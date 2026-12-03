"""Compare methyl burial and the Farrel-derived benchmark on identical coordinate pairs."""
import argparse
import hashlib
import math
from pathlib import Path

import pandas as pd

from hdprep import load_config, project_path
from hdscore.methyl_burial import site_areas
from hdscore.score import read_pdb
from part2_normalize import score_delta
from replicate_null import NULL_PAIRS, PROXIMAL_PAIRS

STATE_NAMES = {"hemiTop": "top", "hemiBot": "bottom"}
STATE_PAIRS = [("top", "unmeth"), ("bottom", "unmeth"), ("full", "unmeth"), ("top", "bottom")]


def validate_panel(frame, expected, key_columns):
    keys = pd.MultiIndex.from_frame(frame[key_columns])
    if keys.has_duplicates or set(keys) != set(expected):
        raise ValueError(f"Incomplete or duplicated state panel for {key_columns}")
    if not frame.combined_delta.map(math.isfinite).all():
        raise ValueError("Nonfinite benchmark score")


def primary_groups(cfg, dest, relaxed):
    folder = Path(cfg["_root"]) / cfg["scoring"]["relax"]["coords"] if relaxed else project_path(cfg, "mutants")
    normalized = pd.read_csv(dest / "normalized_contrasts.csv")
    factors = pd.read_csv(dest / "canonical_spans.csv").set_index("template")
    states = cfg["methylation"]["states"]
    validate_panel(normalized, [(t, s) for t in factors.index for s in states], ["template", "meth_state"])
    for template, frame in normalized.groupby("template"):
        poses = {STATE_NAMES.get(r.meth_state, r.meth_state):
                 (folder / f"{template}_{r.meth_state}.pdb", r.combined_delta) for r in frame.itertuples()}
        yield template, -1, poses, STATE_PAIRS
    for row in pd.read_csv(dest / "part2_decoys.csv").itertuples():
        template, chain, state = row.build_id.split("_", 2)
        template += "_" + chain
        delta = score_delta(row._asdict(), factors.loc[template], cfg["motif"]["weights"])
        poses = {state: (folder / f"{row.build_id}.pdb", 0),
                 state+"_meth": (folder / f"{row.build_id}_meth.pdb", delta)}
        yield template, -1, poses, [(state+"_meth", state)]


def matched_groups(root, dest):
    work = root / "data/part2_two_template"
    frame = pd.read_csv(dest / "normalized_contrasts.csv")
    expected = [(t, s, r) for t in ("5EDN", "5EF6") for s in ("top", "bottom", "unmeth", "full")
                for r in range(-1, 8)]
    validate_panel(frame, expected, ["template", "meth_state", "rep"])
    for (template, rep), rows in frame.groupby(["template", "rep"]):
        poses = {}
        for row in rows.itertuples():
            filename = f"{template}_{row.meth_state}"
            path = work / ("fixed" if rep < 0 else "relaxed") / (filename + ("" if rep < 0 else f"_{rep}") + ".pdb")
            poses[row.meth_state] = (path, row.combined_delta)
        yield template+"_A", rep, poses, STATE_PAIRS


def control_groups(cfg, dest, run):
    root = Path(cfg["_root"])
    mode = "independent" if run == "independent" else "matched"
    folder = root / "data/replicate_null" / f"relaxed_{mode}"
    scores = pd.read_csv(root / cfg["scoring"]["out"] / f"replicate_null_{run}.tsv", sep="\t")
    if not scores.status.eq("ok").all():
        raise ValueError(f"Failed build in {run}")
    factors = pd.read_csv(dest / "canonical_spans.csv").set_index("template")
    scores = scores.set_index(["build_id", "replicate"], verify_integrity=True)
    for first, second, _ in PROXIMAL_PAIRS if run == "proximal_matched" else NULL_PAIRS:
        template = "_".join(first.split("_")[:2])
        for rep in range(8):
            poses = {}
            for build in (first, second):
                state = build[len(template)+1:]
                value = score_delta(scores.loc[(build, rep)], factors.loc[template], cfg["motif"]["weights"])
                poses[state] = (folder / f"{build}__r{rep:02d}.pdb", value)
            ref, comp = first[len(template)+1:], second[len(template)+1:]
            yield template, rep, poses, [(comp, ref)]


def expected_sites(cfg, template, state):
    if state.startswith("decoy_"):
        return [state.split("_")[1]] if state.endswith("_meth") else []
    sites = cfg["methylation"]["sites"].get(template)
    if template == "5EDN_A":
        sites = {"top": ("F", 7), "bot": ("C", 12)}
    names = {"unmeth": [], "top": ["top"], "bottom": ["bot"], "full": ["top", "bot"]}[state]
    return ["".join(map(str, sites[name])) for name in names]


def main(cfg, arm):
    root = Path(cfg["_root"])
    dest = root / "results/part2"
    if arm in ("fixed", "relaxed"):
        dest = dest / ("relaxed" if arm == "relaxed" else "")
        groups = primary_groups(cfg, dest, arm == "relaxed")
    elif arm == "two_template":
        dest = dest / arm
        groups = matched_groups(root, dest)
    else:
        groups = control_groups(cfg, dest, arm)
        dest = dest / "controls" / arm
    poses, sites, contrasts = [], [], []
    for template, rep, entries, pairs in groups:
        areas = {}
        key = dict(template=template, rep=rep)
        for state, (path, benchmark) in entries.items():
            if not math.isfinite(benchmark):
                raise ValueError(f"Nonfinite benchmark for {path}")
            rows = site_areas(read_pdb(path), template.split("_")[1], expected_sites(cfg, template, state))
            sites.extend(dict(**key, state=state, **row) for row in rows)
            areas[state] = sum(r["methyl_burial_A2"] for r in rows)
            poses.append(dict(**key, state=state, methyl_burial_A2=areas[state], n_methyl=len(rows),
                              sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        for comp, ref in pairs:
            contrasts.append(dict(**key, comparison=comp, reference=ref,
                                  farrel_benchmark_delta=entries[comp][1]-entries[ref][1],
                                  methyl_burial_delta_A2=areas[comp]-areas[ref]))
    dest.mkdir(parents=True, exist_ok=True)
    for rows, name in [(poses, "burial_poses"), (sites, "burial_sites"), (contrasts, "model_contrasts")]:
        pd.DataFrame(rows).to_csv(dest / f"{name}.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--arm", choices=["fixed", "relaxed", "two_template", "matched", "independent",
                                          "proximal_matched"], required=True)
    args = parser.parse_args()
    main(load_config(args.config), args.arm)
