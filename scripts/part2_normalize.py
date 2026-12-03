"""Apply the Part 1 Eq. 5 scale and weights to paired methylation-state differences."""
import argparse
import copy
import json
from pathlib import Path

import numpy as np
import pandas as pd

from hdmotif import baseline, matrix
from hdmotif.build import settings
from hdprep import load_config, project_path, structures
from hdprep.mutate import idealize_window, load_templates, substitute_pair
from hdprep.pdbio import get_residue
from hdprep.variants import amber_libs, read_pdb, write_pdb
from hdscore import proflex
from hdscore.score import dna_map_from_window

TERMS = {"baseline": "base_total", "hbond": "hb_base"}


def reference_panel(cfg, window, native_path, chain, dest, protein_range):
    """Score a canonical native and three alternative base pairs per position, as in Part 1."""
    root = Path(cfg["_root"])
    templates = load_templates(root / cfg["x3dna"]["home"] / "config", amber_libs(cfg))
    model = read_pdb(native_path)
    idealize_window(model, window, templates)
    dest.mkdir(parents=True, exist_ok=True)
    params = baseline.BaselineParams.from_config(cfg)
    mapping = dna_map_from_window(window)
    exe, home = proflex.tool_paths(cfg)
    rows = []

    def score(build, name, pos=None, base=None):
        path = dest / f"{name}.pdb"
        write_pdb(build, path)
        _, contact = baseline.score_model(read_pdb(path), chain, mapping, params, protein_range)
        if contact["problems"]:
            raise ValueError(contact["problems"])
        _, hb = proflex.score_file(path, dest / name, chain, mapping, protein_range, exe, home)
        rows.append(dict(build_id=name, is_native=pos is None, position=pos, base=base,
                         base_total=contact["base_total"], hb_base=hb["hb_base"]))

    score(model, "native")
    for site in window["positions"]:
        for base in "ACGT":
            if site["ref_base"] == base:
                continue
            build = copy.deepcopy(model)
            pair = [get_residue(build[site[f"{s}_chain"]], site[f"{s}_resnum"]) for s in ["ref", "comp"]]
            substitute_pair(*pair, base, templates)
            score(build, f"pos{site['position']:02d}_{base}", site["position"], base)
    return pd.DataFrame(rows)


def spans(panel, window):
    """The full 4^8 additive-sequence span is the sum of the eight column spans."""
    factors = {}
    for term, col in TERMS.items():
        values, _ = matrix.term_matrix(panel, window, value_column=col, normalize="none")
        if values.isna().any().any():
            raise ValueError(f"Incomplete canonical panel for {term}")
        factors[term] = float((values.max() - values.min()).sum())
    return factors


def score_delta(frame, factors, weights):
    # For differences on one template the Eq. 5 minimum cancels.
    # Part 1 assigns a flat term zero contribution.
    return sum(frame[col] * (weights[term] / factors[term] if factors[term] else 0.0)
               for term, col in TERMS.items())


def main(config, relaxed=False, two_template=False):
    cfg = load_config(config)
    opts = settings(cfg)
    if opts["normalize"] != "eq5_minmax" or opts["clash_policy"] != "as_built":
        raise ValueError("This analysis requires the canonical Part 1 Eq. 5 and as-built policy.")
    root = Path(cfg["_root"])
    dest = root / "results/part2"
    if two_template:
        work = root / "data/part2_two_template"
        dest = dest / "two_template"
        scores = pd.read_csv(dest / "scores.csv").rename(columns={"baseline": "base_total"})
        frames = []
        for _, group in scores.groupby(["template", "rep"]):
            group = group.copy()
            group[list(TERMS.values())] -= group.loc[group.state == "unmeth", list(TERMS.values())].iloc[0]
            frames.append(group)
        data = pd.concat(frames).rename(columns={"state": "meth_state"})
        cases = [(p, "A", work / "fixed" / f"{p}_unmeth.pdb", work / "windows" / f"{p}_A.json",
                  [217, 276]) for p in ("5EDN", "5EF6")]
    else:
        dest = dest / ("relaxed" if relaxed else "")
        data = pd.read_csv(dest / "part2_table.csv")
        cases = []
        for s in structures(cfg):
            if s["part"].startswith("part2"):
                name = f"{s['pdb_id']}_{s['chain']}"
                cases.append((name, s["chain"], project_path(cfg, "mutants") / f"{name}_unmeth.pdb",
                              project_path(cfg, "windows") / f"{name}.json", s.get("residues")))
    panel_rows, scales, predictions = [], [], []
    for name, chain, native, window_path, protein_range in cases:
        window = json.loads(window_path.read_text())
        folder = root / "data/part2_normalization" / ("matched_span" if two_template else "primary") / name
        panel = reference_panel(cfg, window, native, chain, folder, protein_range)
        factors = spans(panel, window)
        panel_rows.append(panel.assign(template=name))
        scales.append(dict(template=name, **factors, **{t+"_weight": v for t,v in opts["weights"].items()}))
        cols = ["template", "meth_state"] + (["rep"] if two_template else []) + list(TERMS.values())
        group = data.loc[data.template == name, cols].copy()
        group["combined_delta"] = score_delta(group, factors, opts["weights"])
        if not np.isfinite(group.combined_delta).all():
            raise ValueError(f"Nonfinite combined score for {name}")
        predictions.append(group)
    pd.concat(panel_rows, ignore_index=True).to_csv(dest / "canonical_panel.csv", index=False)
    pd.DataFrame(scales).to_csv(dest / "canonical_spans.csv", index=False)
    pd.concat(predictions).to_csv(dest / "normalized_contrasts.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config/config.yaml")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--two-template", action="store_true")
    group.add_argument("--relaxed", action="store_true")
    args = parser.parse_args()
    main(args.config, args.relaxed, args.two_template)
