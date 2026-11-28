"""Task 4.3 runner: score tables -> per-position matrices -> predicted motifs.

Two models are built for each Part 1 protein, which is exactly the comparison the project asks
for:

* ``baseline``        -- the stand-in contact score alone
* ``baseline_hbond``  -- the same score plus Member 3's hydrogen-bond term

Outputs go to ``results/member4/motifs/`` (plus a subfolder per coordinate set) as the matrices,
the motifs in JASPAR plain format for Member 1's metric, and one summary row per model.

Every free choice -- clash policy, cap, normalisation, alpha reading, top fraction, term weights --
is read from the ``motif`` block of config.yaml and copied into ``run_metadata.json``, so that the
settings are frozen in the file rather than in somebody's shell history.
"""
import json
from pathlib import Path

import pandas as pd

from hdmotif import baseline as baseline_mod
from hdmotif import matrix as matrix_mod
from hdmotif import motif as motif_mod

# Defaults match docs/DECISIONS.md (D2, D3, D8); config.yaml's motif block overrides them.
DEFAULTS = {
    "clash_policy": "as_built",   # D8: as_built | cap | exclude
    "cap": 10.0,                  # kcal/mol, used only when clash_policy == "cap"
    "normalize": "eq5_minmax",    # D2: eq5_minmax | none | per_alpha
    "selection": "alpha",         # D3: alpha (alpha_base / n_contacted) | fraction (top_fraction)
    "alpha_base": 0.01,
    "alpha_reading": "nucleotides",
    "top_fraction": 0.01,
    "weights": {"baseline": 1.0, "hbond": 1.0},
}
SELECTIONS = ("alpha", "fraction")
MODELS = {"baseline": ("baseline",), "baseline_hbond": ("baseline", "hbond")}


def settings(cfg):
    out = dict(DEFAULTS)
    out.update((cfg.get("motif") or {}))
    out["weights"] = {**DEFAULTS["weights"], **(cfg.get("motif", {}).get("weights") or {})}
    return out


def kept_fraction(opts, window):
    """Share of the 65,536 sequences that builds the motif.

    ``selection="alpha"`` is Farrel's rule (p. i309): alpha_base divided by the number of contacted
    bases, read as configured by ``alpha_reading``. ``selection="fraction"`` uses top_fraction as is.
    """
    if opts["selection"] == "alpha":
        return float(opts["alpha_base"]) / matrix_mod.alpha(window, opts["alpha_reading"])
    if opts["selection"] == "fraction":
        return float(opts["top_fraction"])
    raise KeyError(f"selection must be one of {SELECTIONS}")


def hbond_scores_path(cfg, relaxed=False):
    path = Path(cfg["_root"]) / cfg["scoring"]["out"]
    return (path / "relaxed" if relaxed else path) / "scores.csv"


def main(config_path, relaxed=False, coordinate_set=None):
    from hdprep import load_config, project_path, start_log, structures
    from hdscore import use_coordinate_set
    from hdscore.score import git_commit

    cfg = use_coordinate_set(load_config(config_path), coordinate_set)
    log = start_log("motif", cfg)
    root = Path(cfg["_root"])
    opts = settings(cfg)
    log.info("settings (frozen): %s", json.dumps(opts, sort_keys=True))

    baseline_path = baseline_mod.out_dir(cfg, relaxed, coordinate_set) / "scores.csv"
    hbond_path = hbond_scores_path(cfg, relaxed)
    for path, who in ((baseline_path, "make baseline"), (hbond_path, "Member 3's make score")):
        if not path.exists():
            raise FileNotFoundError(f"{path} not found; run {who} first")
    baseline_scores = pd.read_csv(baseline_path)
    hbond_scores = pd.read_csv(hbond_path)

    destination = root / "results/member4/motifs"
    if coordinate_set:
        destination = destination / coordinate_set
    if relaxed:
        destination = destination / "relaxed"
    destination.mkdir(parents=True, exist_ok=True)

    summary = []
    for structure in [s for s in structures(cfg) if s["part"] == "part1"]:
        pdb_id, chain = structure["pdb_id"], structure["chain"]
        name = f"{pdb_id}_{chain}"
        window = matrix_mod.read_window(project_path(cfg, "windows"), pdb_id, chain)

        def rows(table):
            selected = table[(table["pdb_id"] == pdb_id) & (table["chain"] == chain)]
            failed = selected[selected["status"] != "ok"]
            if len(failed):
                raise ValueError(f"{name}: {len(failed)} builds did not score: "
                                 f"{sorted(failed['build_id'])[:3]}")
            return selected

        matrices, excluded = {}, set()
        for term, table, value_col, native_col in (
                ("baseline", baseline_scores, "base_total", None),
                ("hbond", hbond_scores, "hb_base", "hb_base_minus_native")):
            built, dropped = matrix_mod.term_matrix(
                rows(table), window, value_column=value_col, native_column=native_col,
                clash_policy=opts["clash_policy"], cap=opts["cap"],
                normalize=opts["normalize"], alpha_reading=opts["alpha_reading"])
            matrices[term] = built
            excluded |= dropped
            built.to_csv(destination / f"{name}_{term}_matrix.csv")
            log.info("%s %s: informative positions %s", name, term,
                     matrix_mod.informative_positions(built))

        for model, terms in MODELS.items():
            combined = matrix_mod.combine({t: matrices[t] for t in terms},
                                          {t: opts["weights"][t] for t in terms})
            combined.to_csv(destination / f"{name}_{model}_combined.csv")
            pfm, ppm, info = motif_mod.build_motif(combined, excluded, kept_fraction(opts, window))
            pfm.to_csv(destination / f"{name}_{model}_pfm.csv")
            motif_mod.write_jaspar(ppm, destination / f"{name}_{model}.jaspar", f"{name}_{model}")
            summary.append({"pdb_id": pdb_id, "chain": chain, "model": model,
                            "window_seq": window["window_seq"],
                            "informative_positions": ",".join(str(p) for p in
                                                              matrix_mod.informative_positions(combined)),
                            "alpha": matrix_mod.alpha(window, opts["alpha_reading"]), **info})
            log.info("%s %s: consensus %s (window %s), kept %d of %d",
                     name, model, info["consensus"], window["window_seq"], info["n_kept"], info["n_scored"])

    summary_df = pd.DataFrame(summary)
    summary_df.to_csv(destination / "summary.csv", index=False)
    (destination / "run_metadata.json").write_text(json.dumps({
        "settings": opts, "config_hash": cfg["_hash"], "git_commit": git_commit(root),
        "coordinate_set": coordinate_set, "relaxed": relaxed,
        "baseline_scores": str(baseline_path.relative_to(root)),
        "hbond_scores": str(hbond_path.relative_to(root)),
    }, indent=2, sort_keys=True))
    log.info("wrote %s", destination / "summary.csv")
    return summary_df
