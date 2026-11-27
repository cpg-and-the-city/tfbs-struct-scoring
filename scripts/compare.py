"""make compare: predicted motifs vs JASPAR, on the fixed register, once, after the design lock.

Settings come from the ``compare`` block of config.yaml; the reasons are in docs/DECISIONS.md
(D4 KL and pseudocount, D5 matrices, C1 fixed register, C2 one IC function, no trimming).

For each Part 1 protein and each model (``baseline``, ``baseline_hbond``, plus a ``flat`` reference
motif as a scale bar) this scores the predicted window columns against the JASPAR columns the
position map assigns them, keeping only positions the map marks ``comparable``. It also runs
``motif_compare.align()`` as a check of whether a free alignment would agree with the register.

Lock-before-look: the script refuses to run unless the tag named by ``compare.lock_tag`` exists and
is an ancestor of HEAD, so the comparison can only ever see settings that were committed first.

Outputs (results/compare/): per_position.csv, summary.csv, alignment_check.csv, run_metadata.json.
"""
import argparse
import json
import logging
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import motif_compare as mc
from hdprep import load_config, start_log, structures

MODELS = ("baseline", "baseline_hbond")


def lock_status(root, tag):
    """Return (ok, message, tag_commit). ok is True only if `tag` exists and HEAD descends from it."""
    def git(*args):
        return subprocess.run(["git", *args], cwd=root, capture_output=True, text=True)
    found = git("rev-parse", "--verify", "--quiet", f"refs/tags/{tag}^{{commit}}")
    if found.returncode != 0:
        return False, f"tag {tag!r} does not exist; lock the design first (docs/DECISIONS.md)", None
    commit = found.stdout.strip()
    if git("merge-base", "--is-ancestor", commit, "HEAD").returncode != 0:
        return False, f"HEAD does not contain tag {tag!r} ({commit[:12]})", commit
    return True, f"lock tag {tag} at {commit[:12]} is an ancestor of HEAD", commit


def register_pairs(position_map, pdb_id, chain, comparable_only=True):
    """(window_pos, jaspar_col, strand, contacted) rows for one protein from the position map.

    ``comparable_only=True`` keeps the positions the map marks comparable (contacted and mapped):
    the primary scope. ``False`` keeps every window position that has a JASPAR column, which is the
    pool the core columns (D6) are drawn from.
    """
    rows = position_map[(position_map["pdb"] == pdb_id) & (position_map["protein_chain"] == chain)]
    if rows.empty:
        raise ValueError(f"position map has no rows for {pdb_id}_{chain}")
    if comparable_only:
        rows = rows[rows["comparable"].astype(str).str.lower() == "true"]
    rows = rows[pd.to_numeric(rows["jaspar_col"], errors="coerce").notna()]
    return [{"window_pos": int(r.window_pos), "jaspar_col": int(float(r.jaspar_col)),
             "strand": r.motif_strand, "contacted": str(r.contacted).lower() == "true"}
            for r in rows.itertuples()]


def core_pairs(setting, name, experimental_counts, mapped, pseudocount, core_n=4):
    """The mapped pairs whose JASPAR columns are the core columns (D6), or None while D6 is pending.

    ``setting`` is ``compare.core_columns`` from config.yaml:
      - null: pending, no core scope is reported
      - "top_ic": the ``core_n`` mapped JASPAR columns with the highest IC (pseudocounted, the C2
        definition); ties go to the lower column number. Uses only the JASPAR matrix.
      - {protein: [jaspar columns]}: an explicit list per protein, e.g. {1B8I_B: [3, 4, 5, 6]}
    """
    if setting is None:
        return None
    if setting == "top_ic":
        freqs = mc.counts_to_freqs(experimental_counts, pseudocount)
        ranked = sorted(mapped, key=lambda p: (-mc.ic(freqs[p["jaspar_col"] - 1]), p["jaspar_col"]))
        chosen = {p["jaspar_col"] for p in ranked[:core_n]}
    elif isinstance(setting, dict):
        if name not in setting:
            raise KeyError(f"compare.core_columns has no entry for {name}")
        chosen = {int(c) for c in setting[name]}
        unmapped = chosen - {p["jaspar_col"] for p in mapped}
        if unmapped:
            raise ValueError(f"{name}: core columns {sorted(unmapped)} have no window position in the register")
    else:
        raise ValueError(f"compare.core_columns must be null, 'top_ic' or a mapping, got {setting!r}")
    return sorted((p for p in mapped if p["jaspar_col"] in chosen), key=lambda p: p["jaspar_col"])


def jaspar_counts(matrix_id, release):
    """(width, 4) count matrix in A, C, G, T order from the bundled JASPAR release."""
    from pyjaspar import jaspardb
    motif = jaspardb(release=release).fetch_motif_by_id(matrix_id)
    return np.array([[motif.counts[b][j] for b in mc.BASES] for j in range(motif.length)], dtype=float)


def predicted_counts(motif_dir, name, model):
    """(8, 4) count matrix from Member 4's PFM CSV (bases as rows, window positions as columns)."""
    pfm = pd.read_csv(Path(motif_dir) / f"{name}_{model}_pfm.csv", index_col=0)
    return pfm.loc[list(mc.BASES)].to_numpy(dtype=float).T


def main(config_path):
    cfg = load_config(config_path)
    root = Path(cfg["_root"])
    opts = cfg["compare"]
    log = start_log("compare", cfg)

    ok, message, tag_commit = lock_status(root, opts["lock_tag"])
    if not ok:
        log.error("refusing to compare: %s", message)
        sys.exit(2)
    log.info(message)

    position_map = pd.read_csv(root / opts["position_map"])
    motif_dir = root / "results/member4/motifs"
    out_dir = root / "results/compare"
    out_dir.mkdir(parents=True, exist_ok=True)

    per_position, summary, alignment = [], [], []
    for s in [s for s in structures(cfg) if s["part"] == "part1"]:
        name = f"{s['pdb_id']}_{s['chain']}"
        spec = opts["matrices"][name]
        exp = jaspar_counts(spec["matrix_id"], spec["release"])
        pairs = register_pairs(position_map, s["pdb_id"], s["chain"])
        scopes = {"comparable": pairs}
        core = core_pairs(opts.get("core_columns"), name, exp,
                          register_pairs(position_map, s["pdb_id"], s["chain"], comparable_only=False),
                          opts["pseudocount"], opts.get("core_n", 4))
        if core is not None:
            scopes["core"] = core
        models = {m: predicted_counts(motif_dir, name, m) for m in MODELS}
        models["flat"] = np.ones((8, 4))   # scale bar: a prediction with no preference anywhere
        for model, pred in models.items():
            tag = {"protein": name, "model": model, "matrix_id": spec["matrix_id"], "release": spec["release"]}
            for scope, scope_pairs in scopes.items():
                rows, stats = mc.compare_fixed(exp, pred, scope_pairs, opts["pseudocount"], opts["pcc_threshold"])
                per_position += [{**tag, "scope": scope, **r} for r in rows]
                summary.append({**tag, "scope": scope, **stats})
                log.info("%s %s [%s]: %d/%d columns correct, mean pcc_ic %.3f, AKL %.3f",
                         name, model, scope, stats["n_correct"], stats["n_columns"], stats["mean_pcc_ic"],
                         stats["akl_symmetric"])
            if opts.get("alignment_check") and model != "flat":
                best = mc.align(mc.counts_to_freqs(exp, opts["pseudocount"]),
                                mc.counts_to_freqs(pred, opts["pseudocount"]))
                register_offset = pairs[0]["jaspar_col"] - pairs[0]["window_pos"]
                alignment.append({**tag, "free_strand": best["strand"], "free_offset": best["offset"],
                                  "register_strand": "+" if pairs[0]["strand"] == "ref" else "-",
                                  "register_offset": register_offset,
                                  "agrees": best["strand"] == ("+" if pairs[0]["strand"] == "ref" else "-")
                                  and best["offset"] == register_offset,
                                  "free_score": best["score"]})

    pd.DataFrame(per_position).to_csv(out_dir / "per_position.csv", index=False)
    pd.DataFrame(summary).to_csv(out_dir / "summary.csv", index=False)
    pd.DataFrame(alignment).to_csv(out_dir / "alignment_check.csv", index=False)
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=root, capture_output=True, text=True).stdout.strip()
    meta = {"lock_tag": opts["lock_tag"], "lock_commit": tag_commit, "git_commit": head,
            "config_hash": cfg["_hash"], "settings": {k: v for k, v in opts.items()},
            "scopes": "comparable (primary)" + ("" if opts.get("core_columns") is None else " + core (D6)"),
            "core_columns_note": None if opts.get("core_columns") is not None
            else "core_columns pending team decision (D6); core scope not reported"}
    (out_dir / "run_metadata.json").write_text(json.dumps(meta, indent=2, default=str) + "\n")
    log.info("wrote %s", out_dir)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", default="config/config.yaml")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    main(args.config)
