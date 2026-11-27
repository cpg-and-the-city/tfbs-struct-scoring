"""make part2: the Part 2 result table -- the frozen methyl term vs the experiments.

Reads the four methylation states per HOXB13 template from Member 3's scores
(results/member3/scores.csv) and the experimental targets in config.yaml (methylation.reference;
docs/DECISIONS.md D11, D13). Two comparisons, sign and rank only, because the methyl term is a
weighted contact count, not an energy:

1. Full vs unmethylated (sign), against Yin 2017 ITC: ddG = -0.81 kcal/mol (methylation helps).
   Predicted dS_full = S(full) - S(unmeth); a match means the same sign.
2. Strand ranking, against Zuo 2017 Methyl-Spec-seq: top-strand methylation about -0.8 kT,
   bottom about +0.1 kT, so top is the more favorable hemimethylation. A match means
   dS_hemiTop < dS_hemiBot.

Negative is favorable on both sides (methyl_score and the experimental energies).

Decoy CpGs (D12) are summarized when the scores contain builds whose build_id contains "decoy";
until Member 2 builds them, the table says they are missing.

Outputs (results/part2/): part2_table.csv (one row per template), part2_states.csv (the scores
behind it), run_metadata.json.
"""
import argparse
import json
import logging
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from hdprep import load_config, start_log, structures

STATES = ("unmeth", "hemiTop", "hemiBot", "full")


def state_scores(scores, template):
    """{state: methyl_score} plus the H-bond total per state for one template, e.g. '5EF6_A'."""
    rows = scores[scores["build_id"].str.startswith(f"{template}_") & scores["meth_state"].isin(STATES)]
    missing = set(STATES) - set(rows["meth_state"])
    if missing:
        raise ValueError(f"{template}: no scores for states {sorted(missing)}")
    if (rows["status"] != "ok").any():
        raise ValueError(f"{template}: unscored builds {sorted(rows.loc[rows['status'] != 'ok', 'build_id'])}")
    rows = rows.set_index("meth_state")
    return rows.loc[list(STATES), ["build_id", "methyl_score", "methyl_contact", "methyl_clash", "hb_total"]]


def compare_template(states, reference):
    """One result row: predicted deltas, experimental targets, and whether sign and rank agree."""
    s = states["methyl_score"]
    d_full, d_top, d_bot = s["full"] - s["unmeth"], s["hemiTop"] - s["unmeth"], s["hemiBot"] - s["unmeth"]
    yin = float(reference["full_vs_unmeth"]["ddG"])
    zuo_top = float(reference["strands"]["hemiTop"])
    zuo_bot = float(reference["strands"]["hemiBot"])
    hb = states["hb_total"]
    return {
        "dS_full": d_full, "dS_hemiTop": d_top, "dS_hemiBot": d_bot,
        "additivity_gap": d_full - (d_top + d_bot),          # 0 when the two methyls score independently
        "dHB_max": float((hb - hb["unmeth"]).abs().max()),   # fixed pose: should be 0
        "yin_ddG_kcal": yin,
        "sign_match_full": bool(np.sign(d_full) == np.sign(yin) and d_full != 0),
        "zuo_hemiTop_kT": zuo_top, "zuo_hemiBot_kT": zuo_bot,
        "predicted_more_favorable_strand": "top" if d_top < d_bot else "bottom" if d_bot < d_top else "tie",
        "measured_more_favorable_strand": "top" if zuo_top < zuo_bot else "bottom" if zuo_bot < zuo_top else "tie",
        "rank_match_strands": bool((d_top < d_bot) == (zuo_top < zuo_bot) and d_top != d_bot),
    }


def decoy_summary(scores):
    """dS for decoy builds (D12) if any exist, else a note. Expect ~0 for a methyl that touches nothing."""
    decoys = scores[scores["build_id"].str.contains("decoy", case=False, na=False)]
    if decoys.empty:
        return {"n_decoys": 0, "note": "decoy CpGs not built yet (D12)"}
    return {"n_decoys": int(len(decoys)), "max_abs_methyl_score": float(decoys["methyl_score"].abs().max()),
            "mean_methyl_score": float(decoys["methyl_score"].mean())}


def main(config_path):
    cfg = load_config(config_path)
    root = Path(cfg["_root"])
    log = start_log("part2", cfg)
    reference = cfg["methylation"]["reference"]
    scores = pd.read_csv(root / cfg["scoring"]["out"] / "scores.csv")
    out_dir = root / "results/part2"
    out_dir.mkdir(parents=True, exist_ok=True)

    table, state_rows = [], []
    for s in structures(cfg):
        if not s["part"].startswith("part2"):
            continue
        template = f"{s['pdb_id']}_{s['chain']}"
        states = state_scores(scores, template)
        row = {"template": template, "role": s["part"].removeprefix("part2_"), **compare_template(states, reference)}
        table.append(row)
        state_rows += [{"template": template, "meth_state": k, **v} for k, v in states.to_dict("index").items()]
        log.info("%s (%s): dS_full %.3f vs Yin %.2f kcal/mol -> sign %s; top %.3f vs bottom %.3f -> "
                 "predicted %s, measured %s (rank %s)", template, row["role"], row["dS_full"],
                 row["yin_ddG_kcal"], "match" if row["sign_match_full"] else "MISMATCH",
                 row["dS_hemiTop"], row["dS_hemiBot"], row["predicted_more_favorable_strand"],
                 row["measured_more_favorable_strand"], "match" if row["rank_match_strands"] else "MISMATCH")

    pd.DataFrame(table).round(6).to_csv(out_dir / "part2_table.csv", index=False)
    pd.DataFrame(state_rows).round(6).to_csv(out_dir / "part2_states.csv", index=False)
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=root, capture_output=True, text=True).stdout.strip()
    meta = {"git_commit": head, "config_hash": cfg["_hash"], "reference": reference,
            "methyl_term": cfg["scoring"]["methyl"], "decoys": decoy_summary(scores)}
    (out_dir / "run_metadata.json").write_text(json.dumps(meta, indent=2, default=str) + "\n")
    log.info("decoys: %s", meta["decoys"])
    log.info("wrote %s", out_dir)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", default="config/config.yaml")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    main(args.config)
