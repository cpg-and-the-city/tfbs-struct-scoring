"""make part2: the Part 2 result -- one matched methylated vs unmethylated comparison per template.

Per the team's locked assumption 3 (docs/DECISIONS.md D13, P2): compare the methylated and
unmethylated models of the same sequence, use the measured direction from Yin et al. 2017's
calorimetry (ddG = -0.81 kcal/mol, methylation strengthens binding) as the check, and show which
methyl-group contacts contribute. The mouse Methyl-Spec-seq panel (Zuo 2017) is deferred.

For each HOXB13 template (5EF6 primary, 5EGO secondary):
- dS_full = S(full) - S(unmeth) for the methyl term; a match means the same sign as Yin's ddG.
- the same difference for the stand-in baseline and the H-bond term, which do not see the methyl
  (the baseline excludes C5A by design; the pose is fixed), so they predict no effect.
- each 5mC's contact score and the protein atoms it packs against (results/member3/methyl_contacts.csv).
The two hemimethylated states are listed in part2_states.csv for completeness; they are not
compared with any measurement.

Negative is favorable for both the scores and the measured ddG. The methyl term is a weighted
contact count, not an energy, so only the sign is compared (D11).

Decoy CpGs (D12) are summarized when the scores contain builds whose build_id contains "decoy";
until Member 2 builds them, the metadata says they are missing.

Outputs (results/part2/): part2_table.csv, part2_contacts.csv, part2_states.csv, run_metadata.json.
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
    """Methyl-term and H-bond scores per methylation state for one template, e.g. '5EF6_A'."""
    rows = scores[scores["build_id"].str.startswith(f"{template}_") & scores["meth_state"].isin(STATES)]
    missing = set(STATES) - set(rows["meth_state"])
    if missing:
        raise ValueError(f"{template}: no scores for states {sorted(missing)}")
    if (rows["status"] != "ok").any():
        raise ValueError(f"{template}: unscored builds {sorted(rows.loc[rows['status'] != 'ok', 'build_id'])}")
    rows = rows.set_index("meth_state")
    return rows.loc[list(STATES), ["build_id", "methyl_score", "methyl_contact", "methyl_clash", "hb_total"]]


def baseline_by_state(baseline, template):
    """{state: base_total} for one template from the stand-in baseline scores, or None if absent."""
    if baseline is None:
        return None
    rows = baseline[baseline["build_id"].str.startswith(f"{template}_") & baseline["meth_state"].isin(STATES)]
    return None if rows.empty else rows.set_index("meth_state")["base_total"].to_dict()


def compare_template(states, reference, baseline=None):
    """One result row: full vs unmethylated for each term, and whether the methyl term's sign matches Yin."""
    s, hb = states["methyl_score"], states["hb_total"]
    d_full = s["full"] - s["unmeth"]
    yin = float(reference["full_vs_unmeth"]["ddG"])
    row = {
        "dS_full_methyl_term": d_full,
        "dS_full_hbond": hb["full"] - hb["unmeth"],
        "dS_full_baseline": (baseline["full"] - baseline["unmeth"]) if baseline else np.nan,
        "yin_ddG_kcal_per_mol": yin,
        "predicted_direction": "stronger" if d_full < 0 else "weaker" if d_full > 0 else "no change",
        "measured_direction": "stronger" if yin < 0 else "weaker" if yin > 0 else "no change",
        "sign_match": bool(np.sign(d_full) == np.sign(yin) and d_full != 0),
        "additivity_gap": d_full - ((s["hemiTop"] - s["unmeth"]) + (s["hemiBot"] - s["unmeth"])),
    }
    return row


def site_labels(sites):
    """{(chain, resnum): 'top'|'bot'} from config methylation.sites for one template."""
    return {(chain, int(resnum)): label for label, (chain, resnum) in sites.items()}


def contact_rows(methyl_contacts, template, sites):
    """Per 5mC in the fully methylated build: strand label, window position, contact score, partners."""
    rows = methyl_contacts[methyl_contacts["build_id"] == f"{template}_full"]
    labels = site_labels(sites)
    out = []
    for r in rows.itertuples():
        out.append({"template": template, "site": labels.get((r.dna_chain, int(r.dna_resnum)), "?"),
                    "dna": f"{r.dna_chain}{int(r.dna_resnum)}", "window_position": int(r.window_position),
                    "contact": r.contact, "clash": r.clash, "methyl_score": r.score, "partners": r.partners})
    return sorted(out, key=lambda x: x["site"], reverse=True)   # top first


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
    scores_dir = root / cfg["scoring"]["out"]
    scores = pd.read_csv(scores_dir / "scores.csv")
    methyl_contacts = pd.read_csv(scores_dir / "methyl_contacts.csv")
    baseline_path = root / cfg["scoring"]["baseline"]["out"] / "scores.csv"
    baseline = pd.read_csv(baseline_path) if baseline_path.exists() else None
    out_dir = root / "results/part2"
    out_dir.mkdir(parents=True, exist_ok=True)

    table, contacts, state_rows = [], [], []
    for s in structures(cfg):
        if not s["part"].startswith("part2"):
            continue
        template = f"{s['pdb_id']}_{s['chain']}"
        states = state_scores(scores, template)
        row = {"template": template, "role": s["part"].removeprefix("part2_"),
               **compare_template(states, reference, baseline_by_state(baseline, template))}
        site_contacts = contact_rows(methyl_contacts, template, cfg["methylation"]["sites"][template])
        row["contacts_full"] = "; ".join(f"{c['site']} {c['dna']}: {c['contact']:.2f} ({c['partners']})"
                                         for c in site_contacts)
        table.append(row)
        contacts += site_contacts
        state_rows += [{"template": template, "meth_state": k, **v} for k, v in states.to_dict("index").items()]
        log.info("%s (%s): methyl term dS_full %.3f -> %s binding; Yin ddG %.2f kcal/mol -> %s (%s). "
                 "Baseline dS %.3f, H-bond dS %.3f. Contacts: %s", template, row["role"],
                 row["dS_full_methyl_term"], row["predicted_direction"], row["yin_ddG_kcal_per_mol"],
                 row["measured_direction"], "match" if row["sign_match"] else "MISMATCH",
                 row["dS_full_baseline"], row["dS_full_hbond"], row["contacts_full"])

    pd.DataFrame(table).round(6).to_csv(out_dir / "part2_table.csv", index=False)
    pd.DataFrame(contacts).round(6).to_csv(out_dir / "part2_contacts.csv", index=False)
    pd.DataFrame(state_rows).round(6).to_csv(out_dir / "part2_states.csv", index=False)
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=root, capture_output=True, text=True).stdout.strip()
    meta = {"git_commit": head, "config_hash": cfg["_hash"], "reference": reference,
            "methyl_term": cfg["scoring"]["methyl"], "decoys": decoy_summary(scores),
            "deferred": "Methyl-Spec-seq (Zuo 2017) strand comparison: deferred per assumption 3"}
    (out_dir / "run_metadata.json").write_text(json.dumps(meta, indent=2, default=str) + "\n")
    log.info("decoys: %s", meta["decoys"])
    log.info("wrote %s", out_dir)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", default="config/config.yaml")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    main(args.config)
