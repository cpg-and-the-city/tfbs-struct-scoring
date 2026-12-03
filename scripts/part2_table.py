"""Compare the two Part 1 components across HOXB13 methylation states and paired decoys."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from hdprep import load_config, structures

STATES = ("unmeth", "hemiTop", "hemiBot", "full")
TERMS = ["base_total", "hb_base"]


def components(hb, baseline, ids):
    """Require exactly one finite, successful observation per build from both scorers."""
    parts = []
    for data, term in [(hb, "hb_base"), (baseline, "base_total")]:
        selected = data[data.build_id.isin(ids)].set_index("build_id", verify_integrity=True).reindex(ids)
        if not selected.status.eq("ok").all() or not np.isfinite(selected[term]).all():
            raise ValueError(f"Missing or failed {term} for {list(ids)}")
        parts.append(selected[term])
    return pd.concat(parts, axis=1)[TERMS]


def main(config, relaxed=False):
    cfg = load_config(config)
    root = Path(cfg["_root"])
    arm = "relaxed" if relaxed else ""
    hb = pd.read_csv(root / cfg["scoring"]["out"] / arm / "scores.csv")
    baseline = pd.read_csv(root / cfg["scoring"]["baseline"]["out"] / arm / "scores.csv")
    manifest = pd.read_csv(root / cfg["paths"]["manifest"])
    states, contrasts, decoys = [], [], []
    yin = cfg["methylation"]["reference"]["full_vs_unmeth"]["ddG"]
    for structure in structures(cfg):
        if not structure["part"].startswith("part2"):
            continue
        template = f"{structure['pdb_id']}_{structure['chain']}"
        ids = [f"{template}_{s}" for s in STATES]
        values = components(hb, baseline, ids)
        for state, (build, row) in zip(STATES, values.iterrows()):
            states.append(dict(template=template, build_id=build, meth_state=state, **row))
            delta = row - values.loc[ids[0]]
            contrasts.append(dict(template=template, meth_state=state, **delta,
                                  yin_full_ddG_kcal_mol=yin if state == "full" else None))
        decoy_ids = set(manifest.loc[manifest.build_id.str.startswith(template+"_decoy_"), "build_id"])
        for build in sorted(decoy_ids):
            if build.endswith("_meth"):
                continue
            pair = components(hb, baseline, [build, build+"_meth"])
            decoys.append(dict(build_id=build, **(pair.iloc[1]-pair.iloc[0])))
        if {b+"_meth" for b in decoy_ids if not b.endswith("_meth")} != {b for b in decoy_ids if b.endswith("_meth")}:
            raise ValueError(f"Unpaired control in {template}")
    out = root / "results/part2" / arm
    out.mkdir(parents=True, exist_ok=True)
    for name, rows in [("states", states), ("table", contrasts), ("decoys", decoys)]:
        pd.DataFrame(rows).round(6).to_csv(out / f"part2_{name}.csv", index=False)
    (out / "run_metadata.json").write_text(json.dumps(dict(config_hash=cfg["_hash"], coordinate_set=arm or "as-built",
        baseline="Part 1 chemistry-weighted contact score", hb_base="ProFlex hydrogen bonds to DNA bases (kcal/mol)",
        contrast="state minus unmethylated; lower favors methylation; raw terms reported separately"), indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--relaxed", action="store_true")
    args = parser.parse_args()
    main(args.config, args.relaxed)
