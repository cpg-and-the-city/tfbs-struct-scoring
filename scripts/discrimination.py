"""How much can the hydrogen-bond term tell the four bases apart, before and after minimization?

Part 1 reproduces Farrel; the term does not have to improve prediction. But the write-up needs to say
what it can distinguish at all, and whether that discrimination is hydrogen-bond chemistry or a steric
artifact of the fixed-pose protocol. The two coordinate sets answer that together:

  as built    Member 2's single minimization, then substitution, no re-minimization (the paper's order).
              24 of 50 builds carry an atom overlap, flagged `clash` in the manifest.
  relaxed     every build re-minimized (`make relax score-relaxed`). Every clash is relieved, so a
              signal that survives here is not an overlap.

Thresholds matter and are not free, and they are measured on Part 1 coordinates rather than borrowed.
`make replicate-null --pairs part1` re-minimizes the two natives and three key substitutions eight
times each from jittered starts (`results/member3/replicate_null_part1_matched.tsv`): the within-build
sd of `hb_total` is 0.14-0.67 kcal/mol, median 0.449 -- about half the Part 2 figure of 1.04, because
the trimmed Part 1 systems settle more reproducibly (1IC8 especially, at 0.14-0.27).

What the floor applies to is a comparison BETWEEN two bases at one position. Both carry the same
native, so that cancels: the quantity is hb(base A) - hb(base B), two independently minimized builds,
sd = 0.449 * sqrt(2) = 0.635. So a spread between bases is read at 0.64 (1 sigma) and 1.27 (2 sigma).
The as-built set is read at 0.5 because nothing was re-minimized there and the native shares its
coordinates exactly, so its only noise is the substitution itself.

Borrowing Part 2's floor of 1.5 would have been wrong in the strict direction: it put 1IC8 pos6 and
pos7 below noise when the measured Part 1 floor clears both.

  .venv/bin/python scripts/discrimination.py --config config/config.local.yaml
"""
import argparse
import pathlib

import numpy as np
import pandas as pd

from hdprep import load_config, project_path, start_log

AS_BUILT_FLOOR = 0.5    # native shares coordinates with the build; only the substituted pair differs
# Measured on Part 1 coordinates: within-build sd 0.449 (median), so a between-base difference is
# 0.449 * sqrt(2) = 0.635. See replicate_null_part1_matched.tsv and the module docstring.
RELAXED_FLOOR = 0.64    # 1 sigma
RELAXED_2SIGMA = 1.27   # 2 sigma -- the threshold to report a position as discriminating


def load(path, label):
    d = pd.read_csv(path)
    x = d[d["position"].notna() & (d["status"] == "ok") & d["base"].notna()].copy()
    x["template"] = x["pdb_id"] + "_" + x["chain"]
    return x


def rank_agreement(a, b):
    ra, rb = pd.Series(a).rank(), pd.Series(b).rank()
    return float(np.corrcoef(ra, rb)[0, 1]) if len(a) > 2 else np.nan


def main(config_path):
    cfg = load_config(config_path)
    log = start_log("discrimination", cfg)
    root = pathlib.Path(cfg["_root"])
    out_dir = root / cfg["scoring"]["out"]
    ab = load(out_dir / "scores.csv", "as_built")
    rx_path = out_dir / "relaxed" / "scores.csv"
    if not rx_path.exists():
        raise FileNotFoundError(f"{rx_path} not found; run `make relax score-relaxed` first")
    rx = load(rx_path, "relaxed")
    key = ["build_id", "template", "position", "base"]
    m = ab.merge(rx, on=key, suffixes=("_ab", "_rx"))

    rows = []
    for (t, pos), g in m.groupby(["template", "position"]):
        sa = g["hb_total_minus_native_ab"].max() - g["hb_total_minus_native_ab"].min()
        sr = g["hb_total_minus_native_rx"].max() - g["hb_total_minus_native_rx"].min()
        rows.append({"template": t, "position": int(pos), "spread_as_built": round(sa, 3),
                     "spread_relaxed": round(sr, 3),
                     "as_built_signal": bool(sa > AS_BUILT_FLOOR),
                     "relaxed_signal": bool(sr > RELAXED_FLOOR),
                     "relaxed_signal_2sigma": bool(sr > RELAXED_2SIGMA),
                     "any_clash_as_built": bool((g["build_status_ab"] == "clash").any())})
    per_pos = pd.DataFrame(rows).sort_values(["template", "position"])
    per_pos.to_csv(out_dir / "discrimination_by_position.tsv", sep="\t", index=False)

    builds = m[key + ["build_status_ab", "hb_total_minus_native_ab", "hb_total_minus_native_rx",
                      "n_hbonds_ab", "n_hbonds_rx"]].copy()
    builds["survives_relaxation"] = builds["hb_total_minus_native_rx"].abs() > RELAXED_FLOOR
    builds.sort_values("hb_total_minus_native_rx", key=abs, ascending=False).to_csv(
        out_dir / "discrimination_by_build.tsv", sep="\t", index=False)

    log.info("positions with signal: as built %d/%d (>%.1f), relaxed %d/%d (>%.1f), relaxed %d/%d (>%.1f)",
             per_pos["as_built_signal"].sum(), len(per_pos), AS_BUILT_FLOOR,
             per_pos["relaxed_signal"].sum(), len(per_pos), RELAXED_FLOOR,
             per_pos["relaxed_signal_2sigma"].sum(), len(per_pos), RELAXED_2SIGMA)
    for t, g in per_pos.groupby("template"):
        keep = g[g["relaxed_signal"]]["position"].tolist()
        log.info("  %s: positions surviving relaxation above %.1f: %s", t, RELAXED_FLOOR, keep or "none")
    nc = m[m["build_status_ab"] != "clash"]
    log.info("never-clash builds: %d; as built above %.1f: %d; relaxed above %.1f: %d",
             len(nc), AS_BUILT_FLOOR, int((nc["hb_total_minus_native_ab"].abs() > AS_BUILT_FLOOR).sum()),
             RELAXED_FLOOR, int((nc["hb_total_minus_native_rx"].abs() > RELAXED_FLOOR).sum()))
    log.info("rank agreement as built vs relaxed: all %.3f", rank_agreement(
        m["hb_total_minus_native_ab"], m["hb_total_minus_native_rx"]))
    for t, g in m.groupby("template"):
        log.info("  %s %.3f", t, rank_agreement(g["hb_total_minus_native_ab"], g["hb_total_minus_native_rx"]))
    log.info("wrote %s and %s", out_dir / "discrimination_by_position.tsv",
             out_dir / "discrimination_by_build.tsv")
    return per_pos


if __name__ == "__main__":
    p = argparse.ArgumentParser(description="Base discrimination of the H-bond term, as built vs relaxed")
    p.add_argument("--config", default="config/config.yaml")
    main(p.parse_args().config)
