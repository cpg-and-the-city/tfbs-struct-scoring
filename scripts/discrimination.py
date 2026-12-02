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

ALL FOUR BASES, including the native (changed 2026-12-01, found by Member 4). Only the three
non-native bases are built as mutants, so the scores carry three rows per position; the native's own
`hb_total_minus_native` is 0 by definition. Earlier versions spread over those three rows alone, which
was not a decision -- the native build has no `position` or `base`, so `load` dropped it. That
under-reports a position where all three alternatives shift the same way relative to the native: the
spread among them is small while every one of them differs from the native. The floor is unchanged by
including it, because (base A - native) - 0 is still a difference of two independently minimized
builds, so the same sqrt(2) applies. Both spreads are reported; `*_subs_only` is the old definition,
kept so the change is auditable, and the verdicts come from the four-base spread.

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


def four_base_spread(values):
    """(spread over all four bases, spread over the built substitutions only).

    ``values`` holds ``hb_total_minus_native`` for the three non-native bases at one position. The
    native is the fourth base and sits at exactly 0, so the four-base spread includes it.
    """
    v = pd.Series(values).astype(float)
    subs_only = float(v.max() - v.min())
    with_native = float(max(v.max(), 0.0) - min(v.min(), 0.0))
    return with_native, subs_only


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
        # the native is the fourth base at this position; it is not built as a mutant, and its
        # hb_total_minus_native is 0 by definition. See the module docstring.
        sa, sa_subs = four_base_spread(g["hb_total_minus_native_ab"])
        sr, sr_subs = four_base_spread(g["hb_total_minus_native_rx"])
        rows.append({"template": t, "position": int(pos),
                     "spread_as_built": round(sa, 3),
                     "spread_as_built_subs_only": round(sa_subs, 3),
                     "spread_relaxed": round(sr, 3),
                     "spread_relaxed_subs_only": round(sr_subs, 3),
                     "n_substitutions": int(len(g)),
                     "as_built_signal": bool(sa > AS_BUILT_FLOOR),
                     "relaxed_signal": bool(sr > RELAXED_FLOOR),
                     "relaxed_signal_2sigma": bool(sr > RELAXED_2SIGMA),
                     "verdict_differs_from_subs_only":
                         bool((sr > RELAXED_2SIGMA) != (sr_subs > RELAXED_2SIGMA)),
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
    changed = per_pos[per_pos["verdict_differs_from_subs_only"]]
    if len(changed):
        log.info("including the native changes the 2-sigma verdict at %d position(s):", len(changed))
        for r in changed.itertuples():
            log.info("  %s pos%d: %.3f over the 3 substitutions -> %.3f over all four bases",
                     r.template, r.position, r.spread_relaxed_subs_only, r.spread_relaxed)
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
