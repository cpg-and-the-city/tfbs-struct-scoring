"""Replicate floor for cross-crystal hydrogen-bond comparisons (docs/part2_crystal_noise_check.md).

5EF6 (methylated) and 5EDN (unmethylated) each hold four independent copies of the HOXB13-DNA
complex. Within one crystal the methylation state is identical by definition, so the spread across
its four copies is measurement-and-modelling noise: a floor to judge the between-crystal difference
against.

Scores every prepared copy with the main ProFlex scorer, then reports, per term:

  * each crystal's four copies, mean, sd
  * mean pairwise |difference| within a crystal vs across crystals
  * whether each copy's nearest neighbour is a sibling
  * Welch's t-test on the two groups (n = 4 each)

Needs `make fetch contacts prepare CONFIG=config/config.fourcopy.yaml` first.

    .venv/bin/python scripts/fourcopy_noise.py --config config/config.fourcopy.yaml
"""
import argparse
import itertools
import json
import logging
import math
import statistics as st
import tempfile
from pathlib import Path

import pandas as pd

from hdprep import load_config, project_path
from hdscore import proflex
from hdscore.score import dna_map_from_window

log = logging.getLogger("fourcopy")
TERMS = ("hb_base", "hb_total")


def score_copies(cfg, pdb_ids, chains):
    """Score every (pdb_id, chain) copy; one row per complex."""
    exe, home = proflex.tool_paths(cfg)
    prepared = project_path(cfg, "prepared")
    windows = project_path(cfg, "windows")
    rows = []
    for pdb_id in pdb_ids:
        for chain in chains:
            name = f"{pdb_id}_{chain}"
            window = json.loads((windows / f"{name}.json").read_text())
            with tempfile.TemporaryDirectory() as work:
                _, summary = proflex.score_file(prepared / f"{name}.pdb", Path(work), chain,
                                                dna_map_from_window(window), None, exe, home)
            log.info("%s  bonds %3d  hb_base %9.3f  hb_total %9.3f",
                     name, summary["n_hbonds"], summary["hb_base"], summary["hb_total"])
            rows.append({"name": name, "pdb_id": pdb_id, "chain": chain,
                         "n_hbonds": summary["n_hbonds"],
                         **{t: summary[t] for t in TERMS}})
    return pd.DataFrame(rows)


def welch(a, b):
    """Welch's t statistic, degrees of freedom and two-sided p (no SciPy dependency)."""
    na, nb = len(a), len(b)
    va, vb = st.variance(a) / na, st.variance(b) / nb
    se = math.sqrt(va + vb)
    t = (st.mean(a) - st.mean(b)) / se
    df = (va + vb) ** 2 / (va ** 2 / (na - 1) + vb ** 2 / (nb - 1))
    return t, df, student_p(t, df)


def student_p(t, df):
    """Two-sided p for Student's t: the regularized incomplete beta I_x(df/2, 1/2)."""
    return betainc(df / 2, 0.5, df / (df + t * t))


def betainc(a, b, x, iterations=300, tiny=1e-30):
    """Regularized incomplete beta I_x(a, b) by the Lentz continued fraction."""
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    log_beta = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
    front = math.exp(a * math.log(x) + b * math.log1p(-x) - log_beta) / a
    f, c, d = 1.0, 1.0, 0.0
    for i in range(iterations):
        m = i // 2
        if i == 0:
            numerator = 1.0
        elif i % 2 == 0:
            numerator = m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m))
        else:
            numerator = -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1))
        d = 1.0 + numerator * d
        d = 1 / (tiny if abs(d) < tiny else d)
        c = 1.0 + numerator / c
        c = tiny if abs(c) < tiny else c
        f *= c * d
        if abs(1 - c * d) < 1e-12:
            break
    return front * (f - 1)


def noise_floor(scores, term, groups):
    """Within-crystal spread against the between-crystal difference, for one term."""
    values = {g: list(scores.loc[scores.pdb_id == g, term]) for g in groups}
    within = [abs(x - y) for v in values.values() for x, y in itertools.combinations(v, 2)]
    between = [abs(x - y) for x in values[groups[0]] for y in values[groups[1]]]
    labelled = [(g, v) for g in groups for v in values[g]]
    crossed = sum(1 for i, (g, v) in enumerate(labelled)
                  if min(((abs(v - w), h) for j, (h, w) in enumerate(labelled) if j != i))[1] != g)
    t, df, p = welch(values[groups[0]], values[groups[1]])
    return {"term": term,
            **{f"{g}_mean": st.mean(values[g]) for g in groups},
            **{f"{g}_sd": st.stdev(values[g]) for g in groups},
            **{f"{g}_range": max(values[g]) - min(values[g]) for g in groups},
            "difference_of_means": st.mean(values[groups[0]]) - st.mean(values[groups[1]]),
            "pairwise_within_mean": st.mean(within), "pairwise_within_max": max(within),
            "pairwise_between_mean": st.mean(between), "pairwise_between_min": min(between),
            "nearest_neighbour_crosses_crystal": crossed, "n_copies": len(labelled),
            "welch_t": t, "welch_df": df, "welch_p": p}


def main(config, out_dir=None):
    cfg = load_config(config)
    pdb_ids = list(cfg["fetch"]["pdb_ids"])
    chains = sorted({s["chain"] for s in cfg["structures"]["part1"]})
    if len(pdb_ids) != 2:
        raise SystemExit(f"this test compares exactly two crystals; config lists {pdb_ids}")

    scores = score_copies(cfg, pdb_ids, chains)
    summary = pd.DataFrame(noise_floor(scores, term, pdb_ids) for term in TERMS)

    out = Path(out_dir) if out_dir else project_path(cfg, "results")
    out.mkdir(parents=True, exist_ok=True)
    scores.to_csv(out / "fourcopy_scores.csv", index=False)
    summary.to_csv(out / "fourcopy_noise_floor.csv", index=False)

    for row in summary.to_dict("records"):
        a, b = pdb_ids
        print(f"\n== {row['term']} ==")
        for g in pdb_ids:
            print(f"  {g}: mean {row[f'{g}_mean']:8.2f}  sd {row[f'{g}_sd']:5.2f}  "
                  f"range {row[f'{g}_range']:5.2f}")
        print(f"  difference of means ({a} - {b}): {row['difference_of_means']:+.2f}")
        print(f"  mean pairwise |difference|: within {row['pairwise_within_mean']:.2f} "
              f"(max {row['pairwise_within_max']:.2f}), across {row['pairwise_between_mean']:.2f}")
        print(f"  copies whose nearest neighbour is in the other crystal: "
              f"{row['nearest_neighbour_crosses_crystal']}/{row['n_copies']}")
        print(f"  Welch t = {row['welch_t']:.2f}, df {row['welch_df']:.1f}, p = {row['welch_p']:.3f}")
    print(f"\nwrote {out / 'fourcopy_scores.csv'} and {out / 'fourcopy_noise_floor.csv'}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", default="config/config.fourcopy.yaml")
    parser.add_argument("--out", help="override the output directory")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    main(args.config, args.out)
