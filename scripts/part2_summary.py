"""Summarize paired replicate differences and the matched-span two-template control."""
import argparse
from pathlib import Path

import pandas as pd

from hdprep import load_config
from part2_normalize import score_delta
from replicate_null import NULL_PAIRS, PROXIMAL_PAIRS


def paired_delta(frame, label, first, second, index, terms):
    parts = []
    for state in [first, second]:
        rows = frame.loc[frame[label] == state].set_index(index, verify_integrity=True).sort_index()
        if list(rows.index) != list(range(8)) or rows[terms].isna().any().any():
            raise ValueError(f"Incomplete {state} replicate set")
        parts.append(rows[terms])
    return parts[1] - parts[0]


def describe(delta, **keys):
    return [dict(**keys, term=term, n=len(series), mean=series.mean(), sd=series.std(),
                 min=series.min(), max=series.max(), n_negative=int((series < 0).sum()))
            for term, series in delta.items()]


def main(config):
    cfg = load_config(config)
    root = Path(cfg["_root"])
    results = root / "results/part2"
    controls = []
    scales = pd.read_csv(results / "canonical_spans.csv").set_index("template")
    for run, pairs in [("matched", NULL_PAIRS), ("independent", NULL_PAIRS),
                       ("proximal_matched", PROXIMAL_PAIRS)]:
        table = pd.read_csv(root / cfg["scoring"]["out"] / f"replicate_null_{run}.tsv", sep="\t")
        if not table.status.eq("ok").all():
            raise ValueError(f"Failed replicate in {run}")
        for first, second, role in pairs:
            delta = paired_delta(table, "build_id", first, second, "replicate", ["base_total", "hb_base", "hb_total"])
            scale = scales.loc["_".join(first.split("_")[:2])]
            delta["combined_delta"] = score_delta(delta, scale, cfg["motif"]["weights"])
            controls.extend(describe(delta, run=run, control=role, reference=first, comparison=second))
    pd.DataFrame(controls).to_csv(results / "replicate_contrasts.csv", index=False)
    table = pd.read_csv(results / "two_template/scores.csv")
    normalized = pd.read_csv(results / "two_template/normalized_contrasts.csv").rename(columns={"meth_state": "state"})
    keys = ["template", "state", "rep"]
    table = table.merge(normalized[keys + ["combined_delta"]], on=keys, validate="one_to_one")
    terms = ["baseline", "hb_base", "combined_delta"]
    relaxed = table.loc[table.rep >= 0]
    relaxed.groupby(["template", "state"])[terms].mean().to_csv(results / "two_template/state_means.csv")
    contrasts = []
    for template, frame in relaxed.groupby("template"):
        for first, second in [("unmeth", "top"), ("unmeth", "bottom"), ("unmeth", "full"), ("bottom", "top")]:
            delta = paired_delta(frame, "state", first, second, "rep", terms)
            contrasts.extend(describe(delta, template=template, reference=first, comparison=second))
    pd.DataFrame(contrasts).to_csv(results / "two_template/paired_contrasts.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config/config.yaml")
    main(parser.parse_args().config)
