"""Every figure in the final report, in the locked theme (scripts/figtheme.py).

Run `make report-figures` (or `python scripts/report_figures.py`); output goes to
docs/figures/report/ with the names the outline cites.

  M1  two-template design schematic                 Methods 5.3
  F1  1B8I:B predicted motifs vs JASPAR             Results 6.1
  F2  1IC8:A predicted motifs vs JASPAR             Results 6.1
  F3  JASPAR comparison: AKL by scope, per-column   Results 6.1
  F4  base-contacting bond strengths                Results 6.2
  F5  Part 1 terms across the methylation states    Results 6.3
  F6  four-copies test: template vs methyl          Results 6.3
  F7  burial: assay, four states, top vs bottom     Results 6.4
  F8  decoy floor                                   Results 6.4
  S1  flat-motif calibration                        Methods 5.6
  S2  mixed-area sensitivity                        Results 6.4
  S3  replicate null: the jitter spread             Methods 5.7

F1-F4 and S1 reuse the drawing code in scripts/results_figures.py with this
file's palette substituted, so there is one implementation of each plot and one
place the colours come from.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import figtheme as T  # noqa: E402

T.apply()

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle, FancyArrowPatch  # noqa: E402

OUT = ROOT / "docs/figures/report"
PART2 = ROOT / "results/part2"
TWO = PART2 / "two_template"
MEASURED = ROOT / "results/member1/hoxb13_four_state_measurements.csv"
FOURCOPY = ROOT / "results/fourcopy/fourcopy_scores.csv"


# ------------------------------------------------------------------ shared

def retheme_results_figures():
    """Point scripts/results_figures.py at the locked palette, then hand it back.

    Its figure functions read module-level colour globals, so rebinding them is
    enough; nothing in its drawing logic changes.
    """
    import results_figures as RF

    RF.SURFACE, RF.INK, RF.INK2, RF.GRID = T.SURFACE, T.INK, T.INK2, T.GRID
    RF.BLUE, RF.NEUTRAL, RF.NEUTRAL_SOFT = T.BLUE, T.NEUTRAL, T.NEUTRAL_SOFT
    RF.ORANGE, RF.AQUA, RF.RED, RF.GRAY = T.ORANGE, T.VIOLET, T.CRITICAL, T.FILL_EMPTY
    RF.BASE_COLOR = dict(T.BASE_COLOR)
    RF.ROW_LABEL = dict(T.ROW_LABEL)
    return RF


def jitter(n, width=0.055):
    return np.linspace(-width, width, n) if n > 1 else np.zeros(1)


def strip(ax, x, values, color, label=None, mean=True):
    """One column of points with a mean rule — the paired-start mark used throughout."""
    values = np.asarray(values, dtype=float)
    ax.scatter(x + jitter(len(values)), values, s=22, lw=0, alpha=0.8, color=color,
               label=label, zorder=3)
    if mean:
        ax.scatter([x], [values.mean()], marker="_", s=300, lw=1.8, color=color, zorder=4)
    return values.mean()


def caption(fig, text):
    fig.text(0.0, -0.015, text, fontsize=7.2, color=T.INK2, ha="left", va="top")


# ------------------------------------------------------------------ M1

STATES = [("none", (False, False)), ("bottom only", (False, True)),
          ("top only", (True, False)), ("both", (True, True))]


def fig_m1(out):
    """The Part 2 design: two crystals, four methylation states each, methyls deleted."""
    fig, axes = plt.subplots(2, 1, figsize=(9.6, 5.2), layout="constrained")
    for ax, (template, origin) in zip(axes, [
            ("5EDN:A", "unmethylated crystal"),
            ("5EF6:A", "methylated crystal")]):
        ax.set_axis_off()
        ax.set(xlim=(0, 4.25), ylim=(0.0, 1.14))
        ax.text(-0.04, 1.12, f"{template}   ·   {origin}", fontsize=9.5, weight="bold",
                color=T.INK, ha="left", va="top")
        colour = T.BLUE if template.startswith("5EDN") else T.ORANGE
        for k, (name, (top, bottom)) in enumerate(STATES):
            x = k * 1.06
            # top strand's methyl points up and away; the bottom strand's points down
            for y, present, strand, up in [(0.66, top, "top", True),
                                           (0.40, bottom, "bottom", False)]:
                ax.add_patch(Rectangle((x, y), 0.92, 0.17, facecolor=T.FILL_EMPTY,
                                       edgecolor=T.GRID, lw=0.8))
                ax.text(x + 0.04, y + 0.085, f"5′ {strand}", fontsize=6.8, color=T.INK2,
                        va="center")
                cx = x + 0.64
                my = y + 0.175 if up else y - 0.095
                if present:
                    ax.add_patch(Rectangle((cx, my), 0.1, 0.09, facecolor=colour,
                                           edgecolor="none"))
                    ax.text(cx + 0.05, my + 0.105 if up else my - 0.015, "CH₃", fontsize=6.4,
                            color=colour, ha="center", va="bottom" if up else "top")
                else:
                    ax.add_patch(Rectangle((cx, my), 0.1, 0.09, facecolor="none",
                                           edgecolor=T.NEUTRAL_SOFT, lw=0.8,
                                           linestyle=(0, (1.6, 1.6))))
                ax.add_patch(Rectangle((cx - 0.012, y), 0.124, 0.17, facecolor="none",
                                       edgecolor=colour if present else T.NEUTRAL_SOFT, lw=1.0))
            ax.text(x + 0.46, 0.21, name, fontsize=8.2, color=T.INK, ha="center", va="top")
    fig.suptitle("Part 2 design: each crystal supplies all four methylation states",
                 fontsize=10.5, color=T.INK, x=0.0, ha="left")
    caption(fig, "Both templates are trimmed to common chain A residues 217–276 and an 18-bp duplex, "
                 "so the two arms differ only in which crystal the coordinates came from. Filled box: "
                 "a 5mC methyl carbon present. Dashed box: the same CpG with the methyl deleted — the "
                 "state is a model, not an observed geometry.\nEvery state within a template is the "
                 "same pocket, so pre-organization is shared across its four states and cannot explain "
                 "a difference between them. It can explain a difference between templates (F6).")
    T.save(fig, out)


# ------------------------------------------------------------------ F5

STATE_LABEL = {"unmeth": "None", "hemiBot": "Bottom only", "hemiTop": "Top only",
               "full": "Both"}
STATE_ORDER = ["unmeth", "hemiBot", "hemiTop", "full"]


def fig_f5(out):
    """The Part 1 terms return the same number for all four methylation states."""
    states = pd.read_csv(PART2 / "part2_states.csv")
    table = pd.read_csv(PART2 / "part2_table.csv")
    templates = list(dict.fromkeys(states.template))
    terms = [("base_total", "baseline (stand-in)"), ("hb_base", "base H-bond term")]

    fig, axes = plt.subplots(len(terms), len(templates), figsize=(9.0, 5.0),
                             layout="constrained", sharex=True)
    for i, (field, term_name) in enumerate(terms):
        row = np.concatenate([states[states.template == t][field].values for t in templates])
        pad = max(0.6, 0.06 * (abs(row).max() or 1))
        for j, tmpl in enumerate(templates):
            ax = axes[i, j]
            sub = states[states.template == tmpl].set_index("meth_state").loc[STATE_ORDER]
            v = sub[field].values
            ax.plot(range(4), v, color=T.TEMPLATE_COLOR.get(tmpl, T.BLUE), lw=1.6, zorder=2)
            ax.scatter(range(4), v, s=54, lw=1.6, zorder=3,
                       color=T.TEMPLATE_COLOR.get(tmpl, T.BLUE), edgecolor=T.SURFACE)
            for k, val in enumerate(v):
                ax.annotate(f"{val:.4f}", (k, val), xytext=(0, 9),
                            textcoords="offset points", ha="center", fontsize=7.2,
                            color=T.INK)
            ax.set_ylim(v.mean() - pad, v.mean() + pad)
            ax.set_xticks(range(4), [STATE_LABEL[s] for s in STATE_ORDER])
            ax.set_xlim(-0.45, 3.45)
            if j == 0:
                ax.set_ylabel(f"{term_name}\n(kcal/mol)")
            ax.set_title(f"{'AB'[i]}{j + 1}  {tmpl.replace('_', ':')} · {term_name}")
            T.grid_x_only(ax)

    diffs = table[["base_total", "hb_base"]].to_numpy(dtype=float)
    assert np.all(diffs == 0.0), "part2_table.csv is no longer all zeros — update this caption"
    fig.suptitle("F5  The Part 1 terms return the same number for every methylation state",
                 fontsize=10.5, color=T.INK, x=0.0, ha="left")
    caption(fig, "Fixed poses, no minimization. The line through each panel is flat because the values "
                 "are identical, not merely close: every state-minus-unmethylated difference in "
                 "results/part2/part2_table.csv is exactly 0.0000. The y-axis is zoomed to ±"
                 f"{0.6:.1f} kcal/mol around the mean so that any real movement would be visible.\n"
                 "The four states differ only by the methyl carbon; the baseline excludes it to keep "
                 "the Part 1 atom vocabulary (src/hdmotif/baseline.py), and a methyl can neither donate "
                 "nor accept a hydrogen bond. Identical atoms are scored, so identical numbers come out.\n"
                 "Sources: results/part2/part2_states.csv, results/part2/part2_table.csv.")
    T.save(fig, out)


# ------------------------------------------------------------------ F6

def fig_f6(out):
    """Four-copies test: the between-crystal gap against the within-crystal spread."""
    df = pd.read_csv(FOURCOPY)
    fields = [("base", "base H-bonds (hb_base)"), ("total", "all H-bonds (hb_total)")]
    fig, axes = plt.subplots(1, 2, figsize=(9.8, 4.2), layout="constrained")
    for ax, (field, name) in zip(axes, fields):
        means = {}
        for x, pdb in enumerate(["5EDN", "5EF6"]):
            sub = df[df.pdb == pdb].sort_values("copy")
            colour = T.TEMPLATE_COLOR[pdb]
            means[pdb] = strip(ax, x, sub[field], colour)
            for xi, (_, r) in zip(x + jitter(len(sub)), sub.iterrows()):
                ax.annotate(r["copy"], (xi, r[field]), fontsize=6.4, color=T.INK2,
                            xytext=(0, 6), textcoords="offset points", ha="center")
            lo, hi = sub[field].min(), sub[field].max()
            ax.add_patch(Rectangle((x - 0.26, lo), 0.52, hi - lo, facecolor=colour,
                                   alpha=0.10, zorder=1))
            ax.text(x + 0.30, (lo + hi) / 2, f"within-crystal\nspread {hi - lo:.2f}",
                    fontsize=7, color=T.INK2, va="center")
        gap = abs(means["5EF6"] - means["5EDN"])
        ax.annotate("", xy=(0.5, means["5EF6"]), xytext=(0.5, means["5EDN"]),
                    arrowprops=dict(arrowstyle="<|-|>", color=T.INK, lw=1.2,
                                    shrinkA=0, shrinkB=0), zorder=5)
        ax.text(0.54, (means["5EF6"] + means["5EDN"]) / 2,
                f"between-crystal\ndifference {gap:.2f}", fontsize=7.4, color=T.INK,
                va="center", weight="bold")
        ax.set_xticks([0, 1], ["5EDN\nunmethylated", "5EF6\nmethylated"])
        ax.set_xlim(-0.55, 1.75)
        ax.set_ylabel("H-bond energy (kcal/mol)")
        ax.set_title(f"{'AB'[fields.index((field, name))]}  {name}")
        T.grid_x_only(ax)
    fig.suptitle("F6  The difference between the crystals is not bigger than the difference "
                 "between copies of one crystal", fontsize=10.5, color=T.INK, x=0.0, ha="left")
    caption(fig, "All four crystallographic copies of each structure, scored identically; letters are "
                 "chain ids. Welch's t-test on the between-crystal difference against the within-crystal "
                 "spread: p = 0.138 on base H-bonds, p = 0.024 on all H-bonds. A methylation effect read "
                 "off a single copy of each crystal would be inside the noise the crystals already carry.\n"
                 "Source: results/fourcopy/fourcopy_scores.csv.")
    T.save(fig, out)


# ------------------------------------------------------------------ F7

def fig_f7(out):
    """Burial: the mouse assay, the four-state means, and the paired top-vs-bottom test."""
    sites = pd.read_csv(TWO / "burial_sites.csv")
    relaxed = sites[sites.rep >= 0]
    # a state's burial is the sum over its methylated sites ("full" has two)
    per_rep = (relaxed.groupby(["template", "rep", "state"], as_index=False)
               .methyl_burial_A2.sum())
    measured = pd.read_csv(MEASURED)
    assay = (measured.query("sequence_top_5to3 == 'TCGTAAA'")
             .set_index("state").loc[["bH", "tH", "dM"]])

    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.3), layout="constrained",
                             gridspec_kw={"width_ratios": [1.0, 1.25, 1.0]})
    order = ["bottom", "top", "full"]
    names = ["Bottom only", "Top only", "Both"]
    x = np.arange(3)

    # A: the measurement
    ax = axes[0]
    for col in ("E_rep1_kT", "E_rep2_kT"):
        ax.scatter(x, assay[col], s=34, lw=0, color=T.NEUTRAL, zorder=3)
    ax.axhline(0, lw=0.9, ls=(0, (3, 3)), color=T.NEUTRAL_SOFT)
    ax.fill_between([-0.5, 2.5], -0.25, 0.25, color=T.FILL_EMPTY, zorder=0)
    ax.text(2.42, 0.0, "±0.25 kT\nerror floor", fontsize=7, color=T.INK2, ha="right",
            va="center")
    ax.set(xticks=x, xlim=(-0.5, 2.5), ylabel="binding difference (kT) · lower is tighter")
    ax.set_xticklabels(names)
    ax.set_title("A  measured, mouse HOXB13")
    T.grid_x_only(ax)

    # B: four-state burial means
    ax = axes[1]
    w = 0.34
    for k, tmpl in enumerate(["5EDN_A", "5EF6_A"]):
        vals, errs = [0.0], [0.0]
        for st in order:
            v = per_rep.query("template == @tmpl and state == @st").methyl_burial_A2
            vals.append(v.mean())
            errs.append(v.std())
        ax.bar(np.arange(4) + (k - 0.5) * w, vals, w * 0.92, color=T.TEMPLATE_COLOR[tmpl],
               yerr=errs, error_kw=dict(ecolor=T.INK2, lw=0.9, capsize=2), label=tmpl[:4])
        for xi, v in zip(np.arange(4) + (k - 0.5) * w, vals):
            ax.text(xi, v + 0.7, f"{v:.1f}", ha="center", fontsize=6.8, color=T.INK)
    ax.set(xticks=np.arange(4), ylabel="methyl burial (Å²)")
    ax.set_xticklabels(["None"] + names)
    ax.set_title("B  buried nonpolar area by state")
    ax.legend(ncol=2, loc="upper left")
    T.grid_x_only(ax)

    # C: the paired test — one methyl on each side, so either could win
    ax = axes[2]
    for dx, tmpl in [(-0.16, "5EDN_A"), (0.16, "5EF6_A")]:
        wide = (per_rep.query("template == @tmpl")
                .pivot(index="rep", columns="state", values="methyl_burial_A2"))
        delta = wide["top"] - wide["bottom"]
        strip(ax, dx, delta, T.TEMPLATE_COLOR[tmpl], label=tmpl[:4])
        ax.text(dx, delta.mean() + 0.45,
                f"{delta.mean():+.2f} Å²\n{int((delta > 0).sum())}/{len(delta)} favour top",
                fontsize=7.2, color=T.INK, ha="center", va="bottom")
    ax.axhline(0, lw=1.0, color=T.INK2)
    ax.set(xticks=[-0.16, 0.16], xlim=(-0.5, 0.5), ylim=(-1.2, 7.0),
           ylabel="top-only minus bottom-only (Å²)")
    ax.set_xticklabels(["5EDN", "5EF6"])
    ax.set_title("C  the comparison that could have failed")
    T.grid_x_only(ax)

    fig.suptitle("F7  Nonpolar burial recovers the measured strand order",
                 fontsize=10.5, color=T.INK, x=0.0, ha="left")
    caption(fig, "B and C: eight matched 0.05 Å jittered starts per crystal, re-minimized; points are "
                 "starts, the rule is their mean, whiskers in B are one SD. 'Both' sums the two sites.\n"
                 "C is the only Part 2 comparison with a methyl on each side, so either strand could "
                 "have won — methylated-versus-unmethylated cannot be lost, because area is non-negative. "
                 "Direction only: burial has no conversion to free energy.\nSources: "
                 "results/part2/two_template/burial_sites.csv, "
                 "results/member1/hoxb13_four_state_measurements.csv.")
    T.save(fig, out)


# ------------------------------------------------------------------ F8

def fig_f8(out):
    """What burial reads at CpGs the protein does not contact."""
    frames = []
    for label, path in [("fixed pose", PART2 / "burial_sites.csv"),
                        ("after relaxation", PART2 / "relaxed/burial_sites.csv")]:
        if not path.exists():
            continue
        d = pd.read_csv(path)
        d["pose"] = label
        frames.append(d)
    d = pd.concat(frames, ignore_index=True)
    d = d[d.state.isin(["top", "bottom"]) | d.state.str.startswith("decoy_")]
    d["kind"] = np.where(d.state.str.startswith("decoy_"), "decoy CpG", "native 5mC site")

    fig, ax = plt.subplots(figsize=(8.4, 4.3))
    poses = [p for p in ("fixed pose", "after relaxation") if p in set(d.pose)]
    for i, pose in enumerate(poses):
        for j, (kind, colour) in enumerate([("native 5mC site", T.BLUE),
                                            ("decoy CpG", T.NEUTRAL)]):
            v = d.query("pose == @pose and kind == @kind").methyl_burial_A2.values
            if not len(v):
                continue
            xx = i + (j - 0.5) * 0.42
            ax.scatter(xx + jitter(len(v), 0.07), v, s=30, lw=0, alpha=0.85, color=colour,
                       label=kind if i == 0 else None, zorder=3)
            ax.scatter([xx], [v.max()], marker="_", s=240, lw=1.6, color=colour, zorder=4)
            ax.text(xx, v.max() + 0.5, f"max {v.max():.2f}", fontsize=7, color=T.INK,
                    ha="center")
    ax.set(xticks=range(len(poses)), xlim=(-0.6, len(poses) - 0.4),
           ylabel="methyl burial (Å²)")
    ax.set_xticklabels(poses)
    ax.set_title("F8  Decoy CpGs sit on the floor")
    ax.legend(loc="center right")
    T.grid_x_only(ax)
    caption(fig, "Decoy CpGs were chosen by distance from the protein before any scoring, then "
                 "methylated and scored exactly as the native sites were. Four distant decoys bury "
                 "nothing; the largest nearby decoy reaches 1.68 Å² after relaxation, against "
                 "7.2–15.6 Å² at native single-methyl sites. The measure is reading contact with the "
                 "protein, not the presence of a methyl group.\nSources: "
                 "results/part2/burial_sites.csv, results/part2/relaxed/burial_sites.csv.")
    T.save(fig, out)


# ------------------------------------------------------------------ S2

def fig_s2(out):
    """Does the discarded mixed area change the answer? (It does not change the sign.)"""
    sites = pd.read_csv(TWO / "burial_sites.csv").query("rep >= 0")
    fig, ax = plt.subplots(figsize=(8.0, 4.2))
    weights = [0.0, 0.5, 1.0]
    for tmpl in ["5EDN_A", "5EF6_A"]:
        means, allpos = [], []
        for w in weights:
            sub = sites[sites.template == tmpl].copy()
            sub["area"] = sub.methyl_burial_A2 + w * sub.mixed_A2
            wide = (sub.groupby(["rep", "state"], as_index=False).area.sum()
                    .pivot(index="rep", columns="state", values="area"))
            delta = wide["top"] - wide["bottom"]
            means.append(delta.mean())
            allpos.append(int((delta > 0).sum()))
            strip(ax, w, delta, T.TEMPLATE_COLOR[tmpl], mean=False)
        ax.plot(weights, means, color=T.TEMPLATE_COLOR[tmpl], lw=1.8, marker="o", ms=6,
                label=f"{tmpl[:4]}  ({'/'.join(str(a) for a in allpos)} of 8 favour top)",
                zorder=5)
    ax.axhline(0, lw=1.0, color=T.INK2)
    ax.set(xticks=weights, xlabel="fraction of the mixed-coverage area counted as nonpolar",
           ylabel="top-only minus bottom-only (Å²)", xlim=(-0.08, 1.08))
    ax.set_xticklabels(["0 %\n(reported)", "50 %", "100 %"])
    ax.set_title("S2  The reported sign does not depend on the discard rule")
    ax.legend(loc="upper left")
    T.grid_x_only(ax)
    caption(fig, "Surface points covered by both a nonpolar and a polar protein atom are discarded in "
                 "the reported measure. Counting half or all of them changes the magnitude — in "
                 "opposite directions for the two crystals — and never the sign: 8 of 8 starts favour "
                 "the top strand at every setting. The discarded area is large (18–32 Å² per site "
                 "against 10–16 counted), which is why this check exists.\nSource: "
                 "results/part2/two_template/burial_sites.csv.")
    T.save(fig, out)


# ------------------------------------------------------------------ S3

def fig_s3(out):
    """How much of the spread in a paired comparison is just re-minimization?"""
    path = ROOT / "results/member3/replicate_null_matched.tsv"
    if not path.exists():
        print(f"skipped {out.name}: {path} not there")
        return
    d = pd.read_csv(path, sep="\t").query("status == 'ok'")
    stats = (d.groupby("build_id")
             .agg(n=("hb_base", "size"), sd=("hb_base", "std"),
                  rng=("hb_base", lambda v: v.max() - v.min()))
             .sort_values("rng", ascending=False))
    fig, ax = plt.subplots(figsize=(8.8, max(3.2, 0.26 * len(stats) + 1.6)))
    y = np.arange(len(stats))
    ax.barh(y, stats.rng, 0.66, color=T.NEUTRAL, label="range across starts")
    ax.barh(y, stats.sd, 0.30, color=T.BLUE, label="1 SD")
    ax.set_yticks(y, stats.index, fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("spread in base H-bond energy across jittered starts (kcal/mol)")
    ax.set_title("S3  Eight jittered starts measure minimization noise, nothing else")
    ax.legend(loc="lower right")
    ax.grid(axis="x", visible=True)
    ax.grid(axis="y", visible=False)
    caption(fig, "Each build was re-minimized from eight starts perturbed by 0.05 Å. These are "
                 "technical repeats of one pose: the spread bounds how much of a paired difference "
                 "could be re-minimization, and says nothing about conformational sampling or about "
                 "how the pocket would relax if it were free to.\nSource: "
                 "results/member3/replicate_null_matched.tsv.")
    T.save(fig, out)


# ------------------------------------------------------------------ main

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    RF = retheme_results_figures()
    import yaml

    cfg = yaml.safe_load((ROOT / "config/config.yaml").read_text())
    position_map = pd.read_csv(ROOT / cfg["compare"]["position_map"])
    names = {}
    for k, structure in enumerate(cfg["structures"]["part1"]):
        pdb_id, chain = structure["pdb_id"], structure["chain"]
        name = f"{pdb_id}_{chain}"
        names[name] = f"F{k + 1}"
        RF.figure_motifs(name, pdb_id, chain, cfg["compare"]["matrices"][name],
                         position_map, OUT / f"F{k + 1}_motifs_{name}.png")
    RF.figure_compare(OUT / "F3_jaspar_comparison.png")
    RF.figure_bond_strength(OUT / "F4_bond_strength.png")
    RF.figure_calibration(OUT / "S1_flat_calibration.png")

    fig_m1(OUT / "M1_two_template_design.png")
    fig_f5(OUT / "F5_part1_terms_on_methylation.png")
    fig_f6(OUT / "F6_four_copies.png")
    fig_f7(OUT / "F7_burial_strands.png")
    fig_f8(OUT / "F8_decoy_floor.png")
    fig_s2(OUT / "S2_mixed_area_sensitivity.png")
    fig_s3(OUT / "S3_replicate_null.png")


if __name__ == "__main__":
    main()
