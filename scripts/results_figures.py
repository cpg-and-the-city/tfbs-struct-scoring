"""Task 4.6: the Member 4 results figures.

  python scripts/results_figures.py            # writes docs/figures/member4_*.png

Figure 1 (one per Part 1 protein, `member4_motifs_{pdb}_{chain}.png`)
    Three sequence logos in the position map's fixed register (C1): the JASPAR reference on top,
    then the motif predicted by the stand-in baseline alone, then baseline + H-bond. The question
    the figure has to answer by eye is whether the H-bond row sits closer to JASPAR than the
    baseline row does. Per-column IC-weighted PCC is printed under each column once
    `make compare` has written results/compare/per_position.csv; until then those slots read "--"
    and everything else in the figure is final.

Figure 2 (`member4_part2.png`)
    The Part 2 comparison: each 5mC's methyl-contact score on each strand, with the summed
    difference against Yin 2017's measured direction, and the baseline and H-bond terms at zero
    (the baseline excludes C5A by construction; the H-bond term is 0 because the pose is fixed, not
    because it cannot see methylation -- re-minimized builds do register it, see Member 3's handoff).
    Needs results/part2/part2_table.csv from `make part2`.

Conventions, so the figures agree with the pipeline:
  * Counts, not frequencies, carry the 0.25 pseudocount (D4) before anything is normalised.
  * Letter heights are p * IC with IC = 2 + sum p log2 p, on the same pseudocounted frequencies
    the comparison scores (C2: one IC definition everywhere).
  * The JASPAR row draws every window position the position map gives a JASPAR column, the same
    `aligned` scope that carries the primary KL in `make compare` (C1); a window position with no
    JASPAR column is left blank rather than guessed at. Dashed outlines mark contacted positions.
  * A triangle under a column marks a position where Member 3's H-bond score still tells the bases
    apart after every build is re-minimized (`relaxed_signal_2sigma` in
    results/member3/discrimination_by_position.tsv, 2-sigma floor 1.27 kcal/mol). A dagger marks
    such a position the protein does not contact: there the change comes from DNA shape, not a
    protein-base hydrogen bond (docs/member3_handoff_to_members_4_5.md).
  * No prediction is used to choose what is drawn.

Colours follow scripts/make_figures.py so the Member 3 and Member 4 figures read as one set.
"""
import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402
from matplotlib.font_manager import FontProperties  # noqa: E402
from matplotlib.patches import PathPatch  # noqa: E402
from matplotlib.textpath import TextPath  # noqa: E402
from matplotlib.transforms import Affine2D  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT / "docs/figures"
MOTIFS = ROOT / "results/member4/motifs"
COMPARE = ROOT / "results/compare"
PART2 = ROOT / "results/part2"
DISCRIMINATION = ROOT / "results/member3/discrimination_by_position.tsv"

BASES = ("A", "C", "G", "T")
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df"
BLUE, ORANGE, AQUA, RED, GRAY = "#2a78d6", "#eb6834", "#1baf7a", "#e34948", "#f0efec"
BASE_COLOR = {"A": AQUA, "C": BLUE, "G": ORANGE, "T": RED}
MODELS = ("baseline", "baseline_hbond")
ROW_LABEL = {"jaspar": "JASPAR", "baseline": "baseline", "baseline_hbond": "baseline + H-bond"}
PSEUDOCOUNT = 0.25
BOLD = FontProperties(family="DejaVu Sans", weight="bold")


# ---------------------------------------------------------------- data

def load_config():
    cfg = yaml.safe_load((ROOT / "config/config.yaml").read_text())
    cfg["_root"] = ROOT
    return cfg


def counts_to_freqs(counts, pseudocount=PSEUDOCOUNT):
    """(width, 4) counts -> frequencies, pseudocount added to the counts (D4)."""
    arr = np.asarray(counts, dtype=float) + float(pseudocount)
    return arr / arr.sum(axis=1, keepdims=True)


def ic(freqs):
    """Information content per column, in bits: 2 + sum_b p log2 p."""
    arr = np.asarray(freqs, dtype=float)
    return 2.0 + np.sum(arr * np.log2(arr), axis=1)


def jaspar_counts(matrix_id, release):
    """(width, 4) JASPAR counts in A, C, G, T order; the same source scripts/compare.py uses."""
    try:
        from pyjaspar import jaspardb
    except ImportError:  # fall back to whatever scripts/fetch_jaspar_motifs.py wrote
        return jaspar_counts_from_file(matrix_id, release)
    motif = jaspardb(release=release).fetch_motif_by_id(matrix_id)
    return np.array([[motif.counts[b][j] for b in BASES] for j in range(motif.length)], dtype=float)


def jaspar_counts_from_file(matrix_id, release):
    hits = sorted((ROOT / "data/jaspar").glob(f"{matrix_id}*.jaspar"))
    if not hits:
        sys.exit(f"no pyjaspar and no data/jaspar/{matrix_id}*.jaspar -- run `make fetch` first")
    rows = {}
    for line in hits[0].read_text().splitlines():
        if line.startswith(">") or not line.strip():
            continue
        base, _, rest = line.partition("[")
        rows[base.strip()] = [float(v) for v in rest.replace("]", "").split()]
    return np.array([rows[b] for b in BASES], dtype=float).T


def predicted_counts(name, model):
    """(8, 4) counts from Member 4's PFM (bases as rows, window positions as columns)."""
    pfm = pd.read_csv(MOTIFS / f"{name}_{model}_pfm.csv", index_col=0)
    return pfm.loc[list(BASES)].to_numpy(dtype=float).T


def register(position_map, pdb_id, chain):
    """Comparable rows for one protein: window_pos -> jaspar_col, with the contacted flag."""
    rows = position_map[(position_map["pdb"] == pdb_id) & (position_map["protein_chain"] == chain)]
    if rows.empty:
        sys.exit(f"position map has no rows for {pdb_id}_{chain}")
    out = []
    for r in rows.itertuples():
        mapped = pd.notna(pd.to_numeric(r.jaspar_col, errors="coerce"))
        out.append({"window_pos": int(r.window_pos),
                    "jaspar_col": int(float(r.jaspar_col)) if mapped else None,
                    "contacted": str(r.contacted).lower() == "true",
                    "mapped": mapped,
                    "strand": r.motif_strand})
    return sorted(out, key=lambda d: d["window_pos"])


def discriminating_positions(name):
    """Window positions where the H-bond score separates bases after re-minimization (2 sigma)."""
    if not DISCRIMINATION.exists():
        return set()
    df = pd.read_csv(DISCRIMINATION, sep="\t")
    df = df[df["template"] == name]
    keep = df["relaxed_signal_2sigma"].astype(str).str.lower() == "true"
    return {int(p) for p in df.loc[keep, "position"]}


def per_column_pcc(name):
    """{(model, window_pos): pcc} from the comparison, or {} before the lock run."""
    path = COMPARE / "per_position.csv"
    if not path.exists():
        return {}
    df = pd.read_csv(path)
    df = df[df["protein"] == name]
    if "scope" in df.columns:          # keep one scope: the primary aligned one
        df = df[df["scope"] == "aligned"] if (df["scope"] == "aligned").any() else df
    col = next((c for c in ("pcc_ic", "pcc", "pcc_weighted") if c in df.columns), None)
    if col is None:
        return {}
    return {(r.model, int(r.window_pos)): float(getattr(r, col)) for r in df.itertuples()}


# ---------------------------------------------------------------- drawing

def letter(ax, base, x, y, width, height):
    """One logo letter scaled into the box (x, y, width, height)."""
    if height <= 0:
        return
    path = TextPath((0, 0), base, size=1, prop=BOLD)
    bb = path.get_extents()
    if bb.width <= 0 or bb.height <= 0:
        return
    tf = (Affine2D().translate(-bb.x0, -bb.y0)
          .scale(width / bb.width, height / bb.height)
          .translate(x, y))
    ax.add_patch(PathPatch(tf.transform_path(path), facecolor=BASE_COLOR[base], edgecolor="none"))


def draw_logo_row(ax, slots, label, highlight=()):
    """One logo row. `slots` is a list of (x_index, freqs or None); None leaves the column blank."""
    for x, freqs in slots:
        if freqs is None:
            ax.add_patch(plt.Rectangle((x + 0.08, 0), 0.84, 2.0, facecolor=GRAY,
                                       edgecolor="none", alpha=0.55, zorder=0))
            continue
        heights = np.asarray(freqs, dtype=float) * float(ic([freqs])[0])
        y = 0.0
        for i in np.argsort(heights):                      # smallest at the bottom
            letter(ax, BASES[i], x + 0.08, y, 0.84, heights[i])
            y += heights[i]
    for x in highlight:
        ax.add_patch(plt.Rectangle((x, 0), 1.0, 2.0, facecolor="none", edgecolor=BLUE,
                                   linewidth=1.4, linestyle=(0, (4, 2)), zorder=5))
    ax.set_ylim(0, 2.05)
    ax.set_ylabel(label, rotation=0, ha="right", va="center", labelpad=12,
                  fontsize=9, color=INK)
    ax.set_yticks([0, 1, 2])
    ax.set_yticklabels(["0", "1", "2"], fontsize=7, color=INK2)
    ax.tick_params(length=0)
    for side in ("top", "right", "bottom"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_color(GRID)


def figure_motifs(name, pdb_id, chain, spec, position_map, out):
    reg = register(position_map, pdb_id, chain)
    width = len(reg)
    exp = jaspar_counts(spec["matrix_id"], spec["release"])
    exp_freqs = counts_to_freqs(exp)
    pred_freqs = {m: counts_to_freqs(predicted_counts(name, m)) for m in MODELS}
    pcc = per_column_pcc(name)
    highlight = [i for i, r in enumerate(reg) if r["contacted"]]
    discriminating = discriminating_positions(name)

    fig, axes = plt.subplots(3, 1, figsize=(1.15 * width + 2.2, 5.0), sharex=True,
                             facecolor=SURFACE, gridspec_kw={"hspace": 0.38})
    rows = [("jaspar", [(i, exp_freqs[r["jaspar_col"] - 1] if r["mapped"] else None)
                        for i, r in enumerate(reg)])]
    rows += [(m, [(i, pred_freqs[m][r["window_pos"] - 1]) for i, r in enumerate(reg)])
             for m in MODELS]
    for ax, (key, slots) in zip(axes, rows):
        ax.set_facecolor(SURFACE)
        draw_logo_row(ax, slots, ROW_LABEL[key], highlight)
        if key in MODELS:
            for i, r in enumerate(reg):
                if not r["mapped"]:
                    continue
                value = pcc.get((key, r["window_pos"]))
                ax.text(i + 0.5, -0.30, "--" if value is None else f"{value:.2f}",
                        ha="center", va="top", fontsize=7,
                        color=INK if value is None or value >= 0.25 else RED)
            ax.text(-0.45, -0.30, "PCC", ha="right", va="top", fontsize=7, color=INK2)

    for i, r in enumerate(reg):
        if r["window_pos"] in discriminating:
            mark = "\u25b2" if r["contacted"] else "\u25b2\u2020"
            axes[-1].text(i + 0.5, -0.62, mark, ha="center", va="top", fontsize=8, color=BLUE)
    axes[-1].tick_params(axis="x", pad=34)
    axes[-1].set_xticks([i + 0.5 for i in range(width)])
    axes[-1].set_xticklabels(
        [f"{r['window_pos']}\n{'J' + str(r['jaspar_col']) if r['mapped'] else '-'}"
         for r in reg], fontsize=7, color=INK2)
    axes[-1].set_xlabel(
        "window position / JASPAR column\n"
        "dashed outline: contacted position     grey: no JASPAR column"
        "     red PCC: below the 0.25 threshold\n"
        "\u25b2 H-bond score still discriminates bases after re-minimizing (2\u03c3)"
        "     \u2020 not contacted by the protein: DNA-shape effect, not a protein\u2013base H-bond",
        fontsize=8, color=INK2, labelpad=10)
    axes[-1].set_xlim(0, width)
    fig.suptitle(f"{pdb_id}:{chain} predicted motifs vs {spec['matrix_id']} ({spec['release']})",
                 fontsize=11, color=INK, y=0.97)
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor=SURFACE)
    plt.close(fig)
    print(f"wrote {out.relative_to(ROOT)}"
          f"{'' if pcc else '  (PCC slots blank: run make compare after the lock)'}")


def figure_part2(out):
    """Part 2: the methylation-state ladder, and which term accounts for the difference."""
    table_path, states_path = PART2 / "part2_table.csv", PART2 / "part2_states.csv"
    if not table_path.exists() or not states_path.exists():
        print(f"skipped {out.name}: results/part2/ incomplete (run make part2)")
        return
    table = pd.read_csv(table_path)
    states = pd.read_csv(states_path)
    order = ["unmeth", "hemiTop", "hemiBot", "full"]

    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.8), facecolor=SURFACE,
                             gridspec_kw={"width_ratios": [1.4, 1.0], "wspace": 0.38})

    # left: the four states, per template. Negative is favourable, so bars drop as methyls are added.
    ax = axes[0]
    ax.set_facecolor(SURFACE)
    pivot = (states.pivot_table(index="meth_state", columns="template", values="methyl_score",
                                aggfunc="first").reindex(order))
    x = np.arange(len(order))
    span = 0.8 / max(len(pivot.columns), 1)
    for k, template in enumerate(pivot.columns):
        role = table.loc[table["template"] == template, "role"]
        label = f"{template} ({role.iloc[0]})" if not role.empty else template
        ax.bar(x + (k - (len(pivot.columns) - 1) / 2) * span, pivot[template], span * 0.9,
               color=[BLUE, ORANGE][k % 2], label=label)
    ax.axhline(0, color=GRID, linewidth=1)
    ax.set_xticks(x)
    ax.set_xticklabels(order, fontsize=8, color=INK2)
    ax.set_ylabel("methyl-contact score", fontsize=8, color=INK2)
    ax.set_title("methylation states (negative = favourable)", fontsize=9, color=INK)
    ax.legend(frameon=False, fontsize=7)

    # right: which term moves at all between full and unmethylated, for the primary template
    ax = axes[1]
    ax.set_facecolor(SURFACE)
    primary = table[table["role"] == "primary"].iloc[0] if "role" in table.columns else table.iloc[0]
    terms = [("methyl", "dS_full_methyl_term"), ("H-bond", "dS_full_hbond"),
             ("baseline", "dS_full_baseline")]
    values = [float(primary[column]) for _, column in terms]
    ax.barh(range(len(terms)), values, 0.5, color=[BLUE if v else GRAY for v in values])
    zero_label = {"H-bond": "  0 (fixed pose)", "baseline": "  0 (excludes the methyl carbon)"}
    for i, v in enumerate(values):
        ax.text(v, i, f" {v:.2f} " if v else zero_label.get(terms[i][0], "  0"),
                va="center", ha="right" if v < 0 else "left", fontsize=7, color=INK2)
    ax.axvline(0, color=GRID, linewidth=1)
    ax.set_yticks(range(len(terms)))
    ax.set_yticklabels([t for t, _ in terms], fontsize=8, color=INK2)
    ax.invert_yaxis()
    ax.set_xlim(min(values) * 1.6, abs(min(values)) * 0.45)
    ax.set_xlabel("full - unmethylated (term units)", fontsize=8, color=INK2)
    ax.set_title(f"{primary['template']} vs Yin 2017 ITC "
                 f"({primary['yin_ddG_kcal_per_mol']} kcal/mol): "
                 f"{'same direction' if primary['sign_match'] else 'opposite direction'}",
                 fontsize=9, color=INK)

    for ax in axes:
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.spines["left"].set_color(GRID)
        ax.spines["bottom"].set_color(GRID)
        ax.tick_params(length=0)
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor=SURFACE)
    plt.close(fig)
    print(f"wrote {out.relative_to(ROOT)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", default="config/config.yaml")
    parser.parse_args()
    FIG.mkdir(parents=True, exist_ok=True)
    cfg = load_config()
    position_map = pd.read_csv(ROOT / cfg["compare"]["position_map"])
    for structure in cfg["structures"]["part1"]:
        pdb_id, chain = structure["pdb_id"], structure["chain"]
        name = f"{pdb_id}_{chain}"
        spec = cfg["compare"]["matrices"][name]
        figure_motifs(name, pdb_id, chain, spec, position_map,
                      FIG / f"member4_motifs_{name}.png")
    figure_part2(FIG / "member4_part2.png")


if __name__ == "__main__":
    main()
