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
    Fixed-pose benchmark and burial contrasts relative to unmethylated DNA.
    Uses results/part2/model_contrasts.csv from `make part2`.

Figure 3 (`member4_compare.png`)
    The JASPAR comparison itself, from results/compare/ (`make compare`, after the design lock).
    Left: average symmetric KL to JASPAR per protein and scope, baseline vs baseline + H-bond
    (lower is closer). Right: IC-weighted PCC per aligned column for both models, with the
    best value that column can reach (`pcc_ic_ceiling`). The flat reference is not drawn: it
    scores 0 columns correct by construction, and AKL against it alone is misleading (C3).
    Skipped with a message until results/compare/ exists.

Conventions, so the figures agree with the pipeline:
  * Counts, not frequencies, carry the 0.25 pseudocount (D4) before anything is normalised.
  * Letter heights are p * IC with IC = 2 + sum p log2 p, on the same pseudocounted frequencies
    the comparison scores (C2: one IC definition everywhere).
  * The JASPAR row draws every window position the position map gives a JASPAR column, the same
    `aligned` scope that carries the primary KL in `make compare` (C1); a window position with no
    JASPAR column is left blank rather than guessed at. Dashed outlines mark contacted positions.
  * A triangle under a column marks a position where Member 3's H-bond score separates the bases
    in the as-built set (`as_built_signal` in results/member3/discrimination_by_position.tsv,
    spread > 0.5 kcal/mol): the same as-built scores the logos are built from (D8). The relaxed
    set's 2-sigma column is deliberately not used here: "survives re-minimization" describes the
    relaxed set only and must not label an as-built figure (docs/member3_handoff_to_members_4_5.md).
    A dagger marks such a position the protein does not contact.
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
# Slide-deck theme (final presentation, 2026-12-02): Tailwind slate + indigo, sampled from the PDF.
# Change these five and every figure in this file follows.
SURFACE, INK, INK2, GRID = "#fbfbfb", "#0f172a", "#475569", "#e2e8f0"
BLUE = "#4f46e5"        # indigo-600: the deck's accent, used for "baseline + H-bond" and the signal
NEUTRAL = "#94a3b8"     # slate-400: the comparison series (baseline, decoys, measured)
NEUTRAL_SOFT = "#cbd5e1"  # slate-300: the flat reference
ORANGE, AQUA, RED, GRAY = "#ea580c", "#0d9488", "#dc2626", "#f1f5f9"
BASE_COLOR = {"A": AQUA, "C": BLUE, "G": ORANGE, "T": RED}
MODELS = ("baseline", "baseline_hbond")
ROW_LABEL = {"jaspar": "JASPAR", "baseline": "baseline", "baseline_hbond": "baseline + H-bond"}
PSEUDOCOUNT = 0.25
BOLD = FontProperties(family="DejaVu Sans", weight="bold")


# ---------------------------------------------------------------- data

def load_config(path="config/config.yaml"):
    path = Path(path)
    cfg = yaml.safe_load((path if path.is_absolute() else ROOT / path).read_text())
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
    """Window positions where the as-built H-bond score separates the bases (as_built_signal)."""
    if not DISCRIMINATION.exists():
        return set()
    df = pd.read_csv(DISCRIMINATION, sep="\t")
    df = df[df["template"] == name]
    keep = df["as_built_signal"].astype(str).str.lower() == "true"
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
        "\u25b2 as-built H-bond score separates the bases here (spread > 0.5 kcal/mol)"
        "     \u2020 not contacted by the protein",
        fontsize=8, color=INK2, labelpad=10)
    axes[-1].set_xlim(0, width)
    fig.suptitle(f"{pdb_id}:{chain} predicted motifs vs {spec['matrix_id']} ({spec['release']})",
                 fontsize=11, color=INK, y=0.97)
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor=SURFACE)
    plt.close(fig)
    print(f"wrote {out.relative_to(ROOT)}"
          f"{'' if pcc else '  (PCC slots blank: run make compare after the lock)'}")


PART2_MODELS = [
    ("farrel_benchmark_delta", "Farrel-derived benchmark", "Score difference · lower favors methylation"),
    ("methyl_burial_delta_A2", "Methyl burial", "Buried area difference (Å²) · higher favors methylation"),
]


def plot_fixed_pairs(frame, labels, out, title):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.6), layout="constrained")
    for ax, (field, name, units) in zip(axes, PART2_MODELS):
        ax.axvline(0, color=NEUTRAL, lw=1)
        ax.scatter(frame[field], np.arange(len(labels)), color=BLUE)
        ax.set_yticks(np.arange(len(labels)), labels)
        ax.invert_yaxis()
        ax.set(title=name, xlabel=units)
        ax.spines[["right", "top"]].set_visible(False)
    fig.suptitle(title)
    fig.savefig(out, dpi=180)
    plt.close(fig)


def figure_part2(out):
    frame = pd.read_csv(PART2 / "model_contrasts.csv").query("reference == 'unmeth'")
    labels = frame.template + "   " + frame.comparison.map({"top": "Top", "bottom": "Bottom", "full": "Both"})
    plot_fixed_pairs(frame, labels, out, "Fixed-pose methylation scores relative to unmethylated DNA")


def figure_compare(out):
    """The JASPAR comparison: AKL per protein/scope, and per-column PCC against its ceiling."""
    deltas_path, per_path = COMPARE / "deltas.csv", COMPARE / "per_position.csv"
    if not deltas_path.exists() or not per_path.exists():
        print(f"skipped {out.name}: results/compare/ not there yet (make compare, after the lock)")
        return
    deltas = pd.read_csv(deltas_path)
    per = pd.read_csv(per_path)
    base_c, hb_c = NEUTRAL, BLUE
    scopes = [s for s in ("aligned", "contacted", "core") if s in set(deltas["scope"])]
    proteins = list(dict.fromkeys(deltas["protein"]))

    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.4), facecolor=SURFACE,
                             gridspec_kw={"width_ratios": [1.0, 1.35], "wspace": 0.22})

    # left: AKL, lower is closer to JASPAR
    ax = axes[0]
    ax.set_facecolor(SURFACE)
    labels, x = [], 0.0
    for protein in proteins:
        for scope in scopes:
            r = deltas[(deltas["protein"] == protein) & (deltas["scope"] == scope)].iloc[0]
            b, h = r["akl_symmetric_baseline"], r["akl_symmetric_baseline_hbond"]
            ax.bar(x - 0.21, b, 0.40, color=base_c)
            ax.bar(x + 0.21, h, 0.40, color=hb_c)
            ax.text(x, max(b, h) + 0.06, f"{h - b:+.2f}", ha="center", va="bottom",
                    fontsize=7, color=INK)
            labels.append((x, f"{scope}\n(n={int(r['n_columns'])})"))
            x += 1.0
        x += 0.5
    ax.set_xticks([p for p, _ in labels])
    ax.set_xticklabels([l for _, l in labels], fontsize=7, color=INK2)
    step = len(scopes) + 0.5
    for k, protein in enumerate(proteins):
        ax.text(k * step + (len(scopes) - 1) / 2, -0.15, protein.replace("_", ":"),
                transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=8, color=INK)
    ax.set_ylabel("average symmetric KL to JASPAR (lower = closer)", fontsize=8, color=INK2)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.06)
    ax.set_title("A  distance to JASPAR by scope (change above each pair)",
                 fontsize=9, color=INK, loc="left")

    # right: per-column IC-weighted PCC, aligned scope, with each column's ceiling
    ax = axes[1]
    ax.set_facecolor(SURFACE)
    al = per[per["scope"] == "aligned"]
    cols = (al[al["model"] == "baseline_hbond"]
            .sort_values(["protein", "jaspar_col"])[["protein", "window_pos", "jaspar_col",
                                                    "contacted", "pcc_ic_ceiling"]])
    xs, ticks = [], []
    pos, last = 0.0, None
    for r in cols.itertuples():
        if last is not None and r.protein != last:
            pos += 0.6
        last = r.protein
        get = lambda m: float(al[(al["protein"] == r.protein) & (al["model"] == m)
                                 & (al["window_pos"] == r.window_pos)]["pcc_ic"].iloc[0])
        b, h = get("baseline"), get("baseline_hbond")
        ax.plot([pos - 0.32, pos + 0.32], [r.pcc_ic_ceiling] * 2, color=INK2, linewidth=1.0,
                linestyle=(0, (2, 2)), zorder=1)
        if abs(h - b) > 1e-9:
            ax.annotate("", xy=(pos, h), xytext=(pos, b), zorder=2,
                        arrowprops=dict(arrowstyle="-|>", color=GRID, linewidth=1.4,
                                        shrinkA=4, shrinkB=4))
        ax.scatter([pos], [b], s=34, color=base_c, edgecolor=SURFACE, linewidth=1.5, zorder=3)
        ax.scatter([pos], [h], s=34, color=hb_c, edgecolor=SURFACE, linewidth=1.5, zorder=4)
        xs.append(pos)
        ticks.append(f"J{r.jaspar_col}\nw{r.window_pos}{'' if r.contacted else chr(0x2020)}")
        pos += 1.0
    ax.axhline(0, color=GRID, linewidth=1)
    ax.axhline(0.25, color=RED, linewidth=0.8, linestyle=(0, (1, 2)))
    ax.text(xs[0] - 0.45, 0.27, "0.25 threshold", va="bottom", fontsize=7, color=INK2)
    ax.set_xticks(xs)
    ax.set_xticklabels(ticks, fontsize=7, color=INK2)
    for k, protein in enumerate(dict.fromkeys(cols["protein"])):
        members = [p for p, pr in zip(xs, cols["protein"]) if pr == protein]
        ax.text(np.mean(members), -0.15, protein.replace("_", ":"),
                transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=8, color=INK)
    ax.set_ylabel("IC-weighted PCC with JASPAR", fontsize=8, color=INK2)
    ax.set_title("B  per aligned column (J = JASPAR column, w = window position, "
                 "\u2020 not contacted)", fontsize=9, color=INK, loc="left")

    for ax in axes:
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.spines["left"].set_color(GRID)
        ax.spines["bottom"].set_color(GRID)
        ax.tick_params(length=0)
        ax.yaxis.grid(True, color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    handles = [Patch(color=base_c, label="baseline (stand-in)"),
               Patch(color=hb_c, label="baseline + H-bond"),
               Line2D([], [], color=INK2, linewidth=1.0, linestyle=(0, (2, 2)),
                      label="best PCC the column can reach (B)")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.04), ncol=3,
               frameon=False, fontsize=8)
    fig.text(0.5, -0.06, "B: where the two models agree, the blue point covers the grey one.",
             ha="center", fontsize=7, color=INK2)
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor=SURFACE)
    plt.close(fig)
    print(f"wrote {out.relative_to(ROOT)}")


# ---------------------------------------------------------------- F4-F6 and the calibration backup

CONTACTS = ROOT / "results/member3/contacts.csv"
MEASUREMENTS = ROOT / "results/member1/hoxb13_four_state_measurements.csv"
SCORES = ROOT / "results/member3/scores.csv"


def figure_bond_strength(out):
    """F4: why 1B8I improves and 1IC8 barely does -- the base-contacting bonds in each native.

    Every hydrogen bond to a base in the two native builds, grouped by protein. The conserved-guanine
    contact the paper rests on is Arg258-G20 in 1B8I and Lys273-G304 in 1IC8; the first is worth about
    ten times the second, which is the mechanism behind the asymmetry in the JASPAR comparison (C3).
    Backbone-only and bondless positions are not drawn: a hydrogen-bond term has nothing to say there.
    """
    if not CONTACTS.exists():
        print(f"skipped {out.name}: {CONTACTS} not there")
        return
    c = pd.read_csv(CONTACTS)
    c = c[c["build_id"].str.endswith("_native") & (c["dna_class"] == "base")]
    if c.empty:
        print(f"skipped {out.name}: no base-contacting bonds in the natives")
        return
    proteins = list(dict.fromkeys(c["build_id"]))
    fig, axes = plt.subplots(1, len(proteins), figsize=(10.6, 4.3), facecolor=SURFACE,
                             gridspec_kw={"wspace": 0.42})
    axes = np.atleast_1d(axes)
    hero = {"1B8I_B_native": 258, "1IC8_A_native": 273}
    # one x-scale across both panels: the contrast between the two is the point of the figure
    span = float(c["energy"].min()) * 1.30
    for ax, build in zip(axes, proteins):
        ax.set_facecolor(SURFACE)
        rows = c[c["build_id"] == build].sort_values("energy")
        key = hero.get(build)
        # the conserved-guanine contact only: this residue's bonds to a G, not its other bonds
        is_hero = (rows["prot_resnum"] == key) & (rows["dna_resname"].str.upper().str.endswith("G"))
        labels, values, colours = [], [], []
        for r, flag in zip(rows.itertuples(), is_hero):
            labels.append(f"{r.prot_resname}{r.prot_resnum} {r.prot_atom}\u2192{r.dna_resname}{r.dna_resnum} {r.dna_atom}")
            values.append(r.energy)
            colours.append(BLUE if flag else NEUTRAL)
        y = np.arange(len(values))
        ax.barh(y, values, color=colours, height=0.68)
        ax.set_yticks(y)
        ax.set_yticklabels(labels, fontsize=7.5, color=INK)
        ax.invert_yaxis()
        for i, v in enumerate(values):
            ax.text(v - 0.18, i, f"{v:.2f}", va="center", ha="right", fontsize=7, color=INK2)
        total = float(rows.loc[is_hero, "energy"].sum())
        name = build.replace("_native", "").replace("_", ":")
        res = f"{rows.loc[is_hero, 'prot_resname'].iloc[0].title()}{key}" if is_hero.any() else f"residue {key}"
        ax.set_title(f"{name}   {res} to the conserved G: {total:.2f} kcal/mol",
                     fontsize=9.5, color=INK, loc="left", pad=8)
        ax.set_xlabel("hydrogen-bond energy (kcal/mol, more negative = stronger)", fontsize=8, color=INK2)
        ax.set_xlim(span, 0)
        ax.tick_params(labelsize=7.5, colors=INK2)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
    fig.suptitle("Base-contacting hydrogen bonds in the native structures (blue: the conserved-guanine contact)",
                 fontsize=10.5, color=INK, x=0.012, ha="left", y=0.99)
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor=SURFACE)
    plt.close(fig)
    print(f"wrote {out}")


def figure_decoy_floor(out):
    frame = pd.read_csv(PART2 / "model_contrasts.csv")
    frame = frame[frame.reference.str.startswith("decoy_")]
    labels = frame.template + "   " + frame.reference.str.removeprefix("decoy_")
    plot_fixed_pairs(frame, labels, out, "Fixed-pose decoy sites · methylated minus unmethylated")


def figure_strand_split(out):
    states = ["bottom", "top", "full"]
    scores = pd.read_csv(PART2 / "two_template/model_contrasts.csv").query(
        "reference == 'unmeth' and rep >= 0")
    measured = pd.read_csv(ROOT / "results/member1/hoxb13_four_state_measurements.csv")
    assay = measured.query("sequence_top_5to3 == 'TCGTAAA'").set_index("state").loc[["bH", "tH", "dM"]]
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 4), layout="constrained")
    x = np.arange(3)
    for offset, col in [(-0.03, "E_rep1_kT"), (0.03, "E_rep2_kT")]:
        axes[0].scatter(x + offset, assay[col], color=INK2)
    axes[0].set(title="Mouse HOXB13 assay", ylabel="Binding difference (kT) · lower is tighter")
    for ax, (field, name, units) in zip(axes[1:], PART2_MODELS):
        for template, dx, color in [("5EDN_A", -0.13, BLUE), ("5EF6_A", 0.13, AQUA)]:
            values = scores[scores.template == template].pivot(index="rep", columns="comparison", values=field)
            values = values.loc[range(8), states]
            for rep in values.index:
                ax.scatter(x + dx + (rep-3.5)*0.014, values.loc[rep], s=18, alpha=.7, color=color)
            ax.scatter(x + dx, values.mean(), marker="_", s=250, color=color, label=template[:4])
        ax.set(title=name, ylabel=units)
    for ax in axes:
        ax.axhline(0, lw=.8, ls="--", color=NEUTRAL)
        ax.set_xticks(x, ["Bottom only", "Top only", "Both"])
        ax.set_xlim(-.5, 2.5)
        ax.spines[["right", "top"]].set_visible(False)
    axes[-1].legend(loc="upper left", frameon=False)
    fig.suptitle("Methylation effects relative to unmethylated DNA")
    fig.supxlabel("Assay: two replicates. Models: eight paired relaxed starts per crystal, horizontal marks show means.", fontsize=10)
    fig.savefig(out, dpi=180)
    plt.close(fig)


def figure_calibration(out):
    """Backup (option C): AKL and columns-correct side by side, so neither can be read alone.

    C3: the flat reference wins on AKL against some predictions because symmetric KL is lenient to a
    distribution that claims nothing, yet flat identifies nothing anywhere (0 columns correct, by
    construction). Drawing the two together is the only honest way to show the flat line at all.
    Not part of the main figure set; generated for the paper if the calibration point is made.
    """
    path = COMPARE / "summary.csv"
    if not path.exists():
        print(f"skipped {out.name}: results/compare/ not there yet")
        return
    s = pd.read_csv(path)
    s = s[s["scope"] == "aligned"]
    proteins = list(dict.fromkeys(s["protein"]))
    order = [("baseline", "baseline (stand-in)", NEUTRAL),
             ("baseline_hbond", "baseline + H-bond", BLUE),
             ("flat", "flat motif (claims nothing)", NEUTRAL_SOFT)]
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.0), facecolor=SURFACE, gridspec_kw={"wspace": 0.26})
    width, xs = 0.26, np.arange(len(proteins))
    for ax, col, ylab, title, better in (
            (axes[0], "akl_symmetric", "average symmetric KL to JASPAR",
             "A  distance to JASPAR (lower = closer)", None),
            (axes[1], "n_correct", "aligned columns with PCC \u2265 0.25",
             "B  columns actually identified (higher = better)", None)):
        ax.set_facecolor(SURFACE)
        for k, (model, label, colour) in enumerate(order):
            vals = [float(s[(s["protein"] == p) & (s["model"] == model)][col].iloc[0]) for p in proteins]
            ax.bar(xs + (k - 1) * width, vals, width, color=colour, label=label if ax is axes[0] else None)
            for i, v in enumerate(vals):
                ax.text(xs[i] + (k - 1) * width, v + (0.04 if col == "n_correct" else 0.05),
                        f"{v:.0f}" if col == "n_correct" else f"{v:.2f}",
                        ha="center", va="bottom", fontsize=7.5, color=INK)
        ax.set_xticks(xs)
        ax.set_xticklabels([p.replace("_", ":") for p in proteins], fontsize=9, color=INK)
        ax.set_ylabel(ylab, fontsize=8.5, color=INK2)
        ax.set_title(title, fontsize=9.5, color=INK, loc="left", pad=8)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.grid(axis="y", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=8, colors=INK2)
    axes[0].set_ylim(0, max(s["akl_symmetric"]) * 1.30)   # room for the legend above the bars
    axes[0].legend(frameon=False, fontsize=8, ncol=3, loc="upper left",
                   bbox_to_anchor=(0.0, 1.14), columnspacing=1.2, handlelength=1.3)
    fig.text(0.012, -0.04,
             "Flat beats some predictions on A and none on B: symmetric KL is lenient to a distribution "
             "that makes no claim. Above the flat line in A means overconfident, not uninformative (C3).",
             fontsize=7.5, color=INK2, ha="left")
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor=SURFACE)
    plt.close(fig)
    print(f"wrote {out}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", default="config/config.yaml")
    args = parser.parse_args()
    FIG.mkdir(parents=True, exist_ok=True)
    cfg = load_config(args.config)
    position_map = pd.read_csv(ROOT / cfg["compare"]["position_map"])
    for structure in cfg["structures"]["part1"]:
        pdb_id, chain = structure["pdb_id"], structure["chain"]
        name = f"{pdb_id}_{chain}"
        spec = cfg["compare"]["matrices"][name]
        figure_motifs(name, pdb_id, chain, spec, position_map,
                      FIG / f"member4_motifs_{name}.png")
    figure_part2(FIG / "member4_part2.png")
    figure_compare(FIG / "member4_compare.png")
    figure_bond_strength(FIG / "member4_bond_strength.png")
    figure_decoy_floor(FIG / "member4_decoy_floor.png")
    figure_strand_split(FIG / "member4_strand_split.png")
    figure_calibration(FIG / "member4_calibration_backup.png")


if __name__ == "__main__":
    main()
