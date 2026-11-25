"""Regenerate the Member 3 figures in docs/figures/ from the result tables.

  .venv/bin/python scripts/make_figures.py      (needs: pip install -e ".[figures]")

Colors follow one fixed scheme: blue = ProFlex / main result, orange = comparison or the paper's
highlighted contact; heatmaps use a diverging blue (favourable) <-> red (penalty) scale with a gray
midpoint at zero.
"""
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RES, FIG = ROOT / "results/member3", ROOT / "docs/figures"
FIG.mkdir(parents=True, exist_ok=True)

SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df"
BLUE, ORANGE, AQUA, RED, GRAY = "#2a78d6", "#eb6834", "#1baf7a", "#e34948", "#f0efec"
DIVERGING = LinearSegmentedColormap.from_list("bgr", ["#1c5cab", "#86b6ef", GRAY, "#f2a3a2", "#c03a39"])
PROTEINS = {"1B8I_B": "1B8I chain B (Ubx)", "1IC8_A": "1IC8 chain A (HNF1α)"}

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": GRID, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "text.color": INK, "font.size": 10, "axes.titlesize": 11, "axes.titleweight": "bold",
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "legend.frameon": False, "figure.dpi": 150,
})


def save(fig, name):
    fig.savefig(FIG / name, bbox_inches="tight")
    plt.close(fig)
    print("wrote", FIG / name)


def windows():
    import json
    return {n: json.loads((ROOT / f"results/member2/windows/{n}.json").read_text()) for n in PROTEINS}


# 1. substitution heatmap ---------------------------------------------------------------------------
def fig_substitution_heatmap():
    s = pd.read_csv(RES / "scores.csv")
    wins = windows()
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.6), constrained_layout=True)
    clip = 12
    norm = TwoSlopeNorm(vmin=-clip, vcenter=0, vmax=clip)
    for ax, (name, title) in zip(axes, PROTEINS.items()):
        native = wins[name]["window_seq"]
        grid = np.full((4, 8), np.nan)
        flags = {}
        for _, r in s[s.build_id.str.startswith(name)].iterrows():
            if r.is_native:
                continue
            i, j = "ACGT".index(r.base), int(r.position) - 1
            grid[i, j] = r.hb_total_minus_native
            flags[(i, j)] = r.build_status
        for j, b in enumerate(native):
            grid["ACGT".index(b), j] = 0.0
        ax.imshow(np.clip(grid, -clip, clip), cmap=DIVERGING, norm=norm, aspect="auto")
        ax.grid(False)
        for i in range(4):
            for j in range(8):
                v = grid[i, j]
                if native[j] == "ACGT"[i]:
                    txt, weight = "native", "normal"
                else:
                    txt, weight = (f"+{v:.0f}" if v >= 9.5 else f"{v:+.1f}") if abs(v) > 0.05 else "0", "normal"
                    if flags.get((i, j)) == "clash":
                        txt += "*"
                color = "white" if abs(v) > 0.6 * clip else INK
                ax.text(j, i, txt, ha="center", va="center", fontsize=8, color=color, fontweight=weight)
            ax.add_patch(plt.Rectangle((j - 0.5, "ACGT".index(native[j]) - 0.5), 1, 1, fill=False,
                                       ec=INK, lw=1.2) if False else plt.Rectangle((0, 0), 0, 0))
        for j, b in enumerate(native):
            ax.add_patch(plt.Rectangle((j - 0.48, "ACGT".index(b) - 0.48), 0.96, 0.96, fill=False, ec=INK2, lw=1))
        ax.set_xticks(range(8), [f"{j + 1}\n{b}" for j, b in enumerate(native)])
        ax.set_yticks(range(4), list("ACGT"))
        ax.set_xlabel("window position (native base)")
        ax.set_ylabel("substituted base")
        ax.set_title(title, loc="left")
        for side in ax.spines.values():
            side.set_visible(False)
    sm = plt.cm.ScalarMappable(cmap=DIVERGING, norm=norm)
    cb = fig.colorbar(sm, ax=axes, shrink=0.85, pad=0.01)
    cb.set_label("ΔHB vs native (kcal/mol)\nred = penalty, blue = gain", color=INK2)
    cb.outline.set_visible(False)
    fig.suptitle("How much each substitution changes the hydrogen-bond energy (ProFlex)", x=0.01, ha="left",
                 fontweight="bold")
    fig.text(0.01, -0.04, "* build flagged 'clash' by Member 2 (unrelaxed overlap). Colors are capped at ±12; "
             "printed values are exact.", color=INK2, fontsize=8.5)
    save(fig, "substitution_heatmap.png")


# 2. native contacts --------------------------------------------------------------------------------
def fig_native_contacts():
    c = pd.read_csv(RES / "contacts.csv")
    key = {"1B8I_B": (258, 20), "1IC8_A": (273, 304)}  # (residue, guanine) highlighted in the paper
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
    for ax, (name, title) in zip(axes, PROTEINS.items()):
        x = c[c.build_id == f"{name}_native"].sort_values("energy", ascending=False)
        labels = [f"{r.prot_resname.title()}{r.prot_resnum} {r.prot_atom} → {r.dna_resname[1]}{r.dna_resnum} {r.dna_atom}"
                  for r in x.itertuples()]
        colors = [ORANGE if (r.prot_resnum, r.dna_resnum) == key[name] else
                  (BLUE if r.dna_class == "base" else "#9ec5f4") for r in x.itertuples()]
        ax.barh(range(len(x)), x.energy, color=colors, height=0.7)
        ax.set_yticks(range(len(x)), labels, fontsize=8.5)
        ax.axvline(0, color=INK2, lw=0.8)
        for i, e in enumerate(x.energy):
            ax.text(e - 0.15, i, f"{e:.1f}", va="center", ha="right", fontsize=8, color=INK2)
        ax.set_xlim(min(x.energy.min() * 1.2, -8), 0.5)
        ax.set_xlabel("bond energy (kcal/mol, more negative = stronger)")
        ax.set_title(f"{title}: {len(x)} bonds, total {x.energy.sum():.1f}", loc="left")
        ax.grid(axis="y", visible=False)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in (ORANGE, BLUE, "#9ec5f4")]
    fig.legend(handles, ["paper's highlighted contact", "other bond to a base", "bond to DNA backbone"],
               loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.08))
    fig.suptitle("Protein–DNA hydrogen bonds in the native structures (ProFlex)", x=0.01, ha="left",
                 fontweight="bold")
    save(fig, "native_contacts.png")


# 3. clash audit ------------------------------------------------------------------------------------
def fig_clash_audit():
    m = pd.read_csv(ROOT / "results/member2/manifest.csv").drop_duplicates("build_id")
    m = m[~m.is_native].copy()
    m["heavy"] = m.notes.map(lambda n: float(re.search(r"closest heavy ([\d.]+|inf)", n).group(1)))
    m["hydrogen"] = m.notes.map(lambda n: float(re.search(r"closest H ([\d.]+|inf)", n).group(1)))
    q = pd.read_csv(RES / "relaxed/relax_qc.tsv", sep="\t").set_index("build_id")
    m["heavy_after"] = m.build_id.map(lambda b: float(q.loc[b, "closest_heavy"].split()[0]))
    m["h_after"] = m.build_id.map(lambda b: float(q.loc[b, "closest_h"].split()[0]))
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.4), constrained_layout=True)
    for ax, (col, after, thr, lab) in zip(axes, [("hydrogen", "h_after", 1.5, "closest hydrogen contact (Å)"),
                                                  ("heavy", "heavy_after", 2.5, "closest heavy-atom contact (Å)")]):
        for k, (name, title) in enumerate(PROTEINS.items()):
            sub = m[m.build_id.str.startswith(name)]
            y = np.full(len(sub), k) + np.linspace(-0.25, 0.25, len(sub))
            ax.scatter(sub[col], y + 0.12, s=28, color=ORANGE, label="as built (paper protocol)" if k == 0 else None,
                       edgecolor=SURFACE, lw=0.8, zorder=3)
            ax.scatter(sub[after], y - 0.12, s=28, color=BLUE, label="after per-build minimization" if k == 0 else None,
                       edgecolor=SURFACE, lw=0.8, zorder=3)
        ax.axvline(thr, color=RED, lw=1.2, ls="--")
        ax.text(thr, 1.55, f" clash threshold {thr} Å", color=RED, fontsize=8.5, va="bottom")
        ax.set_yticks([0, 1], [t.split(" (")[0] for t in PROTEINS.values()])
        ax.set_ylim(-0.6, 1.8)
        ax.set_xlabel(lab)
        ax.grid(axis="y", visible=False)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.13))
    fig.suptitle("Atom overlaps in the 48 substituted structures, before and after minimizing each one",
                 x=0.01, ha="left", fontweight="bold")
    fig.text(0.01, -0.2, "Each dot is one substituted structure. Dots left of the dashed line overlap; "
             "real atoms are rarely closer than ~2 Å (H) or ~2.8 Å (heavy).", color=INK2, fontsize=8.5)
    save(fig, "clash_audit.png")


# 4. paper protocol vs relaxed, and ProFlex vs geometry ---------------------------------------------
def scatter(ax, x, y, ids, title, xl, yl, label_min=8):
    ticks = [-5, 0, 5, 10, 25, 50, 100]
    for k, (name, t) in enumerate(PROTEINS.items()):
        sel = ids.str.startswith(name)
        ax.scatter(x[sel], y[sel], s=36, color=[BLUE, ORANGE][k], edgecolor=SURFACE, lw=0.8, label=t, zorder=3)
    lim = [min(x.min(), y.min()) - 1, max(x.max(), y.max()) + 1]
    ax.plot(lim, lim, color=INK2, lw=0.8, ls=":", zorder=1)
    ax.text(lim[1], lim[1], " y = x", color=INK2, fontsize=8, va="bottom", ha="right")
    for xi, yi, b in zip(x, y, ids):
        if max(abs(xi), abs(yi)) > label_min:
            ax.annotate(b.replace("_native", ""), (xi, yi), xytext=(4, -10), textcoords="offset points",
                        fontsize=7.5, color=INK2)
    ax.set_xscale("symlog", linthresh=10)
    ax.set_yscale("symlog", linthresh=10)
    ax.set_xticks(ticks, [str(t) for t in ticks])
    ax.set_yticks(ticks, [str(t) for t in ticks])
    ax.minorticks_off()
    ax.set_title(title, loc="left")
    ax.set_xlabel(xl)
    ax.set_ylabel(yl)


def fig_comparisons():
    p = pd.read_csv(RES / "scores.csv")
    r = pd.read_csv(RES / "relaxed/scores.csv")
    g = pd.read_csv(RES / "geometry/scores.csv")
    a = p.merge(r, on="build_id", suffixes=("", "_r")).merge(g, on="build_id", suffixes=("", "_g"))
    a = a[~a.is_native]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), constrained_layout=True)
    scatter(axes[0], a.hb_total_minus_native, a.hb_total_minus_native_r, a.build_id,
            "A. Minimizing every structure shrinks the clash outliers",
            "ΔHB, paper protocol (kcal/mol)", "ΔHB, every structure minimized (kcal/mol)")
    scatter(axes[1], a.hb_total_minus_native, a.hb_total_minus_native_g, a.build_id,
            "B. Our re-implementation ranks substitutions like ProFlex",
            "ΔHB, ProFlex (kcal/mol)", "ΔHB, our geometry scorer (kcal/mol)", label_min=50)
    axes[0].legend(loc="upper left", fontsize=8.5)
    fig.text(0.01, -0.05, "Each dot is one substitution (ΔHB = substitution minus native). Axes are linear "
             "between −10 and +10 and logarithmic beyond, so the two clash outliers fit.", color=INK2, fontsize=8.5)
    save(fig, "score_comparisons.png")


# 5. minimization length ----------------------------------------------------------------------------
def fig_minimization_length():
    d = pd.read_csv(RES / "comparisons/minimization_length.csv")

    def parse(key, pat):
        m = re.search(pat, key)
        return float(m.group(1)) if m else np.nan
    d["Arg258→G20"] = d.key.map(lambda k: parse(k, r"258->20: pf (-?[\d.]+)"))
    d["Lys273→G304"] = d.key.map(lambda k: parse(k, r"273->304: pf (-?[\d.]+)"))
    d["Asn270→A416"] = d.key.map(lambda k: parse(k, r"270->416: pf (-?[\d.]+)"))
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8), constrained_layout=True)
    for k, (name, t) in enumerate(PROTEINS.items()):
        x = d[d.template == name]
        axes[0].plot(x.step, x.heavy_rmsd_vs_input, marker="o", ms=5, lw=2, color=[BLUE, ORANGE][k], label=t)
    axes[0].set_title("A. The structure keeps drifting from the crystal", loc="left")
    axes[0].set_ylabel("heavy-atom RMSD from start (Å)")
    series = [("1B8I_B", "Arg258→G20", BLUE), ("1IC8_A", "Asn270→A416", ORANGE), ("1IC8_A", "Lys273→G304", AQUA)]
    for name, col, color in series:
        x = d[d.template == name]
        axes[1].plot(x.step, x[col], marker="o", ms=5, lw=2, color=color, label=col)
    axes[1].set_title("B. …and the key base contacts fade", loc="left")
    axes[1].set_ylabel("contact energy, ProFlex (kcal/mol)")
    axes[1].legend(loc="center right", fontsize=8.5)
    for ax in axes:
        ax.set_xscale("log")
        ax.set_xlabel("minimization steps (Amber, vacuum, no restraints)")
        ax.axvline(200, color=INK2, lw=0.8, ls="--")
        lo, hi = ax.get_ylim()
        ax.text(185, lo + 0.45 * (hi - lo), "paper: 200 steps", color=INK2, fontsize=8, rotation=90,
                ha="right", va="center")
    axes[0].legend(loc="upper left", fontsize=8.5)
    save(fig, "minimization_length.png")


# 6. preparation comparison ---------------------------------------------------------------------------
def fig_preparations():
    path = RES / "comparisons/preparations.csv"
    if not path.exists():
        print("skip preparations (run scripts/compare_preparations.py first)")
        return
    d = pd.read_csv(path)
    d = d[d.scorer == "ProFlex"]
    order = ["Amber, trimmed (Member 2)", "Amber, full crystal complex", "Chimera 1.8, trimmed",
             "Chimera 1.8, chain A + DNA (untrimmed)", "Chimera 1.8, full crystal complex",
             "Crystal + Chimera H, no minimization"]
    contacts = [("1B8I_B", "Arg258->G20"), ("1IC8_A", "Lys273->G304"), ("1IC8_A", "Asn270->A416")]
    colors = [BLUE, "#86b6ef", ORANGE, "#f4a582", "#c0451a", "#b9b8b3"]  # Amber blues, Chimera oranges, gray = none
    fig, ax = plt.subplots(figsize=(10, 3.8), constrained_layout=True)
    w = 0.135
    for k, prep in enumerate(order):
        vals = []
        for name, col in contacts:
            row = d[(d.preparation == prep) & (d.template == name)]
            vals.append(row[col].iloc[0] if len(row) else np.nan)
        xs = np.arange(len(contacts)) + (k - 2.5) * w
        ax.bar(xs, vals, width=w - 0.02, color=colors[k], label=prep)
        for xv, v in zip(xs, vals):
            ax.text(xv, (v if np.isfinite(v) else 0) - 0.3, "–" if not np.isfinite(v) else f"{v:.1f}",
                    ha="center", va="top", fontsize=7, color=INK2)
    ax.axhline(0, color=INK2, lw=0.8)
    ax.set_xticks(range(len(contacts)), [f"{c.replace('->', ' → ')}\n({n.split('_')[0]})" for n, c in contacts])
    ax.set_ylabel("contact energy, ProFlex (kcal/mol)")
    ax.legend(loc="lower left", fontsize=8.5, ncol=3, bbox_to_anchor=(0, -0.42))
    ax.grid(axis="x", visible=False)
    ax.set_title("The paper's key contacts under different structure preparations (more negative = stronger)",
                 loc="left")
    save(fig, "preparations.png")


# 7. methyl term --------------------------------------------------------------------------------------
def fig_methyl():
    path = RES / "comparisons/methyl_check.csv"
    if not path.exists():
        print("skip methyl (run scripts/methyl_check.py first)")
        return
    d = pd.read_csv(path)
    titles = {"5EF6_A": "5EF6 (HOXB13)", "5EGO_B": "5EGO (HOXB13–MEIS1)"}
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.6), constrained_layout=True, sharex=True)
    for ax, (name, title) in zip(axes, titles.items()):
        x = d[d.template == name].copy()

        def site_of(r):
            strand = r["variant"].split()[0]
            partners = r.get(f"{strand}_partners")
            return partners.split(".")[0] if isinstance(partners, str) and partners else strand
        rank = {"both": 0, "ILE262": 1, "VAL269": 2, "unmethylated": 3, "control: methyls moved": 4,
                "control: methyls pushed": 5}
        x["order"] = [rank.get(site_of(r), 9) if "strand methyl only" in r["variant"] else
                      next((v for k, v in rank.items() if r["variant"].startswith(k)), 9) for _, r in x.iterrows()]
        x = x.sort_values("order").reset_index(drop=True)
        labels, colors = [], []
        for r in x.itertuples():
            v = r.variant
            if "strand methyl only" in v:
                strand = v.split()[0]
                partners = getattr(r, f"{strand}_partners")
                site = partners.split(".")[0] if isinstance(partners, str) and partners else strand
                v = f"only the methyl facing {site.title()}"
            labels.append(v.replace("control: ", "control: ").replace("(crystal)", "(crystal)"))
            colors.append("#b9b8b3" if v.startswith("control") and "10 A" in v else
                          (ORANGE if v.startswith("control") else BLUE))
        ax.barh(range(len(x)), x.methyl_score, color=colors, height=0.65)
        ax.set_yticks(range(len(x)), labels, fontsize=8.5)
        ax.invert_yaxis()
        ax.axvline(0, color=INK2, lw=0.8)
        for i, v in enumerate(x.methyl_score):
            ax.text(v + (0.12 if v >= 0 else -0.12), i, f"{v:+.1f}" if v else "0", va="center",
                    ha="left" if v >= 0 else "right", fontsize=8, color=INK2)
        ax.set_title(title, loc="left")
        ax.set_xlabel("methyl score (negative = well packed)")
        ax.grid(axis="y", visible=False)
        ax.set_xlim(-6.5, 3)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in (BLUE, "#b9b8b3", ORANGE)]
    fig.legend(handles, ["methylation state (methyls removed in place)", "control: methyl far from protein",
                         "control: methyl pushed into protein"], loc="lower center", ncol=3,
               bbox_to_anchor=(0.5, -0.1))
    fig.suptitle("Methyl-contact score for the two 5mC methyls in HOXB13", x=0.01, ha="left", fontweight="bold")
    save(fig, "methyl_check.png")


# 8. the two structure sets --------------------------------------------------------------------------
def fig_structure_sets():
    path = RES / "chimera_full/scores.csv"
    if not path.exists():
        print("skip structure sets (run scripts/score_proflex.py --set chimera_full first)")
        return
    a = pd.read_csv(RES / "scores.csv").merge(pd.read_csv(path), on="build_id", suffixes=("", "_c"))
    a = a[~a.is_native]
    fig, ax = plt.subplots(figsize=(6.2, 5), constrained_layout=True)
    scatter(ax, a.hb_total_minus_native, a.hb_total_minus_native_c, a.build_id,
            "Substitution penalties: Amber set vs paper's Chimera set",
            "ΔHB, Amber trimmed set (kcal/mol)", "ΔHB, Chimera 1.8 full-crystal set (kcal/mol)", label_min=15)
    ax.legend(loc="upper left", fontsize=8.5)
    fig.text(0.01, -0.06, "Each dot is one substituted structure, built with Member 2's code from each set's native.\n"
             "Rank agreement: 0.96 (1B8I), 1.00 (1IC8). Axes linear within ±10, logarithmic beyond.",
             color=INK2, fontsize=8.5)
    save(fig, "structure_sets.png")


if __name__ == "__main__":
    fig_substitution_heatmap()
    fig_native_contacts()
    fig_clash_audit()
    fig_comparisons()
    fig_minimization_length()
    fig_preparations()
    fig_methyl()
    fig_structure_sets()
