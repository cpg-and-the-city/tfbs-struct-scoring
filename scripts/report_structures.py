"""Structure panels for the report, in the same locked theme as the plots.

Run it with PyMOL, not the project venv:

    /Applications/PyMOL.app/Contents/MacOS/PyMOL -cq scripts/report_structures.py

Panels (docs/figures/report/):
  P1  1B8I:B  Arg258 — two donor nitrogens on the guanine edge   beside F4
  P2  1IC8:A  Lys273 — one amine reaching for both acceptors      beside F4
  P3  5EF6:A  the 5mC pocket: top methyl against protein,         beside F7
              bottom methyl in solvent

Set STRUCTURES below if the prepared builds live somewhere else. These are the
same minimized coordinates that were scored, not freshly downloaded PDBs — the
figure has to show what the numbers came from.

The lighting here is deliberately not the slide-deck lighting; `slide_style()`
reproduces that, read out of hox_slide2.pse, for anyone who wants it back.
"""
import os
from pathlib import Path

from pymol import cmd

# ---------------------------------------------------------------- inputs
BUILDS = Path(os.environ.get(
    "TFBS_BUILDS", "/Users/svneni/f26/modeling/project")).expanduser()
STRUCTURES = {
    "P1": BUILDS / "mutants/1B8I_B_native.pdb",
    "P2": BUILDS / "mutants/1IC8_A_native.pdb",
    "P3": BUILDS / "member2_part2_meth/5EF6_A_full.pdb",
}
# PyMOL's script runner does not set a usable __file__, so take the repo root
# from the environment or from the working directory it was launched in.
REPO = Path(os.environ.get("TFBS_REPO", Path.cwd())).resolve()
if not (REPO / "scripts/report_structures.py").exists():
    raise SystemExit(
        "run this from the repo root, or set TFBS_REPO=/path/to/tfbs-struct-scoring")
OUT = REPO / "docs/figures/report"
WIDTH, HEIGHT = 2400, 1800   # 8 in at 300 dpi

# ---------------------------------------------------------------- palette
# The same hex values as scripts/figtheme.py, as 0-1 RGB.
PALETTE = {
    "rp_blue":    (0.145, 0.490, 0.878),   # #257de0  the residue under discussion
    "rp_orange":  (0.957, 0.447, 0.188),   # #f47230  the base / the methyl it acts on
    "rp_aqua":    (0.000, 0.722, 0.580),   # #00b894
    "rp_violet":  (0.416, 0.298, 0.886),   # #6a4ce2
    "rp_neutral": (0.612, 0.612, 0.612),   # #9c9c9c  everything not under discussion
    "rp_soft":    (0.847, 0.847, 0.847),   # #d8d8d8  the protein surface
    "rp_ink":     (0.098, 0.098, 0.098),   # #191919  H-bond dashes, labels
    "rp_ink2":    (0.400, 0.400, 0.400),   # #666666
}


def report_style():
    """Flat, low-gloss, white — reads in print and does not compete with the plots."""
    for name, rgb in PALETTE.items():
        cmd.set_color(name, list(rgb))
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("orthoscopic", 1)          # a figure is measured, not photographed
    cmd.set("depth_cue", 0)            # no fog: it mutes the far half of the DNA
    cmd.set("ray_shadows", 0)          # shadows read as dirt at print size
    cmd.set("ambient", 0.28)
    cmd.set("direct", 0.55)
    cmd.set("reflect", 0.25)
    cmd.set("specular", 0.15)
    cmd.set("shininess", 20)
    cmd.set("light_count", 2)
    cmd.set("antialias", 2)
    cmd.set("surface_quality", 1)
    cmd.set("transparency", 0.22)
    cmd.set("cartoon_nucleic_acid_mode", 4)
    cmd.set("cartoon_ladder_mode", 1)
    cmd.set("cartoon_tube_radius", 0.42)
    cmd.set("stick_radius", 0.17)
    cmd.set("dash_radius", 0.055)
    cmd.set("dash_gap", 0.32)
    # No in-scene labels: PyMOL renders them unreliably at ray time and they
    # clip against the geometry. Name the residues in the figure caption.


def slide_style():
    """The 3 December deck's look, read back out of hox_slide2.pse.

    Kept so the deck can be regenerated; not used by the report panels. The
    differences that matter are shadows on, hard specular (1.0 / shininess 55)
    and a saturated surface colour — all of which cost legibility in print.
    """
    cmd.bg_color("white")
    cmd.set("ray_shadows", 1)
    cmd.set("ambient", 0.14)
    cmd.set("direct", 0.45)
    cmd.set("reflect", 0.45)
    cmd.set("specular", 1.0)
    cmd.set("specular_intensity", 0.5)
    cmd.set("shininess", 55)
    cmd.set("light_count", 2)
    cmd.set("transparency", 0.20)
    cmd.set("surface_quality", 0)
    cmd.set("cartoon_nucleic_acid_mode", 4)
    cmd.set("cartoon_ladder_mode", 1)
    cmd.set("cartoon_tube_radius", 0.50)
    cmd.set("field_of_view", 20)
    cmd.set("depth_cue", 1)
    cmd.set("orthoscopic", 0)
    cmd.set("antialias", 1)


# ---------------------------------------------------------------- helpers

def base_scaffold(protein_sel, dna_sel, surface=True, ladder=False):
    """Everything that is not the point of the panel, pushed into the background.

    `ladder` off by default: at close-up zoom the base-pair rungs cross the view
    and read as noise. Leave it on only for whole-complex overviews.
    """
    cmd.hide("everything")
    cmd.show("cartoon", f"({protein_sel}) or ({dna_sel})")
    cmd.color("rp_soft", protein_sel)
    cmd.color("rp_neutral", dna_sel)
    cmd.set("cartoon_ladder_mode", 1 if ladder else 0)
    cmd.set("cartoon_ladder_color", "rp_neutral")
    cmd.set("cartoon_nucleic_acid_mode", 4 if ladder else 1)
    if surface:
        cmd.show("surface", protein_sel)
        cmd.set("transparency", 0.55, protein_sel)


def hbond_pair(name, sel_a, sel_b, cutoff=3.5):
    cmd.distance(name, sel_a, sel_b, cutoff, mode=2)
    cmd.color("rp_ink", name)
    cmd.hide("labels", name)
    return cmd.count_atoms(f"({sel_a}) within {cutoff} of ({sel_b})")


def render(path, width=WIDTH, height=HEIGHT):
    path.parent.mkdir(parents=True, exist_ok=True)
    cmd.ray(width, height)
    cmd.png(str(path), dpi=300)
    print(f"wrote {path}")


# ---------------------------------------------------------------- panels

def panel_contact(tag, pdb, protein_chain, dna_chains, resi, base_resi, base_chain,
                  title):
    """One conserved-guanine contact, with the protein surface cut away around it."""
    cmd.reinitialize()
    report_style()
    cmd.load(str(pdb), tag)
    prot = f"{tag} and polymer.protein and chain {protein_chain}"
    dna = f"{tag} and polymer.nucleic"
    base_scaffold(prot, dna)

    res = f"{prot} and resi {resi}"
    base = f"{dna} and chain {base_chain} and resi {base_resi}"
    for sel, colour in [(res, "rp_blue"), (base, "rp_orange")]:
        cmd.show("sticks", f"({sel}) and not hydro")
        cmd.color(colour, f"({sel}) and elem C")
        cmd.util.cnc(sel)
    cmd.color("rp_blue", f"({res}) and elem C")
    cmd.color("rp_orange", f"({base}) and elem C")

    n = hbond_pair("hb", f"({res}) and (elem N+O)", f"({base}) and (elem N+O)")
    cmd.set("transparency", 0.82, prot)      # let the sticks through

    cmd.orient(f"({res}) or ({base})")
    cmd.zoom(f"({res}) or ({base})", 7.5)
    cmd.clip("slab", 70)
    cmd.turn("y", -12)
    render(OUT / f"{tag}_contact.png")
    return n


def panel_methyl_pocket(tag, pdb, protein_chain, top_chain, bot_chain, title):
    """The two 5mC methyls: one against the protein, one facing solvent."""
    cmd.reinitialize()
    report_style()
    cmd.load(str(pdb), tag)
    prot = f"{tag} and polymer.protein and chain {protein_chain}"
    dna = f"{tag} and polymer.nucleic"
    base_scaffold(prot, dna)
    cmd.set("transparency", 0.30, prot)

    methyls = f"{tag} and resn 5CM and name C5A"
    top = f"{methyls} and chain {top_chain}"
    bot = f"{methyls} and chain {bot_chain}"
    for sel, colour, label in [(top, "rp_orange", "top strand 5mC"),
                               (bot, "rp_neutral", "bottom strand 5mC")]:
        res = f"byres ({sel})"
        cmd.show("sticks", f"({res}) and not hydro")
        cmd.util.cnc(res)
        cmd.color(colour, f"({res}) and elem C")
        cmd.show("spheres", sel)
        cmd.set("sphere_scale", 0.62, sel)
        cmd.color(colour, sel)

    # the nonpolar protein atoms within reach of the top methyl — what burial counts
    near = f"({prot}) and (elem C+S) and (byres ((elem C+S) within 5 of ({top})))"
    cmd.show("sticks", f"({near}) and not hydro")
    cmd.color("rp_blue", f"({near}) and elem C")

    cmd.orient(f"byres (({methyls}) around 8)")
    cmd.zoom(methyls, 9.0)
    cmd.clip("slab", 80)
    render(OUT / f"{tag}_methyl_pocket.png")


def main():
    n1 = panel_contact("P1_1B8I_B", STRUCTURES["P1"], "B", "CD", 258, 20, "D",
                       "Arg258")
    n2 = panel_contact("P2_1IC8_A", STRUCTURES["P2"], "A", "EF", 273, 304, "E",
                       "Lys273")
    panel_methyl_pocket("P3_5EF6_A", STRUCTURES["P3"], "A", "F", "C",
                        "5mC pocket")
    print(f"polar atoms in range: Arg258 {n1}, Lys273 {n2}")


main()
