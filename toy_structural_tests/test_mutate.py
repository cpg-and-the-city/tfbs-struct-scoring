import numpy as np
from Bio.PDB.Atom import Atom
from Bio.PDB.StructureBuilder import StructureBuilder

from hdprep.methylate import add_methyl, remove_methyl
from hdprep.mutate import coord_rmsd, replace_base

# Synthetic standard bases sharing one frame, like 3DNA's Atomic_*.pdb (only names and frame matter here).
RING = {"C1'": (0, 0, 0), "N9": (1.5, 0, 0), "C8": (2.2, 1.1, 0), "C4": (2.2, -1.1, 0),
        "N7": (3.5, 1.0, 0), "C5": (3.5, -0.5, 0)}
CYT = {"C1'": (0, 0, 0), "N1": (1.5, 0, 0), "C2": (2.2, -1.1, 0), "N3": (3.5, -1.0, 0),
       "C4": (4.2, 0.2, 0), "C5": (3.5, 1.4, 0), "C6": (2.2, 1.2, 0)}
TEMPLATES = {k: {n: np.array(v, float) for n, v in d.items()} for k, d in {
    "G": RING | {"O6": (5.0, 0, 0)}, "A": RING | {"N6": (5.0, 0.5, 0)},
    "C": CYT, "5CM": CYT | {"C5A": (4.3, 2.7, 0)}}.items()}
ROT = np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1]], float)  # row-vector convention: xyz @ ROT
SHIFT = np.array([10.0, -3.0, 2.0])


def place(xyz):
    return np.array(xyz, float) @ ROT + SHIFT


def build(resname_c="DG", template_c="G"):
    """Protein chain A (one ARG) + DNA chains C and D, each with one nucleotide placed by ROT/SHIFT."""
    sb = StructureBuilder()
    sb.init_structure("t")
    sb.init_model(0)
    sb.init_chain("A")
    sb.init_seg("    ")
    sb.init_residue("ARG", " ", 10, " ")
    for name, xyz in [("N", (0, 5, 0)), ("CA", (1, 5, 0)), ("NH1", (4, 5, 0))]:
        sb.init_atom(name, np.array(xyz, "f"), 0.0, 1.0, " ", f" {name:<3}", None, name[0])
    for chain, resname, tmpl in [("C", resname_c, template_c), ("D", "DC", "C")]:
        sb.init_chain(chain)
        sb.init_seg("    ")
        sb.init_residue(resname, " ", 5, " ")
        sb.init_atom("P", np.array((9, 9, 9), "f"), 0.0, 1.0, " ", " P  ", None, "P")
        for name, xyz in TEMPLATES[tmpl].items():
            sb.init_atom(name, place(xyz).astype("f"), 0.0, 1.0, " ", f" {name:<3}", None, name[0])
    return sb.get_structure()[0]


def test_mutation_preserves_protein_and_backbone():
    native, mutant = build(), build()
    res = mutant["C"][5]
    assert replace_base(res, "A", TEMPLATES) < 1e-4
    assert res.get_resname() == "DA" and "O6" not in res
    assert np.allclose(res["N6"].coord, place((5.0, 0.5, 0)), atol=1e-3)
    assert coord_rmsd(native, mutant, lambda a: a.get_parent().get_resname() == "ARG") == 0
    assert coord_rmsd(native, mutant, lambda a: a.get_id() in ("P", "C1'")) == 0
    assert [r.id for r in mutant["C"]] == [(" ", 5, " ")]


def test_methyl_goes_on_requested_strand_only():
    model = build(resname_c="DC", template_c="C")
    target, other = model["D"][5], model["C"][5]
    before = {a.get_id(): a.coord.copy() for a in target}
    add_methyl(target, TEMPLATES)
    assert "C5A" in target and "C5A" not in other
    assert np.allclose(target["C5A"].coord, place((4.3, 2.7, 0)), atol=1e-3)
    assert all(np.array_equal(target[n].coord, c) for n, c in before.items())  # ring untouched
    assert model["D"][("H_5CM", 5, " ")] is target  # re-keyed like Biopython reads 5CM from file
    for h in ("H5A1", "H5A2", "H5A3"):  # protonated methyl, as in the Amber-prepared templates
        target.add(Atom(h, target["C5A"].coord + 1.0, 0.0, 1.0, " ", f"{h:<4}", None, element="H"))
    remove_methyl(target)
    assert model["D"][5] is target and target.get_resname() == "DC"
    assert not {"C5A", "H5A1", "H5A2", "H5A3"} & {a.get_id() for a in target}
    axis = place((4.3, 2.7, 0)) - place((3.5, 1.4, 0))
    assert np.allclose(target["H5"].coord, place((3.5, 1.4, 0)) + 1.08 * axis / np.linalg.norm(axis), atol=1e-3)
    assert "C5A" not in other and other.get_resname() == "DC"

