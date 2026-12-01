"""hdprep.methylate invariants: 5CM is DC with H5 *replaced* by the methyl, so add/remove must be mirrors.

Regression guard for the decoy build bug (2026-11-28). `add_methyl` placed C5A but left H5 in place and
never added H5A1-3, so each new 5CM carried two atoms 0.48 A apart, a net charge error of -0.0447 e against
amber/5CM.lib (q(H5) - 3 q(H5A)), and no tleap atom type for H5 -- every methylated decoy failed relaxation.

It survived review because `make methylate` only ever calls `remove_methyl`: both Part 2 crystals already
contain 5CM, and the four states are built by deleting methyls from the methylated pose. `make decoys` is
the first stage that adds one, so these tests cover the path the committed pipeline never exercised. Note
that test_mutate.py hand-adds H5A1-3 after calling add_methyl, which is what masked the omission.
"""
import numpy as np
import pytest
from Bio.PDB.Atom import Atom
from Bio.PDB.StructureBuilder import StructureBuilder

from hdprep.methylate import METHYL_H, add_methyl, methyl_problems, remove_methyl

# One frame, like 3DNA's Atomic_*.pdb; only names and relative geometry matter here.
CYT = {"C1'": (0, 0, 0), "N1": (1.5, 0, 0), "C2": (2.2, -1.1, 0), "N3": (3.5, -1.0, 0),
       "C4": (4.2, 0.2, 0), "C5": (3.5, 1.4, 0), "C6": (2.2, 1.2, 0)}
METHYL = {"C5A": (4.3, 2.7, 0), "H5A1": (5.3, 2.5, 0), "H5A2": (4.0, 3.4, 0.9), "H5A3": (4.0, 3.4, -0.9)}
TEMPLATES = {"5CM": {n: np.array(v, float) for n, v in (CYT | METHYL).items()}}
H5 = (4.0, 2.4, 0)  # the C5 hydrogen the methyl replaces


def cytosine(protonated=True):
    """A lone DC on chain C, with or without the H5 that a tleap-prepared structure carries."""
    sb = StructureBuilder()
    sb.init_structure("t")
    sb.init_model(0)
    sb.init_chain("C")
    sb.init_seg("    ")
    sb.init_residue("DC", " ", 5, " ")
    for name, xyz in (CYT | ({"H5": H5} if protonated else {})).items():
        sb.init_atom(name, np.array(xyz, "f"), 0.0, 1.0, " ", f"{name:>4}", None,
                     "H" if name.startswith("H") else name[0])
    return sb.get_structure()[0]["C"][5]


def test_add_methyl_replaces_h5_with_a_complete_methyl():
    res = cytosine()
    add_methyl(res, TEMPLATES)
    ids = {a.get_id() for a in res}
    assert res.get_resname() == "5CM"
    assert "C5A" in ids and all(h in ids for h in METHYL_H)
    assert "H5" not in ids, "the methyl replaces C5's hydrogen; 5CM.lib has no H5 atom type"
    assert methyl_problems(res) == []


def test_methylated_residue_has_no_atoms_on_top_of_each_other():
    """The bug put H5 0.48 A from C5A. No bonded pair in a real nucleotide is under ~0.9 A."""
    res = cytosine()
    add_methyl(res, TEMPLATES)
    atoms = list(res)
    closest = min((float(np.linalg.norm(a.coord - b.coord)), f"{a.get_id()}-{b.get_id()}")
                  for i, a in enumerate(atoms) for b in atoms[i + 1:])
    assert closest[0] > 0.9, f"{closest[1]} only {closest[0]:.2f} A apart"


def test_united_atom_input_gets_no_methyl_hydrogens():
    """A structure with no hydrogens stays that way: don't invent H on a united-atom model."""
    res = cytosine(protonated=False)
    add_methyl(res, TEMPLATES)
    ids = {a.get_id() for a in res}
    assert "C5A" in ids and not (set(METHYL_H) & ids) and "H5" not in ids
    assert methyl_problems(res, protonated=False) == []


@pytest.mark.parametrize("protonated", [True, False])
def test_add_and_remove_are_mirrors(protonated):
    res = cytosine(protonated)
    before = {a.get_id(): a.coord.copy() for a in res}
    add_methyl(res, TEMPLATES)
    remove_methyl(res)
    after = {a.get_id(): a.coord.copy() for a in res}
    assert res.get_resname() == "DC"
    assert set(before) == set(after), "round trip changed the atom set"
    assert all(np.allclose(before[n], after[n]) for n in CYT), "the ring moved"


def test_remove_then_add_restores_the_methyl_in_place():
    res = cytosine()
    add_methyl(res, TEMPLATES)
    ids0, c5a0 = {a.get_id() for a in res}, res["C5A"].coord.copy()
    remove_methyl(res)
    assert "H5" in res and "C5A" not in res and res.get_resname() == "DC"
    add_methyl(res, TEMPLATES)
    assert {a.get_id() for a in res} == ids0
    assert np.allclose(res["C5A"].coord, c5a0, atol=1e-3)


def methylated():
    res = cytosine()
    add_methyl(res, TEMPLATES)
    return res


def test_methyl_problems_names_a_missing_c5a():
    res = methylated()
    res.detach_child("C5A")
    assert any("missing C5A" in p for p in methyl_problems(res))


def test_methyl_problems_names_missing_methyl_hydrogens():
    res = methylated()
    for h in METHYL_H:
        res.detach_child(h)
    assert any("missing methyl hydrogens" in p for p in methyl_problems(res))
    assert methyl_problems(res, protonated=False) == []  # united-atom input is sound without them


def test_methyl_problems_catches_the_exact_shape_of_the_bug():
    """C5A placed, H5 never removed: what every decoy build looked like before the fix."""
    res = methylated()
    res.add(Atom("H5", np.array(H5, "f"), 0.0, 1.0, " ", " H5 ", None, element="H"))
    assert any("H5 still present" in p for p in methyl_problems(res))


def test_a_plain_cytosine_is_not_reported_as_a_broken_methyl():
    assert methyl_problems(cytosine()) == ["not 5CM: DC"]
