import numpy as np
import pytest
from Bio.PDB.StructureBuilder import StructureBuilder

from hdscore.methyl import MethylParams, score_model, switch

PARAMS = MethylParams(sites={"5CM": ["C5A"]}, r_on=4.0, r_off=5.0, methyl_radius=2.0,
                      radii={"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80}, allowed_overlap=0.5,
                      w_contact=1.0, w_clash=10.0)
DNA_MAP = {("C", 11): (4, "comp")}


def add_residue(sb, resname, num, atoms, het=" "):
    sb.init_residue(resname, het, num, " ")
    for name, xyz, element in atoms:
        sb.init_atom(name, np.array(xyz, "f"), 0.0, 1.0, " ", f" {name:<3}", None, element)


def val_at(x):
    """Valine side chain whose CG1 sits at (x, 0, 0); CB/CA/N keep it chemically typed."""
    return [("N", (x + 3.6, 1.2, 0), "N"), ("CA", (x + 2.5, 0.8, 0), "C"), ("CB", (x + 1.4, 0.5, 0), "C"),
            ("CG1", (x, 0, 0), "C"), ("CG2", (x + 1.4, 1.8, 1.0), "C")]


def methyl_dna(resname="5CM"):
    # C5A at the origin bonded to C5; C5 bonded to C4/C6 so it is not mistaken for a protein-like carbon
    atoms = [("C5", (-1.5, 0, 0), "C"), ("C4", (-2.2, 1.2, 0), "C"), ("C6", (-2.2, -1.2, 0), "C")]
    if resname == "5CM":
        atoms.append(("C5A", (0, 0, 0), "C"))
    return atoms


def model(protein_atoms, extra=(), resname="5CM", transform=None):
    tf = transform or (lambda v: v)
    sb = StructureBuilder()
    sb.init_structure("t")
    sb.init_model(0)
    sb.init_chain("A")
    sb.init_seg("    ")
    add_residue(sb, "VAL", 262, [(n, tf(np.array(x, float)), e) for n, x, e in protein_atoms])
    for k, (name, xyz, element, rname) in enumerate(extra):
        add_residue(sb, rname, 300 + k, [(name, tf(np.array(xyz, float)), element)])
    sb.init_chain("C")
    sb.init_seg("    ")
    add_residue(sb, resname, 11, [(n, tf(np.array(x, float)), e) for n, x, e in methyl_dna(resname)], het="H")
    return sb.get_structure()[0]


def test_switch_is_smooth_and_bounded():
    assert switch(3.5, 4.0, 5.0) == 1 and switch(5.0, 4.0, 5.0) == 0
    assert switch(4.5, 4.0, 5.0) == pytest.approx(0.5)


def test_remote_methyl_gives_no_response():
    rows, s = score_model(model(val_at(12.0)), "A", DNA_MAP, PARAMS)
    assert s["methyl_contact"] == 0 and s["methyl_clash"] == 0 and s["methyl_score"] == 0
    assert s["n_methyl_sites"] == 1 and rows[0]["strand"] == "comp"


def test_ideal_contact_is_favourable():
    _, s = score_model(model(val_at(3.8)), "A", DNA_MAP, PARAMS)
    assert s["methyl_contact"] >= 1 and s["methyl_clash"] == 0 and s["methyl_score"] < 0


def test_severe_overlap_is_unfavourable():
    _, s = score_model(model(val_at(2.4)), "A", DNA_MAP, PARAMS)
    assert s["methyl_clash"] == pytest.approx((3.2 - 2.4) ** 2)
    assert s["methyl_score"] > 0


def test_polar_atoms_clash_but_never_count_as_contacts():
    # a Ser OG 3.6 A away (no clash, not a contact) and one 2.6 A away (clash, below 3.02 A)
    far = model(val_at(12.0), extra=[("OG", (0, 3.6, 0), "O", "SER")])
    near = model(val_at(12.0), extra=[("OG", (0, -2.6, 0), "O", "SER")])
    assert score_model(far, "A", DNA_MAP, PARAMS)[1]["methyl_contact"] == 0
    s = score_model(near, "A", DNA_MAP, PARAMS)[1]
    assert s["methyl_contact"] == 0 and s["methyl_clash"] > 0


def test_contact_depends_on_environment_not_on_the_methyl_alone():
    tight = score_model(model(val_at(3.8)), "A", DNA_MAP, PARAMS)[1]["methyl_score"]
    loose = score_model(model(val_at(4.7)), "A", DNA_MAP, PARAMS)[1]["methyl_score"]
    remote = score_model(model(val_at(12.0)), "A", DNA_MAP, PARAMS)[1]["methyl_score"]
    assert tight < loose < remote == 0


def test_unmethylated_structure_scores_zero_and_identical_states_differ_by_zero():
    rows, s = score_model(model(val_at(3.8), resname="DC"), "A", DNA_MAP, PARAMS)
    assert rows == [] and s["methyl_score"] == 0 and s["n_methyl_sites"] == 0
    a = score_model(model(val_at(3.8)), "A", DNA_MAP, PARAMS)[1]["methyl_score"]
    b = score_model(model(val_at(3.8)), "A", DNA_MAP, PARAMS)[1]["methyl_score"]
    assert a - b == 0


def test_rigid_motion_does_not_change_the_score():
    c, s = np.cos(0.9), np.sin(0.9)
    rot = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    ref = score_model(model(val_at(3.3)), "A", DNA_MAP, PARAMS)[1]
    moved = score_model(model(val_at(3.3), transform=lambda v: rot @ v + [5, -3, 8]), "A", DNA_MAP, PARAMS)[1]
    assert moved["methyl_score"] == pytest.approx(ref["methyl_score"], abs=1e-5)
