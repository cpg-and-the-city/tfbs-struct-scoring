import numpy as np
import pytest
from Bio.PDB.StructureBuilder import StructureBuilder

from hdscore import chem
from hdscore.hbond import angular, radial, theta_term
from hdscore.score import score_model

PARAMS = {"v0": 8.0, "d0": 2.8, "max_donor_acceptor": 3.6, "max_hydrogen_acceptor": 2.7, "min_theta": 90,
          "min_phi": 90, "covalent_heavy": 1.95, "covalent_hydrogen": 1.3}
DNA_MAP = {("D", 5): (3, "ref")}


# --- kernel --------------------------------------------------------------------------------------
def test_radial_energy_at_d0_is_minus_v0():
    assert radial(2.8, 8.0, 2.8) == pytest.approx(-8.0)


def test_radial_is_minimum_at_d0_and_repulsive_when_short():
    d = np.linspace(2.4, 3.6, 121)
    assert d[np.argmin(radial(d, 8.0, 2.8))] == pytest.approx(2.8)
    assert radial(2.4, 8.0, 2.8) > 0


@pytest.mark.parametrize("donor,acceptor,phi", [("sp3", "sp3", 109.5), ("sp3", "sp2", 180),
                                                ("sp2", "sp3", 120), ("sp2", "sp2", 180)])
def test_ideal_geometry_gives_f_of_one(donor, acceptor, phi):
    assert angular(donor, acceptor, 180, phi, 0) == pytest.approx(1.0)


@pytest.mark.parametrize("donor,acceptor", [("sp3", "sp3"), ("sp3", "sp2"), ("sp2", "sp3"), ("sp2", "sp2")])
def test_bent_geometry_scores_worse(donor, acceptor):
    ideal_phi = 109.5 if (donor, acceptor) == ("sp3", "sp3") else 180
    assert angular(donor, acceptor, 130, ideal_phi, 0) < angular(donor, acceptor, 170, ideal_phi, 0)
    assert theta_term(180) == pytest.approx(1.0)


def test_sp2_pair_uses_worse_of_phi_and_gamma():
    assert angular("sp2", "sp2", 180, 180, 60) == pytest.approx(np.cos(np.radians(60)) ** 2)
    assert angular("sp2", "sp2", 180, 120, 10) == pytest.approx(np.cos(np.radians(120)) ** 2)
    with pytest.raises(ValueError):
        angular("sp2", "sp2", 180, 180, None)


# --- typing --------------------------------------------------------------------------------------
@pytest.mark.parametrize("res,donors,acceptors", [
    ("DA", {"N6"}, {"N1", "N3", "N7"}),
    ("DG", {"N1", "N2"}, {"O6", "N3", "N7"}),
    ("DC", {"N4"}, {"O2", "N3"}),
    ("DT", {"N3"}, {"O2", "O4"}),
    ("5CM", {"N4"}, {"O2", "N3"}),
])
def test_base_typing(res, donors, acceptors):
    names = ["N1", "N2", "N3", "N4", "N6", "N7", "O2", "O4", "O6", "C5A", "C7"]
    assert {n for n in names if chem.dna_donor(res, n)} == donors
    assert {n for n in names if chem.dna_acceptor(res, n)} == acceptors


def test_side_chain_typing():
    assert chem.protein_donor("ARG", "NH2") == "sp2" and not chem.protein_acceptor("ARG", "NH2")
    assert chem.protein_donor("LYS", "NZ") == "sp3"
    assert chem.protein_donor("ASN", "ND2") == "sp2" and chem.protein_acceptor("ASN", "OD1") == "sp2"
    assert chem.protein_donor("GLN", "NE2") == "sp2" and chem.protein_acceptor("GLN", "OE1") == "sp2"
    assert chem.protein_donor("PRO", "N") is None and chem.protein_donor("GLY", "N") == "sp2"
    assert chem.protein_donor("HIE", "NE2") == "sp2"
    assert chem.dna_resname("DT5") == "DT" and chem.dna_resname("DA3") == "DA"
    assert chem.dna_atom_class("O1P") == "backbone" and chem.dna_atom_class("O6") == "base"


# --- synthetic complex ---------------------------------------------------------------------------
def add_residue(sb, resname, num, atoms):
    sb.init_residue(resname, " ", num, " ")
    for name, xyz, element in atoms:
        sb.init_atom(name, np.array(xyz, "f"), 0.0, 1.0, " ", f" {name:<3}", None, element)


ARG = [("NE", (4.85, 1.13, 0), "N"), ("CZ", (3.55, 1.13, 0), "C"), ("NH2", (2.9, 0, 0), "N"),
       ("HH21", (1.9, 0, 0), "H"), ("HH22", (3.4, -0.87, 0), "H")]
# guanine N7 with its ring neighbours; lone pair points along +x toward the Arg hydrogen
DG = [("N7", (0, 0, 0), "N"), ("C5", (-0.7, 1.1, 0), "C"), ("C8", (-0.7, -1.1, 0), "C")]


def complex_model(arg=ARG, dg=DG, transform=None, reverse=False):
    if transform is not None:
        arg = [(n, transform(np.array(x, float)), e) for n, x, e in arg]
        dg = [(n, transform(np.array(x, float)), e) for n, x, e in dg]
    if reverse:
        arg, dg = arg[::-1], dg[::-1]
    sb = StructureBuilder()
    sb.init_structure("t")
    sb.init_model(0)
    sb.init_chain("A")
    sb.init_seg("    ")
    add_residue(sb, "ARG", 258, arg)
    sb.init_chain("D")
    sb.init_seg("    ")
    add_residue(sb, "DG", 5, dg)
    return sb.get_structure()[0]


def test_arg_to_guanine_n7_detected_with_expected_energy():
    rows, summary = score_model(complex_model(), "A", DNA_MAP, PARAMS)
    assert summary["status"] == "ok"
    assert [(r["prot_resnum"], r["prot_atom"], r["dna_atom"], r["hydrogen"]) for r in rows] == \
        [(258, "NH2", "N7", "HH21")]
    r = rows[0]
    assert r["hybridization"] == "sp2-sp2" and r["dna_class"] == "base" and r["window_position"] == 3
    assert r["theta"] == pytest.approx(180) and r["phi"] == pytest.approx(180) and r["gamma"] == pytest.approx(0)
    assert r["energy"] == pytest.approx(radial(2.9, 8.0, 2.8))
    assert summary["hb_total"] == pytest.approx(r["energy"]) and summary["hb_backbone"] == 0


def test_rigid_motion_and_atom_order_do_not_change_score():
    _, ref = score_model(complex_model(), "A", DNA_MAP, PARAMS)
    c, s = np.cos(0.7), np.sin(0.7)
    rot = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]]) @ np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
    _, moved = score_model(complex_model(transform=lambda x: rot @ x + [10, -5, 3]), "A", DNA_MAP, PARAMS)
    _, reordered = score_model(complex_model(reverse=True), "A", DNA_MAP, PARAMS)
    assert moved["hb_total"] == pytest.approx(ref["hb_total"], abs=1e-4)
    assert reordered["hb_total"] == pytest.approx(ref["hb_total"])


def test_removing_the_acceptor_removes_the_bond():
    # N7 -> C (as if the acceptor were lost): no eligible bond, zero energy, still a successful score
    no_acceptor = [("C7X", (0, 0, 0), "C")] + DG[1:]
    rows, summary = score_model(complex_model(dg=no_acceptor), "A", DNA_MAP, PARAMS)
    assert rows == [] and summary["hb_total"] == 0 and summary["status"] == "ok"


def test_missing_interface_hydrogen_is_reported():
    no_h = [a for a in ARG if a[0] not in ("HH21", "HH22")] + [("HE", (5.3, 2.0, 0), "H")]  # keep some H in the file
    rows, summary = score_model(complex_model(arg=no_h), "A", DNA_MAP, PARAMS)
    assert summary["status"] == "incomplete" and "NH2" in summary["failure_reason"]


def test_unprepared_structure_fails_visibly():
    heavy_only = [a for a in ARG if a[2] != "H"]
    _, summary = score_model(complex_model(arg=heavy_only), "A", DNA_MAP, PARAMS)
    assert summary["status"] == "failed" and "no hydrogens" in summary["failure_reason"]


def test_wrong_chain_selection_raises():
    with pytest.raises(ValueError, match="not in structure"):
        score_model(complex_model(), "Z", DNA_MAP, PARAMS)
