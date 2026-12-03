from io import StringIO

from Bio.PDB import PDBParser
import numpy as np
import pytest

from hdscore.methyl_burial import METHYL_RADIUS, PROBE, RADII, site_areas


def model_with_partners(partners, dna_neighbor=False):
    atoms = [("C5A", "5CM", "F", 7, 0, "C")]
    if dna_neighbor:
        atoms.append(("C5", "DC", "F", 8, 4, "C"))
    atoms += [(name, "ALA", "A", i, x, element)
              for i, (name, x, element) in enumerate(partners, 1)]
    lines = [f"ATOM  {i:5d} {name:4s} {res:3s} {chain}{num:4d}    "
             f"{x:8.3f}{0.:8.3f}{0.:8.3f}{1.:6.2f}{0.:6.2f}          {element:>2s}"
             for i, (name, res, chain, num, x, element) in enumerate(atoms, 1)]
    return PDBParser(QUIET=True).get_structure("test", StringIO("\n".join(lines)))[0]


def test_analytic_single_cap_and_dna_mask():
    protein = [("CB", 4, "C")]
    row, = site_areas(model_with_partners(protein), "A", ["F7"])
    radius = METHYL_RADIUS + PROBE
    cap_height = radius - (radius**2 + 4**2 - (RADII["C"]+PROBE)**2)/(2*4)
    assert row["methyl_burial_A2"] == pytest.approx(2*np.pi*radius*cap_height, abs=0.05)
    assert row["mixed_A2"] == row["other_A2"] == row["clash_A2"] == 0
    masked, = site_areas(model_with_partners(protein, dna_neighbor=True), "A", ["F7"])
    assert masked["methyl_burial_A2"] == 0


def test_mixed_caps_are_excluded_from_burial():
    # Collinear protein atoms more than the inferred bond distance apart.
    row, = site_areas(model_with_partners([("CB", 3, "C"), ("O", 5.1, "O")]), "A", ["F7"])
    assert row["mixed_A2"] > 0
    pure, = site_areas(model_with_partners([("CB", 3, "C")]), "A", ["F7"])
    assert row["methyl_burial_A2"] + row["mixed_A2"] == pytest.approx(pure["methyl_burial_A2"])
    assert row["clash_A2"] == pytest.approx(0.2**2)


def test_wrong_strand_is_rejected():
    with pytest.raises(ValueError, match="Expected methyl sites"):
        site_areas(model_with_partners([("CB", 4, "C")]), "A", ["C11"])
