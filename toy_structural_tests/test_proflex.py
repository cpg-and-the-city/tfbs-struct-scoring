import pytest

from hdscore.proflex import interface_bonds, parse_dataset


def atom(serial, name, resname, chain, resnum):
    return f"ATOM  {serial:5d} {name:<4} {resname:>3} {chain}{resnum:4d}      0.000   0.000   0.000  1.00  0.00    1 N"


DATASET = "\n".join([
    atom(1, "NH1", "ARG", "B", 258), atom(2, "HH11", "ARG", "B", 258),
    atom(3, "N7", "DG", "D", 20), atom(4, "OP1", "DG", "D", 20),
    atom(5, "O", "GLY", "B", 230), atom(6, "N", "ALA", "B", 300), atom(7, "H", "ALA", "B", 300),
    atom(8, "N1", "DG", "D", 40), atom(9, "H1", "DG", "D", 40),
    "REMARK:HB    1     -6.49220       1       2       3    HB Dsp2 Asp2",   # Arg258 -> G20 N7 (base)
    "REMARK:HB    2     -1.20000       1       2       4    HB Dsp2 Asp2",   # Arg258 -> G20 OP1 (backbone)
    "REMARK:HB    3     -3.00000       6       7       5    HB Dsp2 Asp2",   # protein-protein: excluded
    "REMARK:HB    4     -2.00000       8       9       5    HB Dsp2 Asp2",   # DNA outside window: excluded
    "REMARK:HB    5     -9.99999       1       2       3    PH hydr phob",   # hydrophobic tether: ignored
])
WINDOW = {("D", 20): (3, "ref")}


@pytest.fixture
def dataset(tmp_path):
    path = tmp_path / "x_proflexdataset"
    path.write_text(DATASET + "\n")
    return path


def test_parse_reads_atoms_and_hbonds_only(dataset):
    atoms, hbonds = parse_dataset(dataset)
    assert atoms[3] == ("D", 20, "DG", "N7")
    assert [h["energy"] for h in hbonds] == [-6.4922, -1.2, -3.0, -2.0]
    assert hbonds[0]["hybridization"] == "sp2-sp2"


def test_interface_keeps_protein_to_window_bonds_and_labels_class(dataset):
    rows = interface_bonds(*parse_dataset(dataset), "B", WINDOW)
    assert [(r["prot_atom"], r["dna_atom"], r["dna_class"], r["window_position"]) for r in rows] == \
        [("NH1", "N7", "base", 3), ("NH1", "OP1", "backbone", 3)]
    assert sum(r["energy"] for r in rows) == pytest.approx(-7.6922)


def test_protein_residue_range_is_respected(dataset):
    assert interface_bonds(*parse_dataset(dataset), "B", WINDOW, protein_range=(199, 257)) == []
