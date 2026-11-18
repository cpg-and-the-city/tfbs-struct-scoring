import numpy as np
from Bio.PDB.StructureBuilder import StructureBuilder

from hdprep.contacts import base_atoms, find_contacts, side_chain_atoms


def add_residue(sb, resname, num, atoms):
    sb.init_residue(resname, " ", num, " ")
    for name, xyz, element in atoms:
        sb.init_atom(name, np.array(xyz, "f"), 0.0, 1.0, " ", f" {name:<3}", None, element)


def tiny_complex():
    """ARG10 NH1 sits 3.0 A from G5 N7 (a contact); CA near O6 and NH1 near P are decoys that must not count."""
    sb = StructureBuilder()
    sb.init_structure("t")
    sb.init_model(0)
    sb.init_chain("A")
    sb.init_seg("    ")
    add_residue(sb, "ARG", 10, [("CA", (0, 0, 0), "C"), ("NH1", (3, 0, 0), "N")])
    sb.init_chain("C")
    sb.init_seg("    ")
    add_residue(sb, "DG", 5, [("N7", (6, 0, 0), "N"), ("O6", (0, 3, 0), "O"), ("P", (3, 3, 0), "P")])
    model = sb.get_structure()[0]
    return model["A"], model["C"]


def test_contact_finder_known_contact():
    protein, dna = tiny_complex()
    contacts = find_contacts(side_chain_atoms(protein), base_atoms(list(dna)), 3.9)
    assert [(c["prot_atom"], c["dna_resnum"], c["dna_atom"]) for c in contacts] == [("NH1", 5, "N7")]
    assert contacts[0]["distance"] == 3.0

