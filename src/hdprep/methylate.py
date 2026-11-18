"""5-methylcytosine add/remove that touches only the methyl carbon (C5A), never the crystal ring."""
import numpy as np
from Bio.PDB.Atom import Atom
from Bio.SVDSuperimposer import SVDSuperimposer


def add_methyl(residue, templates):
    """Turn DC into 5CM by placing C5A from 3DNA's standard 5CM fitted on the crystal ring; return fit RMSD.

    The fit puts C5A in the ring plane at the template's C5-C5A bond length (fallback from SPEC section 6).
    """
    if residue.get_resname() != "DC":
        raise ValueError(f"add_methyl needs DC, got {residue.get_resname()} at {residue.get_full_id()}")
    tmpl = templates["5CM"]
    names = [n for n in tmpl if n != "C5A" and n in residue]  # cytosine ring + C1'
    sup = SVDSuperimposer()
    sup.set(np.array([residue[n].coord for n in names], float), np.array([tmpl[n] for n in names]))
    sup.run()
    rot, tran = sup.get_rotran()
    residue.add(Atom("C5A", (tmpl["C5A"] @ rot + tran).astype("f"), 0.0, 1.0, " ", " C5A", None, element="C"))
    residue.resname = "5CM"
    residue.id = ("H_5CM", residue.id[1], residue.id[2])
    return sup.get_rms()


def remove_methyl(residue):
    """Turn 5CM into DC by deleting C5A; every other atom keeps its crystal position."""
    if residue.get_resname() != "5CM":
        raise ValueError(f"remove_methyl needs 5CM, got {residue.get_resname()} at {residue.get_full_id()}")
    residue.detach_child("C5A")
    residue.resname = "DC"
    residue.id = (" ", residue.id[1], residue.id[2])
