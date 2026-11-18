"""Chemical typing for protein-DNA hydrogen bonds: donor/acceptor roles and hybridization by residue and atom.

Roles come from residue chemistry; whether a donor actually carries hydrogens is read from the
coordinates (atoms within bonding distance), so the tables do not depend on hydrogen naming.
"""
from hdprep.pdbio import DNA_BACKBONE

SP2, SP3 = "sp2", "sp3"

# Amber residue names that may survive into a structure; prepare.restore_ids normally rewrites them.
AMBER_PROTEIN = {"HIE": "HIS", "HID": "HIS", "HIP": "HIS", "CYX": "CYS", "CYM": "CYS", "LYN": "LYS",
                 "ASH": "ASP", "GLH": "GLU"}
STANDARD_AA = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET",
               "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}
NUCLEOTIDES = {"DA": "A", "DC": "C", "DG": "G", "DT": "T", "5CM": "C"}
# Legacy phosphate oxygen names seen in older files
ATOM_ALIASES = {"O1P": "OP1", "O2P": "OP2", "O3P": "OP3"}

# --- protein -----------------------------------------------------------------------------------
# Hydroxyls are typed sp3 as both donor and acceptor (including Tyr OH); a documented pilot choice.
PROTEIN_DONORS = {
    "*": {"N": SP2},  # backbone amide (not Pro); an N-terminal NH3+ is retyped sp3 from its 3 hydrogens
    "ARG": {"NE": SP2, "NH1": SP2, "NH2": SP2},
    "ASN": {"ND2": SP2},
    "GLN": {"NE2": SP2},
    "HIS": {"ND1": SP2, "NE2": SP2},  # donor only if protonated in the file
    "LYS": {"NZ": SP3},
    "SER": {"OG": SP3},
    "THR": {"OG1": SP3},
    "TYR": {"OH": SP3},
    "TRP": {"NE1": SP2},
}
PROTEIN_ACCEPTORS = {
    "*": {"O": SP2, "OXT": SP2},
    "ASP": {"OD1": SP2, "OD2": SP2},
    "GLU": {"OE1": SP2, "OE2": SP2},
    "ASN": {"OD1": SP2},
    "GLN": {"OE1": SP2},
    "HIS": {"ND1": SP2, "NE2": SP2},  # acceptor only if it carries no hydrogen
    "SER": {"OG": SP3},
    "THR": {"OG1": SP3},
    "TYR": {"OH": SP3},
}
# Donors whose hydrogens are optional by chemistry (tautomer/terminus); a missing H there is not an error.
OPTIONAL_H_DONORS = {("HIS", "ND1"), ("HIS", "NE2"), ("DNA", "O5'"), ("DNA", "O3'")}

# --- DNA -----------------------------------------------------------------------------------------
DNA_DONORS = {
    "*": {"O5'": SP3, "O3'": SP3},  # only terminal hydroxyls carry H
    "DA": {"N6": SP2},
    "DG": {"N1": SP2, "N2": SP2},
    "DC": {"N4": SP2},
    "DT": {"N3": SP2},
    "5CM": {"N4": SP2},
}
DNA_ACCEPTORS = {
    "*": {"OP1": SP2, "OP2": SP2, "OP3": SP2, "O3'": SP3, "O5'": SP3, "O4'": SP3},
    "DA": {"N1": SP2, "N3": SP2, "N7": SP2},
    "DG": {"O6": SP2, "N3": SP2, "N7": SP2},
    "DC": {"O2": SP2, "N3": SP2},
    "DT": {"O2": SP2, "O4": SP2},
    "5CM": {"O2": SP2, "N3": SP2},
}


def protein_resname(name):
    return AMBER_PROTEIN.get(name, name)


def dna_resname(name):
    """Amber terminal residues (DA5, DT3, ...) map to their parent nucleotide."""
    if name in NUCLEOTIDES:
        return name
    if len(name) == 3 and name[:2] in NUCLEOTIDES and name[2] in "35":
        return name[:2]
    return name


def atom_name(name):
    return ATOM_ALIASES.get(name, name)


def _lookup(table, resname, atom, skip_backbone_n=False):
    atom = atom_name(atom)
    if skip_backbone_n and atom == "N":
        return None
    return table.get(resname, {}).get(atom) or table["*"].get(atom)


def protein_donor(resname, atom):
    resname = protein_resname(resname)
    return _lookup(PROTEIN_DONORS, resname, atom, skip_backbone_n=resname == "PRO")


def protein_acceptor(resname, atom):
    return _lookup(PROTEIN_ACCEPTORS, protein_resname(resname), atom)


def dna_donor(resname, atom):
    return _lookup(DNA_DONORS, dna_resname(resname), atom)


def dna_acceptor(resname, atom):
    return _lookup(DNA_ACCEPTORS, dna_resname(resname), atom)


def dna_atom_class(atom):
    """'backbone' for sugar-phosphate atoms, 'base' otherwise (the T/5mC methyl is a base atom)."""
    return "backbone" if atom_name(atom) in DNA_BACKBONE else "base"


def protein_atom_class(atom):
    return "mainchain" if atom in {"N", "CA", "C", "O", "OXT"} else "sidechain"


def optional_h(resname, atom, side):
    key = ("DNA", atom_name(atom)) if side == "dna" and atom_name(atom) in ("O5'", "O3'") else (
        protein_resname(resname) if side == "protein" else dna_resname(resname), atom_name(atom))
    return key in OPTIONAL_H_DONORS
