"""Structure reading helpers. Author (auth) chain IDs and residue numbers are used everywhere."""
from pathlib import Path

from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

# Parent base for each nucleotide residue name; 5CM is 5-methylcytosine in the Part 2 templates.
NUCLEOTIDES = {"DA": "A", "DC": "C", "DG": "G", "DT": "T", "5CM": "C"}
# Sugar-phosphate atoms; everything else on a nucleotide is a base atom (including the T/5mC methyl).
DNA_BACKBONE = {"P", "OP1", "OP2", "OP3", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'"}
# Amber sugar/terminal hydrogens; kept with the backbone when a base is replaced
SUGAR_H = {"H1'", "H2'", "H2''", "H3'", "H4'", "H5'", "H5''", "HO5'", "HO3'"}


def read_cif(path):
    """Return (first model, raw mmCIF dict) for an mmCIF file."""
    # auth_* are Biopython's defaults; set explicitly because a label/auth mixup fails silently.
    parser = MMCIFParser(QUIET=True, auth_chains=True, auth_residues=True)
    structure = parser.get_structure(Path(path).stem, str(path))
    return structure[0], MMCIF2Dict(str(path))


def first(cif, key):
    """Return the first value of an mmCIF field, or None if absent or '?'/'.'."""
    values = cif.get(key)
    if not values or values[0] in ("?", "."):
        return None
    return values[0]


def polymer_chains(cif):
    """Return {auth_chain: (polymer type, entity description)} from _entity_poly and _entity."""
    descriptions = dict(zip(cif["_entity.id"], cif["_entity.pdbx_description"]))
    out = {}
    for entity, kind, strands in zip(cif["_entity_poly.entity_id"], cif["_entity_poly.type"],
                                     cif["_entity_poly.pdbx_strand_id"]):
        # pdbx_strand_id holds author chain IDs, so this map is auth-keyed
        for chain in strands.split(","):
            out[chain.strip()] = (kind, descriptions.get(entity, ""))
    return out


def protein_chains(cif):
    """Return sorted author IDs of polypeptide chains."""
    return sorted(c for c, (kind, _) in polymer_chains(cif).items() if kind.startswith("polypeptide"))


def dna_chains(cif):
    """Return sorted author IDs of DNA chains."""
    return sorted(c for c, (kind, _) in polymer_chains(cif).items() if kind == "polydeoxyribonucleotide")


def label_to_auth(cif):
    """Return sorted (label_asym_id, auth_asym_id) pairs for polymer chains."""
    # filter on entity, not auth ID: waters/ions get their own label chains that share the polymer's auth ID
    entities = set(cif["_entity_poly.entity_id"])
    rows = zip(cif["_atom_site.label_asym_id"], cif["_atom_site.auth_asym_id"], cif["_atom_site.label_entity_id"])
    return sorted({(label, auth) for label, auth, entity in rows if entity in entities})


def check_protein_chain(cif, chain):
    """Raise if `chain` is not an author-ID protein chain (catches label IDs passed by mistake)."""
    if chain not in protein_chains(cif):
        raise ValueError(f"chain {chain!r} is not an auth protein chain; protein auth chains: "
                         f"{protein_chains(cif)}; label->auth: {label_to_auth(cif)}")


def dna_residues(chain):
    """Return the nucleotide residues of a chain in file (5'->3') order; reject insertion codes."""
    residues = [r for r in chain if r.get_resname() in NUCLEOTIDES]
    for r in residues:
        if r.id[2] != " ":
            raise ValueError(f"insertion code on DNA residue {chain.id}:{r.id}; numbering would be ambiguous")
    return residues


def get_residue(chain, resnum):
    """Return the residue with this author number, whatever its hetero flag (5CM is keyed ('H_5CM', n, ' '))."""
    matches = [r for r in chain if r.id[1] == resnum]
    if len(matches) != 1:
        raise ValueError(f"chain {chain.id} has {len(matches)} residues numbered {resnum}")
    return matches[0]
