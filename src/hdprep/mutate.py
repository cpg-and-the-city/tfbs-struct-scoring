"""Base substitution by superposing 3DNA standard bases onto the existing base.

Fallback for 3DNA's mutate_bases, which is not in the open-source v2.4 release. Same idea:
all 3DNA standard bases share one reference frame (Olson et al. 2001), so the transform that
fits the old standard base onto the crystal base also places any new standard base there.
"""
import re
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.Atom import Atom
from Bio.SVDSuperimposer import SVDSuperimposer

from hdprep.pdbio import DNA_BACKBONE, NUCLEOTIDES, SUGAR_H, get_residue

TEMPLATES = ["A", "C", "G", "T", "5CM"]
RESNAME = {"A": "DA", "C": "DC", "G": "DG", "T": "DT", "5CM": "5CM"}
# 3DNA templates use the pre-2007 PDB name for the thymine methyl; current PDB files and AMBER use C7
RENAME = {"C5M": "C7"}
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}
AMBER_UNIT = {"A": "DA", "C": "DC", "G": "DG", "T": "DT", "5CM": "MC5"}


def read_off_unit(path, unit):
    """Return {atom name: coord} for one unit of an Amber OFF library."""
    text = Path(path).read_text()

    def table(kind):
        body = text.split(f"!entry.{unit}.unit.{kind} table", 1)[1].split("\n!", 1)[0]
        return [l for l in body.splitlines()[1:] if l.strip()]

    names = [re.match(r'\s*"([^"]+)"', l).group(1) for l in table("atoms")]
    return dict(zip(names, (np.array(l.split(), float) for l in table("positions"))))


def base_hydrogens(heavy, amber):
    """Place Amber's base hydrogens on a 3DNA standard base by fitting Amber's base heavy atoms onto it."""
    names = [n for n in heavy if n in amber]
    sup = SVDSuperimposer()
    sup.set(np.array([heavy[n] for n in names]), np.array([amber[n] for n in names]))
    sup.run()
    rot, tran = sup.get_rotran()
    return {n: xyz @ rot + tran for n, xyz in amber.items() if n.startswith("H") and n not in SUGAR_H}


def load_templates(x3dna_config_dir, amber_libs=None):
    """Return {base: {atom name: coord}} from 3DNA's config/Atomic_{base}.pdb files.

    With amber_libs ({unit: OFF file}), each template also gets Amber-named base hydrogens.
    """
    parser = PDBParser(QUIET=True)
    out = {}
    for base in TEMPLATES:
        s = parser.get_structure(base, str(Path(x3dna_config_dir) / f"Atomic_{base}.pdb"))
        out[base] = {RENAME.get(a.get_id(), a.get_id()): a.coord.astype(float) for a in s.get_atoms()}
        if amber_libs:
            unit = AMBER_UNIT[base]
            out[base].update(base_hydrogens(out[base], read_off_unit(amber_libs[unit], unit)))
    return out


def template_key(residue):
    """Template name for a residue's current base (5CM keeps its own template so C5A is fitted too)."""
    name = residue.get_resname()
    return "5CM" if name == "5CM" else NUCLEOTIDES[name]


def replace_base(residue, new, templates):
    """Replace a nucleotide's base with template `new`, holding sugar-phosphate (incl. C1') fixed.

    Returns the RMSD of the old-template fit, a check on how standard the crystal base is.
    The residue number and chain are unchanged, so the DNA register cannot shift.
    """
    old = templates[template_key(residue)]
    names = [n for n in old if n in residue and not n.startswith("H")]  # ring heavy atoms + C1'
    if len(names) < 6:
        raise ValueError(f"residue {residue.get_full_id()} has only {len(names)} base atoms to fit")
    sup = SVDSuperimposer()
    sup.set(np.array([residue[n].coord for n in names], float), np.array([old[n] for n in names]))
    sup.run()
    rot, tran = sup.get_rotran()

    for atom in [a for a in residue if a.get_id() not in DNA_BACKBONE | SUGAR_H]:
        residue.detach_child(atom.get_id())
    for name, xyz in templates[new].items():
        if name == "C1'":  # keep the crystal C1' so the glycosidic bond stays on the real sugar
            continue
        residue.add(Atom(name, (xyz @ rot + tran).astype("f"), 0.0, 1.0, " ",
                         name if len(name) == 4 else f" {name:<3}", None, element=name[0]))
    residue.resname = RESNAME[new]
    # 5CM is a HETATM residue; the id setter re-keys the parent chain so lookups by number still work
    residue.id = ("H_5CM" if new == "5CM" else " ", residue.id[1], residue.id[2])
    return sup.get_rms()


def substitute_pair(residue, partner, base, templates):
    """Set a base pair to base:complement(base) so the duplex stays Watson-Crick; return both fit RMSDs.

    Farrel's sequences are double-stranded, so a substitution changes the pair, not one strand.
    """
    return (round(float(replace_base(residue, base, templates)), 3),
            round(float(replace_base(partner, COMPLEMENT[base], templates)), 3))


def idealize_window(model, window, templates):
    """Replace every window base (both strands) with the standard base of the same identity; return fit RMSDs.

    Applied to the native and every mutant so all window bases share one geometry source, and
    native-vs-mutant energy differences come from base identity, not crystal-vs-template geometry.
    """
    out = []
    for p in window["positions"]:
        for side in ("ref", "comp"):
            res = get_residue(model[p[f"{side}_chain"]], p[f"{side}_resnum"])
            rms = replace_base(res, template_key(res), templates)
            out.append({"position": p["position"], "chain": p[f"{side}_chain"], "resnum": p[f"{side}_resnum"],
                        "resname": res.get_resname(), "fit_rmsd": round(float(rms), 3)})
    return out


def atom_key(atom):
    res = atom.get_parent()
    return res.get_parent().id, res.id[1], atom.get_id()


def coord_rmsd(model1, model2, select):
    """RMSD over atoms matched by (chain, residue number, atom name) for which select(atom) is true.

    Raises if the selected atom sets differ, which would mean renumbering or lost atoms.
    """
    c1 = {atom_key(a): a.coord for a in model1.get_atoms() if select(a)}
    c2 = {atom_key(a): a.coord for a in model2.get_atoms() if select(a)}
    if c1.keys() != c2.keys():
        raise ValueError(f"atom sets differ: {len(c1.keys() - c2.keys())} only in first, "
                         f"{len(c2.keys() - c1.keys())} only in second")
    diff = np.array([c1[k] - c2[k] for k in c1])
    return float(np.sqrt((diff ** 2).sum(axis=1).mean()))
