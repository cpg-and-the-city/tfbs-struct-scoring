"""Solvent-accessible 5mC surface buried exclusively by nonpolar protein atoms (Å²)."""
from functools import lru_cache

import numpy as np

from hdprep.decoys import eligible_nonpolar
from hdprep.pdbio import NUCLEOTIDES
from hdscore import chem
from hdscore.hbond import Bonding

GRID_SIZE = 131072
PROBE = 1.4
METHYL_RADIUS = 2.0
RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}


@lru_cache(maxsize=1)
def directions():
    idx = np.arange(GRID_SIZE) + 0.5
    z = 1 - 2 * idx / GRID_SIZE
    phi = np.pi * (3 - np.sqrt(5)) * idx
    xy = np.sqrt(1 - z*z)
    return xy*np.cos(phi), xy*np.sin(phi), z


def covered(target, partners):
    """Union of spherical caps occluded by these heavy atoms."""
    x, y, z = directions()
    surface = METHYL_RADIUS + PROBE
    mask = np.zeros(GRID_SIZE, dtype=bool)
    for atom in partners:
        if atom is target:
            continue
        vector = atom.coord.astype(float) - target.coord
        radius = (METHYL_RADIUS if atom.name == "C5A" else RADII[atom.element]) + PROBE
        distance2 = vector @ vector
        if distance2 < (surface + radius)**2:
            limit = (surface**2 + distance2 - radius**2) / (2 * surface)
            mask |= x*vector[0] + y*vector[1] + z*vector[2] > limit
    return mask


def site_areas(model, protein_chain, expected):
    """Validate methylation state and return one surface partition per 5CM."""
    residues = [res for chain in model if chain.id != protein_chain
                for res in chain if res.resname in NUCLEOTIDES]
    dna = [atom for res in residues for atom in res if atom.element != "H"]
    targets = {f"{res.parent.id}{res.id[1]}": res["C5A"] for res in residues if res.resname == "5CM"}
    if set(targets) != set(expected) or sum(a.name == "C5A" for a in dna) != len(targets):
        raise ValueError(f"Expected methyl sites {expected}, found {list(targets)}")
    protein = [atom for res in model[protein_chain] if chem.protein_resname(res.resname) in chem.STANDARD_AA
               for atom in res if atom.element != "H"]
    rows = []
    if targets:
        bonding = Bonding(list(model.get_atoms()))
    for site, target in targets.items():
        near = [atom for atom in protein if target - atom < 7]
        nonpolar = [atom for atom in near if eligible_nonpolar(atom, bonding)]
        other = [atom for atom in near if atom not in nonpolar]
        accessible = ~covered(target, dna)
        n = accessible & covered(target, nonpolar)
        o = accessible & covered(target, other)
        area = 4 * np.pi * (METHYL_RADIUS + PROBE)**2 / GRID_SIZE
        clash = sum(max(0, METHYL_RADIUS + RADII[a.element] - 0.5 - float(target-a))**2 for a in near)
        rows.append(dict(site=site, methyl_burial_A2=(n & ~o).sum()*area,
                         other_A2=(o & ~n).sum()*area, mixed_A2=(o & n).sum()*area,
                         dna_accessible_A2=accessible.sum()*area, clash_A2=clash))
    return rows
