"""Methyl-contact term for 5-methylcytosine (task 3.5): two geometric features per methyl group.

For each methyl carbon (5CM C5A) on either strand of the window, against the target protein chain:

  contact C = sum over eligible nonpolar protein atoms of f(r)
      f(r) = 1                                   r <= r_on
           = 0.5 * (1 + cos(pi (r - r_on) / (r_off - r_on)))   r_on < r < r_off
           = 0                                   r >= r_off
      eligible = carbons with no bonded N or O (aliphatic/aromatic side-chain carbons, CB, ...) and
      Met/Cys sulfur. Polar atoms never count as contacts.

  clash R = sum over ALL protein heavy atoms of max(0, d0 - r)^2  (A^2)
      d0 = R_methyl + R_atom - allowed_overlap   (united-atom methyl radius; Bondi radii)

  score S = -w_contact * C + w_clash * R   (empirical; negative = favourable; not kcal/mol)

A structure with no methyl sites in the window scores 0 for all three. Parameters live in config
`scoring.methyl` and are frozen before any comparison with the Methyl-Spec-seq measurements.
"""
from dataclasses import dataclass

import numpy as np
from Bio.PDB import NeighborSearch

from hdscore import chem
from hdscore.hbond import Bonding


@dataclass
class MethylParams:
    sites: dict            # {resname: [methyl atom names]}, e.g. {"5CM": ["C5A"]}
    r_on: float
    r_off: float
    methyl_radius: float
    radii: dict            # element -> van der Waals radius (A)
    allowed_overlap: float
    w_contact: float
    w_clash: float

    @classmethod
    def from_config(cls, cfg):
        m = cfg["scoring"]["methyl"]
        return cls(sites=m["sites"], r_on=m["r_on"], r_off=m["r_off"], methyl_radius=m["methyl_radius"],
                   radii=m["radii"], allowed_overlap=m["allowed_overlap"], w_contact=m["w_contact"],
                   w_clash=m["w_clash"])


def switch(r, r_on, r_off):
    """Smooth contact weight: 1 inside r_on, cosine taper to 0 at r_off."""
    if r <= r_on:
        return 1.0
    if r >= r_off:
        return 0.0
    return 0.5 * (1 + np.cos(np.pi * (r - r_on) / (r_off - r_on)))


def eligible_nonpolar(atom, bonding):
    """Carbon with no bonded N/O, or a sulfur (Met SD, Cys SG)."""
    if atom.element == "S":
        return True
    if atom.element != "C":
        return False
    return not any(n.element in ("N", "O") for n in bonding.heavy_neighbors(atom))


def methyl_sites(model, dna_map, params):
    """Methyl carbons on window residues: [(atom, chain, resnum, resname, position, strand)]."""
    out = []
    for (chain, resnum), (position, strand) in dna_map.items():
        res = [r for r in model[chain] if r.id[1] == resnum] if chain in model else []
        if len(res) != 1:
            continue
        r = res[0]
        for name in params.sites.get(r.get_resname(), []):
            if name not in r:
                raise ValueError(f"{r.get_resname()} {chain}:{resnum} lacks methyl atom {name}")
            out.append((r[name], chain, resnum, r.get_resname(), position, strand))
    return out


def score_model(model, protein_chain, dna_map, params, protein_range=None):
    """Return (per-site rows, summary {methyl_contact, methyl_clash, methyl_score, n_methyl_sites})."""
    if protein_chain not in model:
        raise ValueError(f"protein chain {protein_chain!r} not in structure")
    protein = [a for r in model[protein_chain] if r.id[0] != "W"
               and chem.protein_resname(r.get_resname()) in chem.STANDARD_AA
               and (not protein_range or protein_range[0] <= r.id[1] <= protein_range[1])
               for a in r if a.element != "H"]
    sites = methyl_sites(model, dna_map, params)
    if not sites:
        return [], {"n_methyl_sites": 0, "methyl_contact": 0.0, "methyl_clash": 0.0, "methyl_score": 0.0}
    bonding = Bonding(list(model.get_atoms()))
    ns = NeighborSearch(protein)
    reach = max(params.r_off, params.methyl_radius + max(params.radii.values()))
    rows = []
    for atom, chain, resnum, resname, position, strand in sites:
        contact = clash = 0.0
        partners = []
        for p in ns.search(atom.coord, reach):
            r = float(np.linalg.norm(p.coord - atom.coord))
            label = f"{p.get_parent().get_resname()}{p.get_parent().id[1]}.{p.get_id()}"
            if eligible_nonpolar(p, bonding):
                w = switch(r, params.r_on, params.r_off)
                if w > 0:
                    contact += w
                    partners.append(f"{label} {r:.2f}")
            d0 = params.methyl_radius + params.radii.get(p.element, 1.7) - params.allowed_overlap
            if r < d0:
                clash += (d0 - r) ** 2
                partners.append(f"{label} {r:.2f} CLASH")
        rows.append({"dna_chain": chain, "dna_resnum": resnum, "dna_resname": resname, "methyl_atom": atom.get_id(),
                     "window_position": position, "strand": strand, "contact": contact, "clash": clash,
                     "score": -params.w_contact * contact + params.w_clash * clash,
                     "partners": "; ".join(sorted(partners, key=lambda s: float(s.split()[1])))})
    c, k = sum(r["contact"] for r in rows), sum(r["clash"] for r in rows)
    return rows, {"n_methyl_sites": len(rows), "methyl_contact": c, "methyl_clash": k,
                  "methyl_score": -params.w_contact * c + params.w_clash * k}
