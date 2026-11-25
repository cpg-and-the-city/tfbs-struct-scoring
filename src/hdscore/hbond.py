"""Protein-DNA hydrogen-bond energy (Farrel et al. 2016, via FIRST; Dahiyat et al. 1997 angular terms).

    E = V0 [5 (d0/d)^12 - 6 (d0/d)^10] F(theta, phi, gamma)

d      donor-acceptor distance
theta  donor-H...acceptor angle
phi    H...acceptor-base angle; "base" is the acceptor's heavy neighbour, or the midpoint of its
       heavy neighbours when it has two (ring N, ether O), i.e. opposite the lone-pair direction
gamma  angle between the sp2 donor and sp2 acceptor planes (0-90 deg)

f(theta) = cos^2(theta) * exp(-(pi - theta)^6)
    sp3 donor, sp3 acceptor:  f(theta) * cos^2(phi - 109.5 deg)
    sp3 donor, sp2 acceptor:  f(theta) * cos^2(phi)
    sp2 donor, sp3 acceptor:  f(theta)^2
    sp2 donor, sp2 acceptor:  f(theta) * cos^2(max(phi, gamma))
The sp2-sp2 "max" is taken as the larger *deviation* from ideal (phi -> 180, gamma -> 0), i.e.
min(cos^2 phi, cos^2 gamma). See docs/member3_hbond_model.md for sources and open choices.
"""
from dataclasses import dataclass, field

import numpy as np
from Bio.PDB import NeighborSearch

from hdscore import chem

SP2, SP3 = chem.SP2, chem.SP3


# --- energy kernel -----------------------------------------------------------------------------
def radial(d, v0, d0):
    """Distance term in kcal/mol; equals -v0 at d = d0."""
    r = d0 / d
    return v0 * (5 * r ** 12 - 6 * r ** 10)


def theta_term(theta_deg):
    t = np.radians(theta_deg)
    return np.cos(t) ** 2 * np.exp(-(np.pi - t) ** 6)


def angular(donor_hyb, acceptor_hyb, theta, phi, gamma=None):
    """Angular factor F in [0, 1]; angles in degrees. gamma is required only for sp2-sp2."""
    f = theta_term(theta)
    if donor_hyb == SP3 and acceptor_hyb == SP3:
        return f * np.cos(np.radians(phi - 109.5)) ** 2
    if donor_hyb == SP3 and acceptor_hyb == SP2:
        return f * np.cos(np.radians(phi)) ** 2
    if donor_hyb == SP2 and acceptor_hyb == SP3:
        return f ** 2
    if gamma is None:
        raise ValueError("sp2-sp2 hydrogen bond needs the plane angle gamma")
    return f * min(np.cos(np.radians(phi)) ** 2, np.cos(np.radians(gamma)) ** 2)


# --- geometry ----------------------------------------------------------------------------------
def angle(a, b, c):
    """Angle a-b-c in degrees."""
    u, v = a - b, c - b
    cos = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
    return float(np.degrees(np.arccos(np.clip(cos, -1.0, 1.0))))


def plane_angle(n1, n2):
    """Angle between two plane normals folded into 0-90 degrees."""
    cos = abs(np.dot(n1, n2)) / (np.linalg.norm(n1) * np.linalg.norm(n2))
    return float(np.degrees(np.arccos(np.clip(cos, 0.0, 1.0))))


@dataclass
class Site:
    """A donor or acceptor heavy atom with the local geometry the energy needs."""
    atom: object                 # Bio.PDB Atom
    side: str                    # 'protein' or 'dna'
    hyb: str
    hydrogens: list = field(default_factory=list)   # attached H atoms (donors)
    neighbors: list = field(default_factory=list)   # covalently bonded heavy atoms
    normal: np.ndarray = None    # plane normal for sp2 sites, None if undefined

    @property
    def coord(self):
        return self.atom.coord.astype(float)

    def base_point(self):
        """Point opposite the lone pairs: the heavy neighbour, or the mean of several."""
        if not self.neighbors:
            return None
        return np.mean([n.coord.astype(float) for n in self.neighbors], axis=0)


class Bonding:
    """Covalent connectivity from interatomic distances (works for any naming scheme)."""

    def __init__(self, atoms, heavy_cut=1.95, h_cut=1.3):
        self.heavy_cut, self.h_cut = heavy_cut, h_cut
        self.ns = NeighborSearch(list(atoms))

    def hydrogens(self, atom):
        return [a for a in self.ns.search(atom.coord, self.h_cut)
                if a is not atom and a.element == "H"]

    def heavy_neighbors(self, atom):
        return [a for a in self.ns.search(atom.coord, self.heavy_cut)
                if a is not atom and a.element != "H"]

    def normal(self, atom):
        """Normal of the sp2 plane at `atom`: (n1, atom, n2) if it has two heavy neighbours,
        else (atom, n1, a second neighbour of n1). None if the plane is undefined."""
        nbrs = self.heavy_neighbors(atom)
        x = atom.coord.astype(float)
        if len(nbrs) >= 2:
            pts = (nbrs[0].coord.astype(float), x, nbrs[1].coord.astype(float))
        elif len(nbrs) == 1:
            second = [a for a in self.heavy_neighbors(nbrs[0]) if a is not atom]
            if not second:
                return None
            pts = (x, nbrs[0].coord.astype(float), second[0].coord.astype(float))
        else:
            return None
        n = np.cross(pts[0] - pts[1], pts[2] - pts[1])
        return n if np.linalg.norm(n) > 1e-6 else None


def make_site(atom, side, hyb, bonding, donor):
    site = Site(atom=atom, side=side, hyb=hyb, neighbors=bonding.heavy_neighbors(atom))
    if donor:
        site.hydrogens = bonding.hydrogens(atom)
        if len(site.hydrogens) == 3:      # e.g. N-terminal NH3+
            site.hyb = SP3
    if site.hyb == SP2:
        site.normal = bonding.normal(atom)
    return site


# --- enumeration -------------------------------------------------------------------------------
def evaluate(donor, h, acceptor, params):
    """Geometry and energy for one donor-H...acceptor triple, or None if ineligible."""
    d_coord, h_coord, a_coord = donor.coord, h.coord.astype(float), acceptor.coord
    d = float(np.linalg.norm(a_coord - d_coord))
    d_ha = float(np.linalg.norm(a_coord - h_coord))
    if d > params["max_donor_acceptor"] or d_ha > params["max_hydrogen_acceptor"]:
        return None
    theta = angle(d_coord, h_coord, a_coord)
    base = acceptor.base_point()
    phi = angle(h_coord, a_coord, base) if base is not None else None
    if theta < params["min_theta"] or (phi is not None and phi < params["min_phi"]):
        return None
    gamma = None
    if donor.normal is not None and acceptor.normal is not None:
        gamma = plane_angle(donor.normal, acceptor.normal)
    missing = []
    if phi is None:
        missing.append("acceptor has no bonded heavy atom (phi undefined)")
    if donor.hyb == SP2 and acceptor.hyb == SP2 and gamma is None:
        missing.append("sp2 plane undefined (gamma)")
    e_rad = radial(d, params["v0"], params["d0"])
    if missing:
        f, energy = np.nan, np.nan
    else:
        f = float(angular(donor.hyb, acceptor.hyb, theta, phi, gamma))
        energy = float(e_rad * f)
    return {"hydrogen": h, "d_da": d, "d_ha": d_ha, "theta": theta, "phi": phi, "gamma": gamma,
            "angular_factor": f, "e_radial": float(e_rad), "energy": energy,
            "geometry_status": "; ".join(missing) or "ok"}


def find_hbonds(donors, acceptors, params):
    """All eligible donor-acceptor pairs between opposite sides.

    Policy: one bond per (donor, acceptor) pair, using the hydrogen with the lowest energy; a donor
    or acceptor may take part in several bonds (bifurcation allowed). Pairs on the same side
    (protein-protein, DNA-DNA) are never formed.
    """
    if not acceptors:
        return []
    by_atom = {id(a.atom): a for a in acceptors}
    ns = NeighborSearch([a.atom for a in acceptors])
    out = []
    for donor in donors:
        if not donor.hydrogens:
            continue
        for a_atom in ns.search(donor.atom.coord, params["max_donor_acceptor"]):
            acceptor = by_atom[id(a_atom)]
            if acceptor.side == donor.side:
                continue
            trials = [t for h in donor.hydrogens if (t := evaluate(donor, h, acceptor, params))]
            if trials:
                best = min(trials, key=lambda t: (np.inf if np.isnan(t["energy"]) else t["energy"]))
                out.append({"donor": donor, "acceptor": acceptor, **best})
    return out
