"""5-methylcytosine add/remove that touches only the methyl group, never the crystal ring; Part 2 state builds."""
import copy
import json

import numpy as np
from Bio.PDB import NeighborSearch
from Bio.PDB.Atom import Atom
from Bio.PDB.Polypeptide import is_aa
from Bio.SVDSuperimposer import SVDSuperimposer

from hdprep import load_config, manifest, project_path, start_log, structures
from hdprep.mutate import atom_key, coord_rmsd
from hdprep.pdbio import DNA_BACKBONE, get_residue

METHYL_H = ("H5A1", "H5A2", "H5A3")
C_H_BOND = 1.08  # Amber DC C5-H5
PROTEIN_BACKBONE = {"N", "CA", "C", "O"}


def add_methyl(residue, templates):
    """Turn DC into 5CM by placing C5A from 3DNA's standard 5CM fitted on the crystal ring; return fit RMSD.

    The fit puts C5A in the ring plane at the template's C5-C5A bond length (fallback from SPEC section 6).

    Exact mirror of remove_methyl: the methyl replaces C5's hydrogen, so a protonated cytosine loses H5
    and gains METHYL_H from the same fitted template. Leaving H5 in place puts a hydrogen 0.48 A from C5A,
    which tleap rejects (5CM has no H5 atom type) and which perturbs ProFlex's hydrogen-bond network.
    """
    if residue.get_resname() != "DC":
        raise ValueError(f"add_methyl needs DC, got {residue.get_resname()} at {residue.get_full_id()}")
    tmpl = templates["5CM"]
    names = [n for n in tmpl if n != "C5A" and n not in METHYL_H and n in residue]  # cytosine ring + C1'
    sup = SVDSuperimposer()
    sup.set(np.array([residue[n].coord for n in names], float), np.array([tmpl[n] for n in names]))
    sup.run()
    rot, tran = sup.get_rotran()
    protonated = "H5" in residue
    if protonated:
        residue.detach_child("H5")
    for name in ("C5A",) + (METHYL_H if protonated else ()):
        residue.add(Atom(name, (tmpl[name] @ rot + tran).astype("f"), 0.0, 1.0, " ", f"{name:>4}", None,
                         element="C" if name == "C5A" else "H"))
    residue.resname = "5CM"
    residue.id = ("H_5CM", residue.id[1], residue.id[2])
    return sup.get_rms()


def methyl_problems(residue, protonated=True):
    """Why this residue is not the 5CM that amber/5CM.lib parameterizes; empty list when it is sound.

    5CM is DC with H5 replaced by thymine's methyl (amber/build_5cm.py), and C5's charge is derived as
    q(C5) + q(H5) - (q(C5A) + 3 q(H5A)). So H5 must be gone and the methyl complete, or the residue is one
    the force field does not describe: tleap has no atom type for H5, and the net charge is wrong by
    q(H5) - 3 q(H5A) = -0.0447 e. Pass protonated=False for a united-atom model with no hydrogens at all.
    """
    if residue.get_resname() != "5CM":
        return [f"not 5CM: {residue.get_resname()}"]
    ids = {a.get_id() for a in residue}
    problems = []
    if "C5A" not in ids:
        problems.append("missing C5A")
    if "H5" in ids:
        problems.append("H5 still present; the methyl replaces it")
    if protonated and (missing := [h for h in METHYL_H if h not in ids]):
        problems.append(f"missing methyl hydrogens {missing}")
    return problems


def remove_methyl(residue):
    """Turn 5CM into DC: delete C5A (and its hydrogens); if protonated, put H5 on the C5-C5A axis at 1.08 A."""
    if residue.get_resname() != "5CM":
        raise ValueError(f"remove_methyl needs 5CM, got {residue.get_resname()} at {residue.get_full_id()}")
    c5, c5a = residue["C5"].coord, residue["C5A"].coord
    protonated = any(h in residue for h in METHYL_H)
    for name in ("C5A",) + METHYL_H:
        if name in residue:
            residue.detach_child(name)
    if protonated:
        u = (c5a - c5) / np.linalg.norm(c5a - c5)
        residue.add(Atom("H5", (c5 + C_H_BOND * u).astype("f"), 0.0, 1.0, " ", " H5 ", None, element="H"))
    residue.resname = "DC"
    residue.id = (" ", residue.id[1], residue.id[2])


def nearby_protein_atoms(model, residue, cutoff):
    """Protein residues with a heavy atom within cutoff of C5A, closest first, e.g. ['VAL269 3.78']."""
    search = NeighborSearch([a for a in model.get_atoms() if a.element != "H" and is_aa(a.get_parent())])
    best = {}
    for a in search.search(residue["C5A"].coord, cutoff):
        r = a.get_parent()
        label = f"{r.get_resname()}{r.id[1]}"
        best[label] = min(best.get(label, np.inf), float(a - residue["C5A"]))
    return [f"{k} {d:.2f}" for k, d in sorted(best.items(), key=lambda kv: kv[1])]


def site_residue(model, site):
    return get_residue(model[site[0]], site[1])


def check_state(build, template, keep, drop):
    """Return (protein backbone RMSD, DNA backbone RMSD, problems); only the dropped methyls may differ."""
    problems = []
    for name, site in keep.items():
        if site_residue(build, site).get_resname() != "5CM":
            problems.append(f"{name} site {site[0]}{site[1]} should be 5CM")
    for name, site in drop.items():
        r = site_residue(build, site)
        if r.get_resname() != "DC" or "C5A" in r or "H5" not in r:
            problems.append(f"{name} site {site[0]}{site[1]} should be DC with H5")
    n_5cm = sum(r.get_resname() == "5CM" for r in build.get_residues())
    if n_5cm != len(keep):
        problems.append(f"{n_5cm} 5CM residues, expected {len(keep)}")
    rmsd_p = coord_rmsd(template, build, lambda a: is_aa(a.get_parent(), standard=True)
                        and a.get_id() in PROTEIN_BACKBONE)
    rmsd_d = coord_rmsd(template, build, lambda a: a.get_id() in DNA_BACKBONE)
    before = {atom_key(a): a.coord for a in template.get_atoms()}
    after = {atom_key(a): a.coord for a in build.get_atoms()}
    moved = [k for k in before.keys() & after.keys() if not np.array_equal(before[k], after[k])]
    if moved or max(rmsd_p, rmsd_d) > 0:
        problems.append(f"{len(moved)} atoms moved (protein {rmsd_p:.4f}, DNA bb {rmsd_d:.4f})")
    return rmsd_p, rmsd_d, problems


def build_template(cfg, entry, log):
    """Write the four methylation states of one fully methylated prepared template; return manifest rows."""
    from hdprep.variants import n_unresolved, read_pdb, write_pdb

    name = f"{entry['pdb_id']}_{entry['chain']}"
    sites = {k: tuple(v) for k, v in cfg["methylation"]["sites"][name].items()}
    window = json.loads((project_path(cfg, "windows") / f"{name}.json").read_text())
    template_path = project_path(cfg, "prepared") / f"{name}.pdb"
    template = read_pdb(template_path)
    out_dir = project_path(cfg, "mutants")
    out_dir.mkdir(parents=True, exist_ok=True)

    contacts = {}
    for strand, site in sites.items():
        r = site_residue(template, site)
        if r.get_resname() != "5CM":
            raise ValueError(f"{name}: {strand} site {site[0]}{site[1]} is {r.get_resname()}, template must be 5CM")
        contacts[strand] = nearby_protein_atoms(template, r, cfg["methylation"]["contact_angstrom"])
        log.info("%s: %s methyl %s%d contacts %s", name, strand, site[0], site[1], contacts[strand])

    base_row = {"pdb_id": entry["pdb_id"], "chain": entry["chain"], "chain_convention": "auth",
                "window_start": window["window_start"], "window_end": window["window_end"], "position": None,
                "base": None, "template": str(template_path.relative_to(cfg["_root"])),
                "n_unresolved_contacts": n_unresolved(cfg, name, window)}
    site_note = "; ".join(f"{s} {sites[s][0]}{sites[s][1]} [{', '.join(contacts[s]) or 'no contact'}]"
                          for s in ("top", "bot"))
    rows = []
    for state, kept in cfg["methylation"]["states"].items():
        build_id = f"{name}_{state}"
        keep = {s: sites[s] for s in kept}
        drop = {s: sites[s] for s in sites if s not in kept}
        try:
            model = copy.deepcopy(template)
            for site in drop.values():
                remove_methyl(site_residue(model, site))
            rmsd_p, rmsd_d, problems = check_state(model, template, keep, drop)
            status = "failed" if problems else "ok"
            write_pdb(model, out_dir / f"{build_id}.pdb")
        except Exception as e:  # never skip a build silently
            rmsd_p = rmsd_d = None
            status, problems = "failed", [f"{type(e).__name__}: {e}"]
        methylated = ", ".join(f"{s} {sites[s][0]}{sites[s][1]}" for s in kept) or "none"
        note = f"5CM on: {methylated}; sites: {site_note}" + ("; " + "; ".join(problems) if problems else "")
        log.info("%s: %s %s", build_id, status, note)
        rows.append(dict(base_row, build_id=build_id, meth_state=state, is_native=state == "full",
                         build_status=status, rmsd_protein=rmsd_p, rmsd_dna=rmsd_d, notes=note))
    return rows


def main(config_path):
    cfg = load_config(config_path)
    log = start_log("methylate", cfg)
    path = project_path(cfg, "manifest")
    for entry in [e for e in structures(cfg) if e["part"].startswith("part2")]:
        df = manifest.upsert(path, build_template(cfg, entry, log))
    log.info("manifest: %s (%d rows)", path, len(df))
