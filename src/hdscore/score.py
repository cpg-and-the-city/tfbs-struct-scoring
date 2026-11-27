"""Secondary scorer: our re-implementation of the FIRST H-bond energy with a per-bond angle audit.

The main Member 3 scores come from ProFlex itself (hdscore.proflex, `make score`).
make score-geometry  ->  results/member3/geometry/{scores.csv, contacts.csv, run_metadata.json}
"""
import datetime
import hashlib
import json
import logging
import platform
import subprocess
import sys
from importlib import metadata
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser

from hdprep import load_config, project_path, structures
from hdprep import manifest as manifest_io
from hdscore import chem
from hdscore.hbond import Bonding, find_hbonds, make_site

log = logging.getLogger("hdscore")

SCORE_COLUMNS = ["build_id", "pdb_id", "chain", "position", "base", "meth_state", "is_native", "build_status",
                 "coordinate_path", "model_id", "config_hash", "n_hbonds", "hb_base", "hb_backbone", "hb_total",
                 "hb_base_minus_native", "hb_total_minus_native",
                 "methyl_contact", "methyl_clash", "methyl_score", "status", "failure_reason"]
CONTACT_COLUMNS = ["build_id", "donor_side", "prot_chain", "prot_resnum", "prot_icode", "prot_resname", "prot_atom",
                   "prot_class", "dna_chain", "dna_resnum", "dna_resname", "dna_atom", "dna_class",
                   "window_position", "strand", "donor", "hydrogen", "acceptor", "hybridization",
                   "d_da", "d_ha", "theta", "phi", "gamma", "angular_factor", "e_radial", "energy",
                   "geometry_status"]


def read_pdb(path):
    """First model of a PDB file. Alternate locations: Biopython keeps the highest-occupancy one."""
    return PDBParser(QUIET=True).get_structure(Path(path).stem, str(path))[0]


def atom_label(atom):
    res = atom.get_parent()
    icode = res.id[2].strip()
    return f"{res.get_parent().id}:{res.get_resname()}{res.id[1]}{icode}.{atom.get_id()}"


def dna_map_from_window(window):
    """{(chain, resnum): (window position, 'ref'|'comp')} for both strands of the window."""
    out = {}
    for p in window["positions"]:
        out[(p["ref_chain"], p["ref_resnum"])] = (p["position"], "ref")
        out[(p["comp_chain"], p["comp_resnum"])] = (p["position"], "comp")
    return out


def select(model, protein_chain, dna_map, protein_range=None):
    """Return (protein residues, DNA residues, problems) for the scoring scope."""
    problems = []
    if protein_chain not in model:
        raise ValueError(f"protein chain {protein_chain!r} not in structure (chains: {[c.id for c in model]})")
    protein = []
    for res in model[protein_chain]:
        if res.id[0] == "W":
            continue
        if protein_range and not protein_range[0] <= res.id[1] <= protein_range[1]:
            continue
        if chem.protein_resname(res.get_resname()) not in chem.STANDARD_AA:
            problems.append(f"unsupported protein residue {res.get_resname()}{res.id[1]} (not typed)")
            continue
        protein.append(res)
    dna = []
    for chain_id, resnum in dna_map:
        matches = [r for r in model[chain_id] if r.id[1] == resnum] if chain_id in model else []
        if len(matches) != 1:
            raise ValueError(f"DNA residue {chain_id}:{resnum} found {len(matches)} times")
        if chem.dna_resname(matches[0].get_resname()) not in chem.NUCLEOTIDES:
            problems.append(f"unsupported DNA residue {matches[0].get_resname()} at {chain_id}:{resnum}")
            continue
        dna.append(matches[0])
    if not protein:
        raise ValueError(f"no protein residues selected on chain {protein_chain} range {protein_range}")
    return protein, dna, problems


def build_sites(residues, side, bonding):
    donor_fn = chem.protein_donor if side == "protein" else chem.dna_donor
    acceptor_fn = chem.protein_acceptor if side == "protein" else chem.dna_acceptor
    donors, acceptors = [], []
    for res in residues:
        for atom in res:
            if atom.element == "H":
                continue
            if hyb := donor_fn(res.get_resname(), atom.get_id()):
                donors.append(make_site(atom, side, hyb, bonding, donor=True))
            hyb = acceptor_fn(res.get_resname(), atom.get_id())
            # a protonated His ring N is a donor, not an acceptor
            if hyb and not (side == "protein" and chem.protein_resname(res.get_resname()) == "HIS"
                            and atom.get_id() in ("ND1", "NE2") and bonding.hydrogens(atom)):
                acceptors.append(make_site(atom, side, hyb, bonding, donor=False))
    return donors, acceptors


def missing_hydrogens(donors, acceptors, params):
    """Interface donors that chemistry says must carry H but have none in the file."""
    out = []
    for d in donors:
        if d.hydrogens:
            continue
        res = d.atom.get_parent()
        if chem.optional_h(res.get_resname(), d.atom.get_id(), d.side):
            continue
        near = any(a.side != d.side and np.linalg.norm(a.coord - d.coord) <= params["max_donor_acceptor"]
                   for a in acceptors)
        if near:
            out.append(atom_label(d.atom))
    return out


def contact_row(hb, dna_map):
    donor, acceptor = hb["donor"], hb["acceptor"]
    prot, dna = (donor, acceptor) if donor.side == "protein" else (acceptor, donor)
    pres, dres = prot.atom.get_parent(), dna.atom.get_parent()
    position, strand = dna_map[(dres.get_parent().id, dres.id[1])]
    return {"donor_side": donor.side,
            "prot_chain": pres.get_parent().id, "prot_resnum": pres.id[1], "prot_icode": pres.id[2].strip(),
            "prot_resname": pres.get_resname(), "prot_atom": prot.atom.get_id(),
            "prot_class": chem.protein_atom_class(prot.atom.get_id()),
            "dna_chain": dres.get_parent().id, "dna_resnum": dres.id[1], "dna_resname": dres.get_resname(),
            "dna_atom": dna.atom.get_id(), "dna_class": chem.dna_atom_class(dna.atom.get_id()),
            "window_position": position, "strand": strand,
            "donor": atom_label(donor.atom), "hydrogen": hb["hydrogen"].get_id(), "acceptor": atom_label(acceptor.atom),
            "hybridization": f"{donor.hyb}-{acceptor.hyb}",
            **{k: hb[k] for k in ("d_da", "d_ha", "theta", "phi", "gamma", "angular_factor", "e_radial", "energy",
                                  "geometry_status")}}


def score_model(model, protein_chain, dna_map, params, protein_range=None):
    """Score one structure. Returns (contact rows, summary dict with status and failure_reason)."""
    protein, dna, problems = select(model, protein_chain, dna_map, protein_range)
    atoms = list(model.get_atoms())
    if not any(a.element == "H" for a in atoms):
        return [], {"status": "failed", "failure_reason": "structure has no hydrogens (not prepared)",
                    "n_hbonds": 0, "hb_base": np.nan, "hb_backbone": np.nan, "hb_total": np.nan}
    bonding = Bonding(atoms, params["covalent_heavy"], params["covalent_hydrogen"])
    p_don, p_acc = build_sites(protein, "protein", bonding)
    d_don, d_acc = build_sites(dna, "dna", bonding)
    donors, acceptors = p_don + d_don, p_acc + d_acc
    if missing := missing_hydrogens(donors, acceptors, params):
        problems.append(f"interface donors without hydrogens: {', '.join(missing)}")
    rows = [contact_row(hb, dna_map) for hb in find_hbonds(donors, acceptors, params)]
    rows.sort(key=lambda r: (r["donor"], r["acceptor"]))  # independent of atom order in the file
    if bad := [r for r in rows if r["geometry_status"] != "ok"]:
        problems.append(f"{len(bad)} bonds with undefined geometry")
    # plain sums: a NaN (unscorable) bond makes the sum unknown rather than silently smaller
    hb_base = sum((r["energy"] for r in rows if r["dna_class"] == "base"), 0.0)
    hb_backbone = sum((r["energy"] for r in rows if r["dna_class"] == "backbone"), 0.0)
    return rows, {"n_hbonds": len(rows), "hb_base": hb_base, "hb_backbone": hb_backbone,
                  "hb_total": hb_base + hb_backbone,
                  "status": "incomplete" if problems else "ok", "failure_reason": "; ".join(problems)}


# --- batch ---------------------------------------------------------------------------------------
def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def git_commit(root):
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=root, capture_output=True, text=True,
                              check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def builds_from_manifest(df):
    """One row per build_id; position/base filled for Part 1 substitutions, blank otherwise.

    Blank for natives (their manifest rows list the native base at every window position) and for Part 2
    methylation states (non-native but no substitution, so position/base are empty).
    """
    out = []
    for build_id, rows in df.groupby("build_id", sort=True):
        first = rows.iloc[0]
        native = bool(first["is_native"])
        out.append({"build_id": build_id, "pdb_id": first["pdb_id"], "chain": first["chain"],
                    "position": None if native or pd.isna(first["position"]) else int(first["position"]),
                    "base": None if native or pd.isna(first["base"]) else first["base"],
                    "meth_state": first["meth_state"], "is_native": native, "build_status": first["build_status"]})
    return out


def main(config_path, only=None, relaxed=False):
    """Score every manifest build. relaxed=True scores the per-build minimized comparison set."""
    cfg = load_config(config_path)
    sc = cfg["scoring"]
    params = sc["hbond"]
    root = Path(cfg["_root"])
    coord_dir = root / sc["relax"]["coords"] if relaxed else project_path(cfg, "mutants")
    gc = sc["geometry"]
    out_dir = root / gc["out"] / ("relaxed" if relaxed else "")
    out_dir.mkdir(parents=True, exist_ok=True)
    ranges = {(s["pdb_id"], s["chain"]): s.get("residues") for s in structures(cfg)}
    builds = builds_from_manifest(manifest_io.read(project_path(cfg, "manifest")))
    if only:
        builds = [b for b in builds if b["build_id"] in set(only)]

    scores, contacts, inputs, selections = [], [], {}, {}
    for b in builds:
        name = f"{b['pdb_id']}_{b['chain']}"
        path = coord_dir / f"{b['build_id']}.pdb"
        row = {**b, "coordinate_path": str(path.relative_to(root)), "model_id": gc["model_id"],
               "config_hash": cfg["_hash"]}
        window = json.loads((project_path(cfg, "windows") / f"{name}.json").read_text())
        dna_map = dna_map_from_window(window)
        selections[name] = {"protein_chain": b["chain"], "protein_residues": ranges.get((b["pdb_id"], b["chain"])),
                            "dna_window": [f"{c}:{n}" for c, n in dna_map]}
        try:
            if not path.exists():
                raise FileNotFoundError(f"coordinate file not found: {row['coordinate_path']}")
            inputs[row["coordinate_path"]] = sha256(path)
            rows, summary = score_model(read_pdb(path), b["chain"], dna_map, params,
                                        ranges.get((b["pdb_id"], b["chain"])))
        except Exception as e:  # every requested build gets a summary row
            rows, summary = [], {"status": "failed", "failure_reason": f"{type(e).__name__}: {e}",
                                 "n_hbonds": 0, "hb_base": np.nan, "hb_backbone": np.nan, "hb_total": np.nan}
        row.update(summary)
        scores.append(row)
        contacts += [{"build_id": b["build_id"], **r} for r in rows]
        log.info("%s: %s, %d bonds, HB total %s", b["build_id"], summary["status"], summary["n_hbonds"],
                 f"{summary['hb_total']:.3f}" if pd.notna(summary["hb_total"]) else "NA")

    scores = pd.DataFrame(scores)
    native = scores[scores["is_native"]].set_index(["pdb_id", "chain"])
    keys = list(zip(scores["pdb_id"], scores["chain"]))
    for term in ("hb_base", "hb_total"):
        ref = np.array([native[term].get(k, np.nan) for k in keys], dtype=float)
        scores[f"{term}_minus_native"] = scores[term].to_numpy(dtype=float) - ref
    scores["position"] = scores["position"].astype("Int64")
    scores["n_hbonds"] = scores["n_hbonds"].where(scores["status"] != "failed").astype("Int64")
    for col in ("methyl_contact", "methyl_clash", "methyl_score"):
        scores[col] = np.nan  # Part 2 methyl term (task 3.5) not implemented yet
    scores[SCORE_COLUMNS].to_csv(out_dir / "scores.csv", index=False, float_format="%.4f")
    pd.DataFrame(contacts, columns=CONTACT_COLUMNS).to_csv(out_dir / "contacts.csv", index=False,
                                                           float_format="%.4f")

    meta = {"date": datetime.datetime.now().isoformat(timespec="seconds"),
            "model_id": gc["model_id"], "config_hash": cfg["_hash"], "git_commit": git_commit(root),
            "energy": "E = V0[5(d0/d)^12 - 6(d0/d)^10] F(theta, phi, gamma); kcal/mol; negative is favourable",
            "parameters": params, "units": {"distance": "angstrom", "angle": "degree", "energy": "kcal/mol"},
            "scope": "target protein chain (config structures residue range) vs 8 bp window, both strands; "
                     "protein-protein and DNA-DNA bonds excluded",
            "terms": {"hb_base": "bonds to DNA base atoms", "hb_backbone": "bonds to sugar-phosphate atoms",
                      "hb_total": "hb_base + hb_backbone",
                      "*_minus_native": "build value minus the native build of the same template"},
            "coordinate_set": "per-build restrained minimization (comparison; see src/hdscore/relax.py)" if relaxed
                              else "Member 2 builds, paper protocol (template minimized once, then mutated)",
            "preparation": "Member 2 pipeline (Amber tleap hydrogens + sander minimization of the template; "
                           "substituted bases from 3DNA/Amber templates, not re-minimized)",
            "selections": selections, "input_sha256": inputs,
            "versions": {"python": sys.version.split()[0], "platform": platform.platform(),
                         **{p: metadata.version(p) for p in ("biopython", "numpy", "pandas")}}}
    (out_dir / "run_metadata.json").write_text(json.dumps(meta, indent=1, default=str) + "\n")
    log.info("wrote %d scores, %d contacts to %s", len(scores), len(contacts), out_dir)
    return scores
