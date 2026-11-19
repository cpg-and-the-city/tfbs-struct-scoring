"""Score protein-DNA hydrogen bonds with MSU ProFlex 5.1 (the current release of FIRST, used by Farrel 2016).

ProFlex reads a PDB file that already has hydrogens, applies its default stereochemical filters
(D-A <= 3.5 A, H-A <= 2.5 A, D-H-A >= 110 deg, H-A-preacceptor >= 90 deg) and writes every H-bond
with its energy to <name>_proflexdataset. We keep the bonds between the target protein chain and the
8 bp window (both strands) and sum their energies. No energy cutoff is applied to the sum; ProFlex's
-1.0 kcal/mol default only affects its rigidity analysis.

These are the main Member 3 hydrogen-bond scores. `make proflex` builds ProFlex into tools/ProFlex;
PROFLEX_HOME overrides config `scoring.proflex.home`.

make score          ->  results/member3/{scores,contacts}.csv, run_metadata.json
make score-relaxed  ->  results/member3/relaxed/... (per-build minimized comparison set)
"""
import json
import logging
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from hdprep import load_config, project_path, structures
from hdprep import manifest as manifest_io
from hdscore import chem, use_coordinate_set
from hdscore import methyl
from hdscore.score import builds_from_manifest, dna_map_from_window, read_pdb, sha256

log = logging.getLogger("hdscore.proflex")
MODEL_ID = "proflex_5.1"
SCORE_COLUMNS = ["build_id", "pdb_id", "chain", "position", "base", "meth_state", "is_native", "build_status",
                 "coordinate_path", "model_id", "config_hash", "n_hbonds", "hb_base", "hb_backbone", "hb_total",
                 "hb_base_minus_native", "hb_total_minus_native", "n_methyl_sites", "methyl_contact", "methyl_clash",
                 "methyl_score",
                 "status", "failure_reason"]
METHYL_COLUMNS = ["build_id", "dna_chain", "dna_resnum", "dna_resname", "methyl_atom", "window_position", "strand",
                  "contact", "clash", "score", "partners"]
HB_TYPES = {"Dsp2 Asp2": "sp2-sp2", "Dsp2 Asp3": "sp2-sp3", "Dsp3 Asp2": "sp3-sp2", "Dsp3 Asp3": "sp3-sp3"}


def run_proflex(pdb, work, exe, home):
    """Run ProFlex non-interactively on a copy of `pdb` in `work`; return the dataset path."""
    work = Path(work)
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    name = Path(pdb).stem
    shutil.copy(pdb, work / f"{name}.pdb")
    env = dict(os.environ, PROFLEX_HOME=str(home))
    with open(work / "proflex.log", "w") as out:
        subprocess.run([str(exe), "-nonf", "-h", f"{name}.pdb"], cwd=work, env=env, stdin=subprocess.DEVNULL,
                       stdout=out, stderr=subprocess.STDOUT, check=True)
    dataset = work / f"{name}_proflexdataset"
    if not dataset.exists():
        raise RuntimeError(f"ProFlex wrote no dataset; see {work / 'proflex.log'}")
    return dataset


def parse_dataset(path):
    """Return (atoms {serial: (chain, resnum, resname, atom)}, hbonds [dict])."""
    atoms, hbonds = {}, []
    for line in Path(path).read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            atoms[int(line[6:11])] = (line[21], int(line[22:26]), line[17:20].strip(), line[12:16].strip())
        elif line.startswith("REMARK:HB"):
            f = line.split()
            kind = " ".join(f[6:])
            if kind.startswith("HB "):
                hbonds.append({"energy": float(f[2]), "donor": int(f[3]), "hydrogen": int(f[4]),
                               "acceptor": int(f[5]), "hybridization": HB_TYPES[kind[3:]]})
    return atoms, hbonds


def interface_bonds(atoms, hbonds, chain, dna_map, protein_range=None):
    """Bonds between the target protein chain (optionally a residue range) and the DNA window."""
    rows = []
    for hb in hbonds:
        d, a = atoms[hb["donor"]], atoms[hb["acceptor"]]
        for prot, dna, side in ((d, a, "protein"), (a, d, "dna")):
            in_prot = prot[0] == chain and (not protein_range or protein_range[0] <= prot[1] <= protein_range[1])
            if in_prot and (dna[0], dna[1]) in dna_map:
                position, strand = dna_map[(dna[0], dna[1])]
                rows.append({"donor_side": side, "prot_chain": prot[0], "prot_resnum": prot[1],
                             "prot_resname": prot[2], "prot_atom": prot[3], "dna_chain": dna[0], "dna_resnum": dna[1],
                             "dna_resname": dna[2], "dna_atom": dna[3], "dna_class": chem.dna_atom_class(dna[3]),
                             "window_position": position, "strand": strand, "hydrogen": atoms[hb["hydrogen"]][3],
                             "hybridization": hb["hybridization"], "energy": hb["energy"]})
    return rows


def score_file(pdb, work, chain, dna_map, protein_range, exe, home):
    atoms, hbonds = parse_dataset(run_proflex(pdb, work, exe, home))
    rows = interface_bonds(atoms, hbonds, chain, dna_map, protein_range)
    base = sum(r["energy"] for r in rows if r["dna_class"] == "base")
    backbone = sum(r["energy"] for r in rows if r["dna_class"] == "backbone")
    return rows, {"n_hbonds": len(rows), "hb_base": base, "hb_backbone": backbone, "hb_total": base + backbone}


def tool_paths(cfg):
    home = Path(os.environ.get("PROFLEX_HOME") or Path(cfg["_root"]) / cfg["scoring"]["proflex"]["home"])
    exe = home / "first" / "bin" / "proflex"
    if not exe.exists():
        raise FileNotFoundError(f"proflex binary not found at {exe}; run `make proflex` or set PROFLEX_HOME")
    return exe, home


def main(config_path, only=None, relaxed=False, coordinate_set=None):
    cfg = use_coordinate_set(load_config(config_path), coordinate_set)
    sc = cfg["scoring"]
    root = Path(cfg["_root"])
    exe, home = tool_paths(cfg)
    coord_dir = root / sc["relax"]["coords"] if relaxed else project_path(cfg, "mutants")
    out_dir = root / sc["out"] / ("relaxed" if relaxed else "")
    work_root = root / "data" / "proflex" / ("relaxed" if relaxed else "mutants")
    out_dir.mkdir(parents=True, exist_ok=True)
    ranges = {(s["pdb_id"], s["chain"]): s.get("residues") for s in structures(cfg)}
    builds = builds_from_manifest(manifest_io.read(project_path(cfg, "manifest")))
    if only:
        builds = [b for b in builds if b["build_id"] in set(only)]

    mparams = methyl.MethylParams.from_config(cfg)
    scores, contacts, methyl_rows, inputs = [], [], [], {}
    for b in builds:
        name = f"{b['pdb_id']}_{b['chain']}"
        path = coord_dir / f"{b['build_id']}.pdb"
        dna_map = dna_map_from_window(json.loads((project_path(cfg, "windows") / f"{name}.json").read_text()))
        row = {**b, "coordinate_path": str(path.relative_to(root)), "model_id": MODEL_ID, "config_hash": cfg["_hash"]}
        try:
            inputs[row["coordinate_path"]] = sha256(path)
            rows, summary = score_file(path, work_root / b["build_id"], b["chain"], dna_map,
                                       ranges.get((b["pdb_id"], b["chain"])), exe, home)
            m_rows, m_summary = methyl.score_model(read_pdb(path), b["chain"], dna_map, mparams,
                                                   ranges.get((b["pdb_id"], b["chain"])))
            summary.update(m_summary, status="ok", failure_reason="")
            methyl_rows += [{"build_id": b["build_id"], **r} for r in m_rows]
        except Exception as e:
            rows, summary = [], {"status": "failed", "failure_reason": f"{type(e).__name__}: {e}",
                                 "n_hbonds": None, "hb_base": np.nan, "hb_backbone": np.nan, "hb_total": np.nan,
                                 "n_methyl_sites": None, "methyl_contact": np.nan, "methyl_clash": np.nan,
                                 "methyl_score": np.nan}
        row.update(summary)
        scores.append(row)
        contacts += [{"build_id": b["build_id"], **r} for r in rows]
        log.info("%s: %s, %s bonds, HB total %s", b["build_id"], summary["status"], summary["n_hbonds"],
                 summary["hb_total"])

    scores = pd.DataFrame(scores)
    native = scores[scores["is_native"]].set_index(["pdb_id", "chain"])
    keys = list(zip(scores["pdb_id"], scores["chain"]))
    for term in ("hb_base", "hb_total"):
        ref = np.array([native[term].get(k, np.nan) for k in keys], dtype=float)
        scores[f"{term}_minus_native"] = scores[term].to_numpy(dtype=float) - ref
    scores["position"] = scores["position"].astype("Int64")
    scores["n_hbonds"] = scores["n_hbonds"].astype("Int64")
    scores["n_methyl_sites"] = scores["n_methyl_sites"].astype("Int64")
    scores[SCORE_COLUMNS].to_csv(out_dir / "scores.csv", index=False, float_format="%.4f")
    pd.DataFrame(contacts).to_csv(out_dir / "contacts.csv", index=False, float_format="%.4f")
    pd.DataFrame(methyl_rows, columns=METHYL_COLUMNS).to_csv(out_dir / "methyl_contacts.csv", index=False,
                                                             float_format="%.4f")
    (out_dir / "run_metadata.json").write_text(json.dumps({
        "model_id": MODEL_ID, "tool": "MSU ProFlex 5.1 (FIRST), github.com/psa-lab/ProFlex @ 5808636",
        "energy": "FIRST: E = 8[5(2.8/d)^12 - 6(2.8/d)^10] F(theta, phi, gamma) kcal/mol, d = donor-acceptor",
        "scope": "target protein chain (config residue range) vs 8 bp window, both strands",
        "terms": {"hb_base": "bonds to DNA base atoms", "hb_backbone": "bonds to sugar-phosphate atoms",
                  "*_minus_native": "build value minus the native build of the same template",
                  "methyl_contact": "sum over 5mC methyls of smooth contacts with nonpolar protein atoms (unitless)",
                  "methyl_clash": "sum of squared overlaps of 5mC methyls with protein heavy atoms (A^2)",
                  "methyl_score": "-w_contact*methyl_contact + w_clash*methyl_clash (empirical, not kcal/mol)"},
        "methyl_parameters": cfg["scoring"]["methyl"],
        "proflex_exe": str(exe), "command": "proflex -nonf -h <build>.pdb",
        "filters": "ProFlex defaults: D-A<=3.5, H-A<=2.5 A; D-H-A>=110, H-A-preacceptor>=90 deg; no energy cutoff on sums",
        "coordinate_set": coordinate_set or ("relaxed comparison" if relaxed else "Member 2 builds (Amber, paper order)"),
        "config_hash": cfg["_hash"], "input_sha256": inputs}, indent=1) + "\n")
    log.info("wrote %d scores, %d contacts to %s", len(scores), len(contacts), out_dir)
    return scores
