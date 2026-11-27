"""T5: per template, keep TF chain + both DNA strands, idealize the window, add H and minimize in Amber."""
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
from Bio.PDB import PDBIO, PDBParser, Select
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Polypeptide import is_aa
from Bio.PDB.Structure import Structure

from hdprep import load_config, project_path, start_log, structures
from hdprep.mutate import idealize_window, load_templates
from hdprep.pdbio import NUCLEOTIDES, dna_residues, read_cif

# Amber residue names -> PDB names (termini, protonation/disulfide variants)
AMBER_TO_PDB = {"HIE": "HIS", "HID": "HIS", "HIP": "HIS", "CYX": "CYS", "CYM": "CYS", "LYN": "LYS",
                "ASH": "ASP", "GLH": "GLU"}
PHOSPHATE_5P = {"P", "OP1", "OP2", "OP3"}


def pdb_name(amber_name):
    name = amber_name.strip()
    if re.fullmatch(r"D[ACGT][53]", name):
        name = name[:2]
    elif len(name) == 4 and name[0] in "NC":
        name = name[1:]
    return AMBER_TO_PDB.get(name, name)


AMIDE_PAIRS = {"ASN": ("OD1", "ND2"), "GLN": ("OE1", "NE2")}


def flip_amide(residue):
    """Swap the amide O and N positions (crystal density cannot tell them apart); H atoms are added afterwards."""
    o, n = (residue[a] for a in AMIDE_PAIRS[residue.get_resname()])
    o.coord, n.coord = n.coord.copy(), o.coord.copy()


def build_input(cfg, entry, templates):
    """Return (model with protein chain + 2 strands, window dict, idealization fit rows)."""
    pdb_id, chain_id, rng = entry["pdb_id"], entry["chain"], entry["residues"]
    model, _ = read_cif(project_path(cfg, "raw") / f"{pdb_id}.cif")
    window = json.loads((project_path(cfg, "windows") / f"{pdb_id}_{chain_id}.json").read_text())
    fits = idealize_window(model, window, templates) if cfg["mutation"]["idealize_window_bases"] else []

    out = Model(0)
    protein = Chain(chain_id)
    for r in model[chain_id]:
        if is_aa(r, standard=True) and (rng is None or rng[0] <= r.id[1] <= rng[1]):
            r = r.copy()
            if r.get_resname() == "HIS":
                r.resname = cfg["hydrogens"]["histidine"]  # locked tautomer, not left to tleap's default
            if f"{r.get_resname()}{r.id[1]}" in (cfg["hydrogens"]["flip_amides"] or {}).get(f"{pdb_id}_{chain_id}", []):
                flip_amide(r)
            protein.add(r)
    out.add(protein)
    for strand in (window["ref_strand"], window["comp_strand"]):
        c = Chain(strand)
        residues = dna_residues(model[strand])
        for end in (residues[0], residues[-1]):
            if end.get_resname() == "5CM":
                raise ValueError(f"{pdb_id} {strand}:{end.id[1]} is a terminal 5CM; no terminal 5CM unit in Amber")
        for i, r in enumerate(residues):
            r = r.copy()
            if i == 0:
                for name in [a.get_id() for a in r if a.get_id() in PHOSPHATE_5P]:
                    r.detach_child(name)  # Amber 5' residues (DA5 etc.) carry no phosphate
            c.add(r)
        out.add(c)
    for a in list(out.get_atoms()):
        if a.element == "H":
            a.get_parent().detach_child(a.get_id())
    return out, window, fits


def write_pdb(model, path, select=Select()):
    s = Structure("x")
    s.add(model)
    io = PDBIO()
    io.set_structure(s)
    io.save(str(path), select)


def leap_script(cfg, name):
    a = cfg["amber"]
    root = Path(cfg["_root"])
    lines = [f"source {ff}" for ff in a["leaprc"]]
    lines += [f"loadamberparams {root / a['methyl_frcmod']}", f"loadoff {root / a['methyl_lib']}",
              'addPdbResMap { { "5CM" "MC5" } }',
              f"m = loadpdb {name}_in.pdb", "check m", "charge m",
              f"saveamberparm m {name}.prmtop {name}.inpcrd", "quit"]
    return "\n".join(lines) + "\n"


def min_input(cfg):
    m = cfg["minimization"]
    return ("Farrel 2016: steepest descent then conjugate gradient, vacuum, no restraints\n &cntrl\n"
            f"  imin=1, maxcyc={m['steepest_descent_steps'] + m['conjugate_gradient_steps']}, "
            f"ncyc={m['steepest_descent_steps']}, ntmin=1, dx0={m['steepest_descent_stepsize']},\n"
            f"  ntb=0, igb=0, cut=999.0, nsnb={m['update_interval']}, ntpr=10,\n /\n")


def run(cmd, cwd, env, log):
    log.info("$ %s", " ".join(cmd))
    out = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)
    if out.returncode != 0:
        raise RuntimeError(f"{cmd[0]} exit {out.returncode}: {(out.stdout + out.stderr)[-1500:]}")
    return out.stdout


def energies(mdout):
    """Return (first, last) total energies printed in the minimization log."""
    vals = [float(v) for v in re.findall(r"^\s+\d+\s+(-?\d+\.\d+E[+-]\d+)", mdout.read_text(), re.M)]
    return vals[0], vals[-1]


def restore_ids(amber_pdb, reference, out_path):
    """Rewrite Amber's sequential numbering with the reference model's chain IDs, residue numbers and names."""
    ref = [(c.id, r) for c in reference for r in c]
    amb = list(PDBParser(QUIET=True).get_structure("a", str(amber_pdb))[0].get_residues())
    if len(amb) != len(ref):
        raise ValueError(f"Amber has {len(amb)} residues, input had {len(ref)}")
    model = Model(0)
    for (chain_id, r_ref), r_amb in zip(ref, amb):
        if pdb_name(r_amb.get_resname()) != pdb_name(r_ref.get_resname()):
            raise ValueError(f"residue order mismatch: {r_amb.get_resname()} vs {chain_id}:{r_ref.id}")
        if chain_id not in model:
            model.add(Chain(chain_id))
        r = r_amb.copy()
        r.detach_parent()
        r.id = r_ref.id
        r.resname = pdb_name(r_ref.get_resname())
        model[chain_id].add(r)
    write_pdb(model, out_path)
    return model


def heavy(model):
    return {(a.get_parent().get_parent().id, a.get_parent().id[1], a.get_id()): a.coord
            for a in model.get_atoms() if a.element != "H"}


def qc(name, inp, out, window, fits, mdout):
    h_in, h_out = heavy(inp), heavy(out)
    common = sorted(h_in.keys() & h_out.keys())
    d = np.linalg.norm(np.array([h_in[k] - h_out[k] for k in common]), axis=1)
    win = {(p[f"{s}_chain"], p[f"{s}_resnum"]) for p in window["positions"] for s in ("ref", "comp")}
    dw = np.array([x for k, x in zip(common, d) if k[:2] in win])
    e0, e1 = energies(mdout)
    c5a = [round(float(r["C5"] - r["C5A"]), 3) for r in out.get_residues() if r.get_resname() == "5CM"]
    return {"template": name, "n_atoms": sum(1 for _ in out.get_atoms()),
            "n_hydrogens": sum(a.element == "H" for a in out.get_atoms()),
            "heavy_missing_after": sorted(map(list, h_in.keys() - h_out.keys())),
            "heavy_added_by_leap": sorted(map(list, h_out.keys() - h_in.keys())),
            "energy_initial": e0, "energy_final": e1, "energy_decreased": e1 < e0,
            "heavy_rmsd": round(float(np.sqrt((d ** 2).mean())), 3), "heavy_max_shift": round(float(d.max()), 3),
            "window_heavy_rmsd": round(float(np.sqrt((dw ** 2).mean())), 3),
            "window_max_shift": round(float(dw.max()), 3),
            "idealize_fit_rmsd_max": max((f["fit_rmsd"] for f in fits), default=None),
            "c5_c5a": c5a}


def prepare_one(cfg, entry, templates, env, log, force):
    name = f"{entry['pdb_id']}_{entry['chain']}"
    final = project_path(cfg, "prepared") / f"{name}.pdb"
    work = project_path(cfg, "prepared") / "amber" / name
    if final.exists() and (work / "qc.json").exists() and not force:
        log.info("%s: already prepared, skipping (use --force to redo)", name)
        return json.loads((work / "qc.json").read_text())
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)

    model, window, fits = build_input(cfg, entry, templates)
    write_pdb(model, work / f"{name}_in.pdb")
    (work / "leap.in").write_text(leap_script(cfg, name))
    (work / "min.in").write_text(min_input(cfg))
    log.info("%s: %d chains, %d residues, %d heavy atoms -> tleap", name, len(model),
             sum(1 for _ in model.get_residues()), sum(1 for _ in model.get_atoms()))
    leap_out = run(["tleap", "-f", "leap.in"], work, env, log)
    (work / "tleap.out").write_text(leap_out)
    if not (work / f"{name}.prmtop").exists() or "Errors = 0" not in leap_out:
        raise RuntimeError(f"{name}: tleap failed, see {work / 'tleap.out'}")
    log.info("%s: %s", name, re.search(r"Total unperturbed charge:\s+(\S+)", leap_out).group(0))
    run(["sander", "-O", "-i", "min.in", "-p", f"{name}.prmtop", "-c", f"{name}.inpcrd",
         "-r", f"{name}_min.rst7", "-o", f"{name}_min.out"], work, env, log)
    (work / f"{name}_min_amber.pdb").write_text(
        run(["ambpdb", "-p", f"{name}.prmtop", "-c", f"{name}_min.rst7"], work, env, log))

    out = restore_ids(work / f"{name}_min_amber.pdb", model, final)
    row = qc(name, model, out, window, fits, work / f"{name}_min.out")
    (work / "qc.json").write_text(json.dumps(row, indent=1))
    log.info("%s: energy %.1f -> %.1f; heavy RMSD %.3f (max %.3f); window RMSD %.3f (max %.3f); "
             "H %d; heavy atoms added by leap %d; C5-C5A %s -> %s", name, row["energy_initial"],
             row["energy_final"], row["heavy_rmsd"], row["heavy_max_shift"], row["window_heavy_rmsd"],
             row["window_max_shift"], row["n_hydrogens"], len(row["heavy_added_by_leap"]), row["c5_c5a"], final)
    return row


def main(config_path, force=False):
    cfg = load_config(config_path)
    log = start_log("prepare", cfg)
    home = cfg["amber"]["home"]
    env = dict(os.environ, AMBERHOME=home, PATH=f"{home}/bin:{os.environ['PATH']}")
    log.info("AMBERHOME %s", home)
    templates = load_templates(Path(cfg["_root"]) / cfg["x3dna"]["home"] / "config")
    rows = [prepare_one(cfg, e, templates, env, log, force) for e in structures(cfg)]
    tsv = project_path(cfg, "results") / "prepare_qc.tsv"
    keys = [k for k in rows[0] if not k.startswith("heavy_")] + ["heavy_rmsd", "heavy_max_shift"]
    keys += ["n_heavy_added_by_leap", "n_heavy_missing_after"]
    lines = ["\t".join(keys)]
    for r in rows:
        r = dict(r, n_heavy_added_by_leap=len(r["heavy_added_by_leap"]),
                 n_heavy_missing_after=len(r["heavy_missing_after"]))
        lines.append("\t".join(str(r[k]) for k in keys))
    tsv.write_text("\n".join(lines) + "\n")
    bad = [r["template"] for r in rows if not r["energy_decreased"] or r["heavy_missing_after"]]
    log.info("QC table: %s; problems: %s", tsv, bad or "none")
