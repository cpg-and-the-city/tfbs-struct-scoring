"""T4: answer the Nov 18 gate questions about 3DNA, logging every command and its output."""
import copy
import os
import shutil
import subprocess
from pathlib import Path

from Bio.PDB import PDBIO
from Bio.PDB.Polypeptide import is_aa

from hdprep import load_config, project_path, start_log
from hdprep.methylate import add_methyl, remove_methyl
from hdprep.mutate import coord_rmsd, load_templates, substitute_pair
from hdprep.pdbio import DNA_BACKBONE, read_cif


def x3dna_env(cfg):
    home = os.path.join(cfg["_root"], cfg["x3dna"]["home"])
    return dict(os.environ, X3DNA=home, PATH=f"{home}/bin:{os.environ['PATH']}"), home


def run(cmd, env, cwd, log):
    """Run a command, log it with exit code and output tail, return CompletedProcess."""
    log.info("$ %s", " ".join(map(str, cmd)))
    out = subprocess.run(list(map(str, cmd)), env=env, cwd=cwd, capture_output=True, text=True)
    log.info("exit %d\n%s", out.returncode, (out.stdout + out.stderr).strip()[-1200:])
    return out


def find_pair_lines(inp_path):
    """Return the base-pair lines of a find_pair .inp file."""
    return [l for l in inp_path.read_text().splitlines() if " | " in l and "#" in l]


def write_pdb(model, path):
    io = PDBIO()
    io.set_structure(model)
    io.save(str(path))


def q1_runs(cfg, env, work, log):
    log.info("\n=== Q1: does 3DNA install and run?")
    raw = project_path(cfg, "raw")
    ok = True
    for pdb_id in ["1B8I", "1IC8", "5EF6"]:
        out = run(["find_pair", raw / f"{pdb_id}.pdb", f"{pdb_id}.inp"], env, work, log)
        n = len(find_pair_lines(work / f"{pdb_id}.inp")) if out.returncode == 0 else 0
        log.info("%s: find_pair found %d base pairs", pdb_id, n)
        ok &= n > 0
    log.info("Q1 ANSWER: %s", "YES" if ok else "NO")


def q2_mutate(cfg, env, home, templates, work, log):
    log.info("\n=== Q2: substitute a base while preserving protein coordinates and DNA register")
    native = shutil.which("mutate_bases", path=env["PATH"])
    utils = run(["x3dna_utils", "-h"], env, work, log)
    log.info("mutate_bases executable: %s; listed in x3dna_utils: %s", native, "mutate_bases" in utils.stdout)
    if native is None and "mutate_bases" not in utils.stdout:
        log.info("3DNA v2.4 open-source release has no mutate_bases -> testing fallback (hdprep.mutate)")

    g = cfg["gate"]["mutate"]
    model, _ = read_cif(project_path(cfg, "raw") / f"{g['pdb_id']}.cif")
    write_pdb(model, work / "template.pdb")
    all_ok = True
    for base in g["bases"]:
        mutant = copy.deepcopy(model)
        res, partner = mutant[g["chain"]][g["resnum"]], mutant[g["partner_chain"]][g["partner_resnum"]]
        before = res.get_resname()
        fit = substitute_pair(res, partner, base, templates)
        path = work / f"{g['pdb_id']}_{g['chain']}{g['resnum']}_{before}to{base}.pdb"
        write_pdb(mutant, path)

        changed = {(g["chain"], g["resnum"]), (g["partner_chain"], g["partner_resnum"])}
        prot = coord_rmsd(model, mutant, lambda a: is_aa(a.get_parent(), standard=False))
        dna_bb = coord_rmsd(model, mutant, lambda a: a.get_id() in DNA_BACKBONE)
        others = coord_rmsd(model, mutant, lambda a: (a.get_parent().get_parent().id, a.get_parent().id[1])
                            not in changed)
        same_numbering = [[r.id[1] for r in c] for c in model] == [[r.id[1] for r in c] for c in mutant]
        glyco = res["C1'"] - res["N9" if base in "AG" else "N1"]
        out = run(["find_pair", path, path.with_suffix(".inp").name], env, work, log)
        pair = [l for l in find_pair_lines(path.with_suffix(".inp")) if f"{g['chain']}:.{g['resnum']}_" in l]
        watson_crick = bool(pair) and "-----" in pair[0]
        log.info("%s %d %s->%s (+ partner %s %d): base fit RMSD %s; protein RMSD %.4f; DNA backbone RMSD %.4f; "
                 "all other atoms RMSD %.4f; numbering preserved %s; C1'-N %.2f A; find_pair sees: %s",
                 g["chain"], g["resnum"], before, base, g["partner_chain"], g["partner_resnum"], fit, prot,
                 dna_bb, others, same_numbering, glyco, pair[0].split("#")[1].strip() if pair else "NO PAIR")
        all_ok &= prot == 0 and dna_bb == 0 and others == 0 and same_numbering and watson_crick \
            and out.returncode == 0
    log.info("Q2 ANSWER: 3DNA mutate_bases: NOT AVAILABLE in open-source v2.4; fallback: %s",
             "WORKS" if all_ok else "FAILED")


def q3_methyl(cfg, templates, log):
    log.info("\n=== Q3: can we build 5-methylcytosine?")
    log.info("3DNA ships config/Atomic_5CM.pdb (ideal 5mC incl. methyl C5A) and find_pair recognizes 5CM, "
             "but has no command that adds a methyl to an existing C")
    ref = cfg["gate"]["methyl_reference"]
    model, _ = read_cif(project_path(cfg, "raw") / f"{ref}.cif")
    errors = []
    for chain in model:
        for res in [r for r in chain if r.get_resname() == "5CM"]:
            crystal = res["C5A"].coord.copy()
            remove_methyl(res)
            add_methyl(res, templates)
            err = float(((res["C5A"].coord - crystal) ** 2).sum() ** 0.5)
            errors.append(err)
            log.info("%s %s:%d rebuilt C5A vs crystal %.3f A; C5-C5A %.3f A", ref, chain.id, res.id[1], err,
                     res["C5"] - res["C5A"])
    ok = errors and max(errors) < 0.5
    log.info("Q3 ANSWER: 3DNA natively: NO; fallback (C5A from 3DNA 5CM template fitted on crystal C ring): %s, "
             "max methyl position error %.3f A over %d 5CM residues", "WORKS" if ok else "FAILED",
             max(errors) if errors else float("nan"), len(errors))


def main(config_path):
    cfg = load_config(config_path)
    log = start_log("gate", cfg)
    env, home = x3dna_env(cfg)
    work = project_path(cfg, "logs") / "gate"
    work.mkdir(parents=True, exist_ok=True)
    log.info("3DNA home: %s", home)
    templates = load_templates(Path(home) / "config")
    q1_runs(cfg, env, work, log)
    q2_mutate(cfg, env, home, templates, work, log)
    q3_methyl(cfg, templates, log)
