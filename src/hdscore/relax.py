"""Comparison run: re-minimize every build (native and substitutions) after substitution.

The main reproduction follows Farrel et al. 2016: minimize the native once, then mutate, then score
(Member 2's data/mutants). This module is a documented deviation used only as a sensitivity check.
Each build is put through the same tleap setup and the same 100 SD + 100 CG sander minimization as
the template (config `minimization`), with one difference: heavy atoms outside a fixed "free region"
are harmonically restrained, so changes come from the substitution, not from global drift.

Free region (identical for every build of a template, native included):
  - all atoms of the 8 bp window, both strands
  - protein residues with a heavy atom within `free_radius` of a window base heavy atom in the native
  - every hydrogen

make relax  ->  data/relaxed/{build_id}.pdb, results/member3/relaxed/relax_qc.tsv
"""
import json
import os
import re
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import NeighborSearch, PDBParser

from hdprep import load_config, project_path, start_log
from hdprep import manifest as manifest_io
from hdprep.prepare import energies, leap_script, restore_ids, run
from hdprep.variants import closest_contacts
from hdprep.pdbio import DNA_BACKBONE
from hdscore.score import sha256


def read(path):
    return PDBParser(QUIET=True).get_structure(Path(path).stem, str(path))[0]


def free_residues(native, window, chain, radius):
    """(chain, resnum) keys of the free region, computed once per template from its native."""
    win = {(p[f"{s}_chain"], p[f"{s}_resnum"]) for p in window["positions"] for s in ("ref", "comp")}
    base = [a for c, n in win for r in native[c] if r.id[1] == n for a in r
            if a.element != "H" and a.get_id() not in DNA_BACKBONE]
    ns = NeighborSearch([a for a in native[chain].get_atoms() if a.element != "H"])
    near = {(chain, a.get_parent().id[1]) for b in base for a in ns.search(b.coord, radius)}
    return win | near


def amber_mask(model, free):
    """Amber mask of restrained atoms: heavy atoms of residues outside the free region.
    Amber numbers residues 1..N in file order, which is the order of `model`."""
    order = [(c.id, r.id[1]) for c in model for r in c]
    free_idx = [str(i + 1) for i, k in enumerate(order) if k in free]
    return f"!(:{','.join(free_idx)}) & !@H="


def min_input(cfg, mask):
    m, r = cfg["minimization"], cfg["scoring"]["relax"]
    return ("Member 3 comparison: per-build minimization, restrained outside the free region\n &cntrl\n"
            f"  imin=1, maxcyc={m['steepest_descent_steps'] + m['conjugate_gradient_steps']}, "
            f"ncyc={m['steepest_descent_steps']}, ntmin=1, dx0={m['steepest_descent_stepsize']},\n"
            f"  ntb=0, igb=0, cut=999.0, nsnb={m['update_interval']}, ntpr=10,\n"
            f"  ntr=1, restraint_wt={r['restraint_weight']}, restraintmask='{mask}',\n /\n")


def final_gradient(mdout):
    """RMS gradient of the last printed step (sander's GMAX/RMS columns)."""
    rows = re.findall(r"^\s+\d+\s+-?\d+\.\d+E[+-]\d+\s+(\d+\.\d+E[+-]\d+)", Path(mdout).read_text(), re.M)
    return float(rows[-1]) if rows else np.nan


def max_shift(before, after, keys=None):
    a = {(x.get_parent().get_parent().id, x.get_parent().id[1], x.get_id()): x.coord for x in before.get_atoms()
         if x.element != "H"}
    d = [float(np.linalg.norm(x.coord - a[k])) for x in after.get_atoms()
         if x.element != "H" and (k := (x.get_parent().get_parent().id, x.get_parent().id[1], x.get_id())) in a
         and (keys is None or k[:2] in keys)]
    return max(d) if d else np.nan


class StaleRelaxation(RuntimeError):
    """A minimized structure on disk was produced by different settings or a different input."""


def cache_state(cfg, src):
    """What a cached minimization must match to be reusable: the config and the input coordinates."""
    return {"config_hash": cfg["_hash"], "src_sha256": sha256(src)}


def relax_one(cfg, build_id, src, out, free, env, log, force):
    work = out.parent / "amber" / build_id
    want = cache_state(cfg, src)
    if out.exists() and (work / "qc.json").exists() and not force:
        have = json.loads((work / "qc.json").read_text())
        # A cache keyed only on "the output exists" silently keeps a structure minimized under an
        # earlier protocol -- which is how the Part 1 relaxed set came to predate its own config.
        # Refuse rather than regenerate, so no committed number changes without being asked.
        bad = [k for k, v in want.items() if have.get(k) != v]
        if bad:
            raise StaleRelaxation(
                f"{build_id}: {out} was minimized with a different {' and '.join(bad)} "
                f"({ {k: have.get(k) for k in bad} } on disk, { {k: want[k] for k in bad} } now). "
                f"Re-run with --force to re-minimize it, which will change its scores.")
        return have
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    model = read(src)
    shutil.copy(src, work / f"{build_id}_in.pdb")
    (work / "leap.in").write_text(leap_script(cfg, build_id))
    (work / "min.in").write_text(min_input(cfg, amber_mask(model, free)))
    leap_out = run(["tleap", "-f", "leap.in"], work, env, log)
    (work / "tleap.out").write_text(leap_out)
    if not (work / f"{build_id}.prmtop").exists() or "Errors = 0" not in leap_out:
        raise RuntimeError(f"{build_id}: tleap failed, see {work / 'tleap.out'}")
    added = re.findall(r"Added missing heavy atom: \.R<(\S+) (\d+)>\.A<(\S+)", leap_out)
    run(["sander", "-O", "-i", "min.in", "-p", f"{build_id}.prmtop", "-c", f"{build_id}.inpcrd",
         "-ref", f"{build_id}.inpcrd", "-r", "min.rst7", "-o", "min.out"], work, env, log)
    (work / "min_amber.pdb").write_text(run(["ambpdb", "-p", f"{build_id}.prmtop", "-c", "min.rst7"], work, env, log))
    relaxed = restore_ids(work / "min_amber.pdb", model, out)
    e0, e1 = energies(work / "min.out")
    row = {"build_id": build_id, **want,
           "energy_initial": e0, "energy_final": e1, "rms_gradient_final": final_gradient(work / "min.out"),
           "n_heavy_added_by_leap": len(added), "max_shift_free": round(max_shift(model, relaxed, free), 3),
           "max_shift_restrained": round(max_shift(model, relaxed, {(c.id, r.id[1]) for c in model for r in c} - free), 3)}
    (work / "qc.json").write_text(json.dumps(row, indent=1))
    return row


def main(config_path, only=None, force=False):
    cfg = load_config(config_path)
    log = start_log("relax", cfg)
    rc = cfg["scoring"]["relax"]
    home = os.environ.get("AMBERHOME") or cfg["amber"]["home"]
    env = dict(os.environ, AMBERHOME=home, PATH=f"{home}/bin:{os.environ['PATH']}")
    log.info("AMBERHOME %s", home)
    root = Path(cfg["_root"])
    src_dir, out_dir = project_path(cfg, "mutants"), root / rc["coords"]
    qc_dir = root / rc["out"]
    out_dir.mkdir(parents=True, exist_ok=True)
    qc_dir.mkdir(parents=True, exist_ok=True)

    df = manifest_io.read(project_path(cfg, "manifest"))
    builds = df.drop_duplicates("build_id")[["build_id", "pdb_id", "chain"]].sort_values("build_id")
    if only:
        builds = builds[builds["build_id"].isin(only)]
    # The free region is defined on the template's native build. Part 1 names it {name}_native; Part 2's
    # native is the fully methylated state ({name}_full), so take the name from the manifest's is_native flag.
    native_by_template = {}
    for row in df[df["is_native"].fillna(False)].drop_duplicates("build_id").itertuples(index=False):
        native_by_template.setdefault(f"{row.pdb_id}_{row.chain}", row.build_id)

    rows, free_by_template = [], {}
    for b in builds.itertuples(index=False):
        name = f"{b.pdb_id}_{b.chain}"
        if name not in free_by_template:
            window = json.loads((project_path(cfg, "windows") / f"{name}.json").read_text())
            native = native_by_template.get(name, f"{name}_native")
            free_by_template[name] = free_residues(read(src_dir / f"{native}.pdb"), window, b.chain,
                                                   rc["free_radius"])
            log.info("%s: free region %d residues: %s", name, len(free_by_template[name]),
                     sorted(free_by_template[name]))
        out = out_dir / f"{b.build_id}.pdb"
        try:
            row = relax_one(cfg, b.build_id, src_dir / f"{b.build_id}.pdb", out, free_by_template[name],
                            env, log, force)
            pos = df[df["build_id"] == b.build_id].iloc[0]
            model = read(out)
            window = json.loads((project_path(cfg, "windows") / f"{name}.json").read_text())
            # Part 2 rows carry no position (the methyl state, not one substituted pair), so inspect the
            # whole window as for a native; only a Part 1 substitution narrows it to its own base pair.
            if pos["is_native"] or pd.isna(pos["position"]):
                inspect = [(p[f"{s}_chain"], p[f"{s}_resnum"]) for p in window["positions"] for s in ("ref", "comp")]
            else:
                p = window["positions"][int(pos["position"]) - 1]
                inspect = [(p["ref_chain"], p["ref_resnum"]), (p["comp_chain"], p["comp_resnum"])]
            best, clash = closest_contacts(model, [r for c, n in inspect for r in model[c] if r.id[1] == n], cfg)
            row.update(status="clash" if clash else "ok",
                       closest_heavy=f"{best['heavy'][0]:.2f} ({best['heavy'][1]})",
                       closest_h=f"{best['hydrogen'][0]:.2f} ({best['hydrogen'][1]})")
        except Exception as e:  # never skip a build silently
            row = {"build_id": b.build_id, "status": "failed", "error": f"{type(e).__name__}: {e}"}
        log.info("%s: %s", b.build_id, row)
        rows.append(row)
    # Merge, never overwrite: `make relax --builds ...` used to replace the whole table with just the
    # builds of that run, which is how QC for the 50 Part 1 builds was lost to a 14-build decoy run.
    fresh = pd.DataFrame(rows)
    qc_path = qc_dir / "relax_qc.tsv"
    if qc_path.exists():
        kept = pd.read_csv(qc_path, sep="\t")
        kept = kept[~kept["build_id"].isin(fresh["build_id"])]
        if len(kept):
            log.info("keeping relax_qc.tsv rows for %d build(s) not in this run", len(kept))
        fresh = pd.concat([kept, fresh], ignore_index=True)
    fresh.sort_values("build_id").to_csv(qc_path, sep="\t", index=False)
    (qc_dir / "free_regions.json").write_text(json.dumps(
        {k: sorted(f"{c}:{n}" for c, n in v) for k, v in free_by_template.items()}, indent=1) + "\n")
    log.info("wrote %s", qc_dir / "relax_qc.tsv")
