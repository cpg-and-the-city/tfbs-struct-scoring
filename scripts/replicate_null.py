"""Noise floor of the per-build relaxation, so a relaxed dHB can be called signal or not.

`make relax` minimizes each build once from one starting point, and `make score-relaxed` reports the
dHB between a build and its +/-methyl partner. That difference mixes two things: the methyl genuinely
reorganizing the structure, and the optimizer landing somewhere slightly different. The second is not
small a priori -- 100 SD + 100 CG steps in vacuum leaves rms_gradient_final at 0.3-0.6, so these are
not converged minima, and minimization is chaotic enough that a tiny change of start diverges.

This script measures the second part. Every replicate jitters the starting coordinates by a Gaussian of
`--jitter` angstroms (default 0.05 A, well inside the ~0.3 A coordinate uncertainty of a 3.0 A crystal,
so each replicate is a structure the data could equally well have given), re-minimizes with the same
protocol, and rescores. Two nulls come out of the same run:

  within-build   spread of hb_total over replicates of ONE build. Zero chemical difference, so this is
                 pure optimizer noise. The noise on a dHB between two independently minimized
                 structures is sd_within * sqrt(2).
  paired         dHB between replicate i of a build and replicate i of its +/-methyl partner, for pairs
                 where the methyl cannot matter (the distant decoys). Directly comparable to the
                 reported numbers, and includes any real-but-tiny effect as well as the noise.

Nothing here touches the manifest, data/mutants or results/member3: replicates are written under
`data/replicate_null/` and the table to `results/member3/replicate_null.tsv`.

  .venv/bin/python scripts/replicate_null.py --config config/config.local.yaml --replicates 8
"""
import argparse
import json
import os
import zlib
from pathlib import Path

import numpy as np
from Bio.PDB import PDBIO
import pandas as pd

from hdprep import load_config, project_path, start_log, structures
from hdprep import manifest as manifest_io
from hdmotif import baseline
from hdscore import proflex
from hdscore.relax import free_residues, read, relax_one
from hdscore.score import dna_map_from_window

# Pairs whose methyl cannot plausibly change the H-bond network (distant decoys), plus the two real
# CpG pockets, which are the headline claim and so need their own noise estimate.
NULL_PAIRS = [
    ("5EF6_A_decoy_C14", "5EF6_A_decoy_C14_meth", "distant decoy 11.15 A"),
    ("5EF6_A_decoy_F11", "5EF6_A_decoy_F11_meth", "distant decoy 8.46 A"),
    ("5EGO_B_decoy_D28", "5EGO_B_decoy_D28_meth", "distant decoy 11.13 A"),
    ("5EGO_B_decoy_E8", "5EGO_B_decoy_E8_meth", "distant decoy 9.08 A"),
    ("5EF6_A_unmeth", "5EF6_A_full", "real CpG pocket"),
    ("5EGO_B_unmeth", "5EGO_B_full", "real CpG pocket"),
]
# The proximal decoys are not nulls -- they are the cases being tested. Each showed a large single-shot
# dHB that traced to one bond crossing ProFlex's detection threshold, and threshold flips occur in ~6%
# of null draws, so one observation cannot tell a real structural consequence from a stochastic flip.
# Replicating these says which it is: recurring in 8/8 is structure, in 1-2/8 is the artifact.
PROXIMAL_PAIRS = [
    ("5EF6_A_decoy_F5", "5EF6_A_decoy_F5_meth", "proximal decoy 2.88 A"),
    ("5EF6_A_decoy_C8", "5EF6_A_decoy_C8_meth", "proximal decoy 3.84 A"),
    ("5EGO_B_decoy_D34", "5EGO_B_decoy_D34_meth", "proximal decoy 3.33 A"),
]
# Part 1 reads hb_total_minus_native, so the pair is (native, substitution) and the floor must come
# from Part 1 coordinates, not Part 2's: a whole base pair is swapped rather than one methyl added, so
# more atoms differ and the two minimizations may diverge more. These four cover the cases the
# discrimination result rests on -- the clean never-clash signal, the two collapsed clash penalties,
# and the marginal new 1IC8 signal most likely to be noise.
PART1_PAIRS = [
    ("1B8I_B_native", "1B8I_B_pos02_A", "1B8I pos2 A, never clashed, relaxed +7.375"),
    ("1B8I_B_native", "1B8I_B_pos03_T", "1B8I pos3 T, +82.4 as built, relaxed +13.897"),
    ("1IC8_A_native", "1IC8_A_pos06_G", "1IC8 pos6 G, +86.2 as built, relaxed +3.675"),
    ("1IC8_A_native", "1IC8_A_pos07_A", "1IC8 pos7 A, 0.000 as built, relaxed -1.194"),
]
PAIR_SETS = {"null": NULL_PAIRS, "proximal": PROXIMAL_PAIRS, "part1": PART1_PAIRS,
             "all": NULL_PAIRS + PROXIMAL_PAIRS + PART1_PAIRS}


def jitter(src, dst, sigma, seed, rep, build_id, matched):
    """Write src with every atom displaced by an isotropic Gaussian of width sigma.

    matched=True keys the draw on the atom's own identity (chain:resnum:name) and the replicate, NOT on
    the build. Both members of a +/-methyl pair then receive the SAME displacement on every atom they
    share, which is the real experimental design: the two builds come from one crystal, so they inherit
    one set of coordinate errors rather than two. Only the atoms unique to one member (H5 against
    C5A+H5A1-3, 1 against 4 of ~2235) get independent draws, and those are the atoms that should differ.

    matched=False keys on the build, so the two members diverge from the first step. That measures the
    optimizer's own path sensitivity, but over-counts the noise the paired measurement actually carries.
    """
    model = read(src)
    for atom in model.get_atoms():
        res = atom.get_parent()
        if matched:
            key = f"{res.get_parent().id}:{res.id[1]}:{atom.get_id()}"
        else:
            key = f"{build_id}:{res.get_parent().id}:{res.id[1]}:{atom.get_id()}"
        rng = np.random.default_rng([seed, zlib.crc32(key.encode()), rep])
        atom.set_coord(atom.coord + rng.normal(0.0, sigma, 3).astype("f"))
    io = PDBIO()
    io.set_structure(model)
    dst.parent.mkdir(parents=True, exist_ok=True)
    io.save(str(dst))
    return dst


def main(config_path, replicates, sigma, pairs, seed, matched, label="null"):
    cfg = load_config(config_path)
    log = start_log("replicate_null", cfg)
    root = Path(cfg["_root"])
    exe, home = proflex.tool_paths(cfg)
    env = dict(os.environ, AMBERHOME=(h := os.environ.get("AMBERHOME") or cfg["amber"]["home"]),
               PATH=f"{h}/bin:{os.environ['PATH']}")
    ranges = {(s["pdb_id"], s["chain"]): s.get("residues") for s in structures(cfg)}
    df = manifest_io.read(project_path(cfg, "manifest"))
    native_by_template = {}
    for row in df[df["is_native"].fillna(False)].drop_duplicates("build_id").itertuples(index=False):
        native_by_template.setdefault(f"{row.pdb_id}_{row.chain}", row.build_id)

    work_root = root / "data" / "replicate_null"
    src_dir = project_path(cfg, "mutants")
    params = baseline.BaselineParams.from_config(cfg)
    rows, free_by_template, maps = [], {}, {}
    builds = sorted({b for a, c, _ in pairs for b in (a, c)})
    mode = "matched" if matched else "independent"
    log.info("%d builds x %d replicates, jitter sigma %.3f A, mode %s", len(builds), replicates, sigma, mode)

    for build_id in builds:
        pdb_id, chain = build_id.split("_")[0], build_id.split("_")[1]
        name = f"{pdb_id}_{chain}"
        if name not in free_by_template:
            window = json.loads((project_path(cfg, "windows") / f"{name}.json").read_text())
            native = native_by_template.get(name, f"{name}_native")
            free_by_template[name] = free_residues(read(src_dir / f"{native}.pdb"), window, chain,
                                                   cfg["scoring"]["relax"]["free_radius"])
            maps[name] = dna_map_from_window(window)
        for rep in range(replicates):
            tag = f"{build_id}__r{rep:02d}"
            # crc32, not hash(): str hashing is salted per process, so hash() would make the jitter
            # irreproducible between runs -- fatal for a noise floor someone else has to reproduce.
            try:
                start = jitter(src_dir / f"{build_id}.pdb", work_root / f"start_{mode}" / f"{tag}.pdb",
                               sigma, seed, rep, build_id, matched)
                out = work_root / f"relaxed_{mode}" / f"{tag}.pdb"
                out.parent.mkdir(parents=True, exist_ok=True)
                qc = relax_one(cfg, f"{tag}_{mode}", start, out, free_by_template[name], env, log, force=False)
                _, hb = proflex.score_file(out, work_root / f"proflex_{mode}" / tag, chain, maps[name],
                                           ranges.get((pdb_id, chain)), exe, home)
                _, contact = baseline.score_model(read(out), chain, maps[name], params, ranges.get((pdb_id, chain)))
                if contact["problems"]:
                    raise ValueError(contact["problems"])
                rows.append({"build_id": build_id, "replicate": rep, "mode": mode, "status": "ok",
                             "base_total": contact["base_total"],
                             "hb_base": hb["hb_base"], "hb_total": hb["hb_total"], "n_hbonds": hb["n_hbonds"],
                             "rms_gradient_final": qc.get("rms_gradient_final"),
                             "energy_final": qc.get("energy_final")})
                log.info("%s: hb_total %.4f", tag, hb["hb_total"])
            except Exception as e:  # a replicate that fails is reported, not fatal
                rows.append({"build_id": build_id, "replicate": rep, "mode": mode, "status": f"{type(e).__name__}: {e}"})
                log.error("%s failed: %s", tag, e)

    out_dir = root / cfg["scoring"]["out"]
    out_dir.mkdir(parents=True, exist_ok=True)
    table = pd.DataFrame(rows)
    stem = f"replicate_null_{mode}" if label == "null" else f"replicate_null_{label}_{mode}"
    table.to_csv(out_dir / f"{stem}.tsv", sep="\t", index=False)
    log.info("wrote %s (%d rows, %d failed)", out_dir / f"{stem}.tsv", len(table),
             int((table["status"] != "ok").sum()))
    summarize(table[table["status"] == "ok"], pairs, log)
    return table


def summarize(ok, pairs, log):
    log.info("--- within-build noise (zero chemical difference) ---")
    for build_id, g in ok.groupby("build_id"):
        if len(g) > 1:
            log.info("%-24s n=%d  hb_total mean %+.4f  sd %.4f  range %.4f", build_id, len(g),
                     g["hb_total"].mean(), g["hb_total"].std(ddof=1), g["hb_total"].max() - g["hb_total"].min())
    log.info("--- paired dHB per replicate ---")
    for a, b, label in pairs:
        ga, gb = ok[ok.build_id == a].set_index("replicate"), ok[ok.build_id == b].set_index("replicate")
        shared = sorted(set(ga.index) & set(gb.index))
        if not shared:
            continue
        d = np.array([gb.loc[r, "hb_total"] - ga.loc[r, "hb_total"] for r in shared])
        log.info("%-24s %-22s n=%d  dHB mean %+.4f  sd %.4f  max|.| %.4f", b, label, len(d),
                 d.mean(), d.std(ddof=1) if len(d) > 1 else np.nan, np.abs(d).max())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description="Relaxation noise floor from jittered replicate minimizations")
    p.add_argument("--config", default="config/config.yaml")
    p.add_argument("--replicates", type=int, default=8)
    p.add_argument("--jitter", type=float, default=0.05, help="Gaussian sigma in angstroms")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--matched", action="store_true",
                   help="share the jitter across both members of a pair (the paired design)")
    p.add_argument("--pairs", choices=sorted(PAIR_SETS), default="null",
                   help="null: the distant decoys and the two pockets. proximal: the three cases under "
                        "test. all: both. Output goes to replicate_null_{pairs}_{mode}.tsv")
    a = p.parse_args()
    main(a.config, a.replicates, a.jitter, PAIR_SETS[a.pairs], a.seed, a.matched, a.pairs)
