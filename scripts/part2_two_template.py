"""Score the matched-span HOXB13 sensitivity analysis on 5EDN and 5EF6."""
import argparse
import copy
import json
import logging
import os
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import pandas as pd
from Bio.PDB import MMCIFIO
from hdprep import load_config, prepare
from hdprep.fetch import download
from hdprep.methylate import add_methyl, methyl_problems, remove_methyl
from hdprep.mutate import load_templates
from hdprep.pdbio import NUCLEOTIDES, get_residue, read_cif
from hdprep.variants import amber_libs
from hdmotif import baseline
from hdscore import proflex
from hdscore.relax import free_residues, read, relax_one
from hdscore.score import dna_map_from_window
from replicate_null import jitter

STATES = {"unmeth": (), "top": ("F",), "bottom": ("C",), "full": ("F", "C")}
LOG = logging.getLogger("two_template")


def prepare_template(template, raw, work, cfg, env, templates):
    crystal, _ = read_cif(raw / f"{template}.cif")
    offset = int(template == "5EDN")
    if offset:
        for chain, number in [("C", 1), ("F", 19)]:
            crystal[chain].detach_child(crystal[chain][number].id)
    writer = MMCIFIO()
    writer.set_structure(crystal)
    writer.save(str(work / "matched" / f"{template}.cif"))
    native_window = Path(cfg["_root"]) / "results/member2/windows/5EF6_A.json"
    source = json.loads(native_window.read_text())
    window = {k: source[k] for k in ["ref_strand", "comp_strand", "positions", "window_seq", "window_start", "window_end"]}
    for pos in window["positions"]:
        pos["comp_resnum"] += offset
        for side in ["ref", "comp"]:
            res = get_residue(crystal[pos[f"{side}_chain"]], pos[f"{side}_resnum"])
            pos[f"{side}_resname"] = res.resname
            if NUCLEOTIDES[res.resname] != pos[f"{side}_base"]:
                raise ValueError(f"Sequence mismatch in {template} at {pos}")
    (work / "windows" / f"{template}_A.json").write_text(json.dumps(window))
    entry = dict(pdb_id=template, chain="A", residues=[217, 276])
    qc = prepare.prepare_one(cfg, entry, templates, env, LOG, True)
    if not qc["energy_decreased"] or qc["heavy_missing_after"]:
        raise RuntimeError(qc)
    native = read(work / "prepared" / f"{template}_A.pdb")
    methyl_templates = load_templates(Path(cfg["_root"]) / cfg["x3dna"]["home"] / "config", amber_libs(cfg))
    for state, keep in STATES.items():
        model = copy.deepcopy(native)
        for chain, number in [("F", 7), ("C", 11 + offset)]:
            res = get_residue(model[chain], number)
            if chain in keep and res.resname == "DC":
                add_methyl(res, methyl_templates)
            if chain not in keep and res.resname == "5CM":
                remove_methyl(res)
            if chain in keep and methyl_problems(res):
                raise ValueError(f"Incomplete 5mC in {template} {chain}{number}")
        prepare.write_pdb(model, work / "fixed" / f"{template}_{state}.pdb")


def score_case(case, work, cfg, env):
    template, state, rep = case
    tag = f"{template}_{state}_{rep}"
    source = work / "fixed" / f"{template}_{state}.pdb"
    window = json.loads((work / "windows" / f"{template}_A.json").read_text())
    gradient = None
    if rep >= 0:
        start = jitter(source, work / "jitter" / f"{tag}.pdb", 0.05, 0, rep, tag, True)
        native = read(work / "prepared" / f"{template}_A.pdb")
        free = free_residues(native, window, "A", cfg["scoring"]["relax"]["free_radius"])
        source = work / "relaxed" / f"{tag}.pdb"
        qc = relax_one(cfg, tag, start, source, free, env, LOG, True)
        if qc["energy_final"] >= qc["energy_initial"]:
            raise RuntimeError(qc)
        gradient = qc["rms_gradient_final"]
    mapping = dna_map_from_window(window)
    bonds, hb = proflex.score_file(source, work / "proflex" / tag, "A", mapping, None, *proflex.tool_paths(cfg))
    _, contacts = baseline.score_model(read(source), "A", mapping, baseline.BaselineParams.from_config(cfg))
    if contacts["problems"]:
        raise ValueError(contacts["problems"])
    keys = dict(template=template, state=state, rep=rep)
    return dict(**keys, baseline=contacts["base_total"], **hb, gradient=gradient), [dict(**keys, **b) for b in bonds]


def main(config, raw, workers):
    cfg = load_config(config)
    root = Path(cfg["_root"])
    work = root / "data/part2_two_template"
    for folder in ["matched", "prepared", "windows", "fixed", "relaxed"]:
        (work / folder).mkdir(parents=True, exist_ok=True)
    cfg["paths"].update(raw=str(work / "matched"), prepared=str(work / "prepared"), windows=str(work / "windows"))
    amber = cfg["amber"]["home"]
    env = dict(os.environ, AMBERHOME=amber, PATH=f"{amber}/bin:{os.environ['PATH']}")
    templates = load_templates(root / cfg["x3dna"]["home"] / "config")
    raw.mkdir(parents=True, exist_ok=True)
    for template in ["5EDN", "5EF6"]:
        download(template, "cif", raw, cfg["fetch"]["url"], LOG)
        prepare_template(template, raw, work, cfg, env, templates)
    cases = [(p, s, i) for i in range(-1, 8) for p in ["5EF6", "5EDN"] for s in STATES]
    with ProcessPoolExecutor(workers) as pool:
        results = list(pool.map(partial(score_case, work=work, cfg=cfg, env=env), cases))
    out = root / "results/part2/two_template"
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([r for r, _ in results]).to_csv(out / "scores.csv", index=False)
    pd.DataFrame([b for _, bonds in results for b in bonds]).to_csv(out / "hbonds.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--raw", type=Path, default=Path("data/raw"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    main(args.config, args.raw, args.workers)
