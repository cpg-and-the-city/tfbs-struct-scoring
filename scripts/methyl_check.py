"""Task 3.5 check: methyl-contact term on the HOXB13 natives (5EF6, 5EGO; both cytosines methylated).

For each template it scores:
  - both methyls (as crystallized), and each single methyl alone: a stand-in for the four methylation
    states until Member 2's state structures exist (removing a methyl = scoring that site as cytosine;
    nothing else in the structure moves, so this is NOT a replacement for properly built states)
  - controls on the real structure: every methyl moved 10 A directly away from the protein (should give ~0), and
    each methyl pushed 0.8 A toward its nearest protein carbon (should become unfavourable)

  .venv/bin/python scripts/methyl_check.py   -> results/member3/comparisons/methyl_check.csv
"""
import copy
import json
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import NeighborSearch, PDBParser

from hdprep import load_config, structures
from hdscore.methyl import MethylParams, score_model
from hdscore.score import dna_map_from_window

cfg = load_config("config/config.yaml")
root = Path(cfg["_root"])
params = MethylParams.from_config(cfg)
ranges = {f"{s['pdb_id']}_{s['chain']}": s.get("residues") for s in structures(cfg)}
rows = []


def record(name, variant, model, chain, dna_map):
    sites, s = score_model(model, chain, dna_map, params, ranges[name])
    by_strand = {r["strand"]: r for r in sites}
    rows.append({"template": name, "variant": variant, "methyl_contact": round(s["methyl_contact"], 3),
                 "methyl_clash": round(s["methyl_clash"], 3), "methyl_score": round(s["methyl_score"], 3),
                 **{f"{k}_score": round(by_strand[k]["score"], 3) if k in by_strand else None for k in ("ref", "comp")},
                 **{f"{k}_partners": by_strand[k]["partners"] if k in by_strand else "" for k in ("ref", "comp")}})


def demethylate(model, strand_keys):
    m = copy.deepcopy(model)
    for chain, resnum in strand_keys:
        r = [x for x in m[chain] if x.id[1] == resnum][0]
        r.resname = "DC"  # scored as unmethylated; the methyl atoms are ignored
    return m


for name in ("5EF6_A", "5EGO_B"):
    path = root / f"data/prepared/{name}.pdb"
    if not path.exists():
        print("skip (missing):", path)
        continue
    chain = name.split("_")[1]
    dna_map = dna_map_from_window(json.loads((root / f"results/member2/windows/{name}.json").read_text()))
    model = PDBParser(QUIET=True).get_structure("x", str(path))[0]
    sites = {s: k for k, (p, s) in dna_map.items() for r in model[k[0]] if r.id[1] == k[1] and r.get_resname() == "5CM"}
    record(name, "both methylated (crystal)", model, chain, dna_map)
    for strand, key in sites.items():
        other = [k for s, k in sites.items() if s != strand]
        record(name, f"{strand} strand methyl only", demethylate(model, other), chain, dna_map)
    record(name, "unmethylated", demethylate(model, list(sites.values())), chain, dna_map)

    # control 1: move every methyl 10 A directly away from the protein's centre
    remote = copy.deepcopy(model)
    centre = np.mean([a.coord for a in remote[chain].get_atoms()], axis=0)
    for r in remote.get_residues():
        if r.get_resname() == "5CM":
            u = r["C5A"].coord - centre
            r["C5A"].set_coord(r["C5A"].coord + 10 * u / np.linalg.norm(u))
            far = [a for a in remote[chain].get_atoms() if np.linalg.norm(a.coord - r["C5A"].coord) < 6]
            assert not far, "remote control did not clear the protein"
    record(name, "control: methyls moved 10 A from protein", remote, chain, dna_map)

    # control 2: push each methyl 0.8 A toward its nearest protein carbon
    crowded = copy.deepcopy(model)
    carbons = [a for a in crowded[chain].get_atoms() if a.element == "C"]
    ns = NeighborSearch(carbons)
    for r in crowded.get_residues():
        if r.get_resname() == "5CM":
            c = r["C5A"]
            nearest = min(ns.search(c.coord, 6.0), key=lambda a: np.linalg.norm(a.coord - c.coord))
            u = nearest.coord - c.coord
            c.set_coord(c.coord + 0.8 * u / np.linalg.norm(u))
    record(name, "control: methyls pushed 0.8 A into protein", crowded, chain, dna_map)

out = root / "results/member3/comparisons/methyl_check.csv"
df = pd.DataFrame(rows)
df.to_csv(out, index=False)
pd.set_option("display.width", 250, "display.max_colwidth", 70)
print(df.drop(columns=["ref_partners", "comp_partners"]).to_string(index=False))
print()
print(df[df.variant == "both methylated (crystal)"][["template", "ref_partners", "comp_partners"]].to_string(index=False))
