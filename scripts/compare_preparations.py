"""Comparison only: score native structures from different preparations with ProFlex and our geometry scorer.

Writes results/member3/comparisons/preparations.csv (one row per structure x scorer) with the base and
total HB energy and the paper's key contacts, and preparation_rmsd.csv (heavy-atom RMSD of the protein
chain and window bases between preparations). Structures that are not present locally are skipped.

  .venv/bin/python scripts/compare_preparations.py
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser

from hdprep import load_config, structures
from hdscore import proflex
from hdscore.score import dna_map_from_window, score_model

# (preparation label, template, path relative to the repo root)
PREPARATIONS = [
    ("Amber, trimmed (Member 2)", "1B8I_B", "data/prepared/1B8I_B.pdb"),
    ("Amber, trimmed (Member 2)", "1IC8_A", "data/prepared/1IC8_A.pdb"),
    ("Chimera 1.8, trimmed", "1B8I_B", "data/chimera/1B8I_B.pdb"),
    ("Chimera 1.8, trimmed", "1IC8_A", "data/chimera/1IC8_A.pdb"),
    ("Crystal + Chimera H, no minimization", "1B8I_B", "data/chimera_full/1B8I_hydrogens-only.pdb"),
    ("Crystal + Chimera H, no minimization", "1IC8_A", "data/chimera_full/1IC8_hydrogens-only.pdb"),
    ("Amber, full crystal complex", "1B8I_B", "data/amber_full/1B8I.pdb"),
    ("Amber, full crystal complex", "1IC8_A", "data/amber_full/1IC8.pdb"),
    ("Chimera 1.8, full crystal complex", "1B8I_B", "data/chimera_full/1B8I_minimize.pdb"),
    ("Chimera 1.8, full crystal complex", "1IC8_A", "data/chimera_full/1IC8_minimize.pdb"),
    # faster stand-in for the full 1IC8 complex: whole chain A (87-276) + both DNA strands, no second copy
    ("Chimera 1.8, chain A + DNA (untrimmed)", "1IC8_A", "data/chimera_chainA/1IC8_AEF_minimize.pdb"),
]
# the paper's highlighted contacts, plus Asn270 (the dominant 1IC8 base contact)
KEY_CONTACTS = {"1B8I_B": [("Arg258->G20", 258, 20)],
                "1IC8_A": [("Lys273->G304", 273, 304), ("Asn270->A416", 270, 416)]}

cfg = load_config("config/config.yaml")
root = Path(cfg["_root"])
ranges = {f"{s['pdb_id']}_{s['chain']}": s.get("residues") for s in structures(cfg)}
exe, home = proflex.tool_paths(cfg)
rows = []
for label, name, rel in PREPARATIONS:
    path = root / rel
    if not path.exists():
        print(f"skip (missing): {rel}")
        continue
    chain = name.split("_")[1]
    dna_map = dna_map_from_window(json.loads((root / f"results/member2/windows/{name}.json").read_text()))
    work = root / "data/proflex/preparations" / f"{name}_{path.stem}_{abs(hash(label)) % 10**6}"
    pf_rows, pf = proflex.score_file(path, work, chain, dna_map, ranges[name], exe, home)
    model = PDBParser(QUIET=True).get_structure("x", str(path))[0]
    g_rows, g = score_model(model, chain, dna_map, cfg["scoring"]["hbond"], ranges[name])
    for scorer, bonds, summary in (("ProFlex", pf_rows, pf), ("geometry", g_rows, g)):
        row = {"preparation": label, "template": name, "scorer": scorer, "path": rel,
               "hb_base": round(summary["hb_base"], 3), "hb_backbone": round(summary["hb_backbone"], 3),
               "hb_total": round(summary["hb_total"], 3), "n_hbonds": summary["n_hbonds"]}
        for key, pnum, dnum in KEY_CONTACTS[name]:
            row[key] = round(sum(b["energy"] for b in bonds if b["prot_resnum"] == pnum and b["dna_resnum"] == dnum
                                 and b["dna_class"] == "base"), 3)
        rows.append(row)
out = root / "results/member3/comparisons/preparations.csv"
pd.DataFrame(rows).to_csv(out, index=False)
print(pd.DataFrame(rows).drop(columns="path").to_string(index=False))


# --- structural agreement: heavy-atom RMSD between preparations (same frame, no superposition) -------------
def interface_coords(path, name):
    """Heavy atoms of the target protein chain (scored residue range) and of the window base atoms."""
    chain = name.split("_")[1]
    window = json.loads((root / f"results/member2/windows/{name}.json").read_text())
    win = {(p[f"{s}_chain"], p[f"{s}_resnum"]) for p in window["positions"] for s in ("ref", "comp")}
    rng = ranges[name]
    out = {"protein": {}, "window_bases": {}}
    for a in PDBParser(QUIET=True).get_structure("x", str(path))[0].get_atoms():
        if a.element == "H":
            continue
        r = a.get_parent()
        c = r.get_parent().id
        key = (c, r.id[1], a.get_id())
        if (c, r.id[1]) in win and "'" not in a.get_id() and a.get_id() not in ("P", "OP1", "OP2"):
            out["window_bases"][key] = a.coord
        elif c == chain and r.id[0] == " " and (not rng or rng[0] <= r.id[1] <= rng[1]):
            out["protein"][key] = a.coord
    return out


rmsd_rows = []
crystal = {"1B8I_B": "data/raw/1B8I.pdb", "1IC8_A": "data/raw/1IC8.pdb"}
for name in ("1B8I_B", "1IC8_A"):
    preps = {label: root / rel for label, n, rel in PREPARATIONS if n == name and (root / rel).exists()}
    preps["Crystal (no hydrogens)"] = root / crystal[name]
    coords = {label: interface_coords(p, name) for label, p in preps.items()}
    for ref in ("Chimera 1.8, full crystal complex", "Crystal (no hydrogens)"):
        if ref not in coords:
            continue
        for label in coords:
            if label == ref:
                continue
            row = {"template": name, "preparation": label, "compared_with": ref}
            for part in ("protein", "window_bases"):
                keys = set(coords[label][part]) & set(coords[ref][part])
                d = np.array([np.linalg.norm(coords[label][part][k] - coords[ref][part][k]) for k in keys])
                row[f"rmsd_{part}"] = round(float(np.sqrt((d ** 2).mean())), 3)
            rmsd_rows.append(row)
pd.DataFrame(rmsd_rows).to_csv(root / "results/member3/comparisons/preparation_rmsd.csv", index=False)
print(pd.DataFrame(rmsd_rows).to_string(index=False))
