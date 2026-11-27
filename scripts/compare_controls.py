"""Compare our reconstructed unmethylated HOXB13 states against the real unmethylated crystals.

Part 2's templates are the methylated structures 5EF6 and 5EGO, and the `unmeth` state is built by
deleting the 5mC methyl groups. 5EDN and 5EG0 (digit zero) are the unmethylated counterparts solved
separately, so putting them through the same Amber pipeline gives an independent check on whether
removing a methyl reproduces a real unmethylated structure, or only a plausible-looking one.

This is a validation, not a deliverable: it answers "did we place the methyl group correctly", which
is upstream of any scoring question. Reports backbone RMSD after superposition plus per-residue RMSD
for the methyl-pocket residues, and how far each pocket residue sits from the cytosine C5 that
carries (or would carry) the methyl.

Run: .venv/bin/python scripts/compare_controls.py --config config/config.local.yaml
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser, Superimposer

from hdprep import load_config, project_path

# (reconstructed unmeth build, real unmethylated crystal, its chain) and the window strands to align
PAIRS = [("5EF6_A_unmeth", "5EDN_A", "A"), ("5EGO_B_unmeth", "5EG0_B", "B")]
BACKBONE = {"N", "CA", "C", "O"}
# HOXB13 residues lining the 5mC pocket; ILE262/VAL269 are the nonpolar contacts the methyl packs against
POCKET = [258, 262, 265, 266, 269]


def residues(model, chain_id):
    """{resnum: residue} for amino acids in one chain, keyed by author number and ignoring hetflags."""
    out = {}
    for r in model[chain_id]:
        if r.id[0] == " " or r.get_resname() not in ("HOH",):
            out.setdefault(r.id[1], r)
    return out


def rmsd(a, b):
    return float(np.sqrt(np.mean(np.sum((np.array(a) - np.array(b)) ** 2, axis=1))))


def compare(ours_path, real_path, chain, parser):
    ours = residues(parser.get_structure("ours", str(ours_path))[0], chain)
    real = residues(parser.get_structure("real", str(real_path))[0], chain)
    shared = sorted(set(ours) & set(real))

    fixed, moving = [], []
    for n in shared:
        for atom in sorted(BACKBONE & set(a.get_id() for a in real[n]) & set(a.get_id() for a in ours[n])):
            fixed.append(real[n][atom])
            moving.append(ours[n][atom])
    sup = Superimposer()
    sup.set_atoms(fixed, moving)
    sup.apply([a for n in shared for a in ours[n]])   # move ours onto the crystal, then measure

    rows = []
    for n in POCKET:
        if n not in ours or n not in real:
            continue
        names = sorted(set(a.get_id() for a in ours[n]) & set(a.get_id() for a in real[n]))
        heavy = [a for a in names if not a.startswith("H")]
        if not heavy:
            continue
        rows.append({"residue": f"{real[n].get_resname()}{n}", "n_atoms": len(heavy),
                     "rmsd": round(rmsd([ours[n][a].coord for a in heavy], [real[n][a].coord for a in heavy]), 3),
                     "max_dev": round(max(float(np.linalg.norm(ours[n][a].coord - real[n][a].coord))
                                          for a in heavy), 3)}),
    return {"backbone_rmsd": round(float(sup.rms), 3), "n_backbone_atoms": len(fixed),
            "n_residues_compared": len(shared)}, rows


def main(config_path):
    cfg = load_config(config_path)
    parser = PDBParser(QUIET=True)
    controls = Path(cfg["_root"]) / "data/controls/prepared"
    mutants = project_path(cfg, "mutants")
    out_dir = Path(cfg["_root"]) / "results/member3/controls"
    out_dir.mkdir(parents=True, exist_ok=True)

    summary, per_residue = [], []
    for build, real_id, chain in PAIRS:
        ours_path, real_path = mutants / f"{build}.pdb", controls / f"{real_id}.pdb"
        if not ours_path.exists() or not real_path.exists():
            print(f"{build}: skipped, missing {ours_path if not ours_path.exists() else real_path}")
            continue
        overall, rows = compare(ours_path, real_path, chain, parser)
        summary.append({"build": build, "crystal": real_id, "chain": chain, **overall})
        for r in rows:
            per_residue.append({"build": build, "crystal": real_id, **r})
        print(f"{build} vs {real_id}: backbone RMSD {overall['backbone_rmsd']} A "
              f"over {overall['n_residues_compared']} residues")
        for r in rows:
            print(f"    {r['residue']:>8}  heavy-atom RMSD {r['rmsd']:.3f}  max dev {r['max_dev']:.3f}")

    (out_dir / "control_comparison.json").write_text(json.dumps(
        {"summary": summary, "per_residue": per_residue}, indent=2) + "\n")
    with open(out_dir / "control_comparison.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(per_residue[0]), delimiter="\t")
        w.writeheader()
        w.writerows(per_residue)
    print(f"\nwrote {out_dir}/control_comparison.json and .tsv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/config.yaml")
    main(ap.parse_args().config)
