"""Comparison only: Member 2's Amber protocol applied to the FULL crystal complexes (all chains).

Matches the Chimera full-complex run (scripts/chimera_minimize.py) so the two minimizers can be compared
on the same system:
  - every protein and DNA chain kept; waters removed; crystal bases kept (no window re-idealization)
  - chains split at gaps (C-N > 2 A) so tleap does not bond across missing residues; each piece gets
    charged termini (documented artifact)
  - hydrogens from tleap (ff14SB / OL21), then the same 100 SD + 100 CG vacuum minimization as prepare.py

  AMBERHOME=... .venv/bin/python scripts/amber_full_complex.py [--config config/config.local.yaml]
  -> data/amber_full/{PDB}.pdb, data/amber_full/{PDB}/ (tleap/sander logs)
"""
import argparse
import os
import string
from pathlib import Path

import numpy as np
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model

from hdprep import load_config, project_path
from hdprep.pdbio import NUCLEOTIDES, read_cif
from hdprep.prepare import PHOSPHATE_5P, energies, leap_script, min_input, restore_ids, run, write_pdb
from hdscore import chem


def segments(residues):
    """Split a chain's residues wherever the backbone link is missing (gap in the crystal)."""
    out, cur = [], [residues[0]]
    for a, b in zip(residues, residues[1:]):
        if "C" in a and "N" in b:
            linked = np.linalg.norm(a["C"].coord - b["N"].coord) < 2.0
        elif "O3'" in a and "P" in b:
            linked = np.linalg.norm(a["O3'"].coord - b["P"].coord) < 2.0
        else:
            linked = False
        if not linked:
            out.append(cur)
            cur = []
        cur.append(b)
    out.append(cur)
    return out


def build(pdb_id, raw_dir):
    """Return (reference model with crystal chain IDs, leap model with one chain per segment, gap notes)."""
    model, _ = read_cif(Path(raw_dir) / f"{pdb_id}.cif")
    ref, leap = Model(0), Model(0)
    spare = iter(c for c in string.ascii_uppercase + string.ascii_lowercase if c not in [ch.id for ch in model])
    notes = []
    for chain in model:
        keep = [r for r in chain if r.id[0] != "W" and (chem.protein_resname(r.get_resname()) in chem.STANDARD_AA
                                                        or r.get_resname() in NUCLEOTIDES)]
        if not keep:
            continue
        ref_chain = Chain(chain.id)
        ref.add(ref_chain)
        for k, seg in enumerate(segments(keep)):
            seg_chain = Chain(chain.id if k == 0 else next(spare))
            leap.add(seg_chain)
            if k:
                notes.append(f"{chain.id}: gap before {seg[0].id[1]}")
            for i, r in enumerate(seg):
                r = r.copy()
                for a in [a for a in r if a.element == "H"]:
                    r.detach_child(a.get_id())
                if i == 0 and r.get_resname() in NUCLEOTIDES:
                    for name in [a.get_id() for a in r if a.get_id() in PHOSPHATE_5P]:
                        r.detach_child(name)  # Amber 5' nucleotides carry no phosphate
                seg_chain.add(r)
                ref_chain.add(r.copy())
    return ref, leap, notes


def main(config_path):
    cfg = load_config(config_path)
    home = os.environ.get("AMBERHOME") or cfg["amber"]["home"]
    env = dict(os.environ, AMBERHOME=home, PATH=f"{home}/bin:{os.environ['PATH']}")
    out_dir = Path(cfg["_root"]) / "data/amber_full"
    for pdb_id in ("1B8I", "1IC8"):
        work = out_dir / pdb_id
        work.mkdir(parents=True, exist_ok=True)
        ref, leap, notes = build(pdb_id, project_path(cfg, "raw"))
        write_pdb(leap, work / f"{pdb_id}_in.pdb")
        (work / "leap.in").write_text(leap_script(cfg, pdb_id))
        (work / "min.in").write_text(min_input(cfg))
        leap_out = run(["tleap", "-f", "leap.in"], work, env, _Log())
        (work / "tleap.out").write_text(leap_out)
        if not (work / f"{pdb_id}.prmtop").exists() or "Errors = 0" not in leap_out:
            raise RuntimeError(f"{pdb_id}: tleap failed, see {work / 'tleap.out'}")
        run(["sander", "-O", "-i", "min.in", "-p", f"{pdb_id}.prmtop", "-c", f"{pdb_id}.inpcrd",
             "-r", "min.rst7", "-o", "min.out"], work, env, _Log())
        (work / "min_amber.pdb").write_text(run(["ambpdb", "-p", f"{pdb_id}.prmtop", "-c", "min.rst7"], work, env, _Log()))
        restore_ids(work / "min_amber.pdb", ref, out_dir / f"{pdb_id}.pdb")
        e0, e1 = energies(work / "min.out")
        n_atoms = sum(1 for _ in leap.get_atoms())
        print(f"{pdb_id}: chains {[c.id for c in ref]}; {'; '.join(notes) or 'no gaps'}; heavy atoms {n_atoms}; "
              f"energy {e0:.1f} -> {e1:.1f}; -> {out_dir / f'{pdb_id}.pdb'}")


class _Log:
    def info(self, *a):
        pass


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config/config.yaml")
    main(p.parse_args().config)
