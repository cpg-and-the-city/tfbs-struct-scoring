"""Does a pi term matter for these structures? Geometry only -- no score, no new scoring term.

DECISIONS.md D2 drops Farrel's pi term (weight 0.5) as "out of scope" without a recorded reason. This
survey supplies the evidence for that entry, by measuring whether any pi-type contact exists between the
target protein and the eight-base-pair window at all. Two classes:

  aromatic   Phe/Tyr/Trp/His ring stacked against a base ring (ring-ring).
  cation     Arg guanidinium or Lys ammonium over a base ring face (cation-pi).

For each candidate it reports the centroid separation, the angle between the cation/ring direction and
the base-ring normal, and the lateral offset. The angle is what separates the two geometries that matter
here: a cation sitting over the ring FACE (small angle) is a pi interaction the current two-term model
does not represent, while a cation approaching the ring EDGE (large angle) is making a hydrogen bond,
which ProFlex already scores. The thresholds below are reporting conventions for that split, not
published cutoffs -- read the printed numbers, not the labels.

Every candidate is measured in all three coordinate stages, so a contact can be attributed to the
crystal rather than to `make prepare` (which both re-idealizes the window bases with 3DNA and minimizes):

  crystal    data/raw/{pdb}.cif, as deposited
  minimized  data/prepared/{name}.pdb
  native     data/mutants/{name}_native.pdb   (Part 1 only)

  .venv/bin/python scripts/pi_survey.py --config config/config.local.yaml
"""
import argparse
import json
import pathlib

import numpy as np
import pandas as pd

from hdprep import load_config, project_path, start_log, structures
from hdprep.pdbio import read_cif
from hdscore.score import dna_map_from_window, read_pdb

# Ring atom sets. A fused purine is treated as one plane (all nine atoms are coplanar).
AROMATIC = {"PHE": {"ring": "CG CD1 CD2 CE1 CE2 CZ"}, "TYR": {"ring": "CG CD1 CD2 CE1 CE2 CZ"},
            "TRP": {"6ring": "CD2 CE2 CE3 CZ2 CZ3 CH2", "5ring": "CG CD1 NE1 CE2 CD2"},
            "HIS": {"ring": "CG ND1 CD2 CE1 NE2"}}
CATION = {"ARG": "NE CZ NH1 NH2", "LYS": "NZ"}
PURINE = "N9 C8 N7 C5 C6 N1 C2 N3 C4".split()
PYRIMIDINE = "N1 C2 N3 C4 C5 C6".split()
PURINE_RESNAMES = {"DA", "DG", "A", "G"}
# Reporting conventions for splitting face-on from edge-on; see the module docstring.
MAX_DISTANCE, FACE_DEGREES, EDGE_DEGREES = 5.5, 40.0, 60.0


def ring_plane(residue, names):
    """(centroid, unit normal) from the ring atoms present, or None if too few to define a plane."""
    pts = np.array([residue[n].coord for n in names if n in residue], float)
    if len(pts) < 3:
        return None
    centroid = pts.mean(axis=0)
    return centroid, np.linalg.svd(pts - centroid)[2][-1]


def window_bases(model, dna_map):
    """[(label, (centroid, normal))] for every window base ring present in this model."""
    out = []
    for (chain, resnum), _ in dna_map.items():
        if chain not in model:
            continue
        for res in model[chain]:
            if res.id[1] != resnum:
                continue
            names = PURINE if res.get_resname().strip() in PURINE_RESNAMES else PYRIMIDINE
            if (plane := ring_plane(res, names)):
                out.append((f"{chain}{resnum}{res.get_resname().strip()}", plane))
    return out


def geometry(probe, centroid, normal):
    """Separation, angle between the probe direction and the ring normal, and lateral offset."""
    v = probe - centroid
    d = float(np.linalg.norm(v))
    if d == 0:
        return 0.0, 0.0, 0.0
    angle = float(np.degrees(np.arccos(min(1.0, abs(float(np.dot(v / d, normal)))))))
    offset = float(np.linalg.norm(v - np.dot(v, normal) * normal))
    return d, angle, offset


def probes(residue):
    """[(label, kind, position)] for each pi-capable group on this residue."""
    resname, num = residue.get_resname().strip(), residue.id[1]
    out = []
    for tag, atoms in AROMATIC.get(resname, {}).items():
        if (plane := ring_plane(residue, atoms.split())):
            out.append((f"{resname}{num}/{tag}", "aromatic", plane[0]))
    if resname in CATION:
        names = CATION[resname].split()
        if all(a in residue for a in names):
            out.append((f"{resname}{num}/{'gdm' if resname == 'ARG' else 'NZ'}", "cation",
                        np.mean([residue[a].coord for a in names], axis=0)))
    return out


def survey_model(model, chain, dna_map, stage, name, protein_range=None):
    rows = []
    if chain not in model:
        return rows
    bases = window_bases(model, dna_map)
    for residue in model[chain]:
        if protein_range and not (protein_range[0] <= residue.id[1] <= protein_range[1]):
            continue
        for label, kind, position in probes(residue):
            for base_label, (centroid, normal) in bases:
                d, angle, offset = geometry(position, centroid, normal)
                if d > MAX_DISTANCE:
                    continue
                rows.append({"template": name, "stage": stage, "group": label, "kind": kind,
                             "base": base_label, "distance": round(d, 2), "angle_to_normal": round(angle, 1),
                             "lateral_offset": round(offset, 2),
                             "geometry": "face-on" if angle < FACE_DEGREES
                             else "edge-on" if angle > EDGE_DEGREES else "oblique"})
    return rows


def main(config_path):
    cfg = load_config(config_path)
    log = start_log("pi_survey", cfg)
    rows = []
    for entry in structures(cfg):
        name = f"{entry['pdb_id']}_{entry['chain']}"
        window = json.loads((project_path(cfg, "windows") / f"{name}.json").read_text())
        dna_map = dna_map_from_window(window)
        stages = {"crystal": read_cif(project_path(cfg, "raw") / f"{entry['pdb_id']}.cif")[0],
                  "minimized": read_pdb(project_path(cfg, "prepared") / f"{name}.pdb")}
        native = project_path(cfg, "mutants") / f"{name}_native.pdb"
        if native.exists():
            stages["native"] = read_pdb(native)
        for stage, model in stages.items():
            rows += survey_model(model, entry["chain"], dna_map, stage, name, entry.get("residues"))

    out_dir = pathlib.Path(cfg["_root"]) / cfg["scoring"]["out"]
    out_dir.mkdir(parents=True, exist_ok=True)
    table = pd.DataFrame(rows).sort_values(["template", "kind", "group", "base", "stage"])
    table.to_csv(out_dir / "pi_survey.tsv", sep="\t", index=False)
    log.info("pi_survey: %d rows -> %s", len(table), out_dir / "pi_survey.tsv")

    face = table[table["geometry"] == "face-on"]
    log.info("face-on candidates: %d of %d (%d aromatic, %d cation)", len(face), len(table),
             int((face["kind"] == "aromatic").sum()), int((face["kind"] == "cation").sum()))
    for (tmpl, group, base), g in face.groupby(["template", "group", "base"]):
        per_stage = ", ".join(f"{r['stage']} {r['distance']:.2f} A/{r['angle_to_normal']:.0f} deg"
                              for _, r in g.iterrows())
        log.info("  %s %s - %s: %s", tmpl, group, base, per_stage)
    if face.empty:
        log.info("  none: no pi-type face-on contact to the window in any stage")
    return table


if __name__ == "__main__":
    p = argparse.ArgumentParser(description="Geometry survey of pi-type protein-DNA contacts at the window")
    p.add_argument("--config", default="config/config.yaml")
    main(p.parse_args().config)
