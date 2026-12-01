"""make qc: geometry checks on the built structures; writes results/member2/qc/*.tsv.

contact_survival.tsv  polar side-chain/base contacts in the crystal, minimized template and re-idealized native
clash_geometry.tsv    closest heavy/H distances and overlaps for every Part 1 build (input to the shared clash cap)
hydrogens.tsv         histidine tautomers and Asn/Gln/His amide orientation at the DNA interface
"""
import json

import numpy as np
import pandas as pd
from Bio.PDB import NeighborSearch
from Bio.PDB.Polypeptide import is_aa

from hdprep import load_config, manifest, project_path, start_log, structures
from hdprep.methylate import methyl_problems
from hdprep.pdbio import DNA_BACKBONE, SUGAR_H, get_residue, read_cif
from hdprep.variants import closest_contacts, read_pdb

PROTEIN_BACKBONE = {"N", "CA", "C", "O", "OXT"}
# Base H-bond roles by atom name (N3 of T and N1 of G are donors; N3 of A/G/C and N1 of A are acceptors)
BASE_DONORS = {("A", "N6"), ("C", "N4"), ("G", "N1"), ("G", "N2"), ("T", "N3")}
BASE_ACCEPTORS = {("A", "N1"), ("A", "N3"), ("A", "N7"), ("C", "O2"), ("C", "N3"), ("G", "O6"), ("G", "N3"),
                  ("G", "N7"), ("T", "O2"), ("T", "O4")}
AMIDE = {"ASN": {"OD1": "acceptor", "ND2": "donor"}, "GLN": {"OE1": "acceptor", "NE2": "donor"},
         "HIS": {"ND1": "either", "NE2": "either"}}
BASE = {"DA": "A", "DC": "C", "DG": "G", "DT": "T", "5CM": "C"}


def window_residues(model, window):
    return [get_residue(model[p[f"{s}_chain"]], p[f"{s}_resnum"]) for p in window["positions"] for s in ("ref", "comp")]


def polar_pairs(model, chain, window, cutoff):
    """{(prot residue, prot atom, dna residue, dna atom): distance} for side-chain N/O to base N/O within cutoff."""
    side = [a for r in model[chain] if is_aa(r, standard=True) for a in r
            if a.get_id() not in PROTEIN_BACKBONE and a.element in ("N", "O")]
    search = NeighborSearch(side)
    out = {}
    for r in window_residues(model, window):
        for b in r:
            if b.get_id() in DNA_BACKBONE or b.element not in ("N", "O"):
                continue
            for a in search.search(b.coord, cutoff):
                pr = a.get_parent()
                key = (f"{pr.get_resname()}{pr.id[1]}", a.get_id(), f"{r.get_parent().id}{r.id[1]}{BASE[r.get_resname()]}",
                       b.get_id())
                out[key] = round(float(a - b), 2)
    return out


def contact_survival(cfg, name, entry, window, cutoff):
    stages = {"crystal": read_cif(project_path(cfg, "raw") / f"{entry['pdb_id']}.cif")[0],
              "minimized": read_pdb(project_path(cfg, "prepared") / f"{name}.pdb"),
              "native": read_pdb(project_path(cfg, "mutants") / f"{name}_native.pdb")}
    found = {s: polar_pairs(m, entry["chain"], window, cutoff) for s, m in stages.items()}
    key = set(cfg["qc"]["key_contacts"].get(name, []))
    rows = []
    for k in sorted(set().union(*found.values())):
        d = {s: found[s].get(k) for s in stages}
        rows.append({"template": name, "residue": k[0], "prot_atom": k[1], "base": k[2], "base_atom": k[3],
                     "key_contact": k[0] in key and k[2].endswith("G"), **{f"d_{s}": d[s] for s in stages},
                     "survives": all(v is not None for v in d.values())})
    return rows


def clash_geometry(cfg, name, window, df):
    rows = []
    q = cfg["qc"]
    pos = {p["position"]: p for p in window["positions"]}
    for bid, g in df[(df["pdb_id"] + "_" + df["chain"] == name) & df["position"].notna()].groupby("build_id"):
        model = read_pdb(project_path(cfg, "mutants") / f"{bid}.pdb")
        first = g.iloc[0]
        if first["is_native"]:
            inspect = window_residues(model, window)
        else:
            p = pos[int(first["position"])]
            inspect = [get_residue(model[p[f"{s}_chain"]], p[f"{s}_resnum"]) for s in ("ref", "comp")]
        best, clash = closest_contacts(model, inspect, cfg)
        rows.append({"build_id": bid, "build_status": first["build_status"],
                     "closest_heavy": round(best["heavy"][0], 2), "heavy_pair": best["heavy"][1],
                     "heavy_overlap": round(max(0.0, q["clash_heavy_angstrom"] - best["heavy"][0]), 2),
                     "closest_h": round(best["hydrogen"][0], 2), "h_pair": best["hydrogen"][1],
                     "h_overlap": round(max(0.0, q["clash_hydrogen_angstrom"] - best["hydrogen"][0]), 2),
                     "clash": clash})
    return rows


def methyl_completeness(cfg, name, df):
    """Every 5CM in every build of this template: methyl complete, H5 gone, no atoms sitting on each other.

    Part 1 and the `hydrogens` table read the prepared template, so nothing here used to open a Part 2 or
    decoy build. `make decoys` is the first stage that *adds* a methyl rather than deleting one, which is
    where an incomplete 5CM can appear (see hdprep.methylate.methyl_problems).
    """
    rows = []
    for bid in sorted(df[df["pdb_id"] + "_" + df["chain"] == name]["build_id"].unique()):
        path = project_path(cfg, "mutants") / f"{bid}.pdb"
        if not path.exists():
            continue
        model = read_pdb(path)
        protonated = any(a.element == "H" for a in model.get_atoms())
        for r in [r for r in model.get_residues() if r.get_resname() == "5CM"]:
            atoms = list(r)
            closest = min((float(np.linalg.norm(a.coord - b.coord)), f"{a.get_id()}-{b.get_id()}")
                          for i, a in enumerate(atoms) for b in atoms[i + 1:])
            problems = methyl_problems(r, protonated)
            rows.append({"build_id": bid, "residue": f"{r.get_parent().id}{r.id[1]}",
                         "n_atoms": len(atoms), "closest_pair": closest[1],
                         "d_closest_pair": round(closest[0], 3), "sound": not problems,
                         "problems": "; ".join(problems)})
    return rows


def hydrogens(cfg, name, entry, window, cutoff):
    """His tautomer from the H atoms present; Asn/Gln/His polar atoms near base N/O, labelled complementary or not."""
    model = read_pdb(project_path(cfg, "prepared") / f"{name}.pdb")
    bases = [b for r in window_residues(model, window) for b in r
             if b.get_id() not in DNA_BACKBONE | SUGAR_H and b.element in ("N", "O")]
    search = NeighborSearch(bases)
    rows = []
    for r in model[entry["chain"]]:
        resname = r.get_resname()
        if resname not in AMIDE:
            continue
        tautomer = {(True, False): "HID", (False, True): "HIE", (True, True): "HIP"}.get(
            ("HD1" in r, "HE2" in r), "") if resname == "HIS" else ""
        for atom, role in AMIDE[resname].items():
            if atom not in r:
                continue
            for b in search.search(r[atom].coord, cutoff):
                base = BASE[b.get_parent().get_resname()]
                b_role = ("donor" if (base, b.get_id()) in BASE_DONORS else
                          "acceptor" if (base, b.get_id()) in BASE_ACCEPTORS else "none")
                pairing = ("complementary" if {role, b_role} == {"donor", "acceptor"} or "either" in (role, b_role)
                           else "like-like (flip candidate)" if role == b_role else "n/a")
                bp = b.get_parent()
                rows.append({"template": name, "residue": f"{resname}{r.id[1]}", "tautomer": tautomer,
                             "atom": atom, "role": role, "base": f"{bp.get_parent().id}{bp.id[1]}{base}",
                             "base_atom": b.get_id(), "base_role": b_role,
                             "distance": round(float(r[atom] - b), 2), "pairing": pairing})
        if resname == "HIS" and not any(x["residue"] == f"HIS{r.id[1]}" for x in rows):
            rows.append({"template": name, "residue": f"HIS{r.id[1]}", "tautomer": tautomer})
    return rows


def main(config_path):
    cfg = load_config(config_path)
    log = start_log("qc", cfg)
    cutoff = cfg["qc"]["polar_contact_angstrom"]
    df = manifest.read(project_path(cfg, "manifest"))
    out = {"contact_survival": [], "clash_geometry": [], "hydrogens": [], "methyl_completeness": []}
    for entry in structures(cfg):
        name = f"{entry['pdb_id']}_{entry['chain']}"
        window = json.loads((project_path(cfg, "windows") / f"{name}.json").read_text())
        out["hydrogens"] += hydrogens(cfg, name, entry, window, cutoff)
        if entry["part"] == "part1":
            out["contact_survival"] += contact_survival(cfg, name, entry, window, cutoff)
            out["clash_geometry"] += clash_geometry(cfg, name, window, df)
        else:
            out["methyl_completeness"] += methyl_completeness(cfg, name, df)
    qc_dir = project_path(cfg, "results") / "qc"
    qc_dir.mkdir(parents=True, exist_ok=True)
    for stem, rows in out.items():
        pd.DataFrame(rows).to_csv(qc_dir / f"{stem}.tsv", sep="\t", index=False)
        log.info("%s: %d rows -> %s", stem, len(rows), qc_dir / f"{stem}.tsv")
    mc = out["methyl_completeness"]
    for r in [r for r in mc if not r["sound"]]:
        log.error("unsound 5CM %s %s: %s (closest pair %s %.2f A)", r["build_id"], r["residue"],
                  r["problems"], r["closest_pair"], r["d_closest_pair"])
    log.info("methyl_completeness: %d 5CM residues checked, %d unsound",
             len(mc), sum(not r["sound"] for r in mc))

    cs = pd.DataFrame(out["contact_survival"])
    for _, r in cs[cs["key_contact"]].iterrows():
        log.info("key contact %s %s %s.%s-%s: crystal %s, minimized %s, native %s", r["template"], r["residue"],
                 r["prot_atom"], r["base"], r["base_atom"], r["d_crystal"], r["d_minimized"], r["d_native"])
