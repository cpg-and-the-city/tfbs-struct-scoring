"""T6: Part 1 builds. Per chain: native (window re-idealized) + 24 single base-pair substitutions; 32 manifest rows."""
import copy
import json
from pathlib import Path

import numpy as np
from Bio.PDB import NeighborSearch, PDBIO, PDBParser
from Bio.PDB.Polypeptide import is_aa

from hdprep import load_config, manifest, project_path, start_log, structures
from hdprep.mutate import COMPLEMENT, coord_rmsd, idealize_window, load_templates, substitute_pair, template_key
from hdprep.pdbio import DNA_BACKBONE, SUGAR_H, get_residue

PROTEIN_BACKBONE = {"N", "CA", "C", "O"}
BASES = "ACGT"


def amber_libs(cfg):
    nucleic = Path(cfg["amber"]["home"]) / "dat/leap/lib/ff-nucleic-OL21.lib"
    return dict({u: nucleic for u in ("DA", "DC", "DG", "DT")}, MC5=Path(cfg["_root"]) / cfg["amber"]["methyl_lib"])


def read_pdb(path):
    return PDBParser(QUIET=True).get_structure(Path(path).stem, str(path))[0]


def write_pdb(model, path):
    io = PDBIO()
    io.set_structure(model)
    io.save(str(path))


def base_atoms(residue):
    return [a for a in residue if a.get_id() not in DNA_BACKBONE | SUGAR_H]


def closest_contacts(model, residues, cfg):
    """Closest heavy-heavy and H-involving distances from these residues' base atoms to atoms of other residues."""
    search = NeighborSearch(list(model.get_atoms()))
    best = {"heavy": (np.inf, ""), "hydrogen": (np.inf, "")}
    for r in residues:
        for a in base_atoms(r):
            for b in search.search(a.coord, 3.0):
                if b.get_parent() is r:
                    continue
                kind = "hydrogen" if "H" in (a.element, b.element) else "heavy"
                d = float(a - b)
                if d < best[kind][0]:
                    rb = b.get_parent()
                    best[kind] = (d, f"{r.get_parent().id}{r.id[1]}.{a.get_id()}-"
                                     f"{rb.get_parent().id}{rb.id[1]}.{b.get_id()}")
    q = cfg["qc"]
    clash = best["heavy"][0] < q["clash_heavy_angstrom"] or best["hydrogen"][0] < q["clash_hydrogen_angstrom"]
    return best, clash


def check_build(build, template, changed, expected_atoms):
    """Return (protein backbone RMSD, DNA backbone RMSD, problems) relative to the prepared template."""
    problems = []
    rmsd_p = coord_rmsd(template, build, lambda a: is_aa(a.get_parent(), standard=True)
                        and a.get_id() in PROTEIN_BACKBONE)
    rmsd_d = coord_rmsd(template, build, lambda a: a.get_id() in DNA_BACKBONE)
    key = lambda a: (a.get_parent().get_parent().id, a.get_parent().id[1])
    others = coord_rmsd(template, build, lambda a: key(a) not in changed)
    if max(rmsd_p, rmsd_d, others) > 1e-3:
        problems.append(f"atoms moved outside window bases (protein {rmsd_p:.4f}, DNA bb {rmsd_d:.4f}, "
                        f"other {others:.4f})")
    for (chain, resnum), names in expected_atoms.items():
        have = {a.get_id() for a in base_atoms(get_residue(build[chain], resnum))}
        if have != names:
            problems.append(f"{chain}{resnum} base atoms {sorted(have ^ names)} differ from template")
    return rmsd_p, rmsd_d, problems


def build_chain(cfg, entry, templates, log):
    name = f"{entry['pdb_id']}_{entry['chain']}"
    window = json.loads((project_path(cfg, "windows") / f"{name}.json").read_text())
    template_path = project_path(cfg, "prepared") / f"{name}.pdb"
    template = read_pdb(template_path)
    out_dir = project_path(cfg, "mutants")
    out_dir.mkdir(parents=True, exist_ok=True)
    window_res = {(p[f"{s}_chain"], p[f"{s}_resnum"]) for p in window["positions"] for s in ("ref", "comp")}

    native = copy.deepcopy(template)
    fits = idealize_window(native, window, templates)
    fit_max = max(f["fit_rmsd"] for f in fits)
    native_shift = coord_rmsd(template, native, lambda a: a.element != "H" and a.get_id() not in DNA_BACKBONE
                              and (a.get_parent().get_parent().id, a.get_parent().id[1]) in window_res)
    log.info("%s: window re-idealized; fit RMSD max %.3f; window base heavy-atom RMSD vs minimized %.3f",
             name, fit_max, native_shift)

    base_row = {"pdb_id": entry["pdb_id"], "chain": entry["chain"], "chain_convention": "auth",
                "window_start": window["window_start"], "window_end": window["window_end"], "meth_state": None,
                "template": str(template_path.relative_to(cfg["_root"])),
                "n_unresolved_contacts": n_unresolved(cfg, name, window)}
    rows, builds = [], {}

    def record(build_id, model, changed, expected, extra_note, inspect):
        try:
            rmsd_p, rmsd_d, problems = check_build(model, template, changed, expected)
            best, clash = closest_contacts(model, [get_residue(model[c], n) for c, n in inspect], cfg)
            note = (f"{extra_note}; closest heavy {best['heavy'][0]:.2f} A ({best['heavy'][1]}); "
                    f"closest H {best['hydrogen'][0]:.2f} A ({best['hydrogen'][1]})")
            status = "failed" if problems else "clash" if clash else "ok"
            if problems:
                note += "; " + "; ".join(problems)
            write_pdb(model, out_dir / f"{build_id}.pdb")
        except Exception as e:  # never skip a build silently
            rmsd_p = rmsd_d = None
            status, note = "failed", f"{extra_note}; {type(e).__name__}: {e}"
        builds[build_id] = (status, rmsd_p, rmsd_d, note)
        log.info("%s: %s %s", build_id, status, note)

    native_expected = {k: {n for n in templates[key_for(native, k)] if n != "C1'"} for k in window_res}
    record(f"{name}_native", native, window_res, native_expected,
           f"window re-idealized; fit RMSD max {fit_max:.3f}; base shift vs minimized {native_shift:.3f} A",
           window_res)

    for p in window["positions"]:
        ref = (p["ref_chain"], p["ref_resnum"])
        comp = (p["comp_chain"], p["comp_resnum"])
        for base in BASES:
            if base == p["ref_base"]:
                build_id = f"{name}_native"
            else:
                build_id = f"{name}_pos{p['position']:02d}_{base}"
                mutant = copy.deepcopy(native)
                fit = substitute_pair(get_residue(mutant[ref[0]], ref[1]), get_residue(mutant[comp[0]], comp[1]),
                                      base, templates)
                pair = f"{ref[0]}{ref[1]}{p['ref_base']}>{base}, {comp[0]}{comp[1]}{p['comp_base']}>{COMPLEMENT[base]}"
                expected = {ref: set(templates[base]) - {"C1'"}, comp: set(templates[COMPLEMENT[base]]) - {"C1'"}}
                record(build_id, mutant, window_res, expected, f"{pair}; fit RMSD {fit[0]}/{fit[1]}", [ref, comp])
            status, rmsd_p, rmsd_d, note = builds[build_id]
            rows.append(dict(base_row, build_id=build_id, position=p["position"], base=base,
                             is_native=base == p["ref_base"], build_status=status, rmsd_protein=rmsd_p,
                             rmsd_dna=rmsd_d, notes=note))
    return rows, builds


def key_for(model, key):
    return template_key(get_residue(model[key[0]], key[1]))


def n_unresolved(cfg, name, window):
    """Contacting residues with heavy atoms absent from the crystal (rebuilt by tleap)."""
    qc = json.loads((project_path(cfg, "prepared") / "amber" / name / "qc.json").read_text())
    rebuilt = {(c, n) for c, n, _ in qc["heavy_added_by_leap"]}
    contacting = {int("".join(ch for ch in r if ch.isdigit())) for r in window["contacting_residues"]}
    return sum(1 for c, n in rebuilt if n in contacting)


def main(config_path):
    cfg = load_config(config_path)
    log = start_log("mutate", cfg)
    templates = load_templates(Path(cfg["_root"]) / cfg["x3dna"]["home"] / "config", amber_libs(cfg))
    path = project_path(cfg, "manifest")
    for entry in [e for e in structures(cfg) if e["part"] == "part1"]:
        rows, builds = build_chain(cfg, entry, templates, log)
        df = manifest.upsert(path, rows)
        manifest.check_part1_counts(df, entry["pdb_id"], entry["chain"])
        counts = {s: sum(b[0] == s for b in builds.values()) for s in manifest.STATUSES}
        log.info("%s_%s: %d builds, %d manifest rows, status %s", entry["pdb_id"], entry["chain"], len(builds),
                 len(rows), counts)
    log.info("manifest: %s", path)
