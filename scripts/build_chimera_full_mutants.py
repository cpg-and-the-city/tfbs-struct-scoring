"""Build the 'chimera_full' structure set: the paper's exact preparation + Member 2's substitution step.

Templates: Chimera 1.8 on the full crystal complex (all chains, waters removed, `addh hbond true`,
100 SD + 100 CG at 0.02, update interval 10; scripts/chimera_minimize.py), i.e. Farrel et al. 2016's
stated protocol. The substitutions are then made with Member 2's unchanged code (src/hdprep/variants.py:
window bases re-idealized from 3DNA templates, one base pair swapped per build, Amber-template base
hydrogens, no further minimization), so the only difference from the main Amber set is the preparation.

Run (needs 3DNA templates from `make x3dna` and AmberTools for the base-hydrogen library):
  # 1. Chimera templates (slow: ~15 min for 1B8I, ~2 h for 1IC8)
  chimera --nogui --nostatus --script "scripts/chimera_minimize.py data/raw/1B8I.pdb data/chimera_full/1B8I_minimize.pdb minimize"
  chimera --nogui --nostatus --script "scripts/chimera_minimize.py data/raw/1IC8.pdb data/chimera_full/1IC8_minimize.pdb minimize"
  # 2. substitutions (seconds)
  AMBERHOME=... .venv/bin/python scripts/build_chimera_full_mutants.py
  # 3. scores
  .venv/bin/python scripts/score_proflex.py --set chimera_full
"""
import argparse
import json
import os
import shutil
from pathlib import Path

from hdprep import load_config, manifest, project_path, start_log, structures
from hdprep.mutate import load_templates
from hdprep.pdbio import read_cif
from hdprep.variants import amber_libs, build_chain, read_pdb
from hdscore import use_coordinate_set

CHIMERA = {"1B8I_B": "data/chimera_full/1B8I_minimize.pdb", "1IC8_A": "data/chimera_full/1IC8_minimize.pdb"}


def stage_template(cfg, name, src):
    """Copy the Chimera structure to prepared/{name}.pdb and record which heavy atoms Chimera rebuilt
    (absent from the crystal), in the qc.json format variants.n_unresolved expects."""
    root = Path(cfg["_root"])
    prepared = project_path(cfg, "prepared")
    (prepared / "amber" / name).mkdir(parents=True, exist_ok=True)
    shutil.copy(root / src, prepared / f"{name}.pdb")
    crystal, _ = read_cif(project_path(cfg, "raw") / f"{name.split('_')[0]}.cif")
    have = {(a.get_parent().get_parent().id, a.get_parent().id[1], a.get_id())
            for a in crystal.get_atoms() if a.element != "H"}
    built = [[a.get_parent().get_parent().id, a.get_parent().id[1], a.get_id()]
             for a in read_pdb(prepared / f"{name}.pdb").get_atoms()
             if a.element != "H" and (a.get_parent().get_parent().id, a.get_parent().id[1], a.get_id()) not in have
             and a.get_id() != "OXT"]
    (prepared / "amber" / name / "qc.json").write_text(json.dumps({
        "template": name, "source": src, "preparation": "Chimera 1.8, full crystal complex",
        "heavy_added_by_leap": built}, indent=1))
    return len(built)


def main(config_path):
    cfg = use_coordinate_set(load_config(config_path), "chimera_full")
    cfg["amber"]["home"] = os.environ.get("AMBERHOME") or cfg["amber"]["home"]
    log = start_log("mutate_chimera_full", cfg)
    templates = load_templates(Path(cfg["_root"]) / cfg["x3dna"]["home"] / "config", amber_libs(cfg))
    path = project_path(cfg, "manifest")
    if path.exists():
        path.unlink()  # rebuilt from scratch so stale rows never survive
    for entry in [e for e in structures(cfg) if e["part"] == "part1"]:
        name = f"{entry['pdb_id']}_{entry['chain']}"
        n_built = stage_template(cfg, name, CHIMERA[name])
        log.info("%s: Chimera template staged; %d heavy atoms not in the crystal (rebuilt by Chimera)", name, n_built)
        rows, builds = build_chain(cfg, entry, templates, log)
        df = manifest.upsert(path, rows)
        manifest.check_part1_counts(df, entry["pdb_id"], entry["chain"])
        counts = {s: sum(b[0] == s for b in builds.values()) for s in manifest.STATUSES}
        log.info("%s: %d builds, status %s", name, len(builds), counts)
    log.info("manifest: %s; structures: %s", path, project_path(cfg, "mutants"))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--config", default="config/config.yaml")
    main(p.parse_args().config)
