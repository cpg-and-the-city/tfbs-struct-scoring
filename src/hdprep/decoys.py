"""make decoys: D12 control builds.

A 5mC whose methyl the protein does not pack against should score 0 with the frozen methyl term, while
the real CpG sites score -1.0 (Val269) and -3.9 (Ile262). No window cytosine qualifies in either HOXB13
template, so each decoy is a cytosine substituted in at a window position, built twice (without and with
the methyl) on the unmethylated background so the methyl is the only difference between the pair.

Two classes, both selected by distance alone, before any scoring:
  proximal  protein heavy atom within 5 A, but no eligible nonpolar atom within 5 A. The term could fire
            and should not: a real test of what it responds to.
  distant   nothing within the distant_angstrom cutoff. Zero by construction (contact weight is defined
            as 0 beyond r_off = 5 A); a wiring and artifact check only.
"""
import copy
import json
from pathlib import Path

from Bio.PDB import NeighborSearch
from Bio.PDB.Polypeptide import is_aa

from hdprep import load_config, manifest, project_path, start_log, structures
from hdprep.methylate import add_methyl, remove_methyl
from hdprep.mutate import coord_rmsd, load_templates, substitute_pair
from hdprep.pdbio import DNA_BACKBONE, get_residue
from hdprep.variants import amber_libs, n_unresolved, read_pdb, write_pdb

PROTEIN_BACKBONE = {"N", "CA", "C", "O", "OXT"}


def protein_atoms(model, chain, residues=None):
    return [a for r in model[chain] if is_aa(r, standard=True)
            and (not residues or residues[0] <= r.id[1] <= residues[1]) for a in r if a.element != "H"]


def distances(model, site, chain, residues, search_angstrom):
    """(nearest protein heavy atom, nearest atom the methyl term counts) from this residue's C5A."""
    from hdscore.hbond import Bonding          # Member 3's definitions; imported here to keep hdprep standalone
    from hdscore.methyl import eligible_nonpolar

    atoms = protein_atoms(model, chain, residues)
    bonding = Bonding(list(model.get_atoms()))
    near = NeighborSearch(atoms).search(site["C5A"].coord, search_angstrom)
    d_any = min((float(a - site["C5A"]) for a in near), default=float("inf"))
    d_np = min((float(a - site["C5A"]) for a in near if eligible_nonpolar(a, bonding)), default=float("inf"))
    return d_any, d_np


def unmethylated(template):
    """Copy of the prepared template with every methyl removed, plus the residues they were on."""
    model = copy.deepcopy(template)
    sites = []
    for r in [r for r in model.get_residues() if r.get_resname() == "5CM"]:
        sites.append((r.get_parent().id, r.id[1]))
        remove_methyl(r)
    return model, sites


def candidates(cfg, background, window, chain, residues, real_sites, templates):
    """Every window position/strand scored for distance with a hypothetical methyl; never uses the term."""
    d = cfg["decoys"]
    out = []
    for p in window["positions"]:
        for side in ("ref", "comp"):
            key = (p[f"{side}_chain"], p[f"{side}_resnum"])
            if key in real_sites:
                continue
            model = copy.deepcopy(background)
            ref = get_residue(model[p["ref_chain"]], p["ref_resnum"])
            comp = get_residue(model[p["comp_chain"]], p["comp_resnum"])
            site = ref if side == "ref" else comp
            ref_base = "C" if side == "ref" else "G"   # the comp strand carries the C when the ref base is G
            try:
                if ref.get_resname() != f"D{ref_base}":
                    substitute_pair(ref, comp, ref_base, templates)
                add_methyl(site, templates)
            except Exception:
                continue                                # a position that cannot take a C is simply not a candidate
            d_any, d_np = distances(model, site, chain, residues, d["search_angstrom"])
            if d_np < d["contact_angstrom"]:
                continue                                # the term would fire: not a decoy
            kind = ("proximal" if d_any < d["contact_angstrom"]
                    else "distant" if d_any >= d["distant_angstrom"] else None)
            if kind:
                out.append({"chain": key[0], "resnum": key[1], "position": p["position"], "strand": side,
                            "native_base": p[f"{side}_base"], "kind": kind, "d_any": d_any, "d_nonpolar": d_np})
    return out


def select(cands, cfg):
    """Proximal: closest to the protein first. Distant: farthest first. Distance only, no score."""
    want = cfg["decoys"]["per_template"]
    chosen = sorted([c for c in cands if c["kind"] == "proximal"], key=lambda c: c["d_any"])[:want["proximal"]]
    chosen += sorted([c for c in cands if c["kind"] == "distant"], key=lambda c: -c["d_any"])[:want["distant"]]
    return chosen


def build_template(cfg, entry, templates, log):
    name = f"{entry['pdb_id']}_{entry['chain']}"
    chain, residues = entry["chain"], entry["residues"]
    window = json.loads((project_path(cfg, "windows") / f"{name}.json").read_text())
    template_path = project_path(cfg, "prepared") / f"{name}.pdb"
    template = read_pdb(template_path)
    out_dir = project_path(cfg, "mutants")
    out_dir.mkdir(parents=True, exist_ok=True)

    background, real_sites = unmethylated(template)
    cands = candidates(cfg, background, window, chain, residues, set(real_sites), templates)
    for c in sorted(cands, key=lambda c: (c["kind"], c["d_any"])):
        log.info("%s: candidate %s%d pos%d %s %s, nearest protein %.2f A, nearest counted %.2f A", name,
                 c["chain"], c["resnum"], c["position"], c["strand"], c["kind"], c["d_any"], c["d_nonpolar"])
    chosen = select(cands, cfg)
    if not chosen:
        raise ValueError(f"{name}: no decoy positions satisfy the rule")

    base_row = {"pdb_id": entry["pdb_id"], "chain": entry["chain"], "chain_convention": "auth",
                "window_start": window["window_start"], "window_end": window["window_end"], "position": None,
                "base": None, "is_native": False,
                "template": str(template_path.relative_to(cfg["_root"])),
                "n_unresolved_contacts": n_unresolved(cfg, name, window)}
    by_position = {p["position"]: p for p in window["positions"]}
    rows = []
    for c in chosen:
        model = copy.deepcopy(background)
        p = by_position[c["position"]]
        ref = get_residue(model[p["ref_chain"]], p["ref_resnum"])
        comp = get_residue(model[p["comp_chain"]], p["comp_resnum"])
        site = ref if c["strand"] == "ref" else comp
        ref_base = "C" if c["strand"] == "ref" else "G"
        if ref.get_resname() != f"D{ref_base}":
            substitute_pair(ref, comp, ref_base, templates)
        tag = f"decoy_{c['chain']}{c['resnum']}"
        note = (f"{c['kind']} decoy at window pos{c['position']} {c['strand']} ({c['native_base']}>C); "
                f"nearest protein heavy atom {c['d_any']:.2f} A, nearest atom the term counts "
                f"{c['d_nonpolar']:.2f} A")
        for state, model_i in ((tag, model), (f"{tag}_meth", copy.deepcopy(model))):
            if state.endswith("_meth"):
                add_methyl(get_residue(model_i[c["chain"]], c["resnum"]), templates)
            build_id = f"{name}_{state}"
            rmsd_p = coord_rmsd(template, model_i, lambda a: is_aa(a.get_parent(), standard=True)
                                and a.get_id() in PROTEIN_BACKBONE)
            rmsd_d = coord_rmsd(template, model_i, lambda a: a.get_id() in DNA_BACKBONE)
            write_pdb(model_i, out_dir / f"{build_id}.pdb")
            log.info("%s: ok %s", build_id, note)
            rows.append(dict(base_row, build_id=build_id, meth_state=state, build_status="ok",
                             rmsd_protein=rmsd_p, rmsd_dna=rmsd_d, notes=note))
    return rows


def main(config_path):
    cfg = load_config(config_path)
    log = start_log("decoys", cfg)
    templates = load_templates(Path(cfg["_root"]) / cfg["x3dna"]["home"] / "config", amber_libs(cfg))
    path = project_path(cfg, "manifest")
    for entry in [e for e in structures(cfg) if e["part"].startswith("part2")]:
        df = manifest.upsert(path, build_template(cfg, entry, templates, log))
    log.info("manifest: %s (%d rows)", path, len(df))
