"""Task 4.2: stand-in baseline contact score (protein side chain <-> DNA base).

Why this exists
---------------
Farrel et al. (2016) score sequences with a multibody knowledge-based potential plus explicit
hydrogen-bond and pi terms. The multibody potential was not released and the first author's
dissertation does not give enough detail to rebuild it, so this module supplies a documented
substitute that plays the same role in the combined score.

What it is, precisely
---------------------
A geometric, chemistry-weighted contact count. It is NOT knowledge-based: no parameter here is
derived from PDB statistics. Every protein side-chain heavy atom within ``r_off`` of a window
base atom contributes a tapered weight whose sign depends only on whether the two atoms are
chemically complementary. Write-ups must describe it as a contact score, not as a potential.

Deliberate choices, each of which is a deviation to record in Methods:

* **Side chains only.** Main-chain atoms are excluded, so the score responds to the residues that
  read the bases rather than to backbone geometry that is identical across substitutions.
* **Base atoms only.** Sugar-phosphate atoms are excluded via ``chem.dna_atom_class``; a
  substitution cannot change them, so including them would add a constant to every build.
* **C5A is excluded** (``EXCLUDED_DNA_ATOMS``). That is the 5-methylcytosine methyl carbon scored
  by Member 3's methyl-contact term. Counting it here too would double-count methyl packing in the
  Part 2 combined model. Settled: keep the exclusion, so methyl packing is scored once, in that term
  -- see ``docs/member3_handoff_to_members_4_5.md``.
* **Per position.** The score is decomposed over the eight window positions so ``hdmotif.matrix``
  can build a 4x8 matrix without assuming which position a substitution touched.
* **Short-range repulsion.** Without it a contact count reads a steric overlap as dense packing, so
  the 24 ``clash`` builds score *better* than the native they clash in. Measured on the real
  structures before this term was added: the baseline rated clash builds more favourable than
  native 14 times out of 24, against 7 of 24 for clean builds, and both of the artifacts Member 3
  flagged (1B8I_B_pos03_T, 1IC8_A_pos06_G) came out favourable. Overlap is penalised by
  ``w_clash`` per square angstrom, following the form of ``hdscore.methyl``. Heavy atoms only, so
  the penalty is not comparable with the hydrogen-inclusive distances in the prep audit.

Parameters live under ``scoring.baseline`` in config.yaml and must be frozen before any
comparison with JASPAR, for the same reason Member 3 froze the hydrogen-bond cutoffs.
"""
import math
from dataclasses import dataclass

from Bio.PDB import NeighborSearch

from hdscore import chem
from hdscore.score import select

MODEL_ID = "contact_standin_v0"

# 5CM C5A is Member 3's methyl-contact term (src/hdscore/methyl.py); excluded to avoid double counting.
EXCLUDED_DNA_ATOMS = {"C5A"}

POLAR, NONPOLAR = "polar", "nonpolar"


@dataclass(frozen=True)
class BaselineParams:
    """Frozen parameters of the stand-in contact score."""
    r_on: float = 3.9          # full weight to here; Farrel's 3.9 A contact definition
    r_off: float = 5.0         # weight tapers to zero here (cosine switch, as in methyl.py)
    w_complementary: float = 1.0   # donor <-> acceptor
    w_nonpolar: float = 0.4        # carbon <-> carbon
    w_like_polar: float = -0.5     # donor <-> donor or acceptor <-> acceptor (unfavourable)
    w_mixed: float = 0.0           # polar <-> nonpolar
    w_clash: float = 10.0          # per A^2 of heavy-atom overlap (same form as hdscore.methyl)
    allowed_overlap: float = 0.5   # angstrom of overlap tolerated before the penalty starts
    radii: tuple = (("C", 1.70), ("N", 1.55), ("O", 1.52), ("S", 1.80))   # Bondi

    def radius(self, element):
        return dict(self.radii).get((element or "C").upper().strip(), 1.70)

    @classmethod
    def from_config(cls, cfg):
        params = (cfg.get("scoring") or {}).get("baseline") or {}
        known = {f: params[f] for f in cls.__dataclass_fields__ if f in params}
        unknown = set(params) - set(cls.__dataclass_fields__) - {"out"}  # "out" is a path, not a parameter
        if unknown:
            raise KeyError(f"unknown scoring.baseline keys: {sorted(unknown)}")
        return cls(**known)


def switch(r, r_on, r_off):
    """Cosine taper: 1 up to r_on, 0 beyond r_off. Same form as hdscore.methyl.switch."""
    if r <= r_on:
        return 1.0
    if r >= r_off:
        return 0.0
    return 0.5 * (1.0 + math.cos(math.pi * (r - r_on) / (r_off - r_on)))


def is_hydrogen(atom):
    return atom.element in ("H", "D")


def protein_atom_type(residue, atom):
    """('polar', donor, acceptor) or ('nonpolar', False, False) for a side-chain heavy atom."""
    name = atom.get_id()
    resname = residue.get_resname()
    donor = chem.protein_donor(resname, name) is not None
    acceptor = chem.protein_acceptor(resname, name) is not None
    if donor or acceptor:
        return POLAR, donor, acceptor
    return NONPOLAR, False, False


def dna_atom_type(residue, atom):
    name = atom.get_id()
    resname = residue.get_resname()
    donor = chem.dna_donor(resname, name) is not None
    acceptor = chem.dna_acceptor(resname, name) is not None
    if donor or acceptor:
        return POLAR, donor, acceptor
    return NONPOLAR, False, False


def pair_weight(p_type, p_donor, p_acceptor, d_type, d_donor, d_acceptor, params):
    """Weight for one protein-atom / base-atom pair, before the distance taper."""
    if p_type == NONPOLAR and d_type == NONPOLAR:
        return params.w_nonpolar
    if p_type != d_type:
        return params.w_mixed
    # both polar: complementary if either direction can form a donor/acceptor pair
    if (p_donor and d_acceptor) or (p_acceptor and d_donor):
        return params.w_complementary
    return params.w_like_polar


def side_chain_atoms(residues):
    out = []
    for res in residues:
        for atom in res:
            if is_hydrogen(atom):
                continue
            if chem.protein_atom_class(atom.get_id()) != "sidechain":
                continue
            out.append(atom)
    return out


def base_atoms(residues):
    out = []
    for res in residues:
        for atom in res:
            name = atom.get_id()
            if is_hydrogen(atom) or name in EXCLUDED_DNA_ATOMS:
                continue
            if chem.dna_atom_class(name) != "base":
                continue
            out.append(atom)
    return out


def score_model(model, protein_chain, dna_map, params, protein_range=None):
    """Score one structure.

    Returns ``(rows, summary)``:

    * ``rows``  -- one record per contributing atom pair, for auditing
    * ``summary`` -- ``base_total`` plus ``base_pos01..base_pos08`` per-position contributions
    """
    protein, dna, problems = select(model, protein_chain, dna_map, protein_range)
    prot_atoms = side_chain_atoms(protein)
    rows = []
    per_position = {p: 0.0 for p in range(1, 9)}
    clash_penalty = {p: 0.0 for p in range(1, 9)}

    if prot_atoms:
        search = NeighborSearch(prot_atoms)
        for atom in base_atoms(dna):
            res = atom.get_parent()
            key = (res.get_parent().id, res.id[1])
            if key not in dna_map:
                continue
            position, strand = dna_map[key]
            d_type, d_donor, d_acceptor = dna_atom_type(res, atom)
            for p_atom in search.search(atom.coord, params.r_off):
                p_res = p_atom.get_parent()
                p_type, p_donor, p_acceptor = protein_atom_type(p_res, p_atom)
                w = pair_weight(p_type, p_donor, p_acceptor, d_type, d_donor, d_acceptor, params)
                distance = float(p_atom - atom)
                contribution = -w * switch(distance, params.r_on, params.r_off)
                overlap = max(0.0, params.radius(p_atom.element) + params.radius(atom.element)
                              - params.allowed_overlap - distance)
                penalty = params.w_clash * overlap ** 2
                if contribution == 0.0 and penalty == 0.0:
                    continue
                per_position[position] += contribution + penalty
                clash_penalty[position] += penalty
                rows.append({
                    "prot_chain": p_res.get_parent().id, "prot_resnum": p_res.id[1],
                    "prot_resname": p_res.get_resname(), "prot_atom": p_atom.get_id(), "prot_type": p_type,
                    "dna_chain": key[0], "dna_resnum": key[1], "dna_resname": res.get_resname(),
                    "dna_atom": atom.get_id(), "dna_type": d_type,
                    "window_position": position, "strand": strand,
                    "distance": round(distance, 3), "pair_weight": w,
                    "contact_energy": round(contribution, 4), "overlap": round(overlap, 3),
                    "clash_penalty": round(penalty, 4), "energy": round(contribution + penalty, 4),
                })

    summary = {"base_total": round(sum(per_position.values()), 4),
               "clash_penalty_total": round(sum(clash_penalty.values()), 4),
               "n_contact_pairs": len(rows),
               "n_overlaps": sum(1 for r in rows if r["overlap"] > 0),
               "problems": "; ".join(problems)}
    for position in range(1, 9):
        summary[f"base_pos{position:02d}"] = round(per_position[position], 4)
    return rows, summary


def out_dir(cfg, relaxed=False, coordinate_set=None):
    """Where baseline tables are written: results/member4/baseline[/<set>][/relaxed]."""
    from pathlib import Path
    base = (cfg.get("scoring") or {}).get("baseline", {}).get("out") or "results/member4/baseline"
    path = Path(cfg["_root"]) / base
    if coordinate_set:
        path = path / coordinate_set
    if relaxed:
        path = path / "relaxed"
    return path


def main(config_path, only=None, relaxed=False, coordinate_set=None):
    """Score every manifest build with the stand-in baseline and write the tables."""
    import json
    from pathlib import Path

    import pandas as pd

    from hdprep import load_config, project_path, start_log, structures
    from hdprep import manifest as manifest_io
    from hdscore import use_coordinate_set
    from hdscore.score import builds_from_manifest, dna_map_from_window, git_commit, read_pdb, sha256

    cfg = use_coordinate_set(load_config(config_path), coordinate_set)
    log = start_log("baseline", cfg)
    root = Path(cfg["_root"])
    params = BaselineParams.from_config(cfg)
    coord_dir = root / cfg["scoring"]["relax"]["coords"] if relaxed else project_path(cfg, "mutants")
    destination = out_dir(cfg, relaxed, coordinate_set)
    destination.mkdir(parents=True, exist_ok=True)
    ranges = {(s["pdb_id"], s["chain"]): s.get("residues") for s in structures(cfg)}

    builds = builds_from_manifest(manifest_io.read(project_path(cfg, "manifest")))
    if only:
        builds = [b for b in builds if b["build_id"] in set(only)]
    log.info("baseline: %d builds from %s", len(builds), coord_dir)
    log.info("parameters (frozen): %s", params)

    scores, contacts, inputs = [], [], {}
    for b in builds:
        name = f"{b['pdb_id']}_{b['chain']}"
        path = coord_dir / f"{b['build_id']}.pdb"
        row = {**b, "coordinate_path": str(path.relative_to(root)), "model_id": MODEL_ID,
               "config_hash": cfg["_hash"]}
        try:
            inputs[row["coordinate_path"]] = sha256(path)
            window = json.loads((project_path(cfg, "windows") / f"{name}.json").read_text())
            rows, summary = score_model(read_pdb(path), b["chain"], dna_map_from_window(window),
                                        params, ranges.get((b["pdb_id"], b["chain"])))
            summary.update(status="ok", failure_reason="")
            contacts += [{"build_id": b["build_id"], **r} for r in rows]
        except Exception as e:  # noqa: BLE001 - recorded per build, as in hdscore.score
            summary = {"status": "failed", "failure_reason": f"{type(e).__name__}: {e}",
                       "base_total": float("nan"), "clash_penalty_total": float("nan"),
                       "n_contact_pairs": None, "n_overlaps": None, "problems": ""}
            log.warning("%s failed: %s", b["build_id"], summary["failure_reason"])
        row.update(summary)
        scores.append(row)

    scores_df = pd.DataFrame(scores)
    scores_df.to_csv(destination / "scores.csv", index=False)
    pd.DataFrame(contacts).to_csv(destination / "contacts.csv", index=False)
    (destination / "run_metadata.json").write_text(json.dumps({
        "model_id": MODEL_ID, "config_hash": cfg["_hash"], "git_commit": git_commit(root),
        "coordinate_set": coordinate_set, "relaxed": relaxed,
        "parameters": params.__dict__, "inputs": inputs,
    }, indent=2, sort_keys=True))
    ok = int((scores_df["status"] == "ok").sum())
    log.info("wrote %s (%d/%d scored)", destination / "scores.csv", ok, len(scores_df))
    return scores_df
