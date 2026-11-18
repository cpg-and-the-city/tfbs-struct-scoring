"""T3: find protein side-chain / DNA base contacts and define the 8 bp window."""
import json
from collections import Counter

import pandas as pd
from Bio.PDB import NeighborSearch
from Bio.PDB.Polypeptide import is_aa

from hdprep import load_config, project_path, start_log, structures
from hdprep.pdbio import DNA_BACKBONE, NUCLEOTIDES, check_protein_chain, dna_chains, dna_residues, read_cif

PROTEIN_BACKBONE = {"N", "CA", "C", "O", "OXT"}
PURINES = {"A", "G"}


def is_hydrogen(atom):
    return atom.element in ("H", "D")


def side_chain_atoms(chain, residues=None):
    """Return heavy side-chain atoms of amino-acid residues, optionally within an author residue range."""
    atoms = []
    for res in chain:
        if not is_aa(res, standard=False):
            continue
        if residues and not residues[0] <= res.id[1] <= residues[1]:
            continue
        atoms += [a for a in res if a.get_id() not in PROTEIN_BACKBONE and not is_hydrogen(a)]
    return atoms


def base_atoms(residues):
    """Return heavy base atoms of nucleotide residues."""
    return [a for r in residues for a in r if a.get_id() not in DNA_BACKBONE and not is_hydrogen(a)]


def find_contacts(protein_atoms, dna_atoms, cutoff):
    """Return one record per protein/base atom pair closer than cutoff (Farrel's 3.9 A contact definition)."""
    search = NeighborSearch(dna_atoms)
    records = []
    for p in protein_atoms:
        for d in search.search(p.coord, cutoff):
            pres, dres = p.get_parent(), d.get_parent()
            records.append({
                "dna_chain": dres.get_parent().id, "dna_resnum": dres.id[1], "dna_resname": dres.get_resname(),
                "dna_atom": d.get_id(), "prot_chain": pres.get_parent().id, "prot_resnum": pres.id[1],
                "prot_resname": pres.get_resname(), "prot_atom": p.get_id(),
                "distance": round(float(p - d), 2),
            })
    return sorted(records, key=lambda r: (r["dna_chain"], r["dna_resnum"], r["prot_resnum"], r["prot_atom"]))


def pair_strands(strand1, strand2, cutoff):
    """Return {index in strand1: index in strand2} for base pairs, using purine N1 - pyrimidine N3 distance."""
    pairs = {}
    for i, r1 in enumerate(strand1):
        best = None
        for j, r2 in enumerate(strand2):
            b1, b2 = NUCLEOTIDES[r1.get_resname()], NUCLEOTIDES[r2.get_resname()]
            if (b1 in PURINES) == (b2 in PURINES):
                continue
            a1, a2 = ("N1", "N3") if b1 in PURINES else ("N3", "N1")
            if a1 not in r1 or a2 not in r2:
                continue
            dist = r1[a1] - r2[a2]
            if dist < cutoff and (best is None or dist < best[0]):
                best = (dist, j)
        if best:
            pairs[i] = best[1]
    return pairs


def choose_window(paired, contacted, size):
    """Return the start index of the window on the reference strand, or None if no fully paired window fits.

    Rule: every window position must be base-paired; maximize contacted positions inside the window;
    break ties by closeness of window center to the contacted-span center, then take the 5'-most.
    """
    mid = (min(contacted) + max(contacted)) / 2
    best = None
    for start in range(len(paired) - size + 1):
        if not all(paired[start:start + size]):
            continue
        n_in = sum(start <= i < start + size for i in contacted)
        key = (-n_in, abs(start + (size - 1) / 2 - mid), start)
        if best is None or key < best[0]:
            best = (key, start)
    return None if best is None else best[1]


def analyze(model, cif, pdb_id, chain, residues, cutoff, size, pair_cutoff):
    """Return (window dict, contact records) for one protein chain."""
    check_protein_chain(cif, chain)
    strands = {c: dna_residues(model[c]) for c in dna_chains(cif)}
    contacts = find_contacts(side_chain_atoms(model[chain], residues),
                             base_atoms([r for s in strands.values() for r in s]), cutoff)
    if not contacts:
        raise ValueError(f"{pdb_id}:{chain} has no base contacts within {cutoff} A")

    index = {c: {r.id[1]: i for i, r in enumerate(s)} for c, s in strands.items()}
    contacted_bases = sorted({(c["dna_chain"], c["dna_resnum"]) for c in contacts})
    # Reference strand: the one with the most contacted bases; positions 1-8 run 5'->3' along it.
    per_strand = Counter(ch for ch, _ in contacted_bases)
    ref = max(sorted(per_strand), key=per_strand.get)
    pairings = {c: pair_strands(strands[ref], strands[c], pair_cutoff) for c in strands if c != ref}
    comp = max(sorted(pairings), key=lambda c: len(pairings[c]))
    pairs = pairings[comp]
    comp_to_ref = {j: i for i, j in pairs.items()}

    # Contacts on either strand are mapped onto reference-strand positions (one per base pair).
    contacted, unmapped = set(), []
    for ch, num in contacted_bases:
        i = index[ch][num]
        if ch == ref:
            contacted.add(i)
        elif ch == comp and i in comp_to_ref:
            contacted.add(comp_to_ref[i])
        else:
            unmapped.append(f"{ch}:{num}")

    paired = [i in pairs for i in range(len(strands[ref]))]
    start = choose_window(paired, contacted, size)
    if start is None:
        raise ValueError(f"{pdb_id}:{chain}: no fully base-paired {size} bp window on strand {ref}")
    window_idx = range(start, start + size)

    positions = []
    for k, i in enumerate(window_idx):
        r, cr = strands[ref][i], strands[comp][pairs[i]]
        positions.append({
            "position": k + 1,
            "ref_chain": ref, "ref_resnum": r.id[1], "ref_resname": r.get_resname(),
            "ref_base": NUCLEOTIDES[r.get_resname()],
            "comp_chain": comp, "comp_resnum": cr.id[1], "comp_resname": cr.get_resname(),
            "comp_base": NUCLEOTIDES[cr.get_resname()],
            "contacted": i in contacted,
        })
    window = {
        "pdb_id": pdb_id, "chain": chain, "chain_convention": "auth",
        "cutoff_angstrom": cutoff, "residue_range": residues,
        "ref_strand": ref, "comp_strand": comp,
        "window_start": positions[0]["ref_resnum"], "window_end": positions[-1]["ref_resnum"],
        "window_seq": "".join(p["ref_base"] for p in positions),
        "ref_strand_seq": "".join(NUCLEOTIDES[r.get_resname()] for r in strands[ref]),
        # bp = base-pair positions on the reference strand; nucleotides counts both strands separately
        "n_contacted_bp_in_window": sum(p["contacted"] for p in positions),
        "n_contacted_bp_total": len(contacted),
        "n_contacted_nucleotides": len(contacted_bases),
        "contacted_outside_window": [strands[ref][i].id[1] for i in sorted(contacted) if i not in window_idx],
        "contacts_unmapped": unmapped,
        "contacting_residues": sorted({f"{c['prot_resname']}{c['prot_resnum']}" for c in contacts},
                                      key=lambda s: int(s[3:])),
        "positions": positions,
    }
    return window, contacts


def main(config_path):
    """Write results/member2/windows/{pdb}_{chain}.json, ..._contacts.tsv and windows.tsv for every configured template."""
    cfg = load_config(config_path)
    log = start_log("contacts", cfg)
    out_dir = project_path(cfg, "windows")
    out_dir.mkdir(parents=True, exist_ok=True)
    c = cfg["contacts"]
    summary = []
    for s in structures(cfg):
        cif_path = project_path(cfg, "raw") / f"{s['pdb_id']}.cif"
        log.info("input: %s chain %s", cif_path, s["chain"])
        model, cif = read_cif(cif_path)
        window, contacts = analyze(model, cif, s["pdb_id"], s["chain"], s.get("residues"),
                                   c["cutoff_angstrom"], c["window_size"], c["pair_cutoff_angstrom"])
        stem = out_dir / f"{s['pdb_id']}_{s['chain']}"
        stem.with_suffix(".json").write_text(json.dumps(window, indent=2) + "\n")
        pd.DataFrame(contacts).to_csv(f"{stem}_contacts.tsv", sep="\t", index=False)
        log.info("output: %s.json, %s_contacts.tsv", stem, stem)
        log.info("%s:%s window %s:%d-%d %s | contacted bp in window %d / total %d | outside %s | unmapped %s",
                 s["pdb_id"], s["chain"], window["ref_strand"], window["window_start"], window["window_end"],
                 window["window_seq"], window["n_contacted_bp_in_window"], window["n_contacted_bp_total"],
                 window["contacted_outside_window"], window["contacts_unmapped"])
        if window["contacted_outside_window"]:
            log.warning("WARNING %s:%s has contacted bases outside the window; check residue_range in config",
                        s["pdb_id"], s["chain"])
        summary.append({k: v for k, v in window.items() if k not in ("positions", "ref_strand_seq")} |
                       {"part": s["part"]})
    pd.DataFrame(summary).to_csv(out_dir / "windows.tsv", sep="\t", index=False)
    log.info("output: %s", out_dir / "windows.tsv")
