"""T2: download templates to data/raw/ and report chains, DNA sequences, modified residues and quality."""
import shutil
import ssl
import urllib.request

import certifi

from hdprep import load_config, project_path, start_log
from hdprep.pdbio import (NUCLEOTIDES, dna_chains, dna_residues, first, label_to_auth, polymer_chains,
                          read_cif)


def download(pdb_id, fmt, out_dir, url_template, log):
    """Download one file unless it already exists; return its path."""
    path = out_dir / f"{pdb_id}.{fmt}"
    if path.exists() and path.stat().st_size > 0:
        log.info("exists, skipping: %s", path)
        return path
    tmp = path.with_suffix(path.suffix + ".part")
    # certifi CA bundle: python.org macOS builds have no system certificates by default
    context = ssl.create_default_context(cafile=certifi.where())
    with urllib.request.urlopen(url_template.format(pdb_id=pdb_id, fmt=fmt), context=context) as resp, \
            open(tmp, "wb") as fh:
        shutil.copyfileobj(resp, fh)
    tmp.rename(path)  # rename only after a complete download so a rerun never sees a partial file
    log.info("downloaded: %s", path)
    return path


def strand_text(residues):
    """Format a strand as 5'-SEQ-3' with modified residues in brackets, plus its author numbering."""
    seq = "".join(NUCLEOTIDES[r.get_resname()] if r.get_resname().startswith("D") else f"[{r.get_resname()}]"
                  for r in residues)
    nums = [r.id[1] for r in residues]
    contiguous = nums == list(range(nums[0], nums[0] + len(nums)))
    numbering = f"{nums[0]}..{nums[-1]}" if contiguous else ",".join(map(str, nums))
    return f"5'-{seq}-3'  (auth {numbering})"


def summarize(cif_path):
    """Return a multi-line text report for one mmCIF file."""
    model, cif = read_cif(cif_path)
    polymers = polymer_chains(cif)
    lines = [f"== {cif_path.stem}",
             f"resolution {first(cif, '_refine.ls_d_res_high')} A, "
             f"R-free {first(cif, '_refine.ls_R_factor_R_free')}, R-work {first(cif, '_refine.ls_R_factor_R_work')}",
             "polymer chains (label -> auth):"]
    for label, auth in label_to_auth(cif):
        kind, desc = polymers[auth]
        flag = "" if label == auth else "   <-- relabeled"
        lines.append(f"  {label} -> {auth}  {kind}  {desc}{flag}")
    lines.append("DNA strands:")
    for chain in dna_chains(cif):
        lines.append(f"  {chain}: {strand_text(dna_residues(model[chain]))}")
    mods = list(zip(cif.get("_pdbx_struct_mod_residue.auth_asym_id", []),
                    cif.get("_pdbx_struct_mod_residue.auth_seq_id", []),
                    cif.get("_pdbx_struct_mod_residue.auth_comp_id", []),
                    cif.get("_pdbx_struct_mod_residue.parent_comp_id", [])))
    lines.append("modified residues: " + ("none listed" if not mods else
                 ", ".join(f"{c}:{n} {name} (parent {parent})" for c, n, name, parent in mods)))
    return "\n".join(lines)


def main(config_path):
    """Download every configured PDB ID in mmCIF and legacy PDB format, then log a summary of each."""
    cfg = load_config(config_path)
    log = start_log("fetch", cfg)
    raw = project_path(cfg, "raw")
    raw.mkdir(parents=True, exist_ok=True)
    for pdb_id in cfg["fetch"]["pdb_ids"]:
        for fmt in cfg["fetch"]["formats"]:
            download(pdb_id, fmt, raw, cfg["fetch"]["url"], log)
    for pdb_id in cfg["fetch"]["pdb_ids"]:
        log.info("\n%s", summarize(raw / f"{pdb_id}.cif"))
