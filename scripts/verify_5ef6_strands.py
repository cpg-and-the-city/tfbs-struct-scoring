"""Check the assay strand convention against deposited coordinates and the four generated states."""
import argparse
import csv
from pathlib import Path

from Bio.PDB import PDBParser

from hdprep import load_config, project_path
from hdprep.pdbio import NUCLEOTIDES, dna_residues, read_cif


def verify(config):
    cfg = load_config(config)
    model, _ = read_cif(project_path(cfg, "raw") / "5EF6.cif")
    with (Path(cfg["_root"]) / "results/member1/hoxb13_all_100_variants.csv").open() as f:
        assay = list(csv.DictReader(f))
    for state, index, base in [("tH", 1, "C"), ("bH", 2, "G")]:
        sequences = {r["sequence_top_5to3"] for r in assay if r["state"] == state}
        if len(sequences) != 16 or any(s[index] != base for s in sequences):
            raise ValueError(f"{state}: unexpected assay sequences")

    top = [r for r in dna_residues(model["F"]) if 6 <= r.id[1] <= 12]
    if "".join(NUCLEOTIDES[r.resname] for r in top) != "TCGTAAA":
        raise ValueError("Deposited chain F residues 6–12 do not match the assay site")
    bottom = next(r for r in dna_residues(model["C"]) if r.id[1] == 11)
    if top[1].resname != "5CM" or bottom.resname != "5CM" or top[2]["N1"] - bottom["N3"] > 4.0:
        raise ValueError("Expected F7 methylation and a G(F8)–5mC(C11) base pair")
    print(f"Motif F7 to Val269 CG2: {top[1]['C5A'] - model['A'][269]['CG2']:.2f} Å")
    print(f"Complement C11 to Ile262 CG1: {bottom['C5A'] - model['A'][262]['CG1']:.2f} Å")

    parser = PDBParser(QUIET=True)
    expected = {"unmeth": set(), "hemiTop": {("F", 7)}, "hemiBot": {("C", 11)},
                "full": {("F", 7), ("C", 11)}}
    for state, wanted in expected.items():
        path = project_path(cfg, "mutants") / f"5EF6_A_{state}.pdb"
        build = parser.get_structure(state, path)[0]
        actual = {(r.parent.id, r.id[1]) for r in build.get_residues() if "C5A" in r}
        if actual != wanted:
            raise ValueError(f"{path.name}: expected {wanted}, found {actual}")
        print(f"{state}: {sorted(actual)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config/config.yaml")
    verify(parser.parse_args().config)
