import pandas as pd
import pytest

from hdprep import manifest

NATIVE = "ACGTACGT"


def part1_rows(pdb="1XYZ", chain="A"):
    """32 rows for one chain: every base at every position, native build reused at each position."""
    rows = []
    for pos in range(1, 9):
        for base in "ACGT":
            native = base == NATIVE[pos - 1]
            rows.append({
                "build_id": f"{pdb}_{chain}_native" if native else f"{pdb}_{chain}_pos{pos:02d}_{base}",
                "pdb_id": pdb, "chain": chain, "chain_convention": "auth",
                "window_start": 10, "window_end": 17, "position": pos, "base": base, "meth_state": None,
                "template": f"{pdb}.cif", "is_native": native, "build_status": "ok",
                "rmsd_protein": 0.0, "rmsd_dna": 0.0, "n_unresolved_contacts": 0, "notes": None,
            })
    return rows


def frame(rows):
    return pd.DataFrame(rows, columns=list(manifest.COLUMNS)).astype(manifest.COLUMNS)


def test_good_rows_validate_and_count_25_builds_32_rows():
    df = manifest.validate(frame(part1_rows()))
    manifest.check_part1_counts(df, "1XYZ", "A")
    assert df["unique_build"].sum() == 25


def part2_row(state, pdb="1XYZ", chain="A"):
    return {"build_id": f"{pdb}_{chain}_{state}", "pdb_id": pdb, "chain": chain, "chain_convention": "auth",
            "window_start": 10, "window_end": 17, "position": None, "base": None, "meth_state": state,
            "template": f"{pdb}.cif", "is_native": False, "build_status": "ok", "rmsd_protein": 0.0,
            "rmsd_dna": 0.0, "n_unresolved_contacts": 0, "notes": None}


def test_decoy_states_accepted_and_typos_rejected():
    manifest.validate(frame([part2_row("full"), part2_row("decoy_C8"), part2_row("decoy_C8_meth")]))
    with pytest.raises(ValueError):
        manifest.validate(frame([part2_row("decoy")]))


def test_bad_row_rejected():
    rows = part1_rows()
    rows[1]["chain_convention"] = "label"
    with pytest.raises(ValueError):
        manifest.validate(frame(rows))
