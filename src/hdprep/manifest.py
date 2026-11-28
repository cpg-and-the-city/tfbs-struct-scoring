"""Manifest schema (SPEC section 5), validation, and idempotent writing."""
import re
from pathlib import Path

import pandas as pd

# Column order and pandas dtypes; nullable dtypes so Part 1 / Part 2 nulls survive a CSV round trip.
COLUMNS = {
    "build_id": "string", "pdb_id": "string", "chain": "string", "chain_convention": "string",
    "window_start": "Int64", "window_end": "Int64", "position": "Int64", "base": "string",
    "meth_state": "string", "template": "string", "is_native": "boolean", "build_status": "string",
    "rmsd_protein": "Float64", "rmsd_dna": "Float64", "n_unresolved_contacts": "Int64", "notes": "string",
    "unique_build": "boolean",  # true on the first row of each build_id: 58 builds (50 Part 1 + 8 Part 2) behind 72 rows
}
STATUSES = {"ok", "failed", "clash"}
METH_STATES = {"unmeth", "hemiTop", "hemiBot", "full"}
# D12 decoy controls: a substituted cytosine the protein does not pack against, without/with its methyl
DECOY_STATE = re.compile(r"decoy_[A-Za-z]\d+(_meth)?$")
BASES = {"A", "C", "G", "T"}
# A row is identified by build_id + position, because the native build is listed once per position.
KEY = ["build_id", "position"]


def empty():
    return pd.DataFrame({c: pd.Series(dtype=t) for c, t in COLUMNS.items()})


def row_errors(row):
    """Return a list of schema violations for one manifest row."""
    errs = []
    bid, prefix = row["build_id"], f"{row['pdb_id']}_{row['chain']}_"
    if pd.isna(bid) or not str(bid).startswith(prefix):
        errs.append(f"build_id must start with {prefix}")
    if row["chain_convention"] != "auth":
        errs.append("chain_convention must be 'auth'")
    if row["build_status"] not in STATUSES:
        errs.append(f"build_status must be one of {sorted(STATUSES)}")
    if pd.isna(row["is_native"]):
        errs.append("is_native must be true/false")
    if pd.isna(row["window_start"]) or pd.isna(row["window_end"]):
        errs.append("window_start/window_end required")
    if pd.isna(row["template"]):
        errs.append("template required")
    if row["build_status"] == "ok" and pd.isna(row["rmsd_protein"]):
        errs.append("ok builds need rmsd_protein")

    if pd.notna(row["position"]):  # Part 1 row
        pos, base = row["position"], row["base"]
        if not 1 <= pos <= 8:
            errs.append("position must be 1-8")
        if base not in BASES:
            errs.append("base must be A/C/G/T")
        if pd.notna(row["meth_state"]):
            errs.append("meth_state must be null for Part 1")
        expected = f"{prefix}native" if row["is_native"] else f"{prefix}pos{int(pos):02d}_{base}"
        if bid != expected:
            errs.append(f"build_id should be {expected}")
    else:  # Part 2 row
        if pd.notna(row["base"]):
            errs.append("base must be null for Part 2")
        if row["meth_state"] not in METH_STATES and not DECOY_STATE.fullmatch(str(row["meth_state"])):
            errs.append(f"meth_state must be one of {sorted(METH_STATES)} or match {DECOY_STATE.pattern}")
        elif bid != f"{prefix}{row['meth_state']}":
            errs.append(f"build_id should be {prefix}{row['meth_state']}")
    return errs


def with_unique_build(df):
    """Return df with unique_build recomputed (first row per build_id); older manifests without it still read."""
    df = df.copy()
    df["unique_build"] = pd.array(~df["build_id"].duplicated(), dtype="boolean")
    return df[[c for c in df.columns if c != "unique_build"] + ["unique_build"]]


def validate(df):
    """Raise ValueError listing every schema violation; return df (unique_build filled in) if valid."""
    df = with_unique_build(df)
    if list(df.columns) != list(COLUMNS):
        raise ValueError(f"manifest columns must be exactly {list(COLUMNS)}")
    errors = [f"row {i} ({r['build_id']}): {e}" for i, r in df.iterrows() for e in row_errors(r)]
    dups = df[df.duplicated(KEY, keep=False)]
    errors += [f"duplicate key {tuple(k)}" for k in dups[KEY].drop_duplicates().itertuples(index=False)]
    if errors:
        raise ValueError("manifest invalid:\n" + "\n".join(errors))
    return df


def check_part1_counts(df, pdb_id, chain):
    """Raise unless a Part 1 chain has 32 rows over 25 distinct builds (24 variants + native reused 8x)."""
    rows = df[(df["pdb_id"] == pdb_id) & (df["chain"] == chain) & df["position"].notna()]
    if len(rows) != 32 or rows["build_id"].nunique() != 25:
        raise ValueError(f"{pdb_id}:{chain}: {len(rows)} rows / {rows['build_id'].nunique()} builds, expected 32 / 25")


def read(path):
    """Read and validate a manifest CSV; return an empty manifest if the file does not exist."""
    if not Path(path).exists():
        return empty()
    return validate(pd.read_csv(path, dtype={c: t for c, t in COLUMNS.items() if c != "unique_build"}))


def upsert(path, rows):
    """Replace rows with matching keys (or add them), validate, and write; reruns never duplicate rows."""
    new = validate(pd.DataFrame(rows, columns=list(COLUMNS)).astype(COLUMNS))
    old = read(path)
    keys = set(new[KEY].astype(str).agg("|".join, axis=1))
    old = old[~old[KEY].astype(str).agg("|".join, axis=1).isin(keys)]
    out = pd.concat([old, new] if len(old) else [new], ignore_index=True)
    out = validate(out.sort_values(KEY, na_position="last").reset_index(drop=True))
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(path, index=False)
    return out
