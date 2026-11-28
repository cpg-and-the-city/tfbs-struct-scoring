"""Per-position score matrices: turn per-build score tables into a 4x8 matrix per protein.

Under the independence assumption agreed at kickoff, the score of an 8-base sequence is the sum of
eight per-position terms. Each term is read off a single-substitution build, relative to the native
build of the same structure, so the native base always has a term of exactly 0.0 and every other
base carries the change its substitution produced.

Only 25 builds exist per protein, not 32: at each of the eight positions there are three
alternatives to the native base, so 1 + 8*3 = 25. The 4x8 matrix is still 4x8 -- the native cell is
filled with 0.0 rather than read from a file. Code that expects 32 distinct builds per protein will
misalign here.

NORMALISATION
-------------
``normalize="eq5_minmax"`` is the paper's form (Farrel 2016 Eq. 5, p. i308; docs/DECISIONS.md D2):
each term is min-max normalized over the full set of 65,536 sequences,
``E_N = (E - E_max) / (E_min - E_max)``, so the most favorable sequence scores 1 and the least
favorable 0. Under the additive model the 65,536 extremes are the sums of the per-position column
extremes, so no enumeration is needed. To keep this module's "lower is better" convention, cells
store ``1 - E_N`` contributions: a sequence's summed cells equal ``(E - E_min) / (E_max - E_min)``,
which ranks sequences exactly as Farrel's ``E_N`` does (reversed).

``normalize="none"`` leaves terms in kcal/mol; ``normalize="per_alpha"`` divides each term by alpha.
Both are kept for sensitivity runs only.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

from hdmotif import BASES, WINDOW_SIZE

# alpha readings offered by results/member2/windows/*.json; see Anoushka's 2026-11-18 mail.
ALPHA_FIELDS = {"nucleotides": "n_contacted_nucleotides", "base_pairs": "n_contacted_bp_in_window"}
CLASH_POLICIES = ("as_built", "cap", "exclude")


def read_window(windows_dir, pdb_id, chain):
    return json.loads((Path(windows_dir) / f"{pdb_id}_{chain}.json").read_text())


def native_bases(window):
    """{position: native base on the reference strand}."""
    return {p["position"]: p["ref_base"] for p in window["positions"]}


def alpha(window, reading="nucleotides"):
    if reading not in ALPHA_FIELDS:
        raise KeyError(f"alpha reading must be one of {sorted(ALPHA_FIELDS)}")
    value = window[ALPHA_FIELDS[reading]]
    if not value:
        raise ValueError(f"alpha is {value!r} for {window['pdb_id']}_{window['chain']}")
    return int(value)


def term_matrix(scores, window, value_column, native_column=None, clash_policy="as_built",
                cap=None, normalize="none", alpha_reading="nucleotides"):
    """Build one 4x8 term matrix for a single protein.

    ``scores``        rows for one (pdb_id, chain), natives included
    ``value_column``  the per-build total to difference, e.g. ``base_total``
    ``native_column`` if given, a precomputed difference column (e.g. ``hb_base_minus_native``)
                      used directly instead of subtracting the native row

    Returns ``(matrix, excluded)`` where ``matrix`` is a DataFrame indexed by base with columns
    1..8 (kcal/mol, negative favourable) and ``excluded`` is the set of (position, base) cells the
    clash policy removed.
    """
    if clash_policy not in CLASH_POLICIES:
        raise KeyError(f"clash_policy must be one of {CLASH_POLICIES}")
    natives = native_bases(window)

    matrix = pd.DataFrame(np.nan, index=list(BASES), columns=range(1, WINDOW_SIZE + 1), dtype=float)
    for position, base in natives.items():
        matrix.loc[base, position] = 0.0

    if native_column is None:
        native_rows = scores[scores["is_native"].astype(bool)]
        if len(native_rows) != 1:
            raise ValueError(f"expected exactly 1 native row, found {len(native_rows)}")
        reference = float(native_rows.iloc[0][value_column])

    excluded = set()
    for _, row in scores[~scores["is_native"].astype(bool)].iterrows():
        position, base = int(row["position"]), str(row["base"])
        if base == natives[position]:
            raise ValueError(f"build {row['build_id']} substitutes the native base at position {position}")
        delta = float(row[native_column]) if native_column else float(row[value_column]) - reference
        if str(row.get("build_status", "")) == "clash":
            if clash_policy == "exclude":
                excluded.add((position, base))
                continue
            if clash_policy == "cap":
                if cap is None:
                    raise ValueError("clash_policy='cap' needs a cap value")
                delta = float(np.clip(delta, -abs(cap), abs(cap)))
        matrix.loc[base, position] = delta

    if normalize == "eq5_minmax":
        matrix = eq5_minmax(matrix)
    elif normalize == "per_alpha":
        matrix = matrix / alpha(window, alpha_reading)
    elif normalize != "none":
        raise KeyError(f"normalize must be one of {NORMALIZATIONS}")
    return matrix, excluded


NORMALIZATIONS = ("eq5_minmax", "none", "per_alpha")


def eq5_minmax(matrix):
    """Farrel Eq. 5 over all 65,536 sequences, as per-cell ``1 - E_N`` contributions (lower is better).

    Each cell becomes ``(value - column_min) / (E_max - E_min)`` with ``E_min``/``E_max`` the sums of
    the column minima/maxima, so any sequence's summed cells lie in [0, 1]: 0 for the most favorable
    sequence, 1 for the least. Excluded (NaN) cells stay NaN and are ignored when finding extremes.
    A term that cannot distinguish any sequence (E_max == E_min) contributes 0 everywhere.
    """
    col_min = matrix.min(axis=0, skipna=True)
    span = float(matrix.max(axis=0, skipna=True).sum() - col_min.sum())
    if span <= 0:
        return matrix.where(matrix.isna(), 0.0)
    return (matrix - col_min) / span


def combine(matrices, weights):
    """Weighted sum of term matrices. Cells excluded in any term stay NaN in the result."""
    if set(matrices) != set(weights):
        raise KeyError(f"matrices {sorted(matrices)} and weights {sorted(weights)} must cover the same terms")
    total = None
    for name, matrix in matrices.items():
        scaled = matrix * float(weights[name])
        total = scaled if total is None else total + scaled
    return total


def informative_positions(matrix, tolerance=1e-6):
    """Positions where the term actually distinguishes bases.

    Reported because for the as-built Part 1 sets the hydrogen-bond term returns exactly the native
    score at most positions, which caps how far the combined motif can move from the baseline one.
    """
    out = []
    for position in matrix.columns:
        values = matrix[position].dropna()
        if len(values) > 1 and float(values.abs().max()) > tolerance:
            out.append(int(position))
    return out
