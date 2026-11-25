"""Task 4.3: build a predicted motif from a 4x8 per-position score matrix.

The independence assumption makes the score of an 8-base sequence the sum of its eight
per-position terms, so all 4**8 = 65,536 sequences can be enumerated directly rather than built as
structures. The best-scoring fraction is then counted column by column into a position frequency
matrix.

Sign convention: terms are energies, so lower is better and the kept set is the lowest-energy tail.
"""
import itertools

import numpy as np
import pandas as pd

from hdmotif import BASES, WINDOW_SIZE

_ALL_SEQUENCES = None


def all_sequences():
    """(65536, 8) array of base indices, built once and cached."""
    global _ALL_SEQUENCES
    if _ALL_SEQUENCES is None:
        _ALL_SEQUENCES = np.array(list(itertools.product(range(len(BASES)), repeat=WINDOW_SIZE)), dtype=np.int8)
    return _ALL_SEQUENCES


def matrix_to_array(matrix):
    """DataFrame (bases x positions) -> (8, 4) float array ordered by hdmotif.BASES."""
    return matrix.reindex(index=list(BASES), columns=range(1, WINDOW_SIZE + 1)).to_numpy(dtype=float).T


def enumerate_scores(matrix, excluded=()):
    """Return ``(sequences, energies)`` for every sequence the matrix can score.

    Sequences touching an excluded (position, base) cell, or any cell left NaN, are dropped and
    reported through ``n_dropped`` by :func:`build_motif`.
    """
    array = matrix_to_array(matrix)
    sequences = all_sequences()
    keep = np.ones(len(sequences), dtype=bool)

    missing = np.argwhere(np.isnan(array))
    blocked = {(int(p) + 1, BASES[int(b)]) for p, b in missing} | {(int(p), str(b)) for p, b in excluded}
    for position, base in blocked:
        keep &= sequences[:, position - 1] != BASES.index(base)

    sequences = sequences[keep]
    if len(sequences) == 0:
        raise ValueError("every sequence was excluded; check the clash policy and the matrix")
    safe = np.nan_to_num(array, nan=0.0)
    energies = safe[np.arange(WINDOW_SIZE), sequences].sum(axis=1)
    return sequences, energies


def counts_to_ppm(counts, pseudocount=0.0):
    """Column-normalise a 4x8 count matrix into probabilities."""
    counts = counts.astype(float) + pseudocount
    totals = counts.sum(axis=0, keepdims=True)
    if np.any(totals == 0):
        raise ValueError("a position has zero total count")
    return counts / totals


def consensus_base(column):
    """Most frequent base, or 'N' when the top count is shared.

    A flat position is a real outcome here, not a formatting detail: where a term cannot tell bases
    apart every sequence ties, the column comes out uniform, and reporting the first base
    alphabetically would read as a prediction the model never made.
    """
    top = column.max()
    winners = [BASES[i] for i, value in enumerate(column) if value == top]
    return winners[0] if len(winners) == 1 else "N"


def build_motif(matrix, excluded=(), top_fraction=0.01, pseudocount=0.0):
    """Enumerate, keep the best-scoring fraction, and count bases per position.

    ``top_fraction`` is the share of scoreable sequences kept (0.01 -> the best 1%). It is a free
    choice of this reimplementation, not a value taken from the paper: freeze it before looking at
    JASPAR and report it, because a different cutoff gives a different motif.

    Ties are kept whole. The cutoff is the energy of the sequence at rank ``n_requested``, and every
    sequence at or below that energy is counted, so the kept set never depends on enumeration order.
    Taking a fixed count instead would break ties alphabetically and invent base preferences out of
    nothing: with a term that cannot distinguish bases, every sequence ties at one energy, and a
    fixed count would return a motif reading AAA... rather than the flat motif that is the truth.
    That case is not hypothetical here -- the as-built hydrogen-bond term is flat at most positions.
    """
    if not 0 < top_fraction <= 1:
        raise ValueError("top_fraction must be in (0, 1]")
    sequences, energies = enumerate_scores(matrix, excluded)
    n_requested = max(1, int(round(len(sequences) * top_fraction)))
    order = np.argsort(energies, kind="stable")
    cutoff = float(energies[order[n_requested - 1]])
    kept_mask = energies <= cutoff
    kept = sequences[kept_mask]

    counts = np.zeros((len(BASES), WINDOW_SIZE), dtype=int)
    for position in range(WINDOW_SIZE):
        column = np.bincount(kept[:, position], minlength=len(BASES))
        counts[:, position] = column

    index = list(BASES)
    columns = range(1, WINDOW_SIZE + 1)
    pfm = pd.DataFrame(counts, index=index, columns=columns)
    ppm = pd.DataFrame(counts_to_ppm(counts, pseudocount), index=index, columns=columns)
    consensus = "".join(consensus_base(counts[:, position]) for position in range(WINDOW_SIZE))
    info = {
        "n_scored": int(len(sequences)),
        "n_dropped": int(len(all_sequences()) - len(sequences)),
        "n_requested": int(n_requested),
        "n_kept": int(kept_mask.sum()),
        "ties_at_cutoff": int(kept_mask.sum() - n_requested),
        "energy_cutoff": cutoff,
        "top_fraction": float(top_fraction),
        "best_energy": float(energies[order[0]]),
        "consensus": consensus,
    }
    return pfm, ppm, info


def write_jaspar(ppm, path, name):
    """Write a PPM in JASPAR's plain format, the layout Member 1's metric reads."""
    lines = [f">{name}"]
    for base in BASES:
        values = " ".join(f"{v:.6f}" for v in ppm.loc[base])
        lines.append(f"{base} [ {values} ]")
    path = str(path)
    with open(path, "w") as handle:
        handle.write("\n".join(lines) + "\n")
    return path
