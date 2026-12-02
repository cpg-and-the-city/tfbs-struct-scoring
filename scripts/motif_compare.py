# motif comparison metrics for task 1.3
# akl divergence (farrel fig 4b) and ic-weighted pcc (persikov & singh 2014)
#
# every pwm is a numpy array of shape (width, 4)
# one row per position, columns ordered A, C, G, T, each row summing to 1

import numpy as np

BASES = "ACGT"


# LOADING JASPAR

def as_pwm(matrix):
    # coerce to (width, 4) frequencies 
    arr = np.asarray(matrix, dtype=float)
    if arr.ndim != 2:
        raise ValueError(f"expected a 2d matrix, got shape {arr.shape}")
    if arr.shape[1] != 4:
        if arr.shape[0] == 4:
            raise ValueError(
                f"got shape {arr.shape} -- this looks like a jaspar matrix that "
                "was not transposed; pass matrix.T or load it with read_jaspar")
        raise ValueError(f"expected 4 columns (A, C, G, T), got shape {arr.shape}")

    totals = arr.sum(axis=1, keepdims=True)
    if np.any(totals <= 0):
        raise ValueError("a column sums to zero -- check the file for blank rows")
    return arr / totals


def read_jaspar(path):
    # read a .jaspar or .pfm file and return {matrix_id: (name, pwm)}
    # jaspar stores counts as 4 rows (A, C, G, T) by width columns
    # each matrix is transposed to (width, 4) and normalised to frequencies
    # function handles pfm and JASPAR files
    matrices = {}
    mid, name, rows = None, None, []

    def flush():
        if mid is None:
            return
        if len(rows) != 4:
            raise ValueError(f"{mid}: expected 4 rows of counts, found {len(rows)}")
        widths = {len(r) for r in rows}
        if len(widths) != 1:
            raise ValueError(f"{mid}: rows have different lengths {sorted(widths)}")
        matrices[mid] = (name, as_pwm(np.array(rows, dtype=float).T))

    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                header = line[1:].split(None, 1)
                mid = header[0]
                name = header[1].strip() if len(header) > 1 else ""
                rows = []
                continue
            tokens = line.replace("[", " ").replace("]", " ").split()
            # drop the leading base letter when the bracketed form is used
            if tokens and tokens[0].upper() in ("A", "C", "G", "T"):
                tokens = tokens[1:]
            rows.append([float(t) for t in tokens])

    flush()
    return matrices


def revcomp_seq(seq):
    # reverse complement of a plain dna string
    return seq.upper()[::-1].translate(str.maketrans("ACGT", "TGCA"))


def scan_sequence(pwm, sequence, background=0.25, pseudocount=1e-3):
    # slide the motif along a sequence and its reverse complement, scoring each
    # window as a log-odds sum against a uniform background
    # returns hits sorted best first, each as
    #   (score, strand, start, end, matched subsequence)
    # with start and end always given in forward-strand coordinates
    #
    # this is how you check that a published motif really describes the site in
    # a crystal structure, and how you find the window for a position map
    arr = as_pwm(pwm) + pseudocount
    arr = arr / arr.sum(axis=1, keepdims=True)
    lods = np.log2(arr / background)

    seq = sequence.upper()
    width = len(arr)
    index = {b: i for i, b in enumerate(BASES)}
    hits = []

    for strand, s in (("+", seq), ("-", revcomp_seq(seq))):
        for i in range(len(s) - width + 1):
            window = s[i:i + width]
            if any(b not in index for b in window):
                continue
            score = sum(lods[j, index[b]] for j, b in enumerate(window))
            if strand == "+":
                start, end = i, i + width
            else:
                # map back onto the forward strand
                start, end = len(s) - i - width, len(s) - i
            hits.append((float(score), strand, start, end, window))

    return sorted(hits, reverse=True)


def max_score(pwm, background=0.25, pseudocount=1e-3):
    # the score the consensus sequence would get, as a ceiling for comparison
    arr = as_pwm(pwm) + pseudocount
    arr = arr / arr.sum(axis=1, keepdims=True)
    return float(np.sum(np.max(np.log2(arr / background), axis=1)))


def consensus(pwm):
    # the highest-frequency base at each position, as a quick eyeball check
    # that a loaded matrix matches the motif you think you downloaded
    arr = np.asarray(pwm, dtype=float)
    return "".join(BASES[i] for i in arr.argmax(axis=1))


# INFORMATION CONTENT
# Source: https://pmc.ncbi.nlm.nih.gov/articles/PMC3874201/#sec2

def ic(column):
    # ic(m) = 2 + sum_b m_b * log2(m_b)
    # 0 bits when all four bases are equally likely, 2 bits when one is certain
    # 0 * log2(0) is taken as 0, so zero-frequency bases are skipped
    m = np.asarray(column, dtype=float)
    nz = m > 0
    return 2.0 + float(np.sum(m[nz] * np.log2(m[nz])))


def ic_profile(pwm):
    # information content per column in matrix: shape (width,)
    return np.array([ic(col) for col in np.asarray(pwm, dtype=float)])


def trim_low_ic(pwm, threshold=0.5):
    # drop low-information columns from the 5' and 3' ends only
    # an interior low-ic column is kept: removing it would splice together
    # positions that are not adjacent in the real motif
    # returns the trimmed matrix and how many columns came off the 5' end
    arr = np.asarray(pwm, dtype=float)
    keep = np.flatnonzero(ic_profile(arr) >= threshold)
    if keep.size == 0:
        return arr[:0], 0
    start, stop = int(keep[0]), int(keep[-1]) + 1
    return arr[start:stop], start


# COLUMN SCORE
# source: https://pmc.ncbi.nlm.nih.gov/articles/PMC3874201/#sec2 (equation 6)
def pcc_ic(m, n):
    # pearson correlation between the two columns' four frequencies, scaled by ic(m) / 2 
    # s.t. uninformative experimental columns count less
    # m is the EXPERIMENTAL column and n the PREDICTED one (preserve order in function calls because only m IC is used for weights)
    m = np.asarray(m, dtype=float)
    n = np.asarray(n, dtype=float)

    dm = m - m.mean()
    dn = n - n.mean()

    denom = np.sqrt(np.sum(dm ** 2) * np.sum(dn ** 2))
    if denom == 0:
        return 0.0

    return float(np.sum(dm * dn) / denom * ic(m) / 2.0)


# ALIGNMENT 

def reverse_complement(pwm):
    # reversing the column order and the base order together gives the reverse complement
    return np.asarray(pwm, dtype=float)[::-1, ::-1]


def best_local_run(scores):
    # best-scoring contiguous stretch (kadane): paper allows a local alignment but not gaps
    best = cur = float(scores[0])
    best_start = best_end = cur_start = 0
    for i in range(1, len(scores)):
        s = float(scores[i])
        if s > cur + s:
            cur, cur_start = s, i
        else:
            cur = cur + s
        if cur > best:
            best, best_start, best_end = cur, cur_start, i
    return best, best_start, best_end


def align(experimental, predicted, min_overlap=4):
    # slide the predicted pwm across the experimental matrix
    # score each overlapping column pair
    # keep the best contiguous run
    # try the experimental matrix's reverse compliment as well
    exp = np.asarray(experimental, dtype=float)
    pred = np.asarray(predicted, dtype=float)

    if len(exp) == 0 or len(pred) == 0:
        raise ValueError("cannot align an empty pwm -- check trim_low_ic output")

    # the overlap cannot extend past the length of the shortest matrix (either pred or exp) 
    min_overlap = min(min_overlap, len(exp), len(pred))

    best = None

    for strand, e in (("+", exp), ("-", reverse_complement(exp))):
        # offset = where predicted column 0 sits against experimental column 0
        for offset in range(-(len(pred) - 1), len(e)):
            lo = max(0, offset)
            hi = min(len(e), offset + len(pred))
            if hi - lo < min_overlap:
                continue

            scores = np.array([pcc_ic(e[i], pred[i - offset])
                               for i in range(lo, hi)])
            total, start, end = best_local_run(scores)

            if best is None or total > best["score"]:
                best = {
                    "score": total,
                    "strand": strand,
                    "offset": offset,
                    "exp_start": lo + start,
                    "exp_end": lo + end + 1,
                    "column_scores": scores[start:end + 1],
                }

    return best


def columns_correct(column_scores, total_columns, threshold=0.25):
    # farrel's criterion: a predicted column counts as correct when its
    # ic-weighted pcc with the matching experimental column reaches 0.25
    #
    # total_columns is the denominator and must be passed explicitly -- use the
    # width of the trimmed experimental motif, not the length of the aligned run
    # a local alignment can return a single lucky column, and scoring that
    # 1 out of 1 would report a random prediction as perfect
    s = np.asarray(column_scores, dtype=float)
    return int(np.sum(s >= threshold)), int(total_columns)


def evaluate(experimental, predicted, ic_threshold=0.5,
             pcc_threshold=0.25, min_overlap=4):
    # trim, align and score in one call
    exp_trimmed, _ = trim_low_ic(experimental, ic_threshold)
    width = len(exp_trimmed)
    if width == 0:
        raise ValueError("every experimental column fell below the ic threshold")

    best = align(exp_trimmed, predicted, min_overlap)
    n_correct, total = columns_correct(best["column_scores"], width, pcc_threshold)
    # mean scores ensures that motifs of different widths are comparable
    return {
        "score": best["score"],
        "mean_score": best["score"] / width,
        "correct": n_correct,
        "total": total,
        "fraction_correct": n_correct / total,
        "aligned_width": len(best["column_scores"]),
        "strand": best["strand"],
        "offset": best["offset"],
        "column_scores": best["column_scores"],
    }


# AKL DIVERGENCE https://pmc.ncbi.nlm.nih.gov/articles/PMC2808352/

def akl(p, q, pseudocount=1e-9):
    # symmetric kl divergence, averaged over columns
    # lower means the two motifs agree more closely
    p = np.asarray(p, dtype=float) + pseudocount
    q = np.asarray(q, dtype=float) + pseudocount

    p = p / p.sum(axis=1, keepdims=True)
    q = q / q.sum(axis=1, keepdims=True)

    kl_pq = np.sum(p * np.log(p / q), axis=1)
    kl_qp = np.sum(q * np.log(q / p), axis=1)

    return float(np.mean((kl_pq + kl_qp) / 2.0))


# FIXED-REGISTER COMPARISON (docs/DECISIONS.md D4, C1, C2)
#
# the primary comparison does not search for an alignment: the position map says which jaspar
# column each window position corresponds to, and only those columns are scored. pseudocounts are
# added to COUNTS (both matrices) before converting to frequencies, and the same pseudocounted
# frequencies feed the ic weight, the pcc and the kl, so every metric sees one matrix.

def counts_to_freqs(counts, pseudocount=0.25):
    # (width, 4) counts -> (width, 4) frequencies after adding `pseudocount` to every cell
    arr = np.asarray(counts, dtype=float) + float(pseudocount)
    if arr.ndim != 2 or arr.shape[1] != 4:
        raise ValueError(f"expected (width, 4) counts, got shape {arr.shape}")
    totals = arr.sum(axis=1, keepdims=True)
    if np.any(totals <= 0):
        raise ValueError("a column has no counts and no pseudocount")
    return arr / totals


def kl_column(p, q):
    # kl(p || q) in nats for one column; both must be strictly positive (pseudocounted)
    p = np.asarray(p, dtype=float)
    q = np.asarray(q, dtype=float)
    if np.any(p <= 0) or np.any(q <= 0):
        raise ValueError("kl needs strictly positive frequencies -- add a pseudocount first")
    return float(np.sum(p * np.log(p / q)))


def symmetric_kl_column(p, q):
    # 0.5 * [kl(p||q) + kl(q||p)], the per-column form averaged by akl()
    return 0.5 * (kl_column(p, q) + kl_column(q, p))


def complement_column(column):
    # the same column read on the other strand: a<->t, c<->g, i.e. reverse the acgt order
    return np.asarray(column, dtype=float)[::-1]


def compare_fixed(experimental_counts, predicted_counts, pairs, pseudocount=0.25, pcc_threshold=0.25):
    # score predicted window columns against the jaspar columns the register assigns them
    #   pairs: iterable of dicts with window_pos (1-based, predicted), jaspar_col (1-based,
    #          experimental) and strand ("ref" or "comp": which strand the motif reads on)
    # returns (rows, summary). rows hold one dict per pair with the jaspar column's ic, the
    # ic-weighted pcc, whether it counts as correct, symmetric kl and kl(jaspar || predicted)
    exp = counts_to_freqs(experimental_counts, pseudocount)
    pred = counts_to_freqs(predicted_counts, pseudocount)
    rows = []
    for pair in pairs:
        e = exp[int(pair["jaspar_col"]) - 1]
        p = pred[int(pair["window_pos"]) - 1]
        if pair.get("strand", "ref") == "comp":
            p = complement_column(p)
        elif pair.get("strand", "ref") != "ref":
            raise ValueError(f"strand must be 'ref' or 'comp', got {pair['strand']!r}")
        score = pcc_ic(e, p)
        # pcc_ic = r * ic/2, so ic/2 is the most this column can score. Reported because a raw
        # pcc_ic understates a column drawn from a low-IC JASPAR position (docs/DECISIONS.md C3).
        ceiling = ic(e) / 2.0
        rows.append({**pair,
                     "ic_jaspar": ic(e),
                     "pcc_ic": score,
                     "pcc_ic_ceiling": ceiling,
                     "pcc_ic_fraction_of_max": (score / ceiling) if ceiling > 0 else float("nan"),
                     "correct": bool(score >= pcc_threshold),
                     "kl_symmetric": symmetric_kl_column(e, p),
                     "kl_jaspar_vs_predicted": kl_column(e, p)})
    if not rows:
        raise ValueError("no columns to compare -- check the register")
    summary = {
        "n_columns": len(rows),
        "n_correct": sum(r["correct"] for r in rows),
        "fraction_correct": sum(r["correct"] for r in rows) / len(rows),
        "mean_pcc_ic": float(np.mean([r["pcc_ic"] for r in rows])),
        "akl_symmetric": float(np.mean([r["kl_symmetric"] for r in rows])),
        "akl_jaspar_vs_predicted": float(np.mean([r["kl_jaspar_vs_predicted"] for r in rows])),
    }
    return rows, summary
