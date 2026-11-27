# task 1.2: join member 2's window files to the jaspar matrices
# output: position_map.csv, one row per window position, for member 4

import csv, json, math, argparse
from pyjaspar import jaspardb

# one entry per structure.
# the register is declared here rather than inferred by the code. it is a
# judgment call that has to be defended in the methods section, so it belongs
# somewhere visible, not buried inside a scoring function. the scan below
# still runs and prints what it would have picked, so a disagreement shows up.
STRUCTURES = {
    "1B8I_B": dict(
        window_json = "results/member2/windows/1B8I_B.json",
        release     = "JASPAR2014",
        matrix_id   = "MA0222.1",
        strand      = "ref",      # which strand the motif reads on: ref or comp
        anchor_col  = 5,          # this motif column ...
        anchor_pos  = 3,          # ... sits on this window position (1-based)
        basis       = "structural: invariant G of MA0222.1 placed on the guanine "
                      "contacted by Arg258 (NH2-O6, 2.49 A)",
    ),
    
    "1IC8_A": dict(
        window_json = "results/member2/windows/1IC8_A.json",
        release     = "JASPAR2014",
        matrix_id   = "MA0046.1",
        strand      = "ref",
        anchor_col  = 1,
        anchor_pos  = 4,
        basis       = "structural and sequence agree: Lys273 NZ hydrogen bonds G304 "
                    "(N7 2.37 A, O6 2.86 A); log-odds scan independently places "
                    "motif col 1 on window position 4, GGTTA matching with 0 of 5 mismatches",
    ),
    "5EF6_A": dict(window_json="results/member2/windows/5EF6_A.json", 
                   release="JASPAR2016", 
                   matrix_id="MA0901.1",
                   strand="ref", 
                   anchor_col=5, 
                   anchor_pos=5, 
                   basis = "sequence log-odds scan; no published structural anchor, as 5EF6 is not "
                   "in Farrel et al.: motif TAAA (cols 5-8) placed on crystal TAAA (window "
                    "positions 5-8). Consistent with Arg217 NH1 to C:10 adenine N3 (2.57 A) "
                    "falling on col 5 and Arg220 NE to F:12 adenine N3 (2.69 A) on col 8. "
                    "Cols 2-4 mismatch the crystal because MA0901.1 is from unmethylated "
                    "HT-SELEX and cannot represent the 5mC at window position 3",
    )
}

COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}

def get_counts(release, matrix_id):
    # pull the position frequency matrix as a list of dicts, one per column
    m = jaspardb(release=release).fetch_motif_by_id(matrix_id)
    return [{b: m.counts[b][j] for b in "ACGT"} for j in range(m.length)]

def info_content(col, pseudo=0.25):
    # shannon information content of one column, in bits, max 2
    # ic = 2 + sum over bases of p * log2(p)
    # in plain terms: 2 bits means one base always wins here, so the column is a
    # strong statement. 0 bits means all four bases are equally likely and the
    # column says nothing, so a comparison against it cannot succeed or fail
    tot = sum(col.values()) + 4 * pseudo
    out = 2.0
    for b in "ACGT":
        p = (col[b] + pseudo) / tot
        out += p * math.log2(p)
    return out

def log_odds(col, pseudo=0.25):
    # how much more likely each base is here than under a uniform background
    # score = log2( p_observed / 0.25 )
    # positive means the motif prefers that base at this column, negative means
    # it avoids it. summing these across columns scores a candidate alignment
    tot = sum(col.values()) + 4 * pseudo
    return {b: math.log2(((col[b] + pseudo) / tot) / 0.25) for b in "ACGT"}

def propose_register(window_seq, counts, min_overlap=4):
    # slide the motif across the window at every offset and score each one.
    # offset is the window index (0-based) that motif column 1 lands on.
    # returns the best-scoring offset per strand, for comparison only
    results = {}
    for strand, seq in (("ref", window_seq),
                        ("comp", "".join(COMP[b] for b in reversed(window_seq)))):
        best = None
        for off in range(-len(counts) + min_overlap, len(window_seq) - min_overlap + 1):
            pairs = [(j, off + j) for j in range(len(counts))
                     if 0 <= off + j < len(window_seq)]
            if len(pairs) < min_overlap:
                continue
            # mean rather than sum so offsets with different overlap widths
            # stay comparable to each other
            score = sum(log_odds(counts[j])[seq[i]] for j, i in pairs) / len(pairs)
            if best is None or score > best[0]:
                best = (score, off, pairs)
        results[strand] = best
    return results

def build_rows(name, cfg):
    win = json.load(open(cfg["window_json"]))
    counts = get_counts(cfg["release"], cfg["matrix_id"])
    positions = win["positions"]
    window_seq = "".join(p["ref_base"] for p in positions)

    # show what a pure sequence scan would have chosen, so a disagreement with
    # the declared register is visible rather than silent
    proposed = propose_register(window_seq, counts)
    for strand, (score, off, _) in proposed.items():
        print(f"  scan on {strand:<4} strand: motif col 1 -> window pos {off+1:>2}"
              f"   mean log-odds {score:+.2f}")

    # apply the declared register.
    # anchor_col sits on anchor_pos, so motif column j sits on
    # window position anchor_pos + (j - anchor_col)
    shift = cfg["anchor_pos"] - cfg["anchor_col"]
    col_for_pos = {}
    for j in range(1, len(counts) + 1):
        pos = j + shift
        if 1 <= pos <= len(positions):
            col_for_pos[pos] = j
    print(f"  declared  : motif col {cfg['anchor_col']} -> window pos {cfg['anchor_pos']}"
          f"   (cols {min(col_for_pos.values())}-{max(col_for_pos.values())} land in the window)")

    rows = []
    for p in positions:
        pos = p["position"]
        j = col_for_pos.get(pos)
        col = counts[j - 1] if j else None
        consensus = max("ACGT", key=lambda b: col[b]) if col else ""
        rows.append(dict(
            pdb              = win["pdb_id"],
            protein_chain    = win["chain"],
            window_pos       = pos,
            ref_chain        = p["ref_chain"],
            ref_resnum       = p["ref_resnum"],
            ref_base         = p["ref_base"],
            comp_chain       = p["comp_chain"],
            comp_resnum      = p["comp_resnum"],
            comp_base        = p["comp_base"],
            contacted        = p["contacted"],
            motif_strand     = cfg["strand"],
            jaspar_id        = cfg["matrix_id"],
            jaspar_release   = cfg["release"],
            jaspar_col       = j or "",
            jaspar_consensus = consensus,
            jaspar_ic_bits   = round(info_content(col), 2) if col else "",
            # a position is only worth scoring if the protein reads it AND there
            # is a reference column to compare the prediction against
            comparable       = bool(j) and bool(p["contacted"]),
            register_basis   = cfg["basis"],
        ))
    return rows

def main(out_path):
    all_rows = []
    for name, cfg in STRUCTURES.items():
        print(f"\n{name}  ({cfg['matrix_id']}, {cfg['release']})")
        rows = build_rows(name, cfg)
        n = sum(1 for r in rows if r["comparable"])
        cols = [r["jaspar_col"] for r in rows if r["comparable"]]
        print(f"  comparable: {n} of {len(rows)} positions"
              f"  (motif columns {min(cols)}-{max(cols)})" if cols else "  comparable: 0")
        all_rows += rows

    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0]))
        w.writeheader()
        w.writerows(all_rows)
    print(f"\nwrote {out_path}  ({len(all_rows)} rows)")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", "--out", default="results/member1/position_map.csv")
    main(ap.parse_args().out)
