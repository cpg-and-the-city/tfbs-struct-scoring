# task 1.1

import os
from pyjaspar import jaspardb

out_dir = "data/jaspar"
os.makedirs(out_dir, exist_ok=True)

# (label, pdb chain, release, matrix id, role)
# collect 2014 versions because farrel et al. used jaspar 2014
motifs = [
    ("exd", "1B8I:B", "JASPAR2014", "MA0222.1", "farrel reproduction"),
    ("exd", "1B8I:B", "JASPAR2026", "MA0222.2", "current"),
    ("HNF1A", "1IC8:A", "JASPAR2014", "MA0046.1", "farrel reproduction"),
    ("HNF1A", "1IC8:A", "JASPAR2026", "MA0046.3", "current"),
    # no hoxb13 matrix in the 2014 core collection, first appears in 2016
    ("HOXB13", "5EF6", "JASPAR2016", "MA0901.1", "earliest available HOXB13"),
    ("HOXB13", "5EF6", "JASPAR2026", "MA0901.3", "current"),
]

rows = []
for label, chain, release, matrix_id, role in motifs:
    m = jaspardb(release=release).fetch_motif_by_id(matrix_id)
    # save the raw counts in jaspar format, one file per matrix
    path = os.path.join(out_dir, f"{matrix_id}_{label}.jaspar")
    with open(path, "w") as f:
        f.write(format(m, "jaspar"))
    rows.append([label, chain, matrix_id, release, role, m.data_type,
                 ",".join(m.species), str(m.length), str(m.consensus), path])

# provenance note as a tab-separated table
header = ["tf", "pdb_chain", "matrix_id", "release", "role", "data_type",
          "species_taxid", "length", "consensus", "file"]
with open(os.path.join(out_dir, "provenance.tsv"), "w") as f:
    f.write("\t".join(header) + "\n")
    for r in rows:
        f.write("\t".join(r) + "\n")

for r in rows:
    print("\t".join(r[:9]))
