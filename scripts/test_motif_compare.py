import numpy as np
import motif_compare as mc

# ic endpoints
print("ic uniform      ", round(mc.ic([.25, .25, .25, .25]), 6))
print("ic point mass   ", round(mc.ic([1, 0, 0, 0]), 6))
print("ic half-half    ", round(mc.ic([.5, .5, 0, 0]), 6))

# a motif aligned against itself: every column score should equal ic(m)/2
motif = np.array([
    [.25, .25, .25, .25],   # flat flank, ic = 0
    [.90, .05, .03, .02],
    [.02, .02, .02, .94],
    [.03, .03, .90, .04],
    [.05, .75, .15, .05],
    [.25, .25, .25, .25],   # flat flank
])

trimmed, offset = mc.trim_low_ic(motif)
print("\ntrimmed width   ", len(trimmed), "  columns removed from 5'", offset)

res = mc.align(trimmed, trimmed)
expected = mc.ic_profile(trimmed) / 2
print("self column scores", np.round(res["column_scores"], 4))
print("ic(m)/2 expected  ", np.round(expected, 4))
print("match             ", np.allclose(res["column_scores"], expected))
print("strand            ", res["strand"], " offset", res["offset"])
print("correct columns   ", mc.columns_correct(res["column_scores"], len(trimmed)))

# reverse complement should be found as the minus strand
rc = mc.reverse_complement(trimmed)
res_rc = mc.align(trimmed, rc)
print("\nrevcomp strand    ", res_rc["strand"], " score", round(res_rc["score"], 4))

# a shuffled prediction should score far worse
rng = np.random.default_rng(0)
bad = rng.dirichlet(np.ones(4), size=len(trimmed))
res_bad = mc.align(trimmed, bad)
print("shuffled score    ", round(res_bad["score"], 4),
      " correct", mc.columns_correct(res_bad["column_scores"], len(trimmed)))

# evaluate() is the entry point -- same numbers, right denominator, no manual steps
print("\nevaluate on self    ", {k: (round(v, 4) if isinstance(v, float) else v)
                                 for k, v in mc.evaluate(motif, trimmed).items()
                                 if k != "column_scores"})
print("evaluate on shuffled", {k: (round(v, 4) if isinstance(v, float) else v)
                               for k, v in mc.evaluate(motif, bad).items()
                               if k != "column_scores"})


# akl check
print("\nakl self          ", round(mc.akl(trimmed, trimmed), 6))
print("akl vs shuffled   ", round(mc.akl(trimmed, bad), 4))
