# Comparison only: run the paper's Chimera protocol on one structure (UCSF Chimera 1.x, Python 2).
# Farrel et al. 2016: add hydrogens in Chimera (1.8), then minimize with 100 steepest-descent steps
# (step 0.02) and 100 conjugate-gradient steps (step 0.02), update interval 10. Force field, solvent and
# restraints are not stated in the paper, so Chimera's defaults are used (minimize runs Dock Prep:
# solvent and lone ions removed, highest-occupancy altlocs, incomplete side chains rebuilt, AMBER charges).
#
# chimera --nogui --nostatus --script "scripts/chimera_minimize.py IN.pdb OUT.pdb [hydrogens-only]"
#   hydrogens-only: remove solvent/ions and add hydrogens, but do not minimize
import sys

import chimera
from chimera import runCommand as rc

inp, out = sys.argv[1], sys.argv[2]
hydrogens_only = len(sys.argv) > 3 and sys.argv[3] == "hydrogens-only"
rc("open %s" % inp)
if hydrogens_only:
    rc("delete solvent")
    rc("delete ions")
    rc("addh hbond true")
else:
    rc("addh hbond true")
    rc("minimize nsteps 100 stepsize 0.02 cgsteps 100 cgstepsize 0.02 interval 10 nogui true")
rc("write format pdb 0 %s" % out)
print("chimera version: %s; hydrogens_only: %s" % (chimera.version.release, hydrogens_only))
