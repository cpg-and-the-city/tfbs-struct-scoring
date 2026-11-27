"""hdmotif: Member 4 stand-in baseline, motif construction and comparison.

Two pieces, matching tasks 4.2 and 4.3 of the project plan:

* ``baseline`` -- a geometric residue/base contact score standing in for the multibody
  knowledge-based potential of Farrel et al. (2016), whose implementation was not released.
* ``matrix`` / ``motif`` -- per-position score matrices and the 4**8 enumeration that turns
  them into a predicted binding motif under the independence assumption.

Sign convention follows ``hdscore``: energies are in kcal/mol and more negative is more
favourable, so a baseline column and a hydrogen-bond column can simply be added.
"""

BASES = ("A", "C", "G", "T")
WINDOW_SIZE = 8
