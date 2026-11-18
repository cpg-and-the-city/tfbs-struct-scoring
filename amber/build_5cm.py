# 5-methylcytosine (5CM) for Amber by analogy: DC (OL21) with H5 replaced by DT's methyl.
# Methyl types/charges from DT (C7 CT -0.2269, H7x HC 0.0770); C5 absorbs the difference so net charge = DC's.
# Run inside the amber conda env: python amber/build_5cm.py
import os
import re
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AMBERHOME = Path(os.environ.get("AMBERHOME", Path(os.sys.executable).parents[1]))
LIB = AMBERHOME / "dat/leap/lib/ff-nucleic-OL21.lib"
METHYL_C, METHYL_H = -0.2269, 0.0770
CC, CH, TETRA = 1.50, 1.09, np.deg2rad(109.47)


def section(name):
    text = LIB.read_text().split(f"!entry.{name} ", 1)[1]
    return [l for l in text.split("\n!")[0].splitlines()[1:] if l.strip()]


atoms = [re.findall(r'"([^"]*)"|(\S+)', l) for l in section("DC.unit.atoms table")]
atoms = [[a or b for a, b in row] for row in atoms]
names = [a[0] for a in atoms]
charge = {a[0]: float(a[7]) for a in atoms}
xyz = dict(zip(names, (np.array(l.split(), float) for l in section("DC.unit.positions table"))))

u = xyz["H5"] - xyz["C5"]
u /= np.linalg.norm(u)
normal = np.cross(xyz["C4"] - xyz["C5"], xyz["C6"] - xyz["C5"])
normal /= np.linalg.norm(normal)
perp = np.cross(normal, u)
c7 = xyz["C5"] + CC * u
hs = [c7 + CH * (-np.cos(TETRA) * u + np.sin(TETRA) * (np.cos(t) * normal + np.sin(t) * perp))
      for t in np.deg2rad([90, 210, 330])]

q_c5 = charge["C5"] + charge["H5"] - (METHYL_C + 3 * METHYL_H)
pos = lambda v: "{ %.4f %.4f %.4f }" % tuple(v)
# only missing term: C4-C5-C5A; copied from DT's C4-C5-C7 (parm10 C -CM-CT)
FRCMOD = """5CM methyl by analogy to thymine
MASS

BOND

ANGLE
CA-C1-CT   70.0      119.70    from C -CM-CT (THY C4-C5-C7), parm10

DIHE

IMPROPER

NONBON

"""
(HERE / "5CM.frcmod").write_text(FRCMOD)
leap = [
    "source leaprc.DNA.OL21",
    "loadamberparams 5CM.frcmod",
    "MC5 = copy DC",
    "remove MC5.1 MC5.1.H5",
    f"set MC5.1.C5 charge {q_c5:.4f}",
    f"c = createAtom C5A CT {METHYL_C}",
    "set c element C",
    "add MC5.1 c",
    "bond MC5.1.C5 c",
    f"set c position {pos(c7)}",
]
for i, h in enumerate(hs, 1):
    leap += [f"h{i} = createAtom H5A{i} HC {METHYL_H}", f"set h{i} element H", f"add MC5.1 h{i}",
             f"bond c h{i}", f"set h{i} position {pos(h)}"]
leap += [
    'set MC5.1 name "5CM"',
    "check MC5",
    "charge MC5",
    "saveoff MC5 5CM.lib",
    "savemol2 MC5 5CM.mol2 1",
    "quit",
]
(HERE / "build_5cm.leap").write_text("\n".join(leap) + "\n")
subprocess.run(["tleap", "-f", "build_5cm.leap"], cwd=HERE, check=True)
print(f"C5 charge {q_c5:.4f}; DC net {sum(charge.values()):.4f}")
