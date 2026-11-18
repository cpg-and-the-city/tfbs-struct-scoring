# Member 3: hydrogen-bond model (task 3.1 decision note)

**Decision (Nov 18):** implement the paper's hydrogen-bond energy directly in Python (`src/hdscore`)
rather than running ProFlex/FIRST. Model identifier: `hb_farrel_first_v0`.

**Why:** Member 2's pipeline already adds hydrogens (Amber tleap) and minimizes, so scoring those
coordinates directly avoids a second hydrogen-placement step, a different file format, and an extra
install. Every contact's distances, angles, and energy are exported, so each result can be traced to
its bonds. Because this is our own implementation and not FIRST output, the identifier above names it.

## Energy

    E_HB = V0 [5 (d0/d)^12 - 6 (d0/d)^10] F(theta, phi, gamma)      V0 = 8 kcal/mol, d0 = 2.8 A

| Symbol | Definition |
|---|---|
| d | donor–acceptor heavy-atom distance |
| theta | donor–H···acceptor angle |
| phi | H···acceptor–base angle; base = acceptor's bonded heavy atom, or the midpoint of its two heavy neighbours (ring N, ether O) |
| gamma | angle between the donor and acceptor sp2 planes, 0–90° |

With f(theta) = cos²θ · exp(−(π−θ)⁶):

| Donor | Acceptor | F |
|---|---|---|
| sp3 | sp3 | f(θ) cos²(φ − 109.5°) |
| sp3 | sp2 | f(θ) cos²φ |
| sp2 | sp3 | f(θ)² |
| sp2 | sp2 | f(θ) cos²(max[φ, γ]) |

## Choices to confirm before freezing (Nov 24)

1. **Angular forms** are the commonly cited FIRST/Dahiyat forms. They have not yet been checked against
   the primary sources (Dahiyat, Gordon & Mayo 1997; Jacobs et al. 2001).
2. **The sp2–sp2 `max`** is read as the larger deviation from ideal geometry (φ → 180°, γ → 0°), so
   F uses min(cos²φ, cos²γ). Taking the literal maximum of the two angles always selects φ.
3. **Eligibility cutoffs** (pilot values, in `config.yaml` → `scoring.hbond`): D···A ≤ 3.6 Å,
   H···A ≤ 2.7 Å, θ ≥ 90°, φ ≥ 90°.
4. **Typing:** hydroxyls (Ser, Thr, Tyr) are sp3 donors and acceptors. Phosphate oxygens are sp2
   acceptors. O3′, O4′ and O5′ are sp3 acceptors. A His ring N is a donor if it carries H in the file,
   and an acceptor otherwise. See `src/hdscore/chem.py` for the full tables.
5. **Counting:** each (donor, acceptor) pair is counted once, using the hydrogen with the lowest energy.
   Bifurcated bonds count separately. Protein–protein and DNA–DNA bonds are excluded. Salt bridges get
   no special treatment.
6. **Repulsion:** contacts shorter than about 2.6 Å give positive energy, and those values are kept. A
   clashing substitution is therefore penalized, not ignored.

## Scope and preparation

- Protein: the target chain, restricted to the `structures` residue range in `config.yaml` (1IC8:A uses
  residues 199–279, the homeodomain only).
- DNA: the 8 bp window from `results/member2/windows/{pdb}_{chain}.json`, both strands.
- Hydrogens: used as Member 2 placed them. Attached H atoms and bonded neighbours are found from
  coordinates, so hydrogen naming does not matter. Heavy atoms are never moved.
- Substituted bases are **not re-minimized** after substitution. About half of the builds carry
  `build_status = clash`, and their scores are kept with that flag (see `scores.csv`).

## Outputs (`make score` → `results/member3/`)

- `scores.csv`: one row per `build_id`. Columns include `hb_base`, `hb_backbone`, `hb_total`,
  `*_minus_native`, `status` (`ok` / `incomplete` / `failed`) and `failure_reason`.
- `contacts.csv`: one row per bond, with atoms, d, θ, φ, γ, F, radial energy and energy.
- `run_metadata.json`: parameters, units, selections, input SHA-256 hashes, versions and git commit.

Statuses: `failed` means no score (missing file, no hydrogens, or a bad selection). `incomplete` means a
score was computed but an interface donor lacks H, a residue is untyped, or bond geometry is undefined.

## Still to do

- 3.3: native check on the real structures (Arg258→G in 1B8I:B, Lys273→G in 1IC8:A).
- 3.5: methyl contact and clash term. The columns already exist in `scores.csv` and are empty for now.
