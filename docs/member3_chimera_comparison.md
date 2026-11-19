# Comparison: how the structure is prepared (Amber vs Chimera, trimmed vs full, minimization length)

**Summary:**
- **Amber gives the same answer whether or not the partner proteins are kept.** Member 2's
  trimmed setup is fine.
- **Chimera 1.8 (the paper's tool) agrees with Amber on 1B8I's base contacts**, but adds many more
  bonds to the DNA backbone.
- **On 1IC8, Chimera keeps the key base contacts only when the second HNF1α copy is present.** With
  the full crystal complex (both copies), Chimera roughly matches Amber. With chain A alone, trimmed
  or not, both 1IC8 base contacts collapse. Amber keeps them in every setup.
- **200 minimization steps is the right length.** Running longer makes the structure drift and the
  contacts fade.

← [Overview](member3_overview.md) · Data: `results/member3/comparisons/` · Scripts:
`scripts/amber_full_complex.py`, `scripts/chimera_minimize.py`, `scripts/compare_preparations.py`

## What this means for the main pipeline
- Member 2's **Amber** setup (trimmed, chain A only) is robust: trimming changes nothing.
- The setup closest to the paper's text, **Chimera 1.8 on the full crystal complex**, gives similar
  1IC8 results, including Lys273 → guanine at −1.3 (Amber −1.2). So switching tools would not change
  the paper check, but **Chimera must not be run on a single chain**.
- Amber is ~50× faster here (2.5 min vs about 2 h for the full 1IC8 complex), so keeping Amber is the
  practical choice; this comparison documents that the choice doesn't drive the result.

## Why compare preparations?
The paper adds hydrogens and minimizes in **Chimera 1.8**. Member 2 uses **Amber**, keeps only the
target protein chain, and replaces the window bases with idealized ones. The paper doesn't say whether
it kept partner proteins. So we asked: do these choices change the hydrogen-bond scores?

## Results (ProFlex, kcal/mol; more negative = stronger)

| Preparation | 1B8I base / total | Arg258 → G20 | 1IC8 base / total | Lys273 → G304 | Asn270 → A416 |
|---|---|---|---|---|---|
| Amber, trimmed (Member 2) | −21.2 / −26.5 | −11.2 | −11.4 / −22.0 | −1.2 | −10.2 |
| **Amber, full crystal complex** | −20.1 / −26.8 | −11.5 | −13.7 / −24.2 | −1.2 | −12.5 |
| Chimera 1.8, trimmed | −21.7 / −39.4 | −8.3 | **−2.2** / −12.7 | −0.6 | **−1.6** |
| Chimera 1.8, chain A + DNA (untrimmed) | – | – | **−2.4** / −12.6 | −0.7 | **−1.7** |
| **Chimera 1.8, full crystal complex** | −23.5 / −42.0 | −9.1 | −8.3 / −19.6 | −1.3 | −7.0 |
| Crystal + hydrogens, no minimization | +51.6 / +38.4 | −3.7 | −7.6 / −14.4 | 0.0 | −7.6 |

*"Trimmed" rows are the minimized structures before Member 2 re-idealizes the window bases, so they
differ slightly from `results/member3/scores.csv`.*

What the rows show:
- **Amber, trimmed vs full:** differences of 0–2 kcal/mol, and all key contacts are kept. Removing
  partner proteins is not a problem.
- **Amber vs Chimera on 1B8I:** similar base contacts (−20 to −23.5). Chimera's totals are much more
  negative because it produces far more bonds to phosphates (−18 vs −7).
- **Chimera on 1IC8 with chain A only, trimmed or not:** both key base contacts collapse (−2.2 and
  −2.4 base totals), while heavy atoms differ from Amber's by only 0.44 Å on average. The cause is
  where Lys273's hydrogens point and how Asn270's side chain rotates. ProFlex and our own scorer
  agree, so it is not a scoring artifact.
- **Chimera on the full 1IC8 complex (both HNF1α copies):** the contacts come back (base −8.3;
  Lys273 −1.3, the same as Amber; Asn270 −7.0, weaker than Amber's −12.5). In Chimera's unrestrained
  vacuum minimization, the second protein copy appears to steady the DNA and chain A. One run per
  setup, so treat this as indicative.
- **No minimization at all:** the crystal has a few very tight contacts (e.g. Arg258–G20 O6 at 2.49 Å)
  that the energy formula penalizes heavily, so some minimization is required.

![Preparations](figures/preparations.png)

*Blue = Amber, orange = Chimera 1.8, gray = no minimization. "–" = not run for that protein. Amber
keeps all three contacts in every setup; Chimera keeps the 1IC8 contacts only in the full complex.*

## How long to minimize

![Minimization length](figures/minimization_length.png)

*Amber, vacuum, no restraints, run for up to 20,000 steps. Panel A: the structure drifts steadily
away from the crystal. Panel B: the key base contacts fade, while bonds to the DNA backbone grow.*

- The paper's 200 steps relieve clashes but are not converged (RMS gradient 1–3 kcal/mol/Å).
- Even 20,000 steps do not converge (gradient 0.11–0.15) because, in vacuum with full charges, the
  charged groups keep collapsing onto each other.
- **So 200 steps is the right choice for this protocol.** Longer minimization destroys the very
  contacts we want to score.
