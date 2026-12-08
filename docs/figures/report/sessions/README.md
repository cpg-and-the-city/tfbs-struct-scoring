# ChimeraX sessions for the report structure panels

Built by `make report-sessions`. Each has the right structure, colours and
representations and **no camera work** — orientation and zoom are set by hand.

## How to use one

1. Open the `.cxs` (double-click, or `open <file>.cxs` in ChimeraX).
2. Orient and zoom until the panel reads.
3. Save the figure at report resolution:

       save <repo>/docs/figures/report/P1_1B8I_B_contact.png width 2400 height 1800 supersample 3

   2400 x 1800 is 8 inches at 300 dpi. Keep the filename — the figure table in
   `docs/report_outline.md` and the report prose both refer to it.
4. Re-save the session over itself to keep your orientation for next time.

Re-running `make report-sessions` rebuilds from scratch and discards any
orientation you saved, so export the PNG first.

## What each panel has to show

| Session | The claim it carries |
|---|---|
| `P1_1B8I_B_contact` | Arg258's guanidinium puts **two separate donor nitrogens** on the guanine edge |
| `P2_1IC8_A_contact` | Lys273 has **one amine stretching for both acceptors** |
| `P3_5EF6_A_methyl_pocket` | the **top-strand** methyl sits against protein, the bottom one faces solvent |

P1 and P2 are a comparison, so they are styled identically on purpose — any
styling difference between them would be read as a result. Try to frame them
from similar angles too.

The dashes carry **H···A distances** (1.8–2.0 Å), not the bond energies in
Table/Figure F4. Do not conflate them in the caption: F4 reports ProFlex
energies, these are geometry.

## P3 still needs work

It is the weakest of the three. Known issues, in case you want to fix them
while you are in there:

- The blue patch — nonpolar protein atoms within 5 Å of the top methyl, the
  area the burial measure actually sums — is mostly hidden behind the surface
  at the default angle. It may need `surface zone` or a clipping plane.
- The surface competes with the DNA cartoon. Hiding the DNA cartoon near the
  pocket, or raising the surface opacity further, may help.
- Showing both methyls in one view may be asking too much of one panel; two
  sub-views (surface on for the top methyl, off for the bottom) is the
  fallback if it will not come together.
