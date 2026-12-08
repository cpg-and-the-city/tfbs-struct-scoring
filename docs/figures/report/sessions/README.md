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
| `P3a_5EF6_top_methyl` | the top-strand methyl sits **deeper** in the pocket |
| `P3b_5EF6_bottom_methyl` | the bottom-strand methyl sits **at the rim** of the same pocket |

P1 and P2 are a comparison, so they are styled identically on purpose — any
styling difference between them would be read as a result. Try to frame them
from similar angles too.

The dashes carry **H···A distances** (1.8–2.0 Å), not the bond energies in
Table/Figure F4. Do not conflate them in the caption: F4 reports ProFlex
energies, these are geometry.

## P3a and P3b: read this before captioning them

They are **two views of one scene**, differing only in which methyl is picked
out in orange. Frame them from the same angle if you can — they are a
comparison, and a difference in viewpoint would be read as a result.

**Both methyls are buried.** Top 15.55 Å², bottom 10.57 Å² (relaxed starts,
`results/part2/two_template/burial_sites.csv`). The result is 15.6 against
10.6, *not* buried-versus-free. An earlier version of this figure turned the
surface off for the bottom panel, which would have argued something the
numbers do not support. Do not caption them as "buried vs solvent-exposed".

What carries the claim is **depth**: the top methyl sits inside the pocket and
is seen through the surface, the bottom one sits at the rim and is drawn in
front of it. The surface is 40 % transparent so this is visible at all.

There is deliberately **no highlight on the contacting protein atoms**.
Colouring the nonpolar atoms within 5 Å of each methyl read backwards: the top
methyl's neighbours are buried, so their patch is small and mostly hidden,
while the bottom methyl's sit on the visible rim and paint a large one. The
figure then suggested the bottom strand had more contact. The numbers belong
in the caption and in F7, not in a surface patch.
