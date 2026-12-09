# ChimeraX sessions for the report structure panels

Built by `make report-sessions`. Two sessions, each holding **both members of a
comparison**, so one camera serves both panels and the viewing angle is
identical by construction rather than by eye.

| Session | Panels | The claim each carries |
|---|---|---|
| `P12_contacts_aligned.cxs` | P1, P2 | Arg258 puts **two separate donor nitrogens** on the guanine edge; Lys273 has **one amine stretching for both acceptors** |
| `P3_methyls_one_scene.cxs` | P3a, P3b | the top-strand methyl sits **deeper** in the pocket than the bottom-strand one |

## How to use one

1. Open the `.cxs` (double-click, or `open <file>.cxs`).
2. Orient and zoom **once**. Both panels of the pair use this camera.
3. Run a toggle, save, run the other toggle, save:

       panelP1
       save <repo>/docs/figures/report/P1_1B8I_B_contact.png width 2400 height 1800 supersample 3
       panelP2
       save <repo>/docs/figures/report/P2_1IC8_A_contact.png width 2400 height 1800 supersample 3

   and for the other session, `panelP3a` / `panelP3b` into
   `P3a_5EF6_top_methyl.png` and `P3b_5EF6_bottom_methyl.png`.

   `panelBoth` in the contacts session shows both structures at once, which is
   useful for choosing an angle that suits them both.

4. Re-save the session over itself to keep your orientation.

2400 x 1800 is 8 inches at 300 dpi. Keep the filenames — the figure table in
`docs/report_outline.md` and the report prose refer to them. Re-running
`make report-sessions` rebuilds from scratch and discards a saved orientation,
so export the PNGs first.

## P1 / P2 — what the alignment does

The two homeodomains are superimposed with `matchmaker #2/A to #1/B`, so the
arginine and the lysine sit in the same frame of reference. They occupy the
structurally equivalent position on helix 3, which is the premise of comparing
them at all. Their DNA duplexes overlap once aligned, so show one model at a
time — that is what the toggles do.

The dashes carry **H···A distances** (1.8–2.0 A), not the bond energies in F4.
Do not conflate them in the caption: F4 reports ProFlex energies, these are
geometry.

## P3a / P3b — read this before captioning them

**Both methyls are buried.** Top 15.55 A^2, bottom 10.57 A^2 (relaxed starts,
`results/part2/two_template/burial_sites.csv`). The result is 15.6 against
10.6, *not* buried-versus-free. An earlier version turned the surface off for
the bottom panel, which would have argued something the numbers do not
support. Do not caption them as "buried vs solvent-exposed"; the honest
wording is **deeper vs at the rim**, with the two numbers.

What carries the claim is depth: the top methyl sits inside the pocket and is
seen through the surface, the bottom sits at the rim and is drawn in front of
it. The surface is 40 % transparent so this is visible at all.

There is deliberately **no highlight on the contacting protein atoms**.
Colouring the nonpolar atoms within 5 A of each methyl read backwards: the top
methyl's neighbours are buried, so their patch is small and mostly hidden,
while the bottom methyl's sit on the visible rim and paint a large one. The
figure then suggested the bottom strand had more contact. The numbers belong
in the caption and in F7, not in a surface patch.

## Why `color ... surfaces` then `transparency`

`color` with a surface target resets the surface alpha, so transparency has to
be re-applied after every colour change. That is why it sits inside each P3
toggle rather than being set once.
