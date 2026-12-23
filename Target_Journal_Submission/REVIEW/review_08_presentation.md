# Review round 8 — Reviewer #8, presentation, figures and accessibility

**Angle.** I read the figures before the text, as most readers do. A figure that argues
against its own paper, or that cannot be read in print, is a defect of the same order as a
wrong number.

---

## R8.1 (MAJOR) The coverage figure argued against the paper's own conclusion

**Finding.** Figure 7 (then Figure 6) used an accent colour to highlight the **assembled**
procedure, labelled "Next-cohort PI (proposed)", in both panels. But §3.4 concludes that
this procedure is **not** recommended: it buys 0.7 percentage points of coverage for 27%
extra width, and the paper's recommendation is the simple $t$ prediction interval.

So the paper's most-read figure visually promoted the method the paper tells you not to
use, and called it "proposed" when the paper proposes nothing. A reader skimming the
figures would take away the opposite of the conclusion.

**Fix applied.** A named constant `RECOMMENDED_PROCEDURE = "naive_pi"` now drives the
accent, with a comment at its definition explaining that accenting `ncpi` would make every
coverage figure argue against the paper. The label is now "Next-cohort PI (assembled; not
recommended)" in both the figures and the tables, and the panel title reads
"(orange = recommended)" so the accent is self-explaining.

---

## R8.2 (MAJOR) The power figure plotted a heterogeneity level the text never uses

**Finding.** `fig_power` chose its heterogeneity level as `taus[len(taus) // 2]` — the
median of the grid, which is $\tau_d = 0.050$. Every number in §3.6 is calibrated to the
$\tau_d = 0.0219$ **measured in this corpus**. The figure and the text therefore disagreed
throughout: a reader checking the MDE of 0.195 against the panel would not find it.

**Worse, the error had propagated into the prose.** §3.6 stated the random-effects test's
type-I error as "0.001 at $K=3$, reaching the nominal 5% only at $K \ge 30$". Both figures
came from $\tau_d = 0.050$. At the measured $\tau_d = 0.0219$ the true values are **0.000
at $K=3$** (0 of 2000 null datasets rejected), 0.013 at $K=8$, 0.041 at $K=30$ and 0.044 at
$K=50$ — it **never** reaches nominal anywhere in the grid.

**Fix applied.** The figure is pinned to the measured value with a comment recording why
the median-of-grid default was wrong, and its title names the value. §3.6 is corrected to
the true numbers, and the conclusion is sharpened accordingly: a test that never rejects is
not conservative, it is uninformative. Five new audit claims pin these values.

---

## R8.3 (MAJOR) A generated figure was never cited, and the numbering did not follow citation order

**Finding.** Scanning callouts in order gave: 1, 2, 10, 3, 4, 6, 7, 8, 9, 13, 11, 12.
Two problems. **Figure 5 was never cited at all** — an orphaned figure, which journals
return at the technical-check stage. And the numbering did not ascend, so a reader
following the text jumps backwards and forwards.

**Fix applied.** The orphan (the CI-versus-PI width comparison) is now cited in §3.2, where
the 2.29 median width ratio it illustrates is first quantified — it earns its place rather
than being cited to tick a box. All thirteen figures were then renumbered into citation
order, which is now strictly 1…13, and `figures/figure_manifest.csv` records the mapping
from each generated file to its submission name (`Figure1.pdf` …), so the packaging step
cannot get it wrong by hand.

---

## R8.4 (MODERATE) Label collision, and a title overrunning its neighbour

**Finding.** In the coverage figure the "nominal 95%" annotation sat on the title line and
collided with it. After the R8.2 fix, the power figure's longer left title overran into the
right panel's title.

**Fix applied.** The annotation moved below the axis; both power titles shortened and set
at 9 pt. Verified by rendering and inspecting the PNGs, not by reading the code.

---

## R8.5 Accessibility checks, run rather than asserted

- **Colour-vision deficiency: PASS on all six checks** of the palette validator
  (`#0072B2, #009E73, #D55E00, #6A3D9A, #CC79A7, #8C6D1F`, light surface): lightness band,
  chroma floor, CVD separation (worst adjacent pair ΔE 11.0 deutan, 8.6 tritan),
  normal-vision floor (worst 18.7), and contrast ≥ 3:1.
- **Greyscale: a real collision, already mitigated.** Blue `#0072B2` and olive `#8C6D1F`
  differ by only **0.014** in relative luminance and merge when printed in black and
  white. This is acceptable here only because every multi-series plot also varies marker
  and line style, so identity is never colour-alone. Rather than rely on that holding, a
  new test pins `len(PALETTE) == len(MARKERS) == len(LINESTYLES)` and their uniqueness,
  with a docstring recording the luminance collision — so adding a seventh colour without
  a seventh marker fails the suite instead of silently making the figures unprintable.

---

## Verdict for this round

Three major defects: a figure that contradicted the paper's recommendation, a figure
plotted at the wrong heterogeneity level whose error had already propagated into the prose
(two corrected numbers in §3.6), and an uncited figure with non-monotonic numbering. All
fixed and verified by rendering and looking. Palette passes CVD validation; the greyscale
collision is real, mitigated by secondary encoding, and now protected by a test.
