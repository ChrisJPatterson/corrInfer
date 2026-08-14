# Spearman variance estimators: what the primary sources say

**Date:** 2026-08-13 · **Package:** corrInfer 0.31.41 · **Bears on:** OPEN-24, OPEN-26, P.1.A
**Sources read:** Bonett & Wright (2000) *Psychometrika* 65(1):23–28; Ruscio (2008) *JMASM* 7(2):417–436;
Caruso & Cliff (1997) *Educ. Psychol. Meas.* 57(4):637–654 (OCR'd from scan — see §6)
**Status:** high-ρ measurement complete (LONI R 4.5.0, c2001, B = 100,000 × 18 cells).
Literature and measurement are now integrated — see §7.

---

## 1. The three estimators, as published

Ruscio (2008) Eqs. 5–7 state all three in one place, which resolves the naming
confusion in OPEN-24 definitively:

| | σ²(z_rS) | source |
|---|---|---|
| **F** | `1.06 / (N-3)` | Fieller, Hartley & Pearson 1957 |
| **CC** | `1/(N-2) + z_rS / (6N + 4√N)` | Caruso & Cliff 1997 |
| **BW** | `(1 + r_S²/2) / (N-3)` | Bonett & Wright 2000 |

All three are **variances**. This is the third independent confirmation that
Fieller's 1.06 is a variance and not an SE inflation, and it closes the retraction
recorded in OPEN-24. Ruscio characterises all three as ad hoc adjustments to
`1/(N-3)`, each of which performed well under the conditions its own authors studied
— which is the correct frame for the whole question.

**Implementation note.** Ruscio's Eq. 6 uses `z_rS`, not `|z_rS|`; BW's Appendix
writes `|ζ|`. Identical for ρ_S ≥ 0, divergent for negative correlations. Our
`check_spearman_zse_highrho.R` follows BW (`abs(atanh(r))`). If CC is ever
implemented, the sign convention needs deciding against Caruso & Cliff directly —
their paper is a SAGE scan with no text layer and has not yet been read.

## 2. Validation ranges — each formula was only ever tested where it wins

- **Caruso & Cliff** studied ρ_S from .00 to .89, N = 10 to 200, bivariate normal.
  Their formula achieved nominal coverage **over that range**.
- **Bonett & Wright** studied ρ_S from .10 to .95, N = 25 to 200, and report that
  their Eq. 7 held up at large ρ_S where, on their account, the competing estimators turned liberal.

CC's published validation stops at .89. BW's claim of superiority is made at .90–.95,
i.e. **just outside CC's tested range**. The two studies barely overlap where it
matters. That is the gap our high-ρ run is measuring, and it is a real gap rather
than a settled question.

## 3. Accuracy and certifiability are different questions — and they disagree

BW Table 2, n = 200 column, against the P.1 acceptance region (0.940, 0.980):

| θ | F | BW | CC | F | BW | CC |
|---|---|---|---|---|---|---|
| .10 | 95.3 | 95.0 | 95.0 | in | in | in |
| .30 | 95.3 | 95.2 | 95.1 | in | in | in |
| .50 | 94.8 | 95.5 | 95.1 | in | in | in |
| .70 | 94.0 | 95.8 | 94.9 | **OUT** | in | in |
| .80 | 93.1 | 95.6 | 94.4 | **OUT** | in | in |
| .90 | 92.1 | 95.6 | 94.2 | **OUT** | in | in |
| .95 | 91.0 | 95.5 | 93.7 | **OUT** | in | **OUT** |

Mean |coverage − 95| over θ ≤ .90: **F = 1.10, BW = 0.45, CC = 0.28.**

**CC is the most accurate of the three.** This corroborates our own measurement over
ρ_S ≤ 0.5 (mean |ratio−1|: CC 0.0064, BW 0.0120, F 0.0163) and extends it to θ = .90.

**But accuracy is not what P.1 certifies.** Under `δ_under = 0.01, δ_over = 0.03` the
acceptance region is (0.940, 0.980), and CC errs in the *expensive* direction:

- BW's minimum margin to the 0.940 floor over θ ≤ .90 is **+1.0 pp**
- CC's minimum margin to the same floor is **+0.2 pp**

CC hugs the floor. A cell whose true coverage is 94.2 needs an enormous B to certify
and fails outright if the truth is 93.9. BW, over-covering by 0.5–0.8 pp, sits in the
most comfortable part of the region — the effect quantified in OPEN-26, where the
acceptance region's midpoint is 0.960 rather than 0.950.

**So the honest summary is: BW is the wrong formula and the right choice.** Swapping
spearman's default to CC would make the point estimates better and the certifications
worse. That trade-off should be stated explicitly in the P.1.A write-up rather than
resolved silently in either direction.

## 4. The ordinal result — this is the one with campaign consequences

Ruscio's own study is on **ordinal** data (4- and 5-category variables, N = 25–100,
176 cells), not continuous. Proportion of cells where coverage stayed within control
limits:

| method | within limits |
|---|---|
| bootstrap | **90%** |
| Caruso & Cliff | 67% |
| Fieller et al. | 64% |
| **Bonett & Wright** | **56%** |

**On ordinal data the ordering inverts and BW is the worst of the three analytic
formulas.** Ruscio also reports that the analytic methods erred liberal two to three
times as often as conservative, with most deviations exceeding even the α = .001
control limit, and that coverage worsened as ρ_S grew.

corrInfer uses BW as spearman's default for **all** data, continuous or not, and the
P.1 manifest includes discrete and ordinal DGPs. On the strength of this paper those
cells should be expected to under-cover — the expensive direction — and BW's
conservatism, which rescues it on continuous data, does not transfer.

**This is a prediction for the campaign, registered before the relevant cells run:**
spearman on ordinal DGPs will under-cover and a material fraction will fail P.1.A on
the `δ_under` side. If they instead certify cleanly, either our ordinal DGPs are
closer to bivariate normal than Ruscio's, or the discretisation in `sim_functions.R`
is not producing genuine ordinal ties.

## 5. A methodological discrepancy worth resolving

Ruscio constructs the CI with the **t distribution**, df = N − 2 (his Eq. 4),
following Woods (2007). BW's Eq. (2) uses the **normal** quantile. corrInfer follows
BW and uses `qnorm`.

At N = 30 this is not cosmetic: `t(28, .975) = 2.048` against `z = 1.960`, a 4.5%
wider interval. Part of the coverage difference between the two papers is this choice
rather than the variance formula. corrInfer is consistent with the source it cites,
so nothing needs changing — but any comparison of our numbers against Ruscio's tables
must account for it, and it should not be mistaken for a variance-formula effect.

---

## 6. Caruso & Cliff read directly — the formula is a curve fit, not a derivation

The project copy is an 18-page SAGE scan with no text layer. Rasterised at 300 dpi and
OCR'd (tesseract 5.3.4, 7,340 words, clean). Two things settle, and one of them
overturns §3's reasoning.

*(Aside: Caruso and Cliff were both at the University of Southern California.)*

### 6.1 The sign convention is settled: it is |z|

Caruso & Cliff state it in prose while motivating the term — they wanted a quantity
that grows with the correlation, and chose **the absolute value of the sample z
transform** in the numerator of the addition. BW's Appendix (`|ζ|`) is faithful.
**Ruscio's Eq. 6 drops the bars and is a transcription slip.** Our
`abs(atanh(r))` in `check_spearman_zse_highrho.R` is correct as written, and this
question needs no further work.

Note also that it is the **sample** z transform — CC is a plug-in at the estimate,
exactly as BW is. The convexity mechanism recorded as Q5 in OPEN-24 applies to CC too.

### 6.2 Equation 11 has no asymptotic justification at all

The paper is explicit about how the formula was built. The root term was changed from
`1/(n-3)` to `1/(n-2)` to *lower* the estimate where ρ_S is small; an addition was then
bolted on to *raise* it where ρ_S is large; and for the denominator of that addition the paper
states plainly that **"It was empirically determined that f(n) = 6n + 4√n worked best."**

That is a curve fit. Equation 11 is not derived from the sampling distribution of r_S —
it is three free choices tuned until the residual biases in one simulation had, by their
assessment, been all but removed. The simulation it was tuned on:

| | Caruso & Cliff 1997 | Bonett & Wright 2000 | **this campaign** |
|---|---|---|---|
| replicates | **2,000** | 20,000 | **100,000** |
| non-null cells | 15 | 28 | 18 per grid |
| ρ_S values | .29 .43 .58 .73 .89 | .1 .3 .5 .7 .8 .9 .95 | 0 .3 .5 / .7 .8 .9 |
| n values | **10, 50, 200** | 20, 50, 100, 200 | 30, 50, 80, 120, 200, 500 |
| coverage reported to | **2 dp** | 1 dp | 4 dp |

Their Table 2 reports coverage as `.95`, `.94`, `.96` — two decimals — and their own
note concedes that **differences below .01 are not resolvable at 2,000 replications**.
So their claim of nominal coverage means *rounded to 95% at two decimal places*.
Our Wilson half-width at B = 100,000 is ≈0.14 pp: **we resolve roughly 50× finer than
the data the formula was fitted to.**

(For completeness: Fieller's 1.06 is empirical too. CC describe it as having been arrived at
by simulation rather than derivation — so none of the three estimators is
an asymptotic result. All three are fits. BW's at least has a functional form,
`1 + ρ²/2`, that is motivated rather than searched.)

### 6.3 What this does to the recommendation

§3 concluded that CC is the most accurate but the least certifiable. That still holds,
but the accuracy finding now needs a heavy caveat: **CC was fitted to bivariate normal
data, and every measurement showing it to be accurate on bivariate normal data — BW's
Table 2 column C, and our own ρ_S ≤ 0.5 result — is in-sample performance.** A curve
fitted to a DGP performing well on that DGP is not evidence of correctness; it is
evidence that the fit converged.

Two independent grounds now argue against adopting CC, and they do not depend on each
other:

1. **Certifiability** (§3) — CC errs toward the expensive floor, minimum margin +0.2 pp
   against BW's +1.0 pp.
2. **Provenance** (§6.2) — CC is a three-parameter fit to 15 cells at B = 2,000, with
   no asymptotic backing and no validation outside bivariate normal.

Ruscio's ordinal result (§4) is the exception that proves the point: **off** the DGP it
was fitted to, CC's advantage over BW shrinks to 67% vs 56%, and both are beaten
outright by the bootstrap at 90%.

**This strengthens rather than changes the recommendation: keep BW, and record why.**

## 7. The measurement, run against the literature

`check_spearman_zse_highrho.R`, ρ_S ∈ {0.7, 0.8, 0.9}, joined to the earlier
ρ_S ∈ {0, 0.3, 0.5} grid. Both runs B = 100,000 per cell on LONI R 4.5.0.
Measured Fisher-scale inflation, pooled over n = 30…500:

| ρ_S | measured | BW | SD/BW | **SD/CC** | implied c |
|---|---|---|---|---|---|
| 0.00 | 1.00013 | 1.00000 | 1.00013 | 1.00734 | — |
| 0.30 | 1.01316 | 1.02225 | 0.99111 | 0.99734 | 0.294 |
| 0.50 | 1.03317 | 1.06066 | 0.97408 | 0.99982 | 0.270 |
| 0.70 | 1.07426 | 1.11580 | 0.96277 | **1.01394** | 0.314 |
| 0.80 | 1.10083 | 1.14891 | 0.95815 | **1.02656** | 0.331 |
| 0.90 | 1.13341 | 1.18533 | 0.95620 | **1.03216** | 0.351 |

**CC turns liberal, and §6 predicts the shape of it.** `SD/CC` crosses 1.00
between ρ_S = 0.5 and 0.7 — earlier than we predicted — and reaches 1.032 at 0.9,
i.e. CC understates the true sampling SD by 3.2% there. But look at the profile
across the whole range: **0.7% off at the null, accurate at 0.3–0.5, 3.2% off at
0.9.** Best in the middle of the grid it was fitted to, degrading at both edges.
That is the signature of an in-sample fit, and it is what §6.2 predicts from the
provenance alone. BW's stated reason for rejecting CC reproduces.

**BW's error grows and then plateaus.** `SD/BW` falls monotonically to ≈0.956 and
levels off from ρ_S = 0.7 onward: BW's SE is roughly 4.4% too large across the
whole upper range.

**Two errors of opposite sign partially cancel — and the certification depends on
it.** An SE 4.4% too large would on its own give coverage near 96.0%. Observed
coverage at ρ_S = 0.9 is 95.64%. The difference is a second, opposite effect:
the residual `observed − 2Φ(1.96·zse/SD) + 1` runs **+0.0018 at ρ_S = 0, through
zero near 0.5, to −0.0032 at 0.9** — monotone in ρ_S, and attributable to
`atanh(r_S)` departing from normality as ρ grows. **BW's conservatism is being
partly consumed by a non-normality penalty.** Nothing guarantees that balance
holds off bivariate normal, which is precisely the regime §4 flags.

All 18 high-ρ cells CERTIFY, coverage 0.9544–0.9584. Together with the low-ρ grid,
**spearman certifies at all 36 cells from ρ_S = 0 to 0.9.**

**The functional form is wrong, not just the constant.** The implied `c` in
`sqrt(1 + c·ρ²)` runs 0.294 → 0.270 → 0.314 → 0.331 → 0.351. Non-monotone, so no
single constant fits, and BW's `c = 0.5` is too large everywhere. This is the
argument for obtaining David & Mallows (1961), the exact non-null variance, rather
than fitting another curve.

## 8. The ordinal prediction, tested and refuted

`check_spearman_ordinal_coverage.R`, LONI R 4.5.0, B = 40,000 × 16 cells,
K ∈ {4, 7}, ρ_P ∈ {0.4, 0.7}, n ∈ {30, 50, 100, 200}. Ties are genuine: 77–98% of
observations tied. The estimand is the **grade correlation of the discretised
table**, computed analytically from the bivariate normal CDF, since discretising
moves the population Spearman (e.g. continuous ρ_S = 0.3846 becomes 0.3474 at
K = 4). The script asserts that identity against a 2,000,000-draw simulation before
running anything and stops if it fails; it agreed to 5e-4.

**All 16 cells CERTIFY. Zero under-cover.** Pooled coverage:

| pool | coverage | SE |
|---|---|---|
| K = 4 | 0.95501 | 0.00037 |
| K = 7 | 0.95668 | 0.00036 |
| ρ_P = 0.4 | 0.95393 | 0.00037 |
| ρ_P = 0.7 | 0.95777 | 0.00036 |
| **overall** | **0.95585** | — |

Against the continuous grid's 0.951–0.958, this is **indistinguishable**. P1, P2 and
P3 all fail. Worse for the prediction, the ρ effect runs the *wrong way*: coverage
is HIGHER at ρ_P = 0.7 than 0.4 (+0.0038, z = 7.5, p = 7e-14), the same direction as
on continuous data, where §7 attributes it to BW's conservatism. The K effect exists
but is tiny and also conservative-leaning (K = 4 lower by 0.0017, z = 3.3).

### Why the refutation is narrow, and what it does not license

Ruscio's estimand is not the explanation — he built 100,000-case finite populations
and computed ρ_S within them, matching design values to within .005. That was my
first hypothesis and it is dead.

The real difference is the **marginals**. Ruscio used three types across his design,
with the Woods conditions drawn from empirical data and *generally asymmetric*. This
run discretised a bivariate normal at **equal-probability cuts** — uniform marginals
over a normal copula. **That is the most benign corner of his design space, and it
is the only corner tested here.**

This matters concretely, because `corrInferMC/generate_dgps.R:283` offers three
threshold styles:

```
balanced    = qnorm(seq_len(K-1)/K)                    <- what was tested
mild_skew   = qnorm(seq(0.1, 0.9, length.out = K-1))   <- untested
severe_skew = qnorm(c(0.60, seq(0.65, 0.90, ...)))     <- untested
```

**The campaign will run all three.** So the correct statement is: spearman's ordinal
coverage is sound under `balanced` cuts, and Ruscio's result remains untested against
`mild_skew` and `severe_skew`, which are the conditions his finding actually speaks
to. Extending this run across `thresh_style` is the obvious follow-up and should
happen before P.1.A's ordinal cells are read as certified.

## Recommended actions

1. **No change to spearman's default.** BW stays, on three grounds now: certifiability
   under asymmetric margins (§3), CC's provenance as an in-sample fit (§6), and the
   measurement confirming CC turns liberal above ρ_S ≈ 0.6 (§7). Not accuracy — CC is
   more accurate over 0.3–0.5, and that should be recorded rather than buried.
2. **Record CC as the more accurate estimator** in the OPEN-24 entry, with the
   floor-margin argument for why it is nonetheless not adopted.
3. **Un-alias `method = "Fieller"`.** Three sources now treat F and BW as competing
   estimators. Collapsing them is indefensible, and F is measurably the worst of the
   three above θ = .5 — which is itself a result worth being able to reproduce.
4. ~~Read Caruso & Cliff directly~~ **DONE (§6).** Sign convention is `|z|`; our
   implementation is correct. Do **not** implement CC as a method: it is a curve fit to
   15 cells at B = 2,000 with no asymptotic justification, and it errs toward the
   certification floor. If a better estimator is wanted, the bootstrap is the candidate
   the literature actually supports (Ruscio: 90% vs 56–67%).
5. ~~Flag the ordinal risk~~ **TESTED AND REFUTED under `balanced` cuts (§8).** The
   risk is not retired: re-run `check_spearman_ordinal_coverage.R` across
   `thresh_style` ∈ {`balanced`, `mild_skew`, `severe_skew`} before P.1.A's ordinal
   cells are treated as certified. Asymmetric marginals are the regime Ruscio's
   result actually concerns and the only one still unmeasured.

## Open questions the literature does not answer

- Nobody reports the **sampling SD directly** — all three papers report coverage only.
  Our `SD_obs` columns are, as far as these sources go, new measurements.
- No source covers `0.5 < ρ_S < 0.7` at the resolution we ran, which is exactly where
  our measurement puts CC's crossover. Worth a targeted grid if CC is ever revisited.
- BW's Table 2 and Ruscio's tables both use B = 20,000 or less. Our B = 100,000 gives
  roughly 2.2× tighter intervals, which is why our low-ρ run could resolve a 0.25 pp
  difference that BW's own table could not.
