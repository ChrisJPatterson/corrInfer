# corrInfer — reference equations

**Compiled:** 2026-08-14. Numbers in `[n]` refer to `corrInfer_bibliography.md`.

A transcription worksheet. Every standard error, variance and interval expression that `corrInfer` relies on, transcribed from the published source into LaTeX, with the implementing function named alongside it. The purpose is to make the published formula and the shipped code diffable.

**This file is safe to commit.** Mathematical expressions are not copyrightable subject matter; what is protected is an author's prose. Nothing here reproduces source prose. Scanned and OCR'd copies of the underlying articles stay outside the repository.

---

## Transcription discipline

Two fields govern trust, and they are not the same field.

- `transcribed:` the LaTeX has been written.

- `verified:` the LaTeX has been checked character by character against the page image of the source, by eye, and the page number recorded. **Until this says `yes`, the expression is a guess that looks authoritative.**

A transcription that is wrong is worse than one that is absent, because it will pass review. Set `verified: yes` only after looking at the page.

---

## Block template

Copy one block per equation. The `Source` field carries the full citation and the equation number as printed in the source; where the source does not number its equations, use `unnumbered, p. N, following "<short phrase>"` so the location is recoverable.

```
### <measure> — <what the expression is>

- **Source:** Hawkins DL. Using U statistics to derive the asymptotic distribution of
  Fisher's Z statistic. Am Stat. 1989;43(4):235-7. — eq. (3.1), p. 236
- **Implements:** `R/<file>.R` -> `<function>()`
- **Estimand:** <parameter estimated>
- **Assumptions:** <null/non-null, distributional, large-sample>
- **transcribed:** no
- **verified:** no

$$
<latex>
$$

*Notes:* <divergences between the published form and the implementation, and why>
```

Display maths uses `$$...$$`, which renders on GitHub and survives pandoc conversion to PDF. GitHub also accepts a ```` ```math ```` fence, but `$$` is the more portable of the two.

---

## Worked example — the one equation transcribed so far

### Fisher's z — general asymptotic variance under any F with finite fourth moments

- **Source:** Hawkins DL. Using U statistics to derive the asymptotic distribution of
  Fisher's Z statistic. Am Stat. 1989;43(4):235-7. — eq. (3.1), p. 236
- **Implements:** `R/01_corrInfer_core.R` (Hawkins U-statistic projections); see also
  `R/03_corrInfer_mcc.R` -> Hawkins U-statistic SE for miM*
- **Estimand:** asymptotic variance $\tau_F^2$ of $\sqrt{n}\,Z_n$
- **Assumptions:** iid draws from any bivariate $F$ with finite fourth moments; asymptotic
- **transcribed:** yes
- **verified:** no — checked against the text layer, not yet against the page image

$$
\tau_F^2 = \frac{1}{4(1-\rho^2)^2}
\Big\{ (m_{40} + 2m_{22} + m_{04})\,\rho^2 - 4(m_{31} + m_{13})\,\rho + 4m_{22} \Big\}
$$

where $m_{r,s} = m_{r,s}(F) = E_F(X_1^{\prime r} X_2^{\prime s})$ are moments of the
standardised variables.

*Notes:* under bivariate normality $m_{22} = 1 + 2\rho^2$, $m_{40} = m_{04} = 3$ and
$m_{31} = m_{13} = 3\rho$, giving $\tau_F^2 = 1$ irrespective of $\rho$ — the classical
result, and the reason the Fisher-z variance collapses to $1/(n-3)$. This is the identity
to assert in a test: the Hawkins estimator must reproduce the Fisher-z SE on bivariate
normal data. `Single case.R` in `github.com/yukiitaya/MCC` implements this line for line.

---

## Priority

| priority | meaning | what to do |
|---|---|---|
| **P1** | Not readable from any text layer, and the surrounding text marks it as a standard error, variance, covariance or confidence interval. | **Read off the page image first.** These are the expressions `corrInfer` depends on that currently cannot be checked at all. |
| **P2** | An SE, variance or interval that *is* recoverable from a text layer. | Transcribe to LaTeX, then verify against the page image. |
| **P3** | Supporting derivation — moments, projections, limiting distributions — needed to verify a P1 or P2 expression. | Transcribe as needed to make a P1/P2 check possible. |
| **P4** | Relevance not determinable from surrounding context. | Triage by eye; most will drop to P5. |
| **P5** | Definitional, illustrative, or a table/example. | Visual inspection only. No transcription needed. |

Priority is assigned automatically from the words surrounding each expression, so it is a triage aid and not a judgement. Re-rank freely.

---

# Part I — sources with a machine-readable text layer

Equation numbers below were located automatically as end-of-line tags in the text layer. Page numbers are positions within the PDF or archive, **not** journal pages. **The count is a lower bound, not a census.** Several of these papers carry display equations that the text layer omits entirely, and older papers frequently do not number their equations at all. A source listed with few or no labels is not a source with few equations — it is one that needs a visual pass.


## [1] Gorodkin J. Comparing two K-category assignments by a K-category correlation coefficient. Comput Biol Chem. 2004;28(5–6):367–74.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 3 | **P3** | no | no | (Xnk − Xk)(Ynk − Yk), |
| (2) | 3 | **P3** | no | no | . |
| (3) | 4 | **P3** | no | no | 2 . |
| (4) | 4 | **P3** | no | no | , |
| (5) | 4 | **P3** | no | no | . |
| (6) | 4 | **P3** | no | no | . |
| (7) | 4 | **P3** | no | no | — |
| (8) | 4 | **P3** | no | no | , |


## [2] Grandini M, Bagli E, Visani G. Metrics for multi-class classification: an overview. arXiv:2008.05756 [stat.ML]. 2020.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 2 | **P4** | no | no | — |
| (1) | 12 | **P4** | no | no | great value (0.80) and the Recall for the first class assumes the highest value |
| (2) | 3 | **P4** | no | no | — |
| (3) | 3 | **P4** | no | no | — |
| (4) | 3 | **P4** | no | no | — |
| (5) | 4 | **P4** | no | no | — |
| (6) | 4 | **P4** | no | no | — |
| (7) | 5 | **P4** | no | no | — |
| (8) | 5 | **P4** | no | no | — |
| (9) | 5 | **P4** | no | no | — |
| (10) | 6 | **P4** | no | no | = 0.80 |
| (11) | 6 | **P4** | no | no | = 0.72 |
| (12) | 7 | **P4** | no | no | — |
| (13) | 7 | **P4** | no | no | — |
| (14) | 7 | **P4** | no | no | — |
| (15) | 7 | **P4** | no | no | — |
| (16) | 7 | **P4** | no | no | ) |
| (17) | 7 | **P4** | no | no | Grand T otal |
| (18) | 8 | **P4** | no | no | Grand T otal |
| (19) | 8 | **P4** | no | no | Grand T otal |
| (20) | 8 | **P4** | no | no | p(x) log q(x) |
| (21) | 8 | **P4** | no | no | p(x) log q(x) |
| (22) | 9 | **P4** | no | no | i = k\|Xi) |
| (23) | 9 | **P4** | no | no | i = k\|Xi) |
| (24) | 11 | **P4** | no | no | — |
| (25) | 11 | **P4** | no | no | — |
| (26) | 12 | **P4** | no | no | — |
| (27) | 13 | **P4** | no | no | — |
| (28) | 13 | **P4** | no | no | — |
| (29) | 13 | **P4** | no | no | Pe = PP ositive + PNegative |
| (30) | 13 | **P4** | no | no | — |
| (31) | 14 | **P4** | no | no | — |
| (32) | 14 | **P4** | no | no | PP ositive = P(P rediction1 ∩ Actual1) |
| (33) | 14 | **P4** | no | no | PP ositive = P(P rediction1) × P(Actual1) |
| (34) | 14 | **P4** | no | no | = 0.42 |
| (35) | 14 | **P4** | no | no | Pe = PP ositive + PNegative |
| (36) | 14 | **P4** | no | no | — |
| (37) | 14 | **P4** | no | no | — |
| (38) | 14 | **P4** | no | no | — |
| (39) | 14 | **P4** | no | no | — |
| (40) | 15 | **P4** | no | no | — |


## [3] Itaya Y, Tamura J, Hayashi K, Yamamoto K. Asymptotic properties of Matthews correlation coefficient. Stat Med. 2025;44(1–2):e10303.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 2 | **P3** | no | no | . |
| (2) | 4 | **P3** | no | no | , |
| (3) | 4 | **P2** | no | no | n(bp − p) N(0,Σ(p)), as n → ∞, |
| (4) | 4 | **P3** | no | no | , |
| (5) | 6 | **P3** | no | no | pi jk := P(h1(X) = i,h2(X) = j,Y = k) for i, j, k ∈ Y |
| (6) | 7 | **P2** | no | no | n(bp − p) N(0,Σ(p)), |
| (7) | 7 | **P3** | no | no | — |
| (8) | 22 | **P3** | no | no | — |


## [4] Tamura J, Itaya Y, Hayashi K, Yamamoto K. Statistical inference of the Matthews correlation coefficient for multiclass classification. arXiv:2503.06450 [stat.ME]. 2025 Mar 9.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 3 | **P3** | no | no | . |
| (2) | 3 | **P3** | no | no | . |
| (2) | 4 | **P3** | no | no | (2)), miM = ϕ2(π(2)), miM∗ = ϕ3(π |
| (2) | 5 | **P3** | no | no | (2)) − f ◦ ϕl(π |
| (2) | 9 | **P3** | no | no | (2)) f ◦ ϕ1(π(2)) ϕ2(π(2)) f ◦ ϕ2(π(2)) ϕ3(π(2)) f ◦ ϕ3(π |
| (2) | 13 | **P3** | no | no | (2)), maM[ = ϕ1( ˆπ |
| (2) | 14 | **P3** | no | no | — |
| (2) | 15 | **P3** | no | no | — |
| (3) | 4 | **P3** | no | no | . |
| (3) | 6 | **P3** | no | no | (3) − π |
| (3) | 7 | **P3** | no | no | (3)) − g ◦ ψl(π |
| (3) | 10 | **P3** | no | no | (3)) g ◦ ψ1(π(3)) ψ2(π(3)) g ◦ ψ2(π(3)) ψ3(π(3)) g ◦ ψ3(π |
| (3) | 15 | **P3** | no | no | ∂(π |
| (3) | 16 | **P3** | no | no | ∂(π |
| (3) | 17 | **P3** | no | no | ∂(π |
| (3) | 18 | **P3** | no | no | ∂(π |
| (3) | 19 | **P3** | no | no | (3)) − g ◦ ψl(π |


## [5] Hawkins DL. Using U statistics to derive the asymptotic distribution of Fisher's Z statistic. Am Stat. 1989;43(4):235-7.

*Identified 2026-08-14. This is the real reference #5 — see the note at the foot of this file. The four-page PDF carries the tail of the preceding article, so a label from a neighbouring paper can appear in the table below.*

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1.1) | 4 | **P3** | no | no | log, (U + c) if A = 0. |
| (2.1) | 3 | **P3** | no | no | - 2Et (X2 - X2I)2 ' |
| (2.1) | 4 | **P3** | no | no | for their support and comments. Z(i) = q/[(ri - 3/8)/(n + 1/4)], |
| (3.1) | 3 | **P3** | no | no | -4(m31 + ? l3)p + 4m22}- |


## [8] Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. Stat Med. 2019;38(11):2074–102.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (0.1) | 22 | **P5** | no | no | Relative precision 𝛾 = 1 0.2% (0.1) 0 (–) 0.3% |
| (0.2) | 22 | **P5** | no | no | gain vs Weibull 𝛾 = 1.5 20.5% (0.4) 0 (–) 0.6% |
| (0.003) | 22 | **P5** | no | no | 𝛾 = 1.5 0.138 (0.002) 0.152 (0.003) 0.151 |
| (0.004) | 22 | **P5** | no | no | 𝛾 = 1.5 0.049 (0.003) 0.005 (0.004) 0.006 |
| (0.005) | 22 | **P3** | no | no | Bias 𝛾 = 1 −0.003 (0.005) −0.003 (0.005) −0.002 |
| (0.5) | 22 | **P5** | no | no | Coverage 𝛾 = 1 95.4% (0.5) 95.4% (0.5) 95.4% |
| (1) | 16 | **P5** | no | no | (Monte Carlo SEreq)2 |
| (1) | 25 | **P5** | no | no | BMC Med Res Methodol. 2016;16 |
| (1) | 26 | **P5** | no | no | design of real-data benchmark studies. BMC Med Res Methodol. 2017;17 |
| (1.8) | 22 | **P5** | no | no | Relative error in 𝛾 = 1 −0.7% (1.8) −0.7% (1.8) −0.5% |
| (2) | 18 | **P5** | no | no | hi(t) = h0(t) exp(Xi𝜃), |


## [9] Burton A, Altman DG, Royston P, Holder RL. The design of simulation studies in medical statistics. Stat Med. 2006;25(24):4279–92.

**Only 1 label(s) found — treat as incomplete and confirm visually.**

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 7 | **P5** | no | no | — |


## [10] Skrondal A. Design and analysis of Monte Carlo experiments: attacking the conventional wisdom. Multivariate Behav Res. 2000;35(2):137–67.

**Only 1 label(s) found — treat as incomplete and confirm visually.**

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (2) | 10 | **P4** | no | no | — |


## [11] Chalmers RP, Adkins MC. Writing effective and reliable Monte Carlo simulations with the SimDesign package. Quant Method Psychol. 2020;16(4):248–80.

**Only 1 label(s) found — treat as incomplete and confirm visually.**

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (43) | 28 | **P5** | no | no | the tidyverse. Journal of Open Source Software, 4 |


## [12] Gilbert JB, Miratrix LW. Multilevel metamodels: enhancing inference, interpretability, and generalizability in Monte Carlo simulation studies. Multivar Behav Res. 2026;61(2):271-94.

*Genuine PDF, uploaded 2026-08-14; supersedes the earlier scan and settles the version question flagged in the bibliography.*

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (2) | 5 | **P5** | no | no | odel. Equation 1 gives an overall Y i:k ¼ b0k þ b1 adjustedi:k þ b2 interactedi:k þ ei:k |
| (3) | 5 | **P5** | no | no | ei:k � Nð0, r2 Þ |
| (4) | 5 | **P5** | no | no | averaged across all simulation scenarios, from our two b0k ¼ d0 þ Xk C þ �0k |
| (4) | 20 | **P5** | no | no | stimating effects from multisite indi­ comparisons. Multivariate Behavioral Research, 55 |
| (5) | 5 | **P5** | no | no | �0k � Nð0, w20 Þ: |
| (5) | 19 | **P5** | no | no | //doi.org/10.31234/osf.io/rp34w_v1 eter estimation. Multivariate Behavioral Research, 59 |
| (6) | 6 | **P5** | no | no | — |
| (6) | 19 | **P5** | no | no |  (2013). Benjamini–Hochberg method. In rupted time series designs. Evaluation Review, 46 |
| (7) | 6 | **P5** | no | no | include block fixed effects for similar gains, but that b0jk ¼ c00k þ fjk |
| (7) | 20 | **P5** | no | no | Yeung, H. (2001). Uncertainty esti­ for multilevel models. Behavior Research Methods, 56 |
| (9) | 7 | **P5** | no | no | b10k ¼ d001 þ �1k |
| (11) | 7 | **P5** | no | no | @4 0 5, 4 q10 w21 q12 5A |
| (16) | 25 | **P5** | no | no | PI ¼ b 10k 61:96 w c2 þ Var d ðb10k Þ |


## [14] Wilson EB. Probable inference, the law of succession, and statistical inference. J Am Stat Assoc. 1927;22(158):209–12.

**No numbered equations found in the text layer.** Either this paper does not number its equations or the layer omits them. Needs a visual pass before any expression is taken from it.


## [15] Clopper CJ, Pearson ES. The use of confidence or fiducial limits illustrated in the case of the binomial. Biometrika. 1934;26(4):404–13.

**Only 3 label(s) found — treat as incomplete and confirm visually.**

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (2) | 2 | **P3** | no | no | al=a-3 xp.e(a) and aa=a+3 xp.e(a) ............... |
| (3) | 2 | **P4** | no | no | p1<p<p2 .................................... |
| (5) | 4 | **P4** | no | no | S(p,n;x2 ...n)<'025<S(p,n;(xz-1) ... 12) ............... |


## [17] Newcombe RG. Two-sided confidence intervals for the single proportion: comparison of seven methods. Stat Med. 1998;17(8):857–72.

**Only 3 label(s) found — treat as incomplete and confirm visually.**

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (0) | 10 | **P2** | no | no | 7 methods. From 96,000 parameter space points (n, h) with 5)n)100, 0(h |
| (0) | 11 | **P2** | no | no | From 96,000 parameter space points (n, h) with 5)n)100, 0(h |
| (2n) | 3 | **P2** | no | no | p$(zI(pq/n)#1/ |


## [20] Zou GY. Toward using confidence intervals to compare correlations. Psychol Methods. 2007;12(4):399–413.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 2 | **P2** | no | no | L, U  ˆ  z/ 2 ˆ , ˆ  z/ 2 ˆ , |
| (2) | 2 | **P2** | no | no | varr1  ˆvarr2, |
| (3) | 2 | **P2** | no | no | — |
| (4) | 3 | **P2** | no | no | /n, |
| (5) | 3 | **P2** | no | no | — |
| (6) | 3 | **P2** | no | no | /n. |
| (7) | 3 | **P2** | no | no | — |
| (8) | 3 | **P2** | no | no | , |
| (9) | 4 | **P2** | no | no | 2 , |
| (10) | 4 | **P2** | no | no | 2 . |
| (11) | 4 | **P2** | no | no | . |
| (12) | 5 | **P2** | no | no | . |
| (13) | 5 | **P2** | no | no | — |
| (14) | 5 | **P2** | no | no | — |
| (15) | 5 | **P2** | no | no | 2  r2  l22 . |
| (16) | 8 | **P2** | no | no | . |


## [21] Bonett DG, Wright TA. Sample size requirements for estimating Pearson, Kendall and Spearman correlations. Psychometrika. 2000;65(1):23–8.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 2 | **P4** | no | no | — |
| (2) | 3 | **P4** | no | no | — |
| (3) | 4 | **P4** | no | no | — |
| (4) | 4 | **P4** | no | no | = ............ |
| (5) | 4 | **P4** | no | no | n = (no - b) + b, |
| (5) | 6 | **P4** | no | no | using |


## [22] Berger RL. Multiparameter hypothesis testing and acceptance sampling. Technometrics. 1982;24(4):295-300.

*Genuine PDF, uploaded 2026-08-14; supersedes the earlier scan and settles the version question flagged in the bibliography.*

**Only 1 label(s) found — treat as incomplete and confirm visually.**

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (2.1) | 5 | **P5** | no | no | s. As the sample size increases, fied, for example, if all the tests i are from the list |


## [23] Berger RL, Hsu JC. Bioequivalence trials, intersection-union tests and equivalence confidence sets (with discussion). Stat Sci. 1996;11(4):283–319.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 2 | **P4** | no | no | Often, logarithms are taken and hypotheses |
| (1) | 30 | **P4** | no | no | interested in testing the authors’ hypotheses |
| (1) | 34 | **P4** | no | no | hypotheses in |
| (2) | 2 | **P4** | no | no | te the fact that bioequivalence testing problems are now correctly formulated as (1) or |
| (2) | 3 | **P4** | no | no | lognormal model can be stated as either (1) or |
| (2) | 7 | **P4** | no | no | of |
| (2) | 25 | **P4** | no | no | test for (2); one can always derive a test for |
| (2) | 34 | **P4** | no | no | — |
| (4) | 3 | **P4** | no | no | — |
| (4b) | 29 | **P4** | no | no | ortant differences. One concludes individual bioequivalence if each of (3a)–(3b), (4a)– |
| (5) | 6 | **P4** | no | no | The test that rejects H01x ηT − ηR ≤ θL in |
| (6) | 8 | **P4** | no | no | testing |
| (6) | 25 | **P4** | no | no | TOST) are UMPU tests for hypotheses (5) and |
| (7) | 3 | **P4** | no | no | — |
| (8) | 12 | **P4** | no | no | endpoint of interval |
| (9) | 6 | **P4** | no | no | — |
| (13) | 12 | **P4** | no | no | testing |
| (14) | 11 | **P4** | no | no | (13) or |
| (15) | 11 | **P4** | no | no | — |
| (15) | 28 | **P4** | no | no | ificed nor compromised for regulatory convenience. In addition, the TOST for hypothesis |
| (16) | 12 | **P4** | no | no | — |
| (16) | 13 | **P2** | no | no | fact, the bioequivalence confidence interval |
| (17) | 13 | **P4** | no | no | — |
| (18) | 13 | **P4** | no | no | — |
| (19) | 13 | **P4** | no | no | — |
| (20) | 14 | **P4** | no | no | — |
| (20) | 17 | **P4** | no | no | Brown, Casella and Hwang (1995) applied |
| (21) | 14 | **P4** | no | no | — |
| (22) | 15 | **P4** | no | no | 2Fα; 2; n∗−2 |
| (22) | 32 | **P4** | no | no | using a two-dimensional test in the paragraph containing |
| (23) | 16 | **P4** | no | no | — |
| (23) | 17 | **P4** | no | no | two TOST’s are each size-α, then the test of |
| (24) | 17 | **P4** | no | no | — |
| (26) | 18 | **P4** | no | no | — |
| (27) | 18 | **P4** | no | no | — |


## [24] Schuirmann DJ. A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability. J Pharmacokinet Biopharm. 1987;15(6):657–80.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (0.8) | 21 | **P4** | no | no | and Anderson's procedure would be carried out as before, with log |
| (1) | 1 | **P4** | no | no | to the procedure proposed by Hauck and Anderson |
| (1.2) | 21 | **P4** | no | no | H0: r/X--*iR~log (0.8) or *IX--~TR ->log |
| (2) | 5 | **P4** | no | no | by Westlake |
| (4) | 18 | **P4** | no | no | equivalence interval [-20, 20], as has been noted by Rocke |


## [25] Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B. 1995;57(1):289–300.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 5 | **P4** | no | no | then reject all H U) i = 1, 2, ..., k. |
| (2) | 5 | **P4** | no | no | q*. |
| (3) | 7 | **P4** | no | no | subject to the constraint am/r(a) q*. |
| (4) | 7 | **P4** | no | no | constraint is P |
| (4) | 11 | **P4** | no | no | — |
| (5) | 11 | **P4** | no | no | — |
| (6) | 11 | **P4** | no | no | mo . (p,,)mo:s;; mo. mo + h q*(p,,)mo-I = ~q*(p,,)mo-I. |
| (7) | 12 | **P4** | no | no | — |
| (8) | 12 | **P4** | no | no | — |
| (9) | 12 | **P4** | no | no | — |


## [29] Tak H, Kelly J, Morris C. Rgbp: an R package for Gaussian, Poisson, and binomial random effects models with frequency coverage evaluations. J Stat Softw. 2017;78(5):1–33. doi:10.18637/jss.v078.i05

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 3 | **P4** | no | no | ∼ Normal(µj , Vj ), |
| (1) | 31 | **P4** | no | no | Ghosh M, Rao JNK (1994). “Small Area Estimation: An Appraisal.” Statistical Science, 9 |
| (2) | 3 | **P4** | no | no | , A, |
| (3) | 3 | **P4** | no | no | , |
| (4) | 4 | **P4** | no | no | ∼ Poisson(njλj ), |
| (5) | 4 | **P4** | no | no | , r, |
| (6) | 4 | **P4** | no | no | , |
| (7) | 4 | **P4** | no | no | . |
| (8) | 5 | **P4** | no | no | , |
| (9) | 5 | **P4** | no | no | β ∼ Uniform on Rm and A ∼ Uniform(0, ∞) (or 1/r ∼ Uniform(0, ∞)). |
| (9) | 6 | **P4** | no | no | hyper-prior density functions of r and β based on distributions in |
| (9) | 12 | **P4** | no | no | hyper-prior density function in |
| (9) | 28 | **P4** | no | no | and u are 0 and 1, respectively, for the joint hyper-prior density function specified in |
| (10) | 6 | **P4** | no | no | . |
| (11) | 6 | **P4** | no | no | f(A, β \| y) ∝ L(A, β). |
| (11) | 7 | **P4** | no | no | > and the distributions in the integrand are given in (3) and |
| (12) | 6 | **P4** | no | no | , |
| (12) | 8 | **P4** | no | no | Poisson model is specified in |
| (13) | 6 | **P4** | no | no | f(r \| y) ∝ L(r)/r2. |
| (13) | 7 | **P4** | no | no | > and the distributions in the integrand are given in (6) and |
| (14) | 6 | **P4** | no | no | )) , |
| (15) | 6 | **P4** | no | no | f(r, β \| y) ∝ L(r, β)/r2. |
| (15) | 7 | **P4** | no | no | > and the distributions in the integrand are given in (8) and |
| (16) | 7 | **P4** | no | no | f(p \| y) = Zf(p \| r, β, y)f(r, β \| y)drdβ, |
| (17) | 7 | **P4** | no | no | Bj \| y ∼ Beta(a1j , a0j ). |
| (17) | 8 | **P4** | no | no | We obtain the estimates of a1j and a0j , the two parameters of the beta distribution in |
| (18) | 8 | **P4** | no | no | , |
| (19) | 8 | **P4** | no | no | . |
| (20) | 8 | **P4** | no | no | , |
| (21) | 8 | **P4** | no | no | — |
| (22) | 8 | **P4** | no | no | . |
| (23) | 8 | **P4** | no | no | . |
| (24) | 8 | **P4** | no | no | . |
| (25) | 9 | **P4** | no | no | , |
| (26) | 9 | **P4** | no | no | ≡ ηj , |
| (27) | 9 | **P4** | no | no | . |
| (28) | 9 | **P4** | no | no | = ˆηj , |
| (29) | 9 | **P4** | no | no | . |
| (30) | 10 | **P4** | no | no |  for c ≥ 0. |
| (31) | 10 | **P4** | no | no | µj \| y ∼ Skewed-Normal(φ, ω, δ), |
| (32) | 10 | **P4** | no | no | λj \| y ∼ Gamma(s1j , s0j ), |
| (33) | 10 | **P4** | no | no | pj \| y ∼ Beta(t1j , t0j ), |
| (34) | 11 | **P4** | no | no | , |
| (35) | 11 | **P2** | no | no | VAR(λj \| y) = E(VAR(λj \| r, y) \| y) + VAR(E(λj \| r, y) \| y) |
| (36) | 11 | **P4** | no | no | — |
| (37) | 11 | **P4** | no | no | . |
| (38) | 11 | **P4** | no | no | \| y), |
| (39) | 11 | **P2** | no | no | VAR(pj \| y) = E(VAR(pj \| r, β, y) \| y) + VAR(E(pj \| r, β, y) \| y) |
| (40) | 11 | **P4** | no | no | — |
| (41) | 11 | **P4** | no | no | — |
| (42) | 11 | **P4** | no | no | , |
| (43) | 11 | **P4** | no | no | ˆδ), |
| (44) | 11 | **P4** | no | no | λj \| y ∼ Gamma(ˆs1j , sˆ0j ), |
| (44) | 17 | **P4** | no | no | on the assumed unconditional gamma posterior distributions in |
| (45) | 11 | **P4** | no | no | pj \| y ∼ Beta(tˆ1j ,tˆ0j ). |
| (46) | 12 | **P4** | no | no | f(α, β \| y) ∝ f(α, β)L(α, β) ∝ exp(α)L(α, β). |
| (47) | 12 | **P2** | no | no | g1(α) = g1(α; l, σ, a, b) ≡ Skewed-t(α \| l, σ, a, b), |
| (48) | 12 | **P4** | no | no | g2(β) = g2(β; ξ, S(m×m)) ≡ t4(β \| ξ, S), |
| (49) | 12 | **P4** | no | no | , |
| (50) | 13 | **P4** | no | no | , where T ∼ Beta(a, b). |
| (51) | 13 | **P4** | no | no | , for i = 1, 2, . . . , 4N. |
| (52) | 14 | **P4** | no | no | — |
| (53) | 15 | **P4** | no | no | . |
| (54) | 15 | **P4** | no | no | , |
| (55) | 15 | **P4** | no | no | — |
| (56) | 15 | **P4** | no | no | . |
| (57) | 15 | **P4** | no | no | . |
| (58) | 15 | **P4** | no | no | RB(µj )). |
| (59) | 33 | **P4** | no | no | — |
| (60) | 33 | **P4** | no | no | , |


## [30] Székely GJ, Rizzo ML, Bakirov NK. Measuring and testing dependence by correlation of distances. Ann Stat. 2007;35(6):2769–94.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (2.2) | 2 | **P4** | no | no | w |
| (2.3) | 3 | **P4** | no | no | ((1 + d)/2) |
| (2.4) | 4 | **P4** | no | no | −1 |
| (2.5) | 4 | **P4** | no | no | — |
| (2.6) | 4 | **P4** | no | no | — |
| (2.7) | 5 | **P4** | no | no | — |
| (2.8) | 5 | **P4** | no | no | AklBkl |
| (2.8) | 24 | **P5** | no | no | PROOF OF STATEMENT (2.18). By definition |
| (2.9) | 5 | **P4** | no | no | kl |
| (2.10) | 6 | **P4** | no | no | — |
| (2.22) | 9 | **P4** | no | no | — |
| (2.23) | 9 | **P4** | no | no | — |
| (2.24) | 9 | **P4** | no | no | — |
| (2.24) | 10 | **P4** | no | no | of Xk. Therefore, from |
| (2.25) | 12 | **P4** | no | no | j |
| (2.25) | 14 | **P3** | no | no | −→→∞ Q, where E[Q] = 1 and Q is the quadratic form |
| (2.26) | 14 | **P4** | no | no | j |
| (2.26) | 16 | **P4** | no | no | form |
| (3.2) | 17 | **P4** | no | no | X , Y∗ = YS−1/2Y |
| (4.1) | 17 | **P4** | no | no | F(1) |
| (5.1) | 19 | **P4** | no | no | det(S22) |


## [31] Székely GJ, Rizzo ML. Brownian distance covariance. Ann Appl Stat. 2009;3(4):1236–65.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (2.2) | 4 | **P2** | no | no | w |
| (2.2) | 6 | **P2** | no | no | L2 norm ·, omitting the index w, and write the dependence measure |
| (2.3) | 6 | **P2** | no | no | pendence coefficients and statistics obtained by applying a weight function of the type |
| (2.4) | 5 | **P2** | no | no | −1 |
| (2.5) | 6 | **P2** | no | no | ((1 + d)/2) |
| (2.6) | 6 | **P2** | no | no | — |
| (2.7) | 7 | **P2** | no | no | — |
| (2.8) | 6 | **P2** | no | no | the weight functions (2.3) lead to distance covariance type statistics |
| (2.9) | 7 | **P2** | no | no | — |
| (2.10) | 7 | **P2** | no | no | kl |
| (2.12) | 10 | **P2** | no | no | j |
| (3.3) | 13 | **P2** | no | no | simplifies the computations, so throughout the paper, covariance function |
| (3.5) | 14 | **P2** | no | no | U,V (X, Y ) = E[XUX U YV Y V |
| (3.7) | 14 | **P2** | no | no | \|\|Y − Y \| + E\|X − X \|E\|Y − Y |
| (4.2) | 17 | **P2** | no | no | — |
| (4.3) | 17 | **P2** | no | no | X , Y∗ = YS−1/2Y |


## [33] Cohen J. A coefficient of agreement for nominal scales. Educ Psychol Meas. 1960;20(1):37–46.

**No numbered equations found in the text layer.** Either this paper does not number its equations or the layer omits them. Needs a visual pass before any expression is taken from it.


## [34] Cohen J. Weighted kappa: nominal scale agreement with provision for scaled disagreement or partial credit. Psychol Bull. 1968;70(4):213–20.

**Only 1 label(s) found — treat as incomplete and confirm visually.**

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1.382) | 2 | **P4** | no | no | TOO |


## [35] Fleiss JL, Cohen J, Everitt BS. Large sample standard errors of kappa and weighted kappa. Psychol Bull. 1969;72(5):323–7.

**No numbered equations found in the text layer.** Either this paper does not number its equations or the layer omits them. Needs a visual pass before any expression is taken from it.


## [36] Landis JR, Koch GG. The measurement of observer agreement for categorical data. Biometrics. 1977;33(1):159–74.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 4 | **P4** | no | no | Sub-population Winnipeg Patients |
| (1) | 12 | **P4** | no | no | Winnipeg Patients |
| (2) | 4 | **P4** | no | no | Observer Winnipeg Neurologist |
| (2) | 9 | **P4** | no | no | 2 Certain (1) with Probable |
| (2) | 12 | **P4** | no | no | New Orleans Patients |
| (3) | 9 | **P4** | no | no | Certain (1) with Probable (2); 4 Probable (2) with Possible |
| (3.2) | 6 | **P4** | no | no | K = 1 --- |
| (3.3) | 6 | **P4** | no | no | Nih =W*.. Z iw for = 21,2 ... I |
| (3.6) | 7 | **P4** | no | no | VPik = Oilk = Obi2k = = |
| (3.7) | 7 | **P4** | no | no | = T~iI'o for i= 1, 2, ** ,s. |
| (3.9) | 7 | **P4** | no | no | HSA I Ez Klh = K2h = Kh for t = 1, 2, , , |
| (3.9) | 13 | **P4** | no | no | Kih } satisfy the following hypotheses from |
| (3.11) | 7 | **P4** | no | no | HHAjfEz Ki,h+1 = Ki,h for i = 1, 2, * , s, |
| (4) | 9 | **P4** | no | no | Possible (3) with Doubtful |
| (4.1) | 8 | **P4** | no | no | F1' = (0.295, 0.315, 0.235, 0.564, 0.248, 0.074) |
| (4.3) | 11 | **P4** | no | no | 4AX24 04OX24 0 0 1 0001 ~~~~~~~~~~~~Cont. 0000 0 12; |
| (4.4) | 11 | **P4** | no | no | 1fX40 0 1 1 10 1 1 1 0 1 1 1 1 0 0 0 0 0 |
| (4.5) | 11 | **P4** | no | no | A4 = [14 -I4] 0I2; |
| (4.6) | 11 | **P4** | no | no | F = K14 = 0.596 |
| (4.8) | 13 | **P4** | no | no | HSAI1E,1 KUZb = K2h for t = 1, 2, 3, 4. |
| (4.9) | 13 | **P4** | no | no | EAIFl = X 0 0 0 1 0 K3 |
| (5.1) | 15 | **P4** | no | no | F = K12 = 0.315 |


## [37] Shrout PE, Fleiss JL. Intraclass correlations: uses in assessing rater reliability. Psychol Bull. 1979;86(2):420–8.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 2 | **P4** | no | no | + bj + wtj. |
| (2) | 2 | **P4** | no | no | XH = M + a. + bj + (ab)ij + etf |
| (3) | 3 | **P4** | no | no | c = k- I' |
| (4) | 5 | **P4** | no | no | Fv = F.-Fi_\|.[»(ft - 1), (» - 1)] |
| (5) | 5 | **P4** | no | no | PL = P./Pi-i,l(n - 1), n(k - 1)]. |
| (6) | 5 | **P4** | no | no | FL+ (k~ Pu+(k- |
| (7) | 5 | **P4** | no | no | kJMS + (kn-k- n)EMS + nF+BMS |
| (8) | 5 | **P4** | no | no | - 1)] ; |
| (9) | 5 | **P4** | no | no | - 1)1 |


## [38] McGraw KO, Wong SP. Forming inferences about some intraclass correlation coefficients. Psychol Methods. 1996;1(1):30–46.

**Only 1 label(s) found — treat as incomplete and confirm visually.**

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 4 | **P3** | no | no | 4 and 5 requires making distinctions between |


## [39] Lin LI. A concordance correlation coefficient to evaluate reproducibility. Biometrics. 1989;45(1):255–68.

**Only 1 label(s) found — treat as incomplete and confirm visually.**

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 6 | **P3** | no | no | 2 1 -2[(1 _ p2)p2( _ p2)/p2 4p3(1 _ PC)u2/P 2p4U4/P2]. |


## [41] Goodman LA, Kruskal WH. Measures of association for cross classifications. J Am Stat Assoc. 1954;49(268):732–64.

**Only 2 label(s) found — treat as incomplete and confirm visually.**

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (2) | 29 | **P4** | no | no | case (1) to case |
| (15) | 13 | **P4** | no | no | — |


## [42] Somers RH. A new asymmetric measure of association for ordinal variables. Am Sociol Rev. 1962;27(6):799–811.

**Only 3 label(s) found — treat as incomplete and confirm visually.**

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (2) | 6 | **P4** | no | no | Total (1/2) { n(n-1) } |
| (23) | 8 | **P4** | no | no | (113) |
| (60) | 11 | **P4** | no | no | Number of cases (20) (30) |


## [43] Kendall MG. A new measure of rank correlation. Biometrika. 1938;30(1–2):81–93.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (2) | 6 | **P4** | no | no | — |
| (2a) | 10 | **P4** | no | no | — |
| (2a) | 12 | **P4** | no | no | — |
| (3) | 9 | **P4** | no | no | I>) |
| (4) | 9 | **P4** | no | no | = {pf)^. |
| (6) | 9 | **P4** | no | no | (T = — I . |
| (10) | 12 | **P4** | no | no | terms like (9)}. |
| (11) | 12 | **P4** | no | no | 2_{l2+2*+... + („_])«}», |
| (2s) | 11 | **P4** | no | no | (2*)! = |


## [45] Cochran WG. Some methods for strengthening the common χ² tests. Biometrics. 1954;10(4):417–51.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 2 | **P4** | no | no | by Lewis and Burke |
| (3) | 9 | **P4** | no | no | = V(L) |
| (4) | 9 | **P4** | no | no | L = (fi - mi): V(L) = m - m{ + ( ) } |
| (5) | 12 | **P3** | no | no | E(Xv) (N - 1)(1 + |
| (6) | 12 | **P4** | no | no | V(X ) 2(N- i)( )( - nP A |
| (8) | 14 | **P4** | no | no | V(L) = mi - m ? ( } |
| (9) | 16 | **P4** | no | no | X2 A A 1 |
| (10) | 16 | **P4** | no | no | X2A |
| (10) | 17 | **P4** | no | no | by pq. For the numerator of the total X2, we have from formula |
| (11) | 19 | **P4** | no | no | b =- i(P; p ) - |
| (13) | 16 | **P4** | no | no | the disease, perhaps of genetic origin |
| (13) | 19 | **P4** | no | no | Don. = ~niz- (Znz |
| (14) | 22 | **P2** | no | no | for the variance of a mean score is, from Yates |
| (14) | 25 | **P4** | no | no | General methods have been given by Yates |
| (15) | 21 | **P4** | no | no | _ 17.1837 |
| (16) | 21 | **P4** | no | no | = 227.2653 |
| (17) | 22 | **P4** | no | no | 1 F'-2(Z zinj)2 V(z) = T T zzni iT ] |
| (17) | 24 | **P4** | no | no | V(2) = TiT [zizni - (Z ins)2]D |
| (18) | 24 | **P4** | no | no | 2 _E Ti(% _ T |
| (19) | 15 | **P4** | no | no | further illustrated by Bliss |
| (24) | 32 | **P3** | no | no | most efficient type of F-test is discussed in |


## [47] Olsson U, Drasgow F, Dorans NJ. The polyserial correlation coefficient. Psychometrika. 1982;47(3):337–47.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 2 | **P3** | no | no | Y=y~ if zj_,<rl<z~, j=l, 2 ..... r, |
| (2) | 3 | **P3** | no | no | — |
| (2) | 4 | **P3** | no | no | where z o and z, are taken as - to and 0% respectively, and p~ is defined in |
| (3) | 3 | **P3** | no | no | — |
| (4) | 3 | **P3** | no | no | #r = ~ Y~PJ, |
| (5) | 3 | **P3** | no | no | ay = YJ PJ--#r" |
| (6) | 3 | **P3** | no | no | — |
| (6) | 4 | **P3** | no | no | Thej-th term on the right hand side of |
| (7) | 3 | **P3** | no | no | — |
| (8) | 4 | **P3** | no | no | — |
| (11) | 4 | **P3** | no | no | /5 = p. - ~ ~(~j)(y~+, - yj). |
| (12) | 4 | **P3** | no | no | used by Tate [1955a] is a special case of |
| (12) | 8 | **P3** | no | no | This estimator is obtained by substituting sample statistics into |
| (13) | 4 | **P3** | no | no | I 1 ~' z exp dz [4~(zj-1) - 4~0:/)] |
| (14) | 5 | **P3** | no | no | relations in (1 i) and |
| (15) | 5 | **P3** | no | no | P =,-1 j=l |
| (16) | 5 | **P3** | no | no | p = j= 1 |
| (17) | 5 | **P3** | no | no | L = I-] p(xi, Yi) = I-I P(xi)p(Yi I xl), |
| (18) | 5 | **P3** | no | no | 1 |
| (19) | 6 | **P3** | no | no | j = 1, 2, ..., r |
| (20) | 6 | **P3** | no | no | — |
| (20) | 7 | **P3** | no | no | then P1 = .2 and ~1 = ¢I)-1(.2) = -.8416. The estimate of p is obtained by maximizing |
| (21) | 6 | **P3** | no | no | Od 1 gP(Yil xi) |
| (22) | 6 | **P3** | no | no | ..... 1 0_..( = 1 . @(x,) + ~. |
| (23) | 6 | **P3** | no | no | O: ( 1 @(x,) 1 0p(y, I x,)'~ |
| (24) | 6 | **P3** | no | no | 0¢ 1 OP(Yl l x3 &--]- = Y" p(y, I x~) &~ , j = 1, 2,..., r - 1 |
| (25) | 6 | **P3** | no | no | (1 2 -3/2 * = - p ) E~b(tj)(tjp - z3 - ~(t*_ 1)(t~-xP - z3]. |
| (26) | 6 | **P3** | no | no | Op -- i=a "p(y~-lx~) (1 -- p2)3/2 [~b(~j~Xz~P - z0 - tk(lr~'- tXZ~-lP - zt)] " |
| (26) | 8 | **P3** | no | no | ML estimator was obtained by numerically solving the equation system composed of |
| (27) | 6 | **P3** | no | no | Op(xi) -- P(xf)" z'2 |
| (29) | 7 | **P3** | no | no | P(Yi I xi) a(1 -- p2)t12 [~b(z*) -- tk(z*_ 01. |
| (31) | 7 | **P3** | no | no | Oa ~ (1 _-~2),/2 2-~ [~b(zT)- ~(zT-1)]. |
| (32) | 7 | **P3** | no | no | 002 - 202 (z 2 - 1) + (1 -~-5),/2 [~b(z*) - ~b(z*_l) ] . |
| (33) | 7 | **P3** | no | no | 4~(T 7 ) 8p(yi =jlxi) _ (1 - p2)1/2, if k --j |
| (34) | 7 | **P3** | no | no | az~ - (I - p2)1/2 i~1 P(Yil xi) [rk. y, ~b($*) - 6k, ty,- l~b(~*- 1)], |
| (35) | 7 | **P3** | no | no | = 00, aO, p(x, y----'~) dx. |
| (36) | 8 | **P3** | no | no | — |
| (37) | 8 | **P3** | no | no | (OF~- ' (O---F-F~ (OF~'r(OF~-']' |
| (38) | 8 | **P3** | no | no | = E"'q~J) ' |
| (39) | 10 | **P3** | no | no | — |


## [48] DeLong ER, DeLong DM, Clarke-Pearson DL. Comparing the areas under two or more correlated ROC curves: a nonparametric approach. Biometrics. 1988;44(3):837–45.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (0) | 8 | **P4** | no | no | and albumin |
| (1) | 4 | **P3** | no | no | 0oj = E[t(Xj, Yj)t(Xk, Yj)] - 02, i k; |
| (2) | 4 | **P4** | no | no | +- |
| (3) | 5 | **P3** | no | no | 01l = E [A(Xi, Yjr)(Xs, Yjs)] - 0 rs i 5 k; |


## [49] Harrell FE Jr, Lee KL, Mark DB. Multivariable prognostic models. Stat Med. 1996;15(4):361–87.

**Only 1 label(s) found — treat as incomplete and confirm visually.**

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (2) | 8 | **P4** | no | no | — |


## [50] Uno H, Cai T, Pencina MJ, D'Agostino RB, Wei LJ. On the C-statistics for evaluating overall adequacy of risk prediction procedures with censored survival data. Stat Med. 2011;30(10):1105–17.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1.1) | 2 | **P4** | no | no | — |
| (1.2) | 2 | **P4** | no | no | — |
| (2) | 19 | **P4** | no | no | N (1) (2) (1) (2) (1) (2) (1) |
| (2) | 21 | **P4** | no | no | N (1) (2) (1) (2) (1) (2) (1) |
| (2.1) | 3 | **P4** | no | no | — |
| (2.2) | 3 | **P4** | no | no | — |
| (2.3) | 3 | **P4** | no | no | — |
| (2.4) | 4 | **P4** | no | no | — |
| (2.5) | 4 | **P4** | no | no | — |
| (2.5) | 5 | **P4** | no | no | 12 (years), our results are very similar to those based on the conventional C-index |
| (2.6) | 4 | **P4** | no | no | — |


## [51] Haldane JBS. The estimation and significance of the logarithm of a ratio of frequencies. Ann Hum Genet. 1956;20(4):309–11.

**No numbered equations found in the text layer.** Either this paper does not number its equations or the layer omits them. Needs a visual pass before any expression is taken from it.


## [52] Anscombe FJ. On estimating binomial response relations. Biometrika. 1956;43(3–4):461–4.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 2 | **P4** | no | no | Pi =I [+ exp -a - ixi) -1, or In(Pi/Qi) = /a+ix |
| (1) | 3 | **P4** | no | no | . For any numerical values of n and P, it is possible to calculate S(l - - flix) and var |
| (2) | 2 | **P4** | no | no | -likelihood equations, for a and fiare (a~4 Berkson has p)ointed out) ?r P, )rx = Z'nxP. |
| (3) | 4 | **P4** | no | no | difference whether empirical weights (8) are used, or fitted weights, |
| (5) | 5 | **P4** | no | no | for each series, by equations similar to |
| (6) | 3 | **P3** | no | no | e advantageous to try to eliminate the bias in 1 by using the definition (9) rather than |
| (7) | 4 | **P4** | no | no | STED MODIFICATION OF BERKSON' S METHOD. Defining 1 by (9), mininitze the sUmt Of squares |
| (8) | 3 | **P5** | no | no | where the W's are empirical weigl-its defined by W = r(n-r)/n. |
| (9) | 4 | **P3** | no | no | Table 1. Moments of the distribution of 1 defined by |
| (11) | 3 | **P4** | no | no | ? (l 1-/x ) = e-nPQ (nPQ ln 3 + I (nPQ)21n 5 + I (nPQ)31n 7 +.. .-ln (2nPQ), |
| (13) | 4 | **P4** | no | no | ln (P/Q) = ft(x-,s) +/32(X-ju)2 +/3(X-,u)3. |
| (14) | 5 | **P4** | no | no | P = sin2 (c +,8x) if 0 <oc +,8x< P7rT, = 0 otherwise. |
| (15) | 5 | **P3** | no | no |  The modified transformation, corresponding to (9) above, is (Anscombe, 1954)y = siJ'r+ |
| (16) | 5 | **P2** | no | no | S(y) = *4+>fx +O(n-2), var(y),-, l(Y)2V(nP,Qf |


## [53] Fieller EC, Hartley HO, Pearson ES. Tests for rank correlation coefficients. I. Biometrika. 1957;44(3–4):470–81.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (2) | 2 | **P3** | no | no | where rs = 1-6Ss/(n3-n). |
| (4) | 12 | **P3** | no | no | results for the coefficient r, of equation |
| (5) | 5 | **P3** | no | no | Comparison of the observed mean values of r, with the theoretical values of equation |
| (6) | 3 | **P3** | no | no | — |
| (7) | 3 | **P3** | no | no | 2 b(rK)= -sin-lp (Greiner, 1909), |
| (7) | 6 | **P2** | no | no | these ratios in Table 2, Fs, rK and var (rK)being obtained exactly from equations (5), |
| (8) | 3 | **P2** | no | no | var (rK) = - n(n- 1) [I- (~~in-~~)~+2(~-2) (--' (-sin-lip )2)] (Esscher, 1924). |
| (8) | 8 | **P3** | no | no | equations (7)and |
| (11) | 6 | **P3** | no | no | (11) oba oba. |
| (13) | 6 | **P2** | no | no | leading terms of the expansions for the mean and variance of z are given in equations |
| (14) | 6 | **P3** | no | no | and |
| (15) | 7 | **P3** | no | no | (c) the second or 'corrective term' from the right-hand side of |


## [54] Fieller EC, Pearson ES. Tests for rank correlation coefficients. II. Biometrika. 1961;48(1–2):29–40.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 2 | **P3** | no | no | z = tanh-r = r log,I_r |
| (3) | 3 | **P2** | no | no | iance of z5 and zX, obtained from e(z) = tah-+var (r) (2) tanh -+( 2)21 2 var(z) var (r) |
| (4) | 4 | **P3** | no | no | n, the Fisher-Yates coefficient (1938, pp. 1415) is n n rF = 6 g(iIn) 6(viIn) / 62(iln). |
| (4) | 5 | **P3** | no | no | As in the case of Spearman and Kendall coefficients, values of rF defined by equation |
| (5) | 4 | **P3** | no | no | the two variables are independent l(r2) = 1 |
| (8) | 7 | **P3** | no | no | 9'(ZF) , tanh-1 p (1 + )0 |
| (9) | 12 | **P3** | no | no | X )2 z - W )2 with v = 3 degrees of freedom, |
| (10) | 6 | **P3** | no | no | (1) (2) (3) (4) (5) (6) (7) (8) (9) |


## [56] Ruscio J. Constructing confidence intervals for Spearman's rank correlation with ordinal data: a simulation study comparing analytic and bootstrap methods. J Mod Appl Stat Methods. 2008;7(2):416–34.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 2 | **P2** | no | no | S , |
| (2) | 3 | **P2** | no | no | S . |
| (3) | 3 | **P2** | no | no | CI ρ z , |
| (4) | 3 | **P2** | no | no | tanh[)( ])( S r r CL 2/)1( CI tzz ρ S σ S ×±= + , |
| (5) | 4 | **P2** | no | no | z S σ rF , |
| (6) | 4 | **P2** | no | no | + − σ = , |
| (7) | 4 | **P2** | no | no | rBW S σ . |
| (8) | 5 | **P2** | no | no | αL = (1 – CL)/2, |
| (9) | 5 | **P2** | no | no | αU = (1 + CL)/2. |
| (10) | 5 | **P2** | no | no | α z |
| (11) | 5 | **P2** | no | no | α z , |
| (12) | 5 | **P2** | no | no | 0 , |
| (13) | 5 | **P2** | no | no | a , |


## [57] Berger RL. Likelihood ratio tests and intersection-union tests. In: Panchapakesan S, Balakrishnan N, editors. Advances in Statistical Decision Theory and Applications. Boston: Birkhäuser; 1997.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1.1) | 3 | **P4** | no | no | ; |
| (1.1) | 5 | **P4** | no | no | test is determined by |
| (1.2) | 3 | **P4** | no | no | : |
| (1.3) | 4 | **P4** | no | no | i(x): |
| (1.3) | 5 | **P4** | no | no | rst combined via |
| (1.4) | 5 | **P4** | no | no | : |
| (1.4) | 6 | **P4** | no | no | ned in |
| (1.5) | 6 | **P4** | no | no | g: |
| (1.6) | 7 | **P4** | no | no | A : |
| (1.7) | 7 | **P4** | no | no | H0 : 1 = 0 or 2 = 0 versus Ha : 1 6= 0 and 2 6= 0: |
| (1.8) | 8 | **P4** | no | no | — |
| (1.9) | 8 | **P4** | no | no | =2;n21: |
| (1.10) | 9 | **P4** | no | no | — |


## [58] Woods CM. Confidence intervals for gamma-family measures of ordinal association. Psychol Methods. 2007;12(2):185–204.

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (1) | 4 | **P2** | no | no | N , |
| (2) | 4 | **P2** | no | no | , |
| (3) | 4 | **P2** | no | no | ij, |
| (4) | 5 | **P2** | no | no | , |
| (5) | 5 | **P2** | no | no | 2 . |
| (6) | 5 | **P2** | no | no | — |
| (7) | 6 | **P2** | no | no | N  2N  3 , |
| (8) | 6 | **P2** | no | no | NN  1 for i  j, |
| (9) | 6 | **P2** | no | no | N , |
| (10) | 6 | **P2** | no | no | N  1 . |
| (11) | 6 | **P2** | no | no | NN  1 , |
| (12) | 6 | **P2** | no | no | — |
| (13) | 6 | **P2** | no | no | NN  1 , |
| (14) | 6 | **P2** | no | no | , |
| (15) | 7 | **P2** | no | no | N  3 , |
| (16) | 7 | **P2** | no | no | 6N  4 N . |
| (17) | 7 | **P2** | no | no | N  3 , |


## [59] David FN, Mallows CL. The variance of Spearman's rho in normal samples. Biometrika. 1961;48(1–2):19–28.

**Only 2 label(s) found — treat as incomplete and confirm visually.**

| eq. | page | priority | transcribed | verified | context (text preceding the tag) |
|---|---|---|---|---|---|
| (16) | 8 | **P2** | no | no | a n() (x - x2) (Y1 - y3)(x4 - X5)(y4 -Y6) |
| (31w) | 8 | **P2** | no | no | p n04) (xI-x2) (Y1-Y2) (X2-X3) (Y2-y4) |


---

# Part II — sources with no text layer

These five arrived as page images. The regions below were detected as display equations, tables or figures and cropped; each is an image of the original page, and the OCR's reading of it was discarded. **Every one needs transcribing by eye.** The crop filenames refer to the OCR markdown bundle, which lives outside the repository.

Equation numbers are not given because they did not survive OCR — locate each region by page and crop, read its printed equation number off the image, and record it in the `Source` field.


## [13] Brown LD, Cai TT, DasGupta A. Interval estimation for a binomial proportion. Stat Sci. 2001;16(2):101–33.

67 regions across 17 pages. Crops in `brown_cai_dasgupta_2001_img/`.

| page | region | priority | crop | eq. no. (read off image) | transcribed | verified |
|---|---|---|---|---|---|---|
| 2 | r01 | **P2** | `p002_r01.png` |  | no | no |
| 3 | r01 | **P3** | `p003_r01.png` |  | no | no |
| 4 | r01 | **P3** | `p004_r01.png` |  | no | no |
| 4 | r02 | **P3** | `p004_r02.png` |  | no | no |
| 5 | r01 | **P3** | `p005_r01.png` |  | no | no |
| 5 | r02 | **P4** | `p005_r02.png` |  | no | no |
| 6 | r01 | **P4** | `p006_r01.png` |  | no | no |
| 6 | r02 | **P2** | `p006_r02.png` |  | no | no |
| 6 | r03 | **P2** | `p006_r03.png` |  | no | no |
| 7 | r01 | **P3** | `p007_r01.png` |  | no | no |
| 7 | r02 | **P2** | `p007_r02.png` |  | no | no |
| 7 | r03 | **P3** | `p007_r03.png` |  | no | no |
| 7 | r04 | **P3** | `p007_r04.png` |  | no | no |
| 7 | r05 | **P3** | `p007_r05.png` |  | no | no |
| 8 | r01 | **P2** | `p008_r01.png` |  | no | no |
| 8 | r02 | **P3** | `p008_r02.png` |  | no | no |
| 8 | r03 | **P3** | `p008_r03.png` |  | no | no |
| 8 | r04 | **P3** | `p008_r04.png` |  | no | no |
| 8 | r05 | **P3** | `p008_r05.png` |  | no | no |
| 8 | r06 | **P3** | `p008_r06.png` |  | no | no |
| 9 | r01 | **P1** | `p009_r01.png` | (5) | **yes** | **yes** |
| 9 | r02 | **P3** | `p009_r02.png` |  | no | no |
| 9 | r03 | **P3** | `p009_r03.png` |  | no | no |
| 9 | r04 | **P3** | `p009_r04.png` |  | no | no |
| 9 | r05 | **P3** | `p009_r05.png` |  | no | no |
| 10 | r01 | **P4** | `p010_r01.png` |  | no | no |
| 10 | r02 | **P3** | `p010_r02.png` |  | no | no |
| 10 | r03 | **P3** | `p010_r03.png` |  | no | no |
| 10 | r04 | **P3** | `p010_r04.png` |  | no | no |
| 11 | r01 | **P3** | `p011_r01.png` |  | no | no |
| 11 | r02 | **P3** | `p011_r02.png` |  | no | no |
| 12 | r01 | **P1** | `p012_r01.png` | unnumbered | **yes** | **yes** |
| 12 | r02 | **P3** | `p012_r02.png` |  | no | no |
| 12 | r03 | **P3** | `p012_r03.png` |  | no | no |
| 12 | r04 | **P3** | `p012_r04.png` |  | no | no |
| 12 | r05 | **P3** | `p012_r05.png` |  | no | no |
| 12 | r06 | **P3** | `p012_r06.png` |  | no | no |
| 13 | r01 | **P3** | `p013_r01.png` |  | no | no |
| 13 | r02 | **P3** | `p013_r02.png` |  | no | no |
| 13 | r03 | **P3** | `p013_r03.png` |  | no | no |
| 14 | r01 | **P2** | `p014_r01.png` |  | no | no |
| 14 | r02 | **P2** | `p014_r02.png` |  | no | no |
| 14 | r03 | **P3** | `p014_r03.png` |  | no | no |
| 14 | r04 | **P3** | `p014_r04.png` |  | no | no |
| 15 | r01 | **P2** | `p015_r01.png` |  | no | no |
| 15 | r02 | **P2** | `p015_r02.png` |  | no | no |
| 15 | r03 | **P2** | `p015_r03.png` |  | no | no |
| 15 | r04 | **P2** | `p015_r04.png` |  | no | no |
| 15 | r05 | **P1** | `p015_r05.png` |  | no | no |
| 15 | r06 | **P1** | `p015_r06.png` |  | no | no |
| 15 | r07 | **P1** | `p015_r07.png` |  | no | no |
| 15 | r08 | **P1** | `p015_r08.png` |  | no | no |
| 15 | r09 | **P3** | `p015_r09.png` |  | no | no |
| 16 | r01 | **P1** | `p016_r01.png` |  | no | no |
| 16 | r02 | **P2** | `p016_r02.png` |  | no | no |
| 16 | r03 | **P3** | `p016_r03.png` |  | no | no |
| 16 | r04 | **P3** | `p016_r04.png` |  | no | no |
| 16 | r05 | **P3** | `p016_r05.png` |  | no | no |
| 16 | r06 | **P3** | `p016_r06.png` |  | no | no |
| 17 | r01 | **P4** | `p017_r01.png` |  | no | no |
| 17 | r02 | **P3** | `p017_r02.png` |  | no | no |
| 17 | r03 | **P3** | `p017_r03.png` |  | no | no |
| 18 | r01 | **P2** | `p018_r01.png` |  | no | no |
| 18 | r02 | **P2** | `p018_r02.png` |  | no | no |
| 18 | r03 | **P3** | `p018_r03.png` |  | no | no |
| 18 | r04 | **P3** | `p018_r04.png` |  | no | no |
| 18 | r05 | **P3** | `p018_r05.png` |  | no | no |


## [16] Agresti A, Coull BA. Approximate is better than "exact" for interval estimation of binomial proportions. Am Stat. 1998;52(2):119–26.

40 regions across 8 pages. Crops in `agresti_coull_1998_img/`.

| page | region | priority | crop | eq. no. (read off image) | transcribed | verified |
|---|---|---|---|---|---|---|
| 1 | r01 | **P2** | `p001_r01.png` |  | no | no |
| 1 | r02 | **P1** | `p001_r02.png` | unnumbered | **yes** | **yes** |
| 1 | r03 | **P3** | `p001_r03.png` |  | no | no |
| 2 | r01 | **P2** | `p002_r01.png` |  | no | no |
| 2 | r02 | **P2** | `p002_r02.png` |  | no | no |
| 2 | r03 | **P1** | `p002_r03.png` | (2) | **yes** | **yes** |
| 2 | r04 | **P2** | `p002_r04.png` |  | no | no |
| 2 | r05 | **P2** | `p002_r05.png` |  | no | no |
| 3 | r01 | **P3** | `p003_r01.png` |  | no | no |
| 3 | r02 | **P3** | `p003_r02.png` |  | no | no |
| 3 | r03 | **P3** | `p003_r03.png` |  | no | no |
| 3 | r04 | **P3** | `p003_r04.png` |  | no | no |
| 3 | r05 | **P3** | `p003_r05.png` |  | no | no |
| 3 | r06 | **P3** | `p003_r06.png` |  | no | no |
| 4 | r01 | **P3** | `p004_r01.png` |  | no | no |
| 5 | r01 | **P3** | `p005_r01.png` |  | no | no |
| 5 | r02 | **P3** | `p005_r02.png` |  | no | no |
| 5 | r03 | **P3** | `p005_r03.png` |  | no | no |
| 5 | r04 | **P3** | `p005_r04.png` |  | no | no |
| 5 | r05 | **P3** | `p005_r05.png` |  | no | no |
| 5 | r06 | **P3** | `p005_r06.png` |  | no | no |
| 5 | r07 | **P3** | `p005_r07.png` |  | no | no |
| 5 | r08 | **P3** | `p005_r08.png` |  | no | no |
| 5 | r09 | **P3** | `p005_r09.png` |  | no | no |
| 5 | r10 | **P3** | `p005_r10.png` |  | no | no |
| 5 | r11 | **P3** | `p005_r11.png` |  | no | no |
| 5 | r12 | **P3** | `p005_r12.png` |  | no | no |
| 5 | r13 | **P3** | `p005_r13.png` |  | no | no |
| 5 | r14 | **P3** | `p005_r14.png` |  | no | no |
| 5 | r15 | **P3** | `p005_r15.png` |  | no | no |
| 5 | r16 | **P3** | `p005_r16.png` |  | no | no |
| 5 | r17 | **P3** | `p005_r17.png` |  | no | no |
| 5 | r18 | **P3** | `p005_r18.png` |  | no | no |
| 5 | r19 | **P3** | `p005_r19.png` |  | no | no |
| 6 | r01 | **P3** | `p006_r01.png` |  | no | no |
| 6 | r02 | **P3** | `p006_r02.png` |  | no | no |
| 6 | r03 | **P3** | `p006_r03.png` |  | no | no |
| 6 | r04 | **P3** | `p006_r04.png` |  | no | no |
| 7 | r01 | **P3** | `p007_r01.png` |  | no | no |
| 8 | r01 | **P2** | `p008_r01.png` |  | no | no |


## [19] Fisher RA. On the "probable error" of a coefficient of correlation deduced from a small sample. Metron. 1921;1:3–32.

77 regions across 23 pages. Crops in `fisher_1921_img/`.

| page | region | priority | crop | eq. no. (read off image) | transcribed | verified |
|---|---|---|---|---|---|---|
| 2 | r01 | **P3** | `p002_r01.png` |  | no | no |
| 4 | r01 | **P3** | `p004_r01.png` |  | no | no |
| 4 | r02 | **P2** | `p004_r02.png` |  | no | no |
| 5 | r01 | **P3** | `p005_r01.png` |  | no | no |
| 5 | r02 | **P3** | `p005_r02.png` |  | no | no |
| 5 | r03 | **P3** | `p005_r03.png` |  | no | no |
| 5 | r04 | **P3** | `p005_r04.png` |  | no | no |
| 5 | r05 | **P3** | `p005_r05.png` |  | no | no |
| 5 | r06 | **P3** | `p005_r06.png` |  | no | no |
| 5 | r07 | **P3** | `p005_r07.png` |  | no | no |
| 5 | r08 | **P3** | `p005_r08.png` |  | no | no |
| 6 | r01 | **P3** | `p006_r01.png` |  | no | no |
| 6 | r02 | **P3** | `p006_r02.png` |  | no | no |
| 6 | r03 | **P3** | `p006_r03.png` |  | no | no |
| 6 | r04 | **P3** | `p006_r04.png` |  | no | no |
| 6 | r05 | **P3** | `p006_r05.png` |  | no | no |
| 7 | r01 | **P3** | `p007_r01.png` |  | no | no |
| 7 | r02 | **P3** | `p007_r02.png` |  | no | no |
| 7 | r03 | **P3** | `p007_r03.png` |  | no | no |
| 7 | r04 | **P3** | `p007_r04.png` |  | no | no |
| 7 | r05 | **P3** | `p007_r05.png` |  | no | no |
| 8 | r01 | **P3** | `p008_r01.png` |  | no | no |
| 8 | r02 | **P2** | `p008_r02.png` |  | no | no |
| 8 | r03 | **P3** | `p008_r03.png` |  | no | no |
| 9 | r01 | **P3** | `p009_r01.png` |  | no | no |
| 9 | r02 | **P3** | `p009_r02.png` |  | no | no |
| 9 | r03 | **P2** | `p009_r03.png` |  | no | no |
| 10 | r01 | **P3** | `p010_r01.png` |  | no | no |
| 10 | r02 | **P3** | `p010_r02.png` |  | no | no |
| 10 | r03 | **P3** | `p010_r03.png` |  | no | no |
| 11 | r01 | **P3** | `p011_r01.png` |  | no | no |
| 11 | r02 | **P3** | `p011_r02.png` |  | no | no |
| 11 | r03 | **P1** | `p011_r03.png` |  | no | no |
| 11 | r04 | **P3** | `p011_r04.png` |  | no | no |
| 12 | r01 | **P3** | `p012_r01.png` |  | no | no |
| 12 | r02 | **P3** | `p012_r02.png` |  | no | no |
| 12 | r03 | **P1** | `p012_r03.png` |  | no | no |
| 12 | r04 | **P1** | `p012_r04.png` |  | no | no |
| 12 | r05 | **P1** | `p012_r05.png` |  | no | no |
| 12 | r06 | **P3** | `p012_r06.png` |  | no | no |
| 13 | r01 | **P3** | `p013_r01.png` |  | no | no |
| 14 | r01 | **P3** | `p014_r01.png` |  | no | no |
| 15 | r01 | **P3** | `p015_r01.png` |  | no | no |
| 16 | r01 | **P3** | `p016_r01.png` |  | no | no |
| 16 | r02 | **P3** | `p016_r02.png` |  | no | no |
| 17 | r01 | **P3** | `p017_r01.png` |  | no | no |
| 17 | r02 | **P3** | `p017_r02.png` |  | no | no |
| 18 | r01 | **P3** | `p018_r01.png` |  | no | no |
| 18 | r02 | **P3** | `p018_r02.png` |  | no | no |
| 18 | r03 | **P3** | `p018_r03.png` |  | no | no |
| 18 | r04 | **P3** | `p018_r04.png` |  | no | no |
| 18 | r05 | **P3** | `p018_r05.png` |  | no | no |
| 19 | r01 | **P2** | `p019_r01.png` |  | no | no |
| 19 | r02 | **P2** | `p019_r02.png` |  | no | no |
| 19 | r03 | **P2** | `p019_r03.png` |  | no | no |
| 20 | r01 | **P3** | `p020_r01.png` |  | no | no |
| 20 | r02 | **P3** | `p020_r02.png` |  | no | no |
| 20 | r03 | **P3** | `p020_r03.png` |  | no | no |
| 20 | r04 | **P3** | `p020_r04.png` |  | no | no |
| 21 | r01 | **P3** | `p021_r01.png` |  | no | no |
| 21 | r02 | **P3** | `p021_r02.png` |  | no | no |
| 21 | r03 | **P3** | `p021_r03.png` |  | no | no |
| 21 | r04 | **P3** | `p021_r04.png` |  | no | no |
| 25 | r01 | **P3** | `p025_r01.png` |  | no | no |
| 25 | r02 | **P3** | `p025_r02.png` |  | no | no |
| 25 | r03 | **P3** | `p025_r03.png` |  | no | no |
| 27 | r01 | **P3** | `p027_r01.png` |  | no | no |
| 27 | r02 | **P3** | `p027_r02.png` |  | no | no |
| 27 | r03 | **P3** | `p027_r03.png` |  | no | no |
| 27 | r04 | **P3** | `p027_r04.png` |  | no | no |
| 28 | r01 | **P3** | `p028_r01.png` |  | no | no |
| 28 | r02 | **P3** | `p028_r02.png` |  | no | no |
| 29 | r01 | **P3** | `p029_r01.png` |  | no | no |
| 29 | r02 | **P3** | `p029_r02.png` |  | no | no |
| 29 | r03 | **P3** | `p029_r03.png` |  | no | no |
| 29 | r04 | **P3** | `p029_r04.png` |  | no | no |
| 29 | r05 | **P3** | `p029_r05.png` |  | no | no |


## [32] Hoeffding W. A non-parametric test of independence. Ann Math Stat. 1948;19(4):546–57.

59 regions across 12 pages. Crops in `hoeffding_1948_img/`.

| page | region | priority | crop | eq. no. (read off image) | transcribed | verified |
|---|---|---|---|---|---|---|
| 1 | r01 | **P3** | `p001_r01.png` |  | no | no |
| 1 | r02 | **P3** | `p001_r02.png` |  | no | no |
| 1 | r03 | **P3** | `p001_r03.png` |  | no | no |
| 2 | r01 | **P3** | `p002_r01.png` |  | no | no |
| 2 | r02 | **P3** | `p002_r02.png` |  | no | no |
| 2 | r03 | **P3** | `p002_r03.png` |  | no | no |
| 2 | r04 | **P3** | `p002_r04.png` |  | no | no |
| 3 | r01 | **P3** | `p003_r01.png` |  | no | no |
| 3 | r02 | **P3** | `p003_r02.png` |  | no | no |
| 3 | r03 | **P3** | `p003_r03.png` |  | no | no |
| 3 | r04 | **P1** | `p003_r04.png` |  | no | no |
| 3 | r05 | **P3** | `p003_r05.png` |  | no | no |
| 3 | r06 | **P3** | `p003_r06.png` |  | no | no |
| 4 | r01 | **P1** | `p004_r01.png` |  | no | no |
| 4 | r02 | **P2** | `p004_r02.png` |  | no | no |
| 4 | r03 | **P2** | `p004_r03.png` |  | no | no |
| 4 | r04 | **P3** | `p004_r04.png` |  | no | no |
| 5 | r01 | **P3** | `p005_r01.png` |  | no | no |
| 5 | r02 | **P3** | `p005_r02.png` |  | no | no |
| 5 | r03 | **P3** | `p005_r03.png` |  | no | no |
| 5 | r04 | **P3** | `p005_r04.png` |  | no | no |
| 5 | r05 | **P3** | `p005_r05.png` |  | no | no |
| 5 | r06 | **P3** | `p005_r06.png` |  | no | no |
| 6 | r01 | **P3** | `p006_r01.png` |  | no | no |
| 6 | r02 | **P3** | `p006_r02.png` |  | no | no |
| 6 | r03 | **P3** | `p006_r03.png` |  | no | no |
| 6 | r04 | **P3** | `p006_r04.png` |  | no | no |
| 6 | r05 | **P3** | `p006_r05.png` |  | no | no |
| 6 | r06 | **P3** | `p006_r06.png` |  | no | no |
| 6 | r07 | **P3** | `p006_r07.png` |  | no | no |
| 7 | r01 | **P3** | `p007_r01.png` |  | no | no |
| 7 | r02 | **P3** | `p007_r02.png` |  | no | no |
| 7 | r03 | **P3** | `p007_r03.png` |  | no | no |
| 7 | r04 | **P3** | `p007_r04.png` |  | no | no |
| 8 | r01 | **P3** | `p008_r01.png` |  | no | no |
| 8 | r02 | **P3** | `p008_r02.png` |  | no | no |
| 8 | r03 | **P3** | `p008_r03.png` |  | no | no |
| 9 | r01 | **P4** | `p009_r01.png` |  | no | no |
| 9 | r02 | **P3** | `p009_r02.png` |  | no | no |
| 9 | r03 | **P3** | `p009_r03.png` |  | no | no |
| 9 | r04 | **P3** | `p009_r04.png` |  | no | no |
| 10 | r01 | **P3** | `p010_r01.png` |  | no | no |
| 10 | r02 | **P3** | `p010_r02.png` |  | no | no |
| 10 | r03 | **P3** | `p010_r03.png` |  | no | no |
| 10 | r04 | **P3** | `p010_r04.png` |  | no | no |
| 10 | r05 | **P3** | `p010_r05.png` |  | no | no |
| 10 | r06 | **P3** | `p010_r06.png` |  | no | no |
| 10 | r07 | **P3** | `p010_r07.png` |  | no | no |
| 11 | r01 | **P3** | `p011_r01.png` |  | no | no |
| 11 | r02 | **P3** | `p011_r02.png` |  | no | no |
| 11 | r03 | **P3** | `p011_r03.png` |  | no | no |
| 11 | r04 | **P3** | `p011_r04.png` |  | no | no |
| 12 | r01 | **P1** | `p012_r01.png` |  | no | no |
| 12 | r02 | **P3** | `p012_r02.png` |  | no | no |
| 12 | r03 | **P3** | `p012_r03.png` |  | no | no |
| 12 | r04 | **P3** | `p012_r04.png` |  | no | no |
| 12 | r05 | **P3** | `p012_r05.png` |  | no | no |
| 12 | r06 | **P3** | `p012_r06.png` |  | no | no |
| 12 | r07 | **P3** | `p012_r07.png` |  | no | no |


## [44] Blomqvist N. On a measure of dependence between two random variables. Ann Math Stat. 1950;21(4):593–600.

36 regions across 8 pages. Crops in `blomqvist_1950_img/`.

| page | region | priority | crop | eq. no. (read off image) | transcribed | verified |
|---|---|---|---|---|---|---|
| 1 | r01 | **P3** | `p001_r01.png` |  | no | no |
| 1 | r02 | **P3** | `p001_r02.png` |  | no | no |
| 2 | r01 | **P3** | `p002_r01.png` |  | no | no |
| 2 | r02 | **P3** | `p002_r02.png` |  | no | no |
| 2 | r03 | **P3** | `p002_r03.png` |  | no | no |
| 2 | r04 | **P3** | `p002_r04.png` |  | no | no |
| 2 | r05 | **P3** | `p002_r05.png` |  | no | no |
| 2 | r06 | **P3** | `p002_r06.png` |  | no | no |
| 3 | r01 | **P3** | `p003_r01.png` |  | no | no |
| 3 | r02 | **P3** | `p003_r02.png` |  | no | no |
| 3 | r03 | **P3** | `p003_r03.png` |  | no | no |
| 3 | r04 | **P3** | `p003_r04.png` |  | no | no |
| 3 | r05 | **P3** | `p003_r05.png` |  | no | no |
| 4 | r01 | **P3** | `p004_r01.png` |  | no | no |
| 4 | r02 | **P3** | `p004_r02.png` |  | no | no |
| 4 | r03 | **P2** | `p004_r03.png` |  | no | no |
| 4 | r04 | **P2** | `p004_r04.png` |  | no | no |
| 4 | r05 | **P2** | `p004_r05.png` |  | no | no |
| 4 | r06 | **P2** | `p004_r06.png` |  | no | no |
| 4 | r07 | ~~P1~~ **P4** | `p004_r07.png` | — | n/a | one line: $Eq' \sim q$ |
| 4 | r08 | **P2** | `p004_r08.png` |  | no | no |
| 5 | r01 | **P2** | `p005_r01.png` |  | no | no |
| 5 | r02 | **P3** | `p005_r02.png` |  | no | no |
| 5 | r03 | **P3** | `p005_r03.png` |  | no | no |
| 5 | r04 | **P3** | `p005_r04.png` |  | no | no |
| 6 | r01 | **P4** | `p006_r01.png` |  | no | no |
| 6 | r02 | ~~P1~~ **P5** | `p006_r02.png` | — | n/a | numeric table, not an equation |
| 6 | r03 | **P3** | `p006_r03.png` |  | no | no |
| 6 | r04 | **P2** | `p006_r04.png` |  | no | no |
| 7 | r01 | **P3** | `p007_r01.png` |  | no | no |
| 7 | r02 | **P3** | `p007_r02.png` |  | no | no |
| 7 | r03 | **P3** | `p007_r03.png` |  | no | no |
| 7 | r04 | **P3** | `p007_r04.png` |  | no | no |
| 7 | r05 | **P3** | `p007_r05.png` |  | no | no |
| 8 | r01 | **P3** | `p008_r01.png` |  | no | no |
| 8 | r02 | **P3** | `p008_r02.png` |  | no | no |


---

## Not available

- **[18]** Bradley JV. Robustness? Br J Math Stat Psychol. 1978;31(2):144-52. Paywalled, no USC access. The 0.925-0.975 coverage band quoted in `STAGE_P1_DESIGN.md` traces to this paper and is currently uncited.
- **[33]** Cohen 1960 — SAGE paywall, no USC access.
- **[40]** Cramer 1946 — a book; available via Google Scholar.
- **[46]** Olsson 1979 polychoric — paper copy in USC stacks; scannable.

---

# Part III — transcribed equations

Each block below was read **off the page image**, not off a text layer, and so carries
`verified: yes`. That is the only claim being made: the LaTeX matches the printed page.
Whether the implementation matches the LaTeX is a separate question and is untouched.

## [13] Brown LD, Cai TT, DasGupta A. Interval estimation for a binomial proportion. Stat Sci. 2001;16(2):101-33.

### Agresti–Coull interval, as restated by Brown, Cai and DasGupta

- **Source:** as above — eq. (5), archive p. 9
- **Implements:** *(unfilled)*
- **Estimand:** binomial $p$
- **Assumptions:** large-sample; recommended in this paper for larger $n$
- **transcribed:** yes · **verified:** yes

$$
CI_{AC} = \tilde{p} \pm \kappa (\tilde{p}\tilde{q})^{1/2} \tilde{n}^{-1/2}
$$

*Notes:* the paper's own compact notation — $\tilde{n} = n + \kappa^2$,
$\tilde{p} = \tilde{X}/\tilde{n}$ with $\tilde{X} = X + \kappa^2/2$, $\tilde{q} = 1 - \tilde{p}$,
$\kappa$ the normal quantile. Confirm the definitions of $\tilde{X}$ and $\tilde{n}$ on the
same page before use; only the displayed line above has been verified.

### Expected length of an interval

- **Source:** as above — unnumbered, archive p. 12, in the expected-length section
- **Estimand:** $E_{n,p}(\text{length})$ for interval with endpoints $L(x,n)$, $U(x,n)$
- **transcribed:** yes · **verified:** yes

$$
E_{n,p}(\text{length}(CI)) = \sum_{x=0}^{n} \big(U(x,n) - L(x,n)\big) \binom{n}{x} p^{x}(1-p)^{n-x}
$$

*Notes:* directly usable as an exact expected-length check in Stage 0 — no simulation
needed, since the sum is finite and closed form for any interval whose endpoints can be
evaluated at each $x$.

## [16] Agresti A, Coull BA. Approximate is better than "exact" for interval estimation of binomial proportions. Am Stat. 1998;52(2):119-26.

### Clopper–Pearson endpoints, defining equations

- **Source:** as above — unnumbered, archive p. 1, defining the "exact" interval
- **Estimand:** binomial $p$; the endpoints solve these in $p_0$
- **transcribed:** yes · **verified:** yes

$$
\sum_{k=x}^{n} \binom{n}{k} p_0^{k}(1-p_0)^{n-k} = \alpha/2
\qquad\text{and}\qquad
\sum_{k=0}^{x} \binom{n}{k} p_0^{k}(1-p_0)^{n-k} = \alpha/2
$$

*Notes:* the lower bound is $0$ when $x = 0$ and the upper bound is $1$ when $x = n$.
This is the definition to test `Clopper-Pearson` against — solve directly rather than
calling the beta-quantile shortcut, and the two must agree.

### Score (Wilson) interval, as printed in this paper

- **Source:** as above — eq. (2), archive p. 2
- **Estimand:** binomial $p$
- **transcribed:** yes · **verified:** yes

$$
\left( \hat{p} + \frac{z_{\alpha/2}^{2}}{2n} \pm z_{\alpha/2}
\sqrt{\big[\hat{p}(1-\hat{p}) + z_{\alpha/2}^{2}/4n\big]/n} \right)
\Big/ \left( 1 + z_{\alpha/2}^{2}/n \right)
$$

*Notes:* this supersedes the Wilson transcription in the worked-example section above,
which was reconstructed rather than read. Prefer this one.

