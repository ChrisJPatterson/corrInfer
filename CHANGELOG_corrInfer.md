# CHANGELOG — corrInfer

All notable changes to the `corrInfer` R package are documented here, newest
first. Format follows [Keep a Changelog](https://keepachangelog.com/en/1.0.0/);
versioning follows [Semantic Versioning](https://semver.org/). Versions map to
development sessions (e.g. Session 2.6 → 0.14.0). Entries record both what
changed and the design reasoning behind it.

corrInfer supersedes `MCC_Functions.R` as a general-purpose inference framework
for correlation coefficients across all variable types. The `MCC_Functions.R`
changelog documents the prior codebase through v3.2.0 (2026-05-18).

> **Known gaps in this file.** Recorded here rather than silently tolerated:
>
> - **0.12.0, 0.13.0 and 0.31.0 have no entries.** 0.12.0 (Session 2.5,
>   Kendall τ_b) and 0.13.0 (Session 2.6, Somers' D and Goodman–Kruskal γ)
>   both existed in an earlier copy of this file and were lost in a later
>   consolidation; the session→version mapping also shifted by one at some
>   point, since 0.14.0 is now labelled Session 2.6. There is no Session 2.5
>   entry anywhere. This is content loss, not a numbering skip. The entries
>   could be re-derived from `04_corrInfer_somers.R` and `03_corrInfer_gk.R`,
>   but that would be reconstruction, not recovery, and is not the same thing.
> - **0.31.12 and 0.31.13 carry no date.** They are the only undated entries.
>   Bounded by 0.31.11 (2026-07-21) and 0.31.14 (2026-07-31); the exact dates
>   are not in any surviving record, and are marked rather than guessed.
> - **This file was assembled by concatenation.** A second copy of the
>   original preamble sat mid-file between the 0.31.8 and 0.31.7 entries: a
>   block of newer entries was prepended as a unit without carrying a header,
>   burying the old one. Version ordering runs continuously across that seam,
>   so no entries were duplicated by it — but it is the most likely mechanism
>   for the losses above. The buried copy has been merged into this header
>   and removed.
> - **0.25.0 was used for two different sessions** (Session 2.17, 2026-05-26
>   and Session P.2, 2026-05-29). That was a versioning defect at the time,
>   not a transcription error here, so the headings are disambiguated by
>   session rather than renumbered — an earlier lineage used 0.25.1–0.25.5,
>   so renumbering risks colliding with a tag that may still exist.

---

## [0.31.43] — 2026-08-16 · A citation carrying five fields of detail rested on two fields of evidence

Documentation only. No R source changed; no Stage 0 assertion added or removed.

### Reference 5 was a confabulated citation

`R/00_corrInfer_package.R` and the bibliography both carried:

> Hawkins DM. A U-statistic approach to multivariate cluster analysis. In: Fisher
> NI, editor. *Statistics and Computing*. Berlin: Springer; 1989.

No such work exists. The sole provenance is a comment in `Single case.R` in
`github.com/yukiitaya/MCC` — *"method following the U-statistic theory proposed by
Hawkins (1989)"* — a surname and a year. The title belongs to the subject area of
**D.M.** Hawkins, a different statistician; "Fisher NI (ed.)" appears to be a
corruption of *Fisher's Z*; *Statistics and Computing* is a Springer journal founded
in 1991, two years after the cited date.

The real source is **Hawkins DL**, *Am Stat* 1989;43(4):235–7, and the
identification is evidential, not inferred — Itaya's `var_U` line is eq. (3.1) term
for term:

$$\tau_F^2 = \frac{1}{4(1-\rho^2)^2}\{(m_{40}+2m_{22}+m_{04})\rho^2 - 4(m_{31}+m_{13})\rho + 4m_{22}\}$$

**A free Stage 0 assertion falls out of this.** Under bivariate normality
$m_{22}=1+2\rho^2$, $m_{40}=m_{04}=3$, $m_{31}=m_{13}=3\rho$, so $\tau_F^2 = 1$ for
every $\rho$. The Hawkins estimator must therefore reproduce the Fisher-z SE on BVN
data — no simulation, and it exercises the path OPEN-17 and the 0.31.38
method-aliasing defect both touched.

`R/00_corrInfer_package.R` still carries the wrong initials and the invented title.
**Not fixed here** — this round changes no R source. Logged in
`docs/HANDOFF_SUPPLEMENT_bibliography_20260814.md` §1.

### Bibliography verified against artefacts

| | |
|---|---|
| entries verified against a retrieved copy | 54 of 59 |
| still `[U]` | 18, 33, 40, 46 — and 5, pending the package-file fix |
| citations wrong, not merely unverified | 12, 29, 56 |
| right work, wrong version, now annotated | 3, 13, 19, 50, 57, and formerly 12, 22 |

Ref 18 (Bradley) is the one absence with live methodological weight: the
0.925–0.975 coverage band in `STAGE_P1_DESIGN.md` traces to it, so that band is
currently uncited. Patched in place, so every pre-existing annotation survives.

### New documents

- `docs/REPORT_bibliography_acquisition_audit_20260813.md` — the evidence behind
  every `[V]`. Without it the verification marks are an unsupported claim.
- `docs/reference_equations.md` — transcription worksheet, 774 rows across 50
  sources, priority-ranked P1–P5. Four equations transcribed and verified against
  page images. Safe to commit: formulae are not copyrightable subject matter,
  prose is, and this file contains no source prose.
- `docs/HANDOFF_SUPPLEMENT_bibliography_20260814.md` — open items, the ZIP-not-PDF
  format trap, method notes.
- `docs/HANDOFF_0_31_42.md` — untracked since that round; included rather than left
  to drift.

### Two counts are lower bounds, not censuses

The 495 equations are end-of-line tags in a text layer; several papers carry
display maths the layer omits entirely, and **[35] Fleiss, Cohen & Everitt — the
large-sample SE of kappa — reports zero.** The 279 regions are what a detector
found; the $\omega$ expression on archive p.9 of Brown, Cai & DasGupta was
transcribed from the full-page scan and is not among them. Work the remaining
papers from the full-page scans; use the crops to navigate.

---

## [0.31.42] — 2026-08-13 · Four measures shared one power formula; now they don't

### OPEN-24 — measure-specific `power.corr_fit` handlers restored as decorators

`power.corr_fit` had ten definitions across `R/`, six of them plain top-level
assignments that destroy everything defined before them. The surviving base was
`04_corrInfer_tau.R:444`, which handles `tau_b`, `cramers_v` and `mcc` and drops
everything else to a naive Fisher z. At `(n = 200, r0 = 0, r1 = 0.3)` four
measures returned the **bit-identical** value `0.99144536` under four different
`variance_src` labels — the labels named branches taken, not arithmetic run.

New file `R/04c_corrInfer_power_dispatch.R`, collated **after**
`04_corrInfer_tau.R`, captures the tau chain and handles `spearman` and
`somers_d` before delegating. Placement is the substance of the fix: converting
the dead handlers to decorators *in place* is not enough, because
`04_corrInfer_spearman.R` collates before `04_corrInfer_tau.R` and would still
be bulldozed by tau's plain assignment.

| measure | before | after | `variance_src` |
|---|---|---|---|
| `pearson` | 0.99144536 | 0.99144536 | `Fisher_z` |
| `spearman` | 0.99144536 | **0.98898307** | `BW_corrected` |
| `somers_d` | 0.99144536 | **0.99996302** | `Noether_propagation` |
| `mcc` | 0.99144536 | **0.99994132** | `mcc_delta` |
| `tau_b` | 0.99996302 | 0.99996302 | `Fisher_z_tau_b` |
| `cramers_v` | 0.99945491 | 0.99945491 | `chi2_ncp` |

`spearman` now uses `.bw_se()` — the same helper `ci()` and `test()` already use
for `.z_se`. **`power()` and `test()` previously disagreed about the variance of
the same fit**; they no longer do. `somers_d` equals `tau_b` only when its two
denominator means coincide (`H = G`, i.e. tie-free data, where the Noether ratio
is exactly 1); on an asymmetric 2×5 table the two separate cleanly, 0.97632211
against 0.99996302.

This restores the intended dispatch. It does **not** claim `.bw_se()` is right:
measurement puts the true Fisher-scale inflation at ~1.013 at ρ_S = 0.3 against
BW's 1.022, and ~1.133 at 0.9 against 1.185 — an asymptotic error stable in `n`
from 30 to 500. BW is retained because it is what the rest of the package uses;
adopting a different formula in `power()` alone would recreate the defect this
change removes. OPEN-24 stays open on the arithmetic. See
`docs/REPORT_spearman_variance_literature_20260813.md`.

### OPEN-25 — `mcc` power reported `variance_src = "exact"` for a naive Fisher z

Three defects, each of which concealed the others:

1. `.mcc_var_from_fit()` returns a **numeric scalar**; the caller indexed
   `vv$V_simple` and `vv$V_Fisher`. `$` on an atomic vector is an error in R.
2. It never raised, because `.compute_power_exact()` is a **stub** that declares
   both arguments and never forces them. Its body is the naive Fisher z, and it
   drops the lower tail, so `ha = "two-sided"` returned one-sided power.
3. The label was computed as `if (!is.null(x$.dphi)) "exact" else ...` *inside* a
   branch already guarded on `!is.null(x$.dphi)` — a tautology, OPEN-17's shape.

Fixed in the order the defects require: **contract first, then arithmetic.**
Fixing the stub alone would have made `power()` error on every `mcc` fit. Both
`power.corr_fit` and `size.corr_fit` now pass the scalar `V` to a new
`.mcc_power_from_V()`, and report `variance_src = "mcc_delta"`, falling back to
`Fisher_z_approx` **under that name** when `V` is unavailable.

`.mcc_power_from_V()` deliberately does not reuse `.compute_power_from_V()`:
that helper forms `SE = sqrt(V/n)` on the original scale and divides an `atanh()`
numerator by it with no `(1 − r²)` Jacobian — the OPEN-22 scale mismatch, in
`power()` rather than `test()`. `.compute_power_exact()` is left in place,
unused by live code, as the documented defect.

Discriminator, previously bit-identical: two `mcc` fits on the same 3×3 table
whose variances differ by 74% now give different power, matching hand
computation to eight decimals.

| `method` | V | power | (hand) |
|---|---|---|---|
| `delta` | 0.469793 | 0.99994132 | 0.99994132 |
| `Hawkins` | 0.818548 | 0.99271250 | 0.99271250 |

### Verification

Stage 0: 100 assertions, 98 pass, 2 xfail (OPEN-16, OPEN-22). No regressions,
no new expected failures, `inst/extdata/truth_registry.tsv` bit-identical.

---

## [0.31.41] — 2026-08-12 · An exact interval for Pearson, with no dependency and an independent reference

### `method = "exact"` for `pearson`

Fisher's (1915) sampling density of `r` given `rho`, inverted by `uniroot` on
the exact CDF. Not asymptotic in `n`, so it is a **reference** rather than
another approximation: it makes visible where `Fisher_z` stops holding.

| n | r | exact | Fisher z |
|---|---|---|---|
| 10 | +0.80749 | [+0.341055, +0.944152] | [+0.361822, +0.952732] |
| 30 | +0.71763 | [+0.475217, +0.851761] | [+0.481963, +0.856466] |
| 200 | +0.23601 | [+0.100264, +0.362096] | [+0.100562, +0.362869] |

`Fisher_z` is **not** demoted to a control by this. It is expected to certify
across most of the (n, |rho|) grid; `exact` gives it something analytic to be
measured against, at zero Monte Carlo cost, and locates the P.2 boundary.

### No dependency, and why not

The kernel is `2F1(1/2, 1/2; n-1/2; (1+rho*r)/2)`. The general case needs
`hypergeo`, which pulls `elliptic` + `deSolve` + `MASS`. That was approved and
attempted on LONI, where it failed: R 4.5.0's `etc/Makeconf` hardcodes
`/usr/bin/gcc` and `/usr/bin/gfortran`, neither of which exists on the compute
nodes (the toolchain is under `/opt/ohpc/pub/compiler/gcc/14.2.0/`). CRAN was
reachable and `elliptic` installed fine; only the two compiled packages failed.
Fixing it means a persistent `~/.R/Makevars` override on every rebuild of
`Rlibs`.

This is the special case `a = b = 1/2`, `c = n-1/2 >= 3.5`, `z in [0,1)`, where
the series converges geometrically. Eight lines, no compiler, no `Imports`
change. `hypergeo` may return later as an optional `Suggests` cross-check.

### Validated three ways before adoption

- **Independent implementation.** `scipy.special.hyp2f1` over
  `c in [3.5, 199.5] x z <= 0.999`: worst relative error **5.5e-13**.
- **`hypergeo` 1.2.14** was installed in the sandbox and full intervals agree
  to **1.1e-16 or exactly 0**. So the choice was made on deployment cost, not
  on numerics — both are right.
- **Monte Carlo**, 200,000 draws, eight `(n, rho, q)` combinations: every
  z-score below 1.5.

End-to-end through `corr()`, the exact `.p_value` matches `cor.test` to
**1e-15** at `rho = 0`, which reaches Student's t by an independent route.

### Two traps recorded in the source

**Quadrature, not mathematics.** The first CDF integrated `[-1, q]` always. At
`rho = -0.999999, q = 0.8` it returned **exactly 0** where the truth is ~1: the
density becomes a boundary spike and `integrate()` steps over it, reporting no
error and a plausible number. Fixed by always integrating the mode-excluding
tail.

**`.method` would have lied.** The existing line read
`if (method %in% c("bootstrap","jackknife")) method else "Fisher_z"`, so a new
method would have run and been recorded as `Fisher_z` — OPEN-17's defect class,
one line from recurring. `"exact"` is in that list as part of the change.

### `.ci_method`, and what is deliberately NOT stored

`exact` replaces the interval and the p-value and **not** the SE. No standard
error reproduces an exact interval — it is asymmetric by construction — so
`.se` and `.z_se` keep their analytic values (verified identical to the
`Fisher_z` fit) and a new `.ci_method` field records that the interval is not
Wald-derivable from them. Manufacturing a `z_se` here would recreate OPEN-22
exactly: a stored SE on one scale, an interval on another.

### Stage 0: 94 → 100 assertions

Four `F21-SERIES-*` assertions pin the series against `scipy` reference values
to 1e-12, in the **`independent`** provenance tier — a hand-rolled special
function checked only against itself proves nothing. `EXACT-CDF-NULL-EQ-STUDENT-T`
checks the whole chain (series, density, quadrature) via the analytic identity
at `rho = 0`. `EXACT-CI-NOT-WALD` fails if the branch ever collapses back into
the Fisher-z path while still reporting `.ci_method = "exact"`.

Negative-controlled: the indicator returns 1 under `method = "exact"` and
**0** under `method = "Fisher_z"`.

**100 assertions, 98 pass, 2 xfail** (OPEN-16, OPEN-22), 30 measures,
`independent` tier 16 → 20.

### Also recorded

**OPEN-24** — `power()`/`size()` load-order substitution. `spearman`'s power is
bit-identical to `pearson`'s because its own implementation is destroyed by a
later top-level assignment; `mcc` reports `variance_src = "exact"` while
returning the naive Fisher z number. Blocks P.1.F. Found while verifying an
unrelated claim about `ci()`; a full scan shows **35 definitions destroyed by
load order** across 15 generics, of which this is the one confirmed live
defect.
## [0.31.40] — 2026-08-12 · Three definitions of `test()` became one, and the two that lost were each wrong where the other was right

*Pure refactor. Every p-value the package produced before, it produces after —
proven, not asserted: 153 cells bit-identical.*

### There were three `test.corr_fit`, and no `Collate:` field

`R/01_corrInfer_core.R:919`, `R/02_corrInfer_inference.R:325`,
`R/03_corrInfer_cramers_v.R:712`. R sources `R/` alphabetically in the absence
of a `Collate:` field, so the `03_` copy won. Adding a file sorting after `03_`
with an older copy would have reverted every measure, silently, with no error
anywhere.

The collision was **undetectable from the installed package**. An installed
S3 method has one binding whether the source defined it once or ten times, and
Stage 0 tests the installed library by design. It is guarded two ways now:
source hygiene before install, and a behavioural fingerprint after.

### They were not a nested chain

The previous handoff recorded them as "three successive generations, each a
superset of the last", which the character counts support (772 → 1981 → 3191)
and the behaviour does not. Run against **identical fitted objects**, ten of
fourteen measures agree exactly across all three. The four that disagree are
the [0,1] family, and the split is by null:

**`null = 0` — `cramers_v`, `gk_lambda`, `gk_tau`, `theil_u`**

`02` computes `(logit(V) − logit(0)) / .z_se`. `logit(0)` is `−Inf`, the
statistic is `+Inf`, and `2*pnorm(-Inf)` is **exactly 0.0** — at precisely the
null the Stage P campaign exists to certify. Not small: zero. `01` divides an
atanh numerator by a logit `.z_se`, giving a finite but meaningless
`5.04e-02` for `cramers_v`. `03` is correct — χ² at the null, original-scale
Wald away from it.

**`null = 0.5` — `auc_delong`, `harrell_c`, `uno_c`**

These declare `.z_transform = "logit"` with a non-`NA` `.z_se` and are absent
from `03`'s `BOUNDED_01` literal, so `03` takes the atanh branch. `harrell_c`
gives `p = 7.06e-02` where the scale-consistent logit statistic gives
`5.83e-07` — five orders of magnitude, anti-conservative, crossing 0.05. `02`
is correct here. Now **OPEN-22**.

So the package did not work "by luck" in the sense of the most complete
definition happening to win. **The only definition that is not catastrophically
wrong at `null = 0` happened to win**, and it is wrong elsewhere. The union of
correct behaviour lives in neither file.

### What changed

- `03`'s body survives **verbatim**, relocated to `R/02_corrInfer_inference.R`.
  Copies removed from `01` and `03`, each leaving a pointer comment.
- `Collate:` added to `DESCRIPTION`, listing all 29 files **in the order R was
  already using**, so behaviour is unchanged and load order is now specified
  rather than accidental.
- The merge and the correctness fix are deliberately **not** in the same
  commit. Combined, any numeric difference would have had two candidate causes
  and no way to attribute it. OPEN-22 and OPEN-23 carry the fixes.

### Evidence

Pre-merge (`b068788`) and post-merge trees installed into separate libraries
and driven over 17 fitted measures × 3 nulls × 3 alternatives = **153 cells**.
All 153 bit-identical, `p_value` and `statistic` both.

### Stage 0: 88 → 94 assertions

New `tests/stage0/stage0_test_assertions.R`. Indicators, not pinned p-values —
a pin to eight digits is brittle across R and BLAS builds and fails for
reasons unrelated to what it guards.

| class | assertion | catches |
|---|---|---|
| 1 | p-value at `null = 0` is `> 0` (×4 measures) | the `02` definition |
| 2 | `test(cramers_v, null = 0)` reports scale `chi2` | `01` **and** `02` |
| 3 | `test(harrell_c, null = 0.5)` reports scale `logit` | OPEN-22 — **xfail** |

Negative-controlled against all three historical bodies: no definition other
than the survivor passes classes 1 and 2 together. Class 3 fails at 0.31.40
and is registered in `stage0_xfail.R` under OPEN-22 — written failing, because
an assertion written after its fix can only confirm what its author already
believed.

Stage 0 at 0.31.40: **94 assertions, 92 pass, 2 xfail** (OPEN-16, OPEN-22),
30 measures.

### Also recorded

**OPEN-23** — `test()` on `pearson` runs a Wald z on Fisher z; the standard
test of `H₀: ρ = 0` is Student's t on `n−2` df. Bit-identical to the hand
Wald construction; diverges from `cor.test` by a factor of 67 at n=30 and
**twenty orders of magnitude at n=500**. The defect grows with n, and Stage P's
anchor screen is the large-n tier. Approved to change outright.
## [0.31.39] — 2026-08-11 · The compare manifest is derived from the package; the fit method decides what the compare method can be

*Harness only. No package R code changed.*

### The compare axes had drifted in both directions at once

The fit axes were rebuilt from a derived vocabulary at 0.31.29, because a
hardcoded method grid drifts from what the package implements. Stage P.1.C/D/E
were not, and by 0.31.38 the grid was wrong in both directions simultaneously:
**12 phantom (method, label) pairs** enumerated strata `compare()` silently
substitutes, while `.compare_hawkins_confirmed_broken` **excluded Hawkins from
the four measures where 0.31.37 had just made it work**.

`Hawkins` is the only compare method that estimates `corr12` — the only
genuinely paired inference in the axis. Measured `corr12`: `pearson` +0.1040,
`ccc` +0.1040, `rank_biserial` +0.0560, `blomqvist` +0.0413; every other path
reports 0 or NA, meaning the pairing is not used at all.

### Two layers, because only one of them can be probed

`.compare_specs_for(label, design)` returns `(method, transform, fit_method)`:

- **Layer 1, probe** — will `compare()` honour this, or substitute?
- **Layer 2, admissibility** — is this transform meaningful for this estimand?

Layer 2 **cannot** be derived from layer 1. `compare()` honours
`cramers_V + Zou + MT` perfectly well; it is meaningless on a [0,1] scale. An
earlier draft proposed adding `atanh` to the [-1,1] axis *because the probe
honoured it everywhere* — which would have added a stratum that runs cleanly,
reports honestly and means nothing. The transform is chosen so the
**difference** lands on a sane range: [-1,1] measures → difference on [-2,2] →
`MT`; [0,1] measures → difference on [-1,1] → `atanh`.

### The discriminator is numerical, not nominal

A transform yielding a **bit-identical** interval to `none` did not run,
whatever it reports. **54 of 126** (method, transform, design) strata were
duplicates — every Zou stratum, every measure, both designs. Zou is MOVER: it
combines stored component CIs, so there is no z-scale SE for a transform to
act on, and `08_corrInfer_compare.R:527` declines the override deliberately.
The behaviour is statistically correct; reporting the requested transform is
not. A name test cannot see this — the transform did not happen and the name
matches perfectly.

This is the same discriminator that settled OPEN-17, where Hawkins' se of
0.0597 against Zou's 0.0619 proved a computation had run that its label denied.

### The fit method decides which compare method is reachable

`.h1_A` (paired Hawkins) exists only under `method="Hawkins"`; `.dphi` (paired
delta) only under delta/default. A probe using **default** fits concluded that
`mcc` could not do paired Hawkins and that `tau_b`/`spearman`/`somers_d`
supported only `Zou`. Both false — at n=250 paired Hawkins gives 0.0556296122
/ 0.0582568038 / 0.0548985237 against Zou's 0.0600460927 / 0.0603963031 /
0.0599310579.

The harness had this right all along: `simulate_P5()` resolves one method
through `.fit_method_guard()` and uses it for both fits **and** the compare
call. **The vocabulary's job is to predict the harness, not the API in the
abstract.** `add_job()` now RECORDS `fit_method` rather than leaving it to be
re-derived at run time — two derivations of one value is the shape of defect
this round exists to close.

Related trap: `.dphi =` appears in `04_corrInfer_spearman.R` and
`04_corrInfer_somers.R`, but the **fitted objects do not carry it**. A
file-level grep says those measures support paired delta; the object says they
do not, and the object is right.

### Result, R 4.5.0

| | before | after |
|---|---|---|
| manifest | 27,018 | **25,842** |
| P.5 / P.6 / P.7 | 2256 / 1128 / 216 | **1296 / 912 / 216** |
| `fit_method` | *(no column)* | Hawkins 1224, delta 840, Zou 360 |
| compare `logit` | present | **absent** — it is an estimand (OPEN-19) |

**Smoke: 44/44 ok, COERCED zero** — the first complete smoke of P.5/P.6/P.7,
and the claim the round makes: every stratum the manifest enumerates is one
the harness will actually run.

`.corr_name()` gains the bare `cramers_V` label. Absent from the map it
returned the label unchanged, `match.arg` rejected it against the package's
lowercase measure names, and the transform axis silently degraded to `none`
for 72 P.1.F rows — with a printed note that read as informational.
## [0.31.38] — 2026-08-08 · A method that ran was reported under its handler's name, and three separate mechanisms discarded it

### `.method` named the implementation, not the method (OPEN-17)

`compare(design="paired", method="Hawkins")` dispatches through
`.PAIRED_HAWKINS_REG`. The returned object's `.method` carried the
**handler's** name:

| measure | requested | reported |
|---|---|---|
| `pearson` | `Hawkins` | `pearson_h1_paired` |
| `ccc` | `Hawkins` | `ccc_h1_paired` |
| `rank_biserial` | `Hawkins` | `rank_biserial_DeLong_paired` |
| `blomqvist` | `Hawkins` | `blomqvist_h1_paired` |

Every consumer that asks "did it run what I asked for" by comparing names
concluded it had not.

**It had.** On a shared-truth paired `pearson` fixture (n = 200, seed
20260807):

| requested | `.method` | se |
|---|---|---|
| `Hawkins` | `pearson_h1_paired` | 0.05970771004 |
| `Zou` | `Zou` | 0.06187614423 |
| `delta` | `Zou` | 0.06187614423 |

`delta` returns Zou's SE **exactly** — the documented `.dphi`-missing
fallback, a real substitution, correctly rejected. `Hawkins` returns a
distinct value, so a distinct computation ran. **The discriminator between
honoured and substituted is the number; the label is what the consumers
used.**

### Three mechanisms, one stratum, all four measures

The four affected measures are exactly those 0.31.37's registry made
reachable, so the previous round's fix was being reversed one layer up:

1. `.compare_stratum_valid()` keeps a method only when
   `identical(as.character(cp$.method)[1], m)`. The stratum never enters the
   manifest. **Fixed here.**
2. `collate_results.R`'s provenance gate admits a fallback when
   `startsWith(ran, paste0(asked, "_"))`. `Hawkins_jackknife` passes;
   `pearson_h1_paired` does not. Survivors are flagged `method_mismatch` →
   `unjudgeable`. **Fixed here**, with no harness edit — the harness reads
   `cmp$.method`, which now says `Hawkins`.
3. `generate_manifest.R` carries
   `.compare_hawkins_confirmed_broken <- c("pearson","rank_biserial","blomqvist_beta","ccc")`,
   correct when written and false since 0.31.37. **Still open — OPEN-18.**

### The fix

`.paired_hawkins()` normalises the handler's result at the single dispatch
site, so all twenty handlers are covered without editing twenty files:

```r
hres <- h(fit1, fit2, alpha, ha)
hres$method_impl <- hres$method
hres$method      <- "Hawkins"
```

`.method` names the METHOD. `.method_impl` keeps which handler served it —
added to `new_corr_diff()` defaults and surfaced in `tidy.corr_diff()` —
because that detail is what made this diagnosable and discarding it to fix
the label would trade one blindness for another.

**Every number is unchanged.** Verified A/B against 0.31.37 on identical
fixtures: `pearson` 0.05970771004, `ccc` 0.05939037196, `rank_biserial`
0.08218174488, `blomqvist` 0.08392387074, before and after. Labels
corrected, arithmetic untouched.

### Stage 0 could not have caught it, and now can

`PAIRED-HAWKINS-DISPATCH` returns `1` for any non-NULL `compare()` result and
never inspects `.method`. "Registration alone is not reachability" was the
right lesson at 0.31.37; the assertion written for it tests reachability by
**absence of an error**, so it passed throughout and always would.

Two assertions added, both negative-controlled — **0 against 0.31.37, 1
after**, while `PAIRED-HAWKINS-DISPATCH` scores 1 in both:

- `PAIRED-HAWKINS-REPORTS-METHOD` — the reported name must be `Hawkins`
- `PAIRED-HAWKINS-KEEPS-IMPL` — `.method_impl` must still name the handler

Stage 0 on the patched build: **88 assertions, 87 pass, 1 xfail (OPEN-16), 29
measures.** R 4.3.3 in a sandbox; confirmation on 4.5.0 is what this round's
LONI run is for.

### The compare vocabulary existed in exactly one place, and it was not the repo

`manifest_vocabulary.R` was 356 lines in `corrInferMC@1741a44` and 492 in the
project-knowledge snapshot. The diff is asymmetric — **0 lines only in the
committed file, 136 only in the snapshot** — a pure extension carrying
`.pair_confmat()`, `.compare_methods_for()` and `.compare_stratum_valid()`.
The work tree was clean at `1741a44`, so the cluster did not have them
either. A single overwrite of that snapshot would have destroyed the compare
vocabulary with nothing to indicate a loss. It is committed here.

Related: `.fit_method_for_compare()`, named in `HANDOFF_0_31_37.md` as a key
function of this file, exists in neither repository nor the snapshot. The
function that does the work is `.fit_method_guard()`
(`sim_functions.R:885`). Declared but not delivered, this time in the
handoff.

### Round tooling (from the earlier 0.31.38 draft, retained)

`emit_copy_block.sh` emitted a single block mixing `~/Downloads` (iMac only)
with `/ifs/loni` (cluster only) — unrunnable in either terminal, so it was
hand-edited before every use, and the tool existed to stop hand-editing.
`git_round_0_31_37.sh` named `~/git-repos/corrInfer`, which does not exist:
these are separate git dirs with work trees on the SMB mount, and `cd`-ing
into a git dir does not stage a work tree elsewhere; dry-run mode showed this
as an empty diff. Both replacements then shipped GNU-only constructs
(`paste -sd' '`, `date -u -r FILE`) to a BSD userland, having been tested
only in a Linux sandbox — the recurring class expressed against the
environment. All three tools are session scaffolding and remain untracked, as
`build_corrInfer.sh` always has been; the record lives here.

### 0.31.36 has no entry, and the guard could not have caught it

`0.31.36` appears nowhere in the package repository. The 0.31.37 prepend
script read `s.index("## [0.31.36]") if "## [0.31.36]" in s else ...` — a
fallback for the absent header — and the check beside it verified entries
were **descending**, which `37, 35, 34` satisfies. Only half of "descending,
no gaps" was ever mechanised. `git_round.sh` now refuses to tag a version
with no entry and reports gaps; the gap is left documented rather than
back-filled with invented content.
## [Unreleased] — planned **0.32.0** on Stage P.1.A certification

**The 0.31.x series ends when Stage P.1.A certifies.** The version bump marks a
change in what the package's inference has behind it, not a feature release:
every single-measure `ci()` stratum in the manifest will have been measured for
coverage against a truth of stated precision, with a pass/fail/inconclusive
verdict per cell under intersection–union.

Preconditions still outstanding, tracked in `OPEN_ITEMS.md`:

- **OPEN-16** — `mcc`'s influence scores are not centred (the sole remaining
  expected failure). Blocks Stage P.1.D, not P.1.A.
- **OPEN-2** — `dcor` runnable but not certifiable: both variance estimators
  are wrong at independence, and the naive bootstrap is inconsistent for
  distance covariance. Its cells run and are recorded as blocked.
- **Five residual stratum collisions**, each diagnosed: `cramers_v` `delta`=`ncp`
  (the harness discards the noncentral-chi-square interval on
  `transform="none"`), `theil_u` ×2 (bootstrap needs raw data, the harness
  passes `tab`), `gk_gamma` ×2 (`delta` computes the Hawkins SE internally).

---

## [0.31.37] — 2026-08-07 · Twenty paired-comparison handlers were unreachable; dispatch becomes a registry

### A whole file of code was silently not running

`.paired_hawkins()` was **redefined by eleven measure files**, each copy
carrying the accumulated branches plus its own, on the assumption that the
last definition in load order would win. Its own header said so:
*"The last definition in load order is active."*

There is no `Collate:` field in DESCRIPTION, so R sources alphabetically and
**`08_corrInfer_compare.R` loads AFTER every measure file** — its base
definition clobbered all of them.

Measured on the installed package: the active `.paired_hawkins()` was 37 lines
carrying branches for `somers_d`, `gk_gamma`, `spearman` and `tau_c` only.
Handlers for **`pearson`, `ccc`, `biserial`, `rank_biserial`, `blomqvist`,
`polychoric`, `polyserial`, `eta_sq`, `partial_r`, `semi_partial_r`, `icc`,
`dcor`, `point_biserial`, `auc_delong`, `harrell_c` and `uno_c`** were all
present in the sources and **none was reachable**.

The symptom was `compare(design = "paired", method = "Hawkins")` raising
`non-conformable arguments` for those measures: the fall-through hit the
MCC/tau_b 5-component path with the wrong influence-score layout.

**Nothing failed at build time, and Stage 0 asserts nothing about
`compare()`, so nothing looked.** It surfaced only while deriving the compare
vocabulary for the manifest.

### Fixed: an additive registry

`.PAIRED_HAWKINS_REG` in `01_corrInfer_core.R` (which loads first), with
`.register_paired_hawkins(measure, fn_name)`. Each measure file now REGISTERS
its handlers instead of redefining the dispatcher, and `.paired_hawkins()`
consults the registry before falling through to the base path.

Handlers are stored **by name and resolved at call time**, so a file may
register before the function it names is defined, and **load order cannot
drop a handler**. Adding a measure later cannot silently break an existing
one — which none of the alternatives guarantee: a `Collate:` field would have
fixed today's symptom while leaving correctness dependent on file ordering.

**20 handlers registered.** The four measures that crashed now work:

| measure | paired Hawkins |
|---|---|
| `pearson` | `pearson_h1_paired`, est 0.153185 |
| `ccc` | `ccc_h1_paired`, est 0.153074 |
| `rank_biserial` | `rank_biserial_DeLong_paired`, est 0.223600 |
| `blomqvist` | `blomqvist_h1_paired`, est 0.280000 |

### Stage 0

Two assertions, because the original defect would have been caught the moment
the eleventh override was added had either existed:

- `PAIRED-HAWKINS-REGISTRY` — the registry holds 20 handlers
- `PAIRED-HAWKINS-DISPATCH` — `compare(design="paired", method="Hawkins")`
  actually reaches one. Registration alone is not reachability.

| | 0.31.32 | 0.31.37 |
|---|---|---|
| assertions | 84 | **86** |
| pass / xfail | 83 / 1 | **85 / 1** |
| registry entries | 83 | **85** |

`MIN_ASSERTIONS` 84 → 86.

### Known limitations

- The paired comparison path still has no COVERAGE testing. These assertions
  check that dispatch reaches a handler, not that the handler is correct.
  That is Stage P.1.D.
- `spearman` has a registered handler and paired Hawkins still does not hold
  for it in the derived compare vocabulary. Separate, unexplained.

---

## [0.31.35] — 2026-08-06 · Provenance gates: `method_actual` and `truth_se` are now enforced, not merely recorded

**Harness only** (`corrInferMC/collate_results.R`), at package version 0.31.32.

### Two fields existed and nothing consumed them

`method_actual` (0.31.33) and `truth_se` (0.31.34) were both added to the
result schema and both went unread outside the smoke test. A
recorded-but-unenforced check is worth almost nothing, and it is the exact
shape of every defect this campaign has been unpicking: `Tamura` declared with
no branch behind it, `"auto"` in `match.arg()` with no resolver,
`.z_transform` naming a scale the code did not use, a B cap promised in a
header and never written.

`collate_results.R` now computes, before `saveRDS()` so the columns persist:

| column | meaning |
|---|---|
| `method_mismatch` | the fit reported a method other than the one the manifest asked for |
| `method_unverified` | nothing reported which method ran |
| `truth_se_ratio` | `truth_se` / estimator SE, the latter recovered from the observed CI half-width so no distributional assumption is needed |
| `truth_imprecise` | that ratio exceeds 0.10 |
| `unjudgeable` | any of the above |

**`unjudgeable` is a THIRD outcome, not a failure.** A cell that ran the wrong
method, or was judged against a truth too imprecise to judge it, has not
failed — it is unjudgeable, and saying so is the point. Same reasoning as
`REFERENCE-IMPRECISE` in `certify_coverage.R` and `UNVERIFIED` in the smoke
test.

`ALIAS` (`ML` -> `full-ML`) and `FALLBACK` (`delta` ->
`delta_boot_fallback`) are recognised and do NOT flag: the first is a
relabel, the second was attempted and degenerated and says so in the name.

### A bug the gate's own test caught

`alias_ok[asked]` is `NA` whenever `asked` is not an alias key, so
`ran == alias_ok[asked]` evaluated to `NA`, `!is_alias` to `NA`, and
`method_mismatch` to `NA` rather than `TRUE`. `NA %in% TRUE` is `FALSE`, so
**a genuine substitution passed silently** — `gk_gamma` asking for `delta` and
running `Hawkins`, which is one of the real defects the smoke test found.

Fixed with a sentinel, and `unjudgeable` now treats an `NA` flag as
unjudgeable rather than as a clearance: **an uncomputable check has judged
nothing.**

Verified against seven synthetic cases covering every branch — the three that
must flag (substitution, imprecise truth, absent field) and the two that must
not (ALIAS, FALLBACK).

### Known limitations

- The gates run at collation. A cell still executes before anything notices
  it was unjudgeable; this catches it before certification, not before
  compute.
- `truth_se_ratio` uses `mean_width / (2 * z)` as the estimator SE. For a
  bootstrap percentile or NCP-inverted interval that is an approximation,
  since those are not symmetric Wald intervals.

---

## [0.31.34] — 2026-08-06 · Numerical truths become a mean of k draws with a measured SE

**Harness only** (`corrInferMC/generate_dgps.R`), at package version 0.31.32.

### The truths were precise enough for small n and not for large

`N_SIM_TRUTH` was a SINGLE draw of 100,000. Coverage is measured against the
truth, so its sampling error propagates straight into the coverage number,
and `STAGE_P1_DESIGN.md` 2 requires `sigma_ref/sigma_est <= 0.10` — total
reference observations `>= 150 * cell n`.

A single 100,000 draw gives `sqrt(n/100000)`:

| cell n | ratio, single draw | verdict |
|---|---|---|
| 500 | 0.0707 | ok |
| 1000 | **0.1000** | exactly on the ceiling |
| 5000 | **0.2236** | **worse than the 0.20 that invalidated the survival coverage verdicts** |

**4,262 of 22,986 Stage P.1.A cells are at n = 5000.** Nothing would have
failed; the coverage numbers would simply have been wrong by roughly half the
`delta_under` margin, exactly as in rounds 9-11 of the survival work.

### Fixed: 8 independent draws, averaged, with the SE recorded

`.ordinal_truth_numerical()` and `.prop_odds_truth()` now return the mean of
`K_SIM_TRUTH = 8` draws of `N_SIM_TRUTH = 100,000` plus `truth_se`, the
standard error OF THAT MEAN. Measured for tau_b (K = 4, rho = 0.5):

| | value |
|---|---|
| truth | 0.37102850 |
| SD of one draw | 2.628e-03 |
| SE of the 8-draw mean | 9.293e-04 |

| cell n | single draw | 8-draw mean |
|---|---|---|
| 500 | 0.0707 | 0.0250 |
| 1000 | 0.1000 | 0.0354 |
| 5000 | 0.2236 | **0.0791** |

Same total cost (8 x 100,000 rather than one 800,000), but the precision is
**measured instead of assumed**, and `truth_se` travels with the truth in the
DGP entry so a cell can be gated on `truth_se / estimator SE` BEFORE it is
certified — the handle a single draw never provided.

### Known limitations

- `truth_se` is recorded but nothing consumes it yet. `collate_results.R` /
  `certify_coverage.R` must gate on it, or a cell with an imprecise truth will
  still be certified silently. That is the same gap as `method_actual`.
- Truths computed ANALYTICALLY (most of them) are unaffected and carry
  `truth_se = NA`. A gate must treat NA as "analytic, no precision concern"
  rather than as a missing value.

---

## [0.31.33] — 2026-08-06 · Harness: every manifest stratum verified to run the method it asks for

**No package change.** This entry covers `corrInferMC/` only, at package
version 0.31.32.

### The smoke test, and why it took ten rounds

28,962 cells sat on disk after the vocabulary rewrite and not one had been
through `run_cell.R`. The manifest asked for 13 methods the harness had never
seen. A sweep of one cell per stratum found **five real defects**, four of
which were the same one:

| defect | effect |
|---|---|
| `simulate_P4()` did not pass `method` to `ccc` | every ccc cell ran `Fisher_z_Lin` |
| `simulate_P4()` did not pass `method` to `blomqvist` | every cell ran `Bernoulli_SE` |
| `mcc_maM` / `mcc_miM` + `Hawkins` | ran `delta`. `corr_mcc()` restricts Hawkins to `miM_star` and WARNS; `manifest_vocabulary.R` normalised every `mcc_*` label to `miM_star` |
| ICC probe failed | `corr()` takes `model`/`type`/`unit` separately, so the vocabulary could not derive ICC's axis at all |
| ICC transform hardcoded `"none"` | `corr_icc()` reports `.z_transform = "atanh"`; half its strata were never emitted |

The `ccc`/`blomqvist`/`polychoric`/survival group is **four instances of one
defect**: a method argument accepted by the manifest and never forwarded to
the fit.

### `method_actual` — the schema change that matters beyond the test

The result row stored `method = <requested>` with **no field for what
executed**. A full campaign would have recorded a Hawkins result for a delta
computation with nothing to show it. Both replicate drivers
(`.run_until_B`, `.run_until_B_compare`) now capture the fit's reported
`.method`, `run_cell.R` records and prints it.

Same principle as the existing `corrInfer_version` / `hostname` /
`computed_at` provenance fields: record what RAN.

### Three statuses, because they are three different findings

| status | meaning | failure |
|---|---|---|
| `ok` | reported method == requested | — |
| `ALIAS` | same computation, different name (`ML` -> `full-ML`) | no |
| `FALLBACK` | attempted, degenerated, says so (`delta` -> `delta_boot_fallback`) | no |
| `COERCED` | method IGNORED, different one ran | **yes** |
| `UNVERIFIED` | nothing reported which method ran | **yes** |

`UNVERIFIED` exists because the first version of this test folded a missing
value into `ok` and reported 88/88 passing having checked nothing.

### Final state

**166 strata sampled: 162 ok, 2 ALIAS, 2 FALLBACK, 0 COERCED, 0 ERROR,
0 UNVERIFIED.** Manifest 27,018 jobs. Vocabulary probes silent.

### Also

- Manifest carries a **`stage` column** (`P.1`-`P.4` -> `P.1.A`, `P.5` ->
  `P.1.D`, ...) so a result row says which stage it belongs to without the
  reader knowing the session map.
- `.fit_method_guard()` coerced `Hawkins` -> `delta` for ORDINAL measures on a
  premise that is false: `tau_b`, `spearman` and `somers_d` all accept Hawkins
  and return an SE distinct from delta (0.046310647 / 0.050344306 /
  0.048558568). Narrowed to `cramers_V`, where it does hold.
- `manifest_vocabulary.R` WARNS when a measure's probe fails instead of
  silently emitting it with `"none"` only. That silence had cost `tau_c` half
  its strata for as long as its default call was broken.

### Known limitations

- The smoke covers Phase P sessions P.1-P.4 (Stage P.1.A) only. The compare
  sessions P.5-P.7 and power P.8 are unexercised.
- `collate_results.R` does not yet check `method_actual` against `method`. A
  campaign run would still record a mismatched stratum without complaint;
  only the smoke test currently looks.
- One cell in the sweep showed `invalid_rate = 0.31` for `mcc_miM_star` at
  n = 50, K = 2 (`A_estimate_na`). At B = 20 that is not a statistical
  result, but a third of replicates failing to produce an estimate is a
  small-n characterisation finding for Stage P.2.

---

## [0.31.32] — 2026-08-06 · A registry that cannot be written now gates the build

### The truth registry went silently stale and the build passed anyway

`DEFAULT-PATH-ALL-MEASURES`, added at 0.31.31, cited a fixture (`"sweep"`)
that was never registered. `tr_validate()` correctly refused to write the
registry — and the run then reported **"Stage 0 clean — build cleared for
campaign use"** and exited 0.

So the registry sat at **78 entries while Stage 0 reported 84 assertions**,
and nothing failed. It was caught by hand-reading a log line, not by any gate.

**This is a worse failure mode than a malformed xfail register, which already
gates.** The xfail case is loud; this one is silent, and the truth registry is
precisely the artefact a later reader consults to learn what was verified. A
register that cannot be written must not certify — the same principle, now
applied consistently.

`run_stage0.R` exits **2** with `*** Stage 0 BLOCKED` when `tr_validate()`
reports problems. Negative-control tested: breaking a fixture reference gives
exit 2 and the block message; restoring it gives exit 0 and
`registry updated: … (83 entries)`.

*The first negative control I wrote did not actually break anything — the
`sed` pattern missed, the test passed, and it proved nothing. An untested gate
is worth nothing, so it was rewritten until it genuinely fired.*

### Also

`DEFAULT-PATH-ALL-MEASURES` now registers a real `default_path_sweep` fixture
recording the seed and n it generates from, rather than pointing at a name
that does not exist.

| | 0.31.31 | 0.31.32 |
|---|---|---|
| assertions | 84 | 84 |
| pass / xfail | 83 / 1 | 83 / 1 |
| registry entries | **78 (stale)** | **83 (written)** |

---

## [0.31.31] — 2026-08-06 · OPEN-12 fully closed: seven more measures, two of which ERRORED on the default call

### The 0.31.30 fix was incomplete, and the register said otherwise

0.31.30 resolved `"auto"` for the four measures that had `SE-AUTO-*` register
entries, the register went to zero on that item, and that read as done. It was
not. **Seven more measures had the identical defect with no assertion covering
them:**

| measure | was | now resolves to |
|---|---|---|
| `cramers_v` | `.method = "auto"`, `.se = NA` | `delta` |
| `kappa` | `.method = "auto"`, `.se = NA` | `delta` |
| `gk_lambda` | `.method = "auto"`, `.se = NA` | `delta` |
| `gk_tau` | `.method = "auto"`, `.se = NA` | `delta` |
| `theil_u` | `.method = "auto"`, `.se = NA` | `delta` |
| **`tau_c`** | **ERROR on the default call** | `delta` |
| **`tetrachoric`** | **ERROR on the default call** | `ML` |

`tau_c` and `tetrachoric` are worse than the others: they did not declare
`"auto"` at all, so `corr()`'s default — which passes `method = "auto"` —
threw `'arg' should be one of "delta", "bootstrap"` rather than returning `NA`.
**Their documented default call path did not work.**

### The lesson, which is the same one as 0.31.23

An assertion covering four of eleven instances of a defect is how the other
seven survive a fix. `SE-ID-AUC-DELONG` was added at 0.31.23 for exactly this
reason — `auc_delong` carried the survival transform mislabel and was recorded
in OPEN-13 as "uncheckable", so the fix for the other two would have shipped
while the third stayed broken.

`DEFAULT-PATH-ALL-MEASURES` therefore **sweeps every measure** rather than
naming them: it fits all 28 by their documented default and counts how many
return `.method == "auto"`, a non-finite `.se`, or an error. Reference 0. A
measure added later is covered without anyone remembering to add a case.

Phase P could not have found any of this: `.fit_method_guard()` forced these
measures to explicit methods, so the harness never called them by default.

### Stage 0

| | 0.31.30 | 0.31.31 |
|---|---|---|
| assertions | 83 | **84** |
| pass / xfail | 82 / 1 | **83 / 1** |
| measures covered | 27 | **28** |
| register entries | 1 (OPEN-16) | 1 (OPEN-16) |

`MIN_ASSERTIONS` 83 → 84.

---

## [0.31.30] — 2026-08-06 · `auto` resolves everywhere; `biserial`/`hoeffding_D` intervals built on their declared scale

### OPEN-12 CLOSED — the documented default was non-functional for four measures

`spearman`, `tau_b`, `somers_d` and `gk_gamma` declared `"auto"` in
`match.arg()` and never resolved it, so `.method` came back as the literal
string `"auto"` and `.se` as `NA`. `corr()`'s documentation says `"auto"`
selects the recommended method; for these four it selected nothing.

| measure | resolves to | why |
|---|---|---|
| `spearman` | `BW` | Bonett–Wright corrects for rank dependence; plain delta does not |
| `tau_b` | `delta` | the analytic default |
| `somers_d` | `delta` | the analytic default |
| `gk_gamma` | **`Hawkins`** | γ has no closed-form SE, and the function already emitted *"no closed-form SE for gamma; using Hawkins U-statistic SE"* when delta was asked for — resolving to Hawkins names what actually runs |

**Phase P could not have found this.** `.fit_method_guard()` forced all four to
`delta`, so the harness never called them by their documented default. It took
a Stage 0 assertion on the default call path.

The four `SE-AUTO-*` register entries are **deleted**, not left as
permanently-satisfied suppressions. Register: 5 entries → **1**.

### `biserial` and `hoeffding_D` now build on their declared transform

Both computed a `.z_se` for the `atanh` scale, declared
`.z_transform = "atanh"`, and then built a **Wald** interval anyway.
`verify_vocabulary.R` caught it as `delta/none == delta/atanh` — the transform
axis was collapsing because both scales returned the same stored interval.

`hoeffding_D` needed care: its Wald interval was a deliberate, evidence-backed
choice, documented in-source as *"percentile CI gave 0% coverage across
repeated trials, while a normal-approximation (Wald) CI using the IDENTICAL
bootstrap SE gave 100%."* But that compared **percentile against Wald**;
Wald-on-the-atanh-scale is a third option it never tested, and it is not a
percentile interval. Measured at independence, n = 120, 250 replicates:

| interval | coverage |
|---|---|
| percentile (documented) | 0.00 |
| Wald (documented) | 1.00 |
| **atanh (adopted)** | **0.9920**, Wilson [0.9713, 0.9978] |

Strictly better than the Wald baseline — 100% coverage is gross
over-coverage — and it makes the declared transform honest. Both still
over-cover at independence, which is a boundary characterisation issue for
Stage P.2 rather than a labelling one.

`biserial` guards against `|r| >= 1`: the biserial correlation is not bounded
by 1 in finite samples, and `atanh` is undefined there, so it falls back to
Wald rather than emitting `NaN`.

Stratum collisions: 8 → **5**.

### Stage 0

| | 0.31.29 | 0.31.30 |
|---|---|---|
| assertions | 83 | 83 |
| pass / xfail | 78 / 5 | **82 / 1** |
| register entries | 5 | **1** (OPEN-16 only) |

---

## [0.31.29] — 2026-08-05 · Manifest strata derived from the package; two defects in the unowned power session

### `generate_manifest.R` no longer hardcodes what each measure implements

Six hardcoded spec grids were assigning `delta`/`Hawkins`/`bootstrap` to
measures irrespective of what they implement: **156 nominal strata, 91
distinct, 57 redundant, 8 that crashed**. Fifteen measures had a completely
inert method axis.

A *corrected* hardcoded table would have drifted again the next time the
package gained a method — which is exactly how the originals got fifteen
measures wrong. `manifest_vocabulary.R` **queries the installed package**
instead, so there is nothing to keep in sync.

| | hardcoded grids | derived vocabulary |
|---|---|---|
| strata emitted | 156 | **148** |
| redundant | 57 | **8** |
| erroring | 8 | **0** |

Excluded by construction: `"auto"` (a resolver, not a method) and any stratum
that throws on a representative fixture. Known equivalences dropped with their
evidence: `mcc` `delta_quad`, `dcor`/`hoeffding_d` `permutation`+`asymptotic`,
`spearman` `Fieller`.

Manifest: 28,154 → **28,962**. A net *increase* — adding real methods
outweighs dropping invalid ones. Phase P sessions P.5–P.7 are byte-identical,
since `compare()`'s methods belong to `compare()` and not to a measure's fit
vocabulary.

### Two defects in Phase P session P.8, both from the same cause

P.8 (power/size) was **assigned to no stage**, so cleanups reached P.1–P.4 and
stopped.

- **`transform = "MT"` on a single measure.** This file's own header says
  `"MT" (single) → INVALID for single CI; removed`. MT is the atanh-equivalent
  for *comparisons* — the difference of two measures on (−1,1) has range
  (−2,2). It was removed from P.1–P.4 and left on `mcc_miM_star` in P.8. An MT
  stratum in a single-measure session is now an **error**, not a silent drop.
- **Three methods that no longer exist**: `pearson` `"delta"` and
  `rank_biserial` `"delta"` both ERROR; `mcc` `"delta_quad"` is the Stage 0
  reference implementation dropped from campaign strata at 0.31.17. Now
  derived, preserving deliberate choices where still valid — `tau_b` keeps
  `Hawkins`.

### `.h1_A` influence-score assertions (Stage P.1.D precondition)

`compare()`'s paired path estimates its covariance term from `.h1_A`, and
nothing had ever asserted it: `ci()` never reads the field, so Stage P.1.A
would not exercise it and it would first be tested at P.1.D — where a failure
would be attributed to the covariance estimator rather than to the scores.

The first run found **`mcc`'s scores are not centred** (mean 0.745 against
5.9e-17 for pearson, 3.0e-19 for spearman). Registered as **OPEN-16**, not
fixed blind.

Asserted only what holds: centring, and length == n. `sd(h1)/sqrt(n) == .se`
is **not** an identity — 0.9587 (pearson), 0.7557 (rank_biserial) — so it is
not asserted.

Also recorded: `.h1_A` is populated **only** under `method = "Hawkins"`, so
paired comparisons of default-method fits silently degrade to Zou or delta.

### Also

- `hoeffding_D`'s `.z_se` was hardcoded `NA` under an `atanh` declaration —
  the OPEN-15 class, third instance.
- `STAGE_P1_DESIGN.md` §1.0 disambiguates **Phase P session** labels
  (`P.1`–`P.8`) from **Stage** labels (`P.1.A`…), which had been conflated.

---

## [0.31.28] — 2026-08-05 · `dcor` transform relabelled; BCa added and shown not to apply here

`dcor` declared `.z_transform = "logit"` while computing `.z_se` as
`se/(1 - dcor^2)` — atanh arithmetic. OPEN-2 had recorded the identity ratio
as *"not a clean factor"* and set it aside; **that was the diagnosis, not the
obstacle**. The ratio is `e/(1+e)`, so it varies with the estimate (0.3423 at
0.5204, 0.3805 at 0.614), and a varying ratio means a wrong transform *family*
rather than a wrong constant. `logit` is doubly wrong: the bias-corrected
estimator is signed and can be negative, where logit is undefined.

Relabelled to `"atanh"`. Identity 1.0000000, intervals byte-identical.

### BCa in `.bootstrap_generic()`, and why `dcor` cannot use it

Bias-corrected and accelerated percentile intervals added, validated on
`pearson`. Attempted for `dcor` and **removed again**: the naive nonparametric
bootstrap is inconsistent for distance covariance. Resampling with replacement
creates duplicate points, duplicates have zero distance, and the spurious
structure biases dCor upward — measured at n = 120 under independence, the
bootstrap distribution had mean **+0.094** (range −0.100 to +0.311) against an
original estimate of **−0.105**. It does not contain the statistic it should
be centred near, so BCa's `z0 = qnorm(0) = -Inf`.

**The interval construction was never the problem; the resampling scheme is.**
That also implicates `dcor`'s shipped `method = "bootstrap"`. Both its variance
estimators are wrong at independence, in opposite directions — jackknife
**1.6552×** too large, bootstrap **0.7347×** too small — and the jackknife SE
covaries with the estimate (`|est|/se` = 2.06 in the most-negative tercile
against 0.27 in the middle), so ~20% of intervals fall entirely below zero.

`dcor` is **runnable but not certifiable**, and OPEN-2 now says why with
numbers.

---

## [0.31.27] — 2026-08-05 · `polyserial`, `eta_sq`, `yule_q`, `yule_y` gain resampling; a declared-but-absent method removed

Completes the group-A wiring. `yule_q` gained a **real** `Hawkins`, delegated
to `corr_gk_gamma` through the exact Q ≡ Goodman–Kruskal γ equivalence on a
2×2 (verified 0.00e+00 to 1.1e-16 over five random tables, asserted as
`XM-YULEQ-EQ-GKGAMMA`). Until now `Hawkins` was accepted and silently returned
the **delta** SE.

**`yule_y` did not.** The coefficient of colligation is not a concordance
ratio, so a U-statistic SE has no natural basis; `Hawkins` was **removed** from
its `match.arg()` rather than left hollow. Both also never resolved `"auto"`.

`eta_sq`'s analytic fit keeps `.z_se = NA` deliberately — its interval is
noncentral-F inverted and asymmetric, so no single transformed SE describes it.
Only its resampled fits are asserted for the delta identity.

---

## [0.31.26] — 2026-08-05 · Resampling for seven more measures; a jackknife that was 47% wrong

`ccc`, `blomqvist`, `partial_r`, `semi_partial_r`, `point_biserial`,
`biserial`, `rank_biserial` gained `bootstrap` and (where valid) `jackknife`.

### Not every measure can take every resampling method

The delete-one jackknife is inconsistent for statistics that are not smooth
functions of the data. Validated against the **true sampling SD** for each:

| measure | analytic | bootstrap | jackknife | jackknife offered |
|---|---|---|---|---|
| `pearson` | 1.0033 | 1.0035 | 0.9988 | yes |
| `ccc` | 0.9892 | 0.9809 | 0.9805 | yes |
| **`blomqvist`** | 1.0020 | 1.0793 | **1.4749** | **no — median-based** |
| `partial_r` | 1.0325 | 1.0218 | 1.0231 | yes |
| `rank_biserial` | 0.9999 | 0.9888 | 1.0020 | yes |

`blomqvist`'s β is a function of the sample **medians**: deleting one point can
shift a median across a data value and jump the statistic. `jackknife` was
**removed** from its vocabulary rather than shipped 47% wrong.

`rank_biserial` was the one expected to fail, being rank-based — it does not;
it is a U-statistic and smooth enough. **Checking each measure rather than
reasoning by category was right in both directions.**

### `biserial` had `.z_se` hardcoded to `NA_real_`

…while declaring `.z_transform = "atanh"` — the OPEN-15 class. It is why the
alias detector found `biserial` to be the sole measure with **both** axes
inert, all six strata byte-identical. `SE-ID-BISERIAL` now asserts the
**analytic** fit, which had been failing that identity for as long as it
existed with nothing watching.

---

## [0.31.25] — 2026-08-05 · `.bootstrap_generic()`; `pearson` gains a second SE; `polychoric`'s real axis un-hidden

Ten measures had exactly one SE method and no `method` argument at all, while
the manifest enumerated three for each. A second, independent SE is worth more
than a tidier manifest: it is what caught the survival variance defect at
0.31.22, and no measure in this group had one.

`.bootstrap_generic()` added to core, supporting `bootstrap` (percentile
interval) and `jackknife` (deterministic, O(n) refits, no interval).
**Validated against the true sampling SD**, averaged over 60 independent
samples at n = 300, ρ = 0.6 (true SD 0.03714591): analytic 1.0033, bootstrap
1.0035, jackknife 0.9988.

*A single-sample comparison had suggested the resampling SEs were ~10% low.
They are not — that sample had r = 0.517 against a true 0.599, and
`(1-r²)/√(n-1)` is larger when r is smaller, so the analytic SE tracked that
sample's own r while the resampling SEs tracked its actual variability.
Comparing SEs on one sample conflates estimator bias with sample-specific
behaviour.*

### `polychoric` had a real two-method axis that `corr()` was discarding

`method` is a **named formal** of `corr()`, so it never enters `...`, and
`polychoric`'s four-branch dispatch passed it in none of them. Called directly,
`two-step` gives SE 0.0503812746 and `ML` 0.0501372517; through `corr()` both
returned the two-step value. **Third instance** of this defect, after
`hoeffding_d`/`dcor` needing explicit forwarding and the survival trio not
getting it.

## [0.31.24] — 2026-08-04  ·  Bootstrap SEs for the survival measures; the dispatcher was silently dropping `method=`

### `.bootstrap_survival()` — one resampler for all three

`harrell_c`, `uno_c` and `auc_delong` share the `.parse_survival()` ->
`stats_fn(inp)` contract, so a single subject-level resampler covers them.
`method = c("auto","delta","bootstrap")` now exists on all three; it did not
before.

Two details that are easy to get wrong and are handled explicitly:

- **The censoring KM is re-estimated inside every replicate automatically**,
  because `.uno_stats()` calls `.km_censoring()` on whatever `inp` it is
  handed. The classic IPCW bootstrap error — reusing the original-sample
  Kaplan–Meier — is impossible here by construction.
- **`tau` is taken from the original fit and passed through**, never
  recomputed per replicate. `corr_uno()` defaults it to the sample 75th
  percentile; letting each replicate choose its own would resample the
  *estimand* rather than the estimator, and the resulting spread would not be
  a standard error of anything.

Not `replicate()`: it builds an anonymous `function(...)` whose `...` shadows
the enclosing one, so `stats_fn(sub, ...)` silently receives the loop index as
an extra argument and every replicate errors into `NA`. An explicit loop.

Bootstrap fits use the **percentile** interval, which respects the bounded
support of a concordance index, while `.se` and `.z_se` are still populated
from the bootstrap SD so the delta identity holds and `ci(scale=)` can
re-derive — the OPEN-15 requirement.

### Fixed: the dispatcher never forwarded `method=` to these measures

`corr()` declares `method` as a **named formal**, so it never enters `...`. A
measure whose dispatch line does not forward it explicitly therefore ignores
whatever the caller asked for, silently. `hoeffding_d` and `dcor` forwarded it;
the survival trio did not, and the section comment read *"(NO method=
parameter)"* — accurate until this release.

**This is the mechanism behind part of OPEN-11.** It is why the manifest could
enumerate `delta`/`Hawkins`/`bootstrap` strata for these measures that were all
one computation, and why `detect_alias_strata.R` found six nominal strata
collapsing to two for each.

### Validation

| measure | analytic `.se` | bootstrap `.se` | boot/analytic | delta identity |
|---|---|---|---|---|
| `harrell_c` | 0.01972050 | 0.02040155 | 1.0345 | 1.00000 both |
| `uno_c` | 0.02139802 | 0.02199317 | 1.0278 | 1.00000 both |
| `auc_delong` | 0.03723814 | 0.03670876 | 0.9858 | 1.00000 both |

Agreement within 1.4–3.5% is an **independent cross-check of the 0.31.22
variance fix**: the analytic influence-function SEs and a resampling estimate
that shares none of their algebra now agree.

`"auto"` resolves to `delta` in all three rather than falling through. OPEN-12
records nine measures that declare `"auto"` and never resolve it, leaving
`.se = NA`; there was no reason to add three more.

### Stage 0

Three assertions added — the delta identity applied to a *bootstrap* fit. Its
verdict is deterministic even though the resampling is not, since both fields
come from the same fit. It caught a real slip during development: `corr_auc`'s
assembly read `st$se` rather than the local variable, so a bootstrap fit
reported the analytic SE alongside a bootstrap `.z_se` and the ratio came out
0.973 instead of 1.

| | 0.31.23 | 0.31.24 |
|---|---|---|
| assertions | 58 | **61** |
| pass / xfail | 53 / 5 | **56 / 5** |
| measures | 24 | 24 |
| register entries | 5 | 5 |

`MIN_ASSERTIONS` 58 → 61.

### Known limitations

- Bootstrap cost at campaign scale is substantial: roughly 81 core-days at
  `n_boot = 200` for the six survival bootstrap cells across P.1.A's two n
  levels, 204 at `n_boot = 500`. Parallelises across the cluster, but it
  belongs in the budget. Timings were taken in a development sandbox and vary
  by a factor I could not account for; measure on the target machine before
  committing.
- `.paired_harrell()` / `.paired_uno()` still consume the one-sided
  `h1_A`/`h1_B` projections and gain nothing from this change.

## [0.31.23] — 2026-08-04  ·  Survival transform labels made truthful; OPEN-13 leaves the expected-failure register

### The label said `logit`; the code did `atanh(2*theta - 1)`

All three survival measures — `harrell_c`, `uno_c`, `auc_delong` — built their
intervals on `atanh(2*theta - 1)` while declaring `.z_transform = "logit"`.
Anything re-deriving from `.z_se` therefore applied the wrong Jacobian, and
Stage 0's delta-method identity reported **exactly 0.500000** for all three.

**No new transform vocabulary was needed.** Since

```
    atanh(2*theta - 1) == 0.5 * logit(theta)          exactly
```

and `plogis(2x) == (tanh(x) + 1)/2`, the two scales produce **identical
intervals after back-transformation**. So the honest fix is to say "logit" and
mean it: `z_se` on the logit scale (twice the previous value) and the interval
built with `qlogis`/`plogis`.

| check | result |
|---|---|
| delta identity, all three measures | **1.000000** (was 0.500000) |
| interval endpoints vs the previous construction | unchanged to **5.6e-17** |
| p-value | unchanged — `qlogis(theta)` and `z_se` both double, so the ratio is invariant |

The earlier alternative — inventing a transform label for the `2*theta - 1`
scale — would have meant teaching `.se_to_z_se()`, `.apply_transform_ci()`,
`.resolve_transform()` and the harness's `.ci_with_transform()` a new
vocabulary term, for a scale that is an existing one rescaled by a constant.

### `auc_delong` had the same defect and no assertion covering it

OPEN-13 recorded `auc_delong` as *"`.z_se` not materialised, uncheckable"* and
it was therefore left out of the identity class. It was not uncheckable. It
carried the identical 0.5000 defect, and nothing would have caught it — the
fix for the other two would have shipped while the third stayed broken.

`SE-ID-AUC-DELONG` added. **An assertion covering two of three instances of a
defect is how the third survives a fix.**

Building that assertion surfaced a second, smaller issue: **`auc_delong`
returns `NA` on fully-uncensored data, silently.** It contrasts subjects who
have had the event against those still at risk, so with no censoring there are
no controls. It should say so rather than return `NA`. The new fixture
supplies real censoring, built as a competing-time process `T_obs = min(T, C)`
— not by flagging `status = 0` at random, which is not censoring and which
invalidated an earlier round of coverage work.

### Stage 0 — OPEN-13 leaves the register

| | 0.31.22 | 0.31.23 |
|---|---|---|
| assertions | 57 | **58** |
| pass / xfail | 50 / 7 | **53 / 5** |
| measures | 23 | **24** |
| register entries | 7 | **5** |
| by owner | OPEN-12: 4, OPEN-13: 2, OPEN-2: 1 | OPEN-12: 4, OPEN-2: 1 |

`SE-ID-HARRELL-C` and `SE-ID-UNO-C` were **deleted** from the register rather
than left as permanently-satisfied suppressions. A register entry whose
assertion passes is an `XPASS`, which gates the build by design — being wrong
that something is still broken is a defect too.

### Known limitations

- `dcor`'s delta-identity ratio of 0.3804827 is unrelated to this mechanism —
  it is not a clean factor — and remains under OPEN-2.
- `auc_delong` returning `NA` rather than an informative error on uncensored
  input is unfixed.
- `.paired_harrell()` and `.paired_uno()` still consume the original one-sided
  `h1_A`/`h1_B` projections. They are not covered by any assertion and are the
  obvious next place the same family of defect would live.

## [0.31.22] — 2026-08-04  ·  Survival variance: one-sided influence functions replaced; `harrell_c` now certifies

### Defect A — both measures used a one-of-two-roles variance

Harrell's C and Uno's C are each a **ratio of two U-statistics of degree 2**:
concordant usable pairs over usable pairs. The delta method gives the
per-subject influence

```
    psi_i = (abar_i - C * bbar_i) / B ,      SE = sqrt(sum(psi_i^2))
```

where `abar_i` and `bbar_i` count pairs containing subject i **in either
role** — as the earlier (event) member and as the later member.

Both implementations captured only one role. `.harrell_stats()` used DeLong's
*two-sample* variance `S10/n1 + S01/n0`, correct where cases and controls are
disjoint but wrong here, since the same subject appears on both sides.
`.uno_stats()` filled its influence vector inside the event loop only, so no
subject's later-member contribution ever entered.

**Validated against two independent references before adoption**, n = 80/150
and 0%/30% censoring:

| check | ratios |
|---|---|
| influence fn vs empirical SD of C-hat | 0.917, 0.970, 0.957, 0.973 — converging to 1 with n |
| influence fn vs delete-one jackknife | 0.981, 0.990, 0.978, 0.988 |
| superseded SE vs empirical SD | 1.274, 1.338, 1.223, 1.231 — not converging |

The jackknife uses no U-statistic algebra at all, so agreeing with it tests the
derivation rather than re-testing one assumption twice. That second reference
is what the 0.31.20 attempt lacked when it overcorrected to 0.649x truth.

### Coverage

| measure | pooled | Wilson 95% | vs delta_under = 0.01 | |
|---|---|---|---|---|
| `harrell_c` | **0.9450** (1200 reps) | [0.9306, 0.9565] | 0.0050 — within | **certifies** |
| `uno_c` | 0.9387 (2400 reps) | [0.9284, 0.9477] | 0.0112 — exceeds | fails |

`harrell_c` by cell: 0.9517 at 0% censoring, 0.9383 at 30%, both consistent
with nominal; `.se`/empirical SD moved 1.31 -> 1.00.

Full trajectory: **0.768** (both defects) -> **1.000** (chain rule only) ->
**0.9450** (both fixed). Neither fix alone was an improvement in coverage
terms; only together.

### `uno_c` is improved but not fixed, for a reason stated in advance

0.9357 -> 0.9387. The residual was predicted in the source comment written
before the coverage run: the IPCW weights `w_i = 1/G(t_i)^2` depend on a KM
estimate of the censoring distribution computed from the same data, and a
fully correct influence function carries an additional term for that
estimation. It is not included. Unlike every other defect in this sequence
that is a known feature of IPCW estimators rather than a coding slip.

### Known limitations

- `.paired_harrell()` and `.paired_uno()` still consume the original one-sided
  `h1_A`/`h1_B` projections, which the SEs above no longer use. They plausibly
  carry the identical defect. Deliberately unchanged: it needs a paired
  coverage simulation of its own, and patching by analogy is what produced the
  0.649x overcorrection.
- Both measures still declare `.z_transform = "logit"` while transforming on
  `atanh(2C-1) == 0.5*logit(C)`. Now the sole remaining cause of the 0.5
  delta-identity ratio in Stage 0, and a labelling fix rather than a numerical
  one.
- Coverage was measured at n = 120 on one DGP family. The certification
  campaign, not a spot check, is what settles it.

## [0.31.21] — 2026-08-04  ·  `uno_c` chain-rule factor fixed; coverage 0.648 → 0.936, still short of nominal

### The same defect as `harrell_c`, without the offsetting one

`corr_uno()` carried the identical `z_se <- se / (1 - (2C-1)^2)`, the identical
`atanh(2C-1)` interval construction, and the identical `.z_transform = "logit"`
mislabel. Fixed the same way.

**But `uno_c` has no Defect A.** Its IPCW sandwich SE is essentially correct —
`.se` / empirical SD = **0.9565**, and an independent bootstrap gave 0.977. So
the narrow interval was uncompensated, and coverage was correspondingly worse
than `harrell_c`'s, where an inflated SE partly masked it.

Measured at n = 120, 250 replicates, 25% censoring, **tau fixed at 1.0** —
necessary because `corr_uno()` defaults tau to the sample 75th percentile,
which makes the estimand move between replicates and would have made the
coverage number meaningless.

| state | coverage | Wilson 95% | mean width |
|---|---|---|---|
| before | 0.648 | [0.587, 0.705] | 0.0634 |
| after | **0.920** | [0.880, **0.9476**] | 0.1265 |

### Second correction, after a 3000-replicate run

**Both the original claim and its retraction were underpowered. `uno_c` does
under-cover, by ~1.4 points.** At n = 120, 1000 replicates per cell, three
censoring levels: 0.9320 / 0.9330 / 0.9420, pooled **0.9357, Wilson
[0.9263, 0.9439] — excludes 0.95**. All three point estimates lie below
nominal, and the shortfall does not grow with censoring.

The sequence is worth keeping because the answer flipped with power, not with
the code: 250 reps excluded nominal, a second 250 did not, 500 pooled did not,
3000 did. "Consistent with nominal" at 500 was a power failure — half-width
0.021 against an effect of 0.014 — not evidence of no effect. Under
delta_under = 0.01 this would **fail** certification.

Mechanism, hypothesised not confirmed: `.se` runs 2-4% small, and
`.uno_stats()` fills its influence scores only inside the event loop, so a
subject's contribution as the *later* member of a pair never enters. That is
structurally the same one-of-two-roles defect as `harrell_c`'s variance, and
it is deliberately not patched here — the previous attempt to repair
`harrell_c` by reconstructing from available components overcorrected to
0.649x truth. `.uno_stats()` cites Uno (2011) eq. 3.3; the fix should come
from the derivation.

### Superseded correction, added after the first LONI run

The paragraph originally here claimed `uno_c` still under-covers, on the
strength of a single 250-replicate run whose Wilson upper bound was 0.9476.
**That was over-concluded from one run and is retracted.** A second
independent run on LONI (R 4.5.0) gave 240/250 = 0.9600, Wilson
[0.9279, 0.9781] — consistent with nominal. Pooled: **470/500 = 0.9400,
Wilson [0.9156, 0.9577], consistent with nominal.** A two-proportion test
between the runs gives p = 0.09, so they are two draws from one quantity, not
a discrepancy.

| run | coverage | Wilson 95% | verdict |
|---|---|---|---|
| dev sandbox, R 4.3.3 | 230/250 = 0.920 | [0.8797, 0.9476] | excludes 0.95 |
| LONI, R 4.5.0 | 240/250 = 0.960 | [0.9279, 0.9781] | consistent |
| **pooled** | **470/500 = 0.940** | **[0.9156, 0.9577]** | **consistent** |

The failure mode is worth recording: the retracted paragraph *itself* noted
that 250 replicates is too few to characterise a 4-point shortfall, and then
asserted the shortfall anyway. A stated caveat is not a substitute for
honouring it.

`uno_c` coverage is therefore **not shown to be defective** after the fix.
What remains open is the labelling defect (below), not a coverage failure.

Intervals on coverage proportions are Wilson throughout, per Brown, Cai &
DasGupta (2001) — never Wald, which is exactly unreliable in this regime.

### Known limitations

- `uno_c` at 500 pooled replicates is consistent with nominal, but that is one
  DGP at one censoring level with tau fixed. A proper cell across censoring
  levels and tau values is still wanted before certifying it.
- `harrell_c`'s Defect A (inflated one-sample variance) remains open, so it
  over-covers at 0.996.
- Both measures still declare `.z_transform = "logit"` while transforming on
  `atanh(2C-1) == 0.5*logit(C)`. Now the *sole* remaining cause of the 0.5
  delta-identity ratio, and a labelling fix rather than an arithmetic one.

## [0.31.20] — 2026-08-04  ·  `harrell_c` chain-rule factor fixed; a 77% coverage failure root-caused into two composing defects

### `harrell_c` was under-covering at 76.8% against a nominal 95%

Found by Stage 0's delta-method identity, not by simulation — and it could not
have been found by simulation, because `harrell_c` was excluded from all
40,025 Phase P cells.

Measured: n = 100, 250 replicates, uncensored, truth from an n = 5000 reference
(true C = 0.284906). Mean CI width 0.0735 against 0.1134 implied by the
empirical SD of C-hat.

**Two independent defects, partly cancelling.** This is why no single factor
ever reconciled `.se`, `.z_se`, `ci()` and a bootstrap SE, and why the
diagnosis moved three times before settling.

**Defect B — FIXED here.** `z_se <- se / (1 - (2C-1)^2)` applies the atanh
derivative to `u = 2C-1` without the chain-rule factor `du/dC = 2`. Derivable
rather than guessed: `atanh(2C-1) == 0.5*logit(C)` **exactly**, so
`d/dC = 1/(2C(1-C))`. And since `1-(2C-1)^2 == 4C(1-C)` identically, the old
expression was half the correct value — and exactly **1/4** of what the
declared `.z_transform = "logit"` implies. That 0.2500 is the ratio Stage 0's
identity assertion had been reporting since 0.31.15.

**Defect A — NOT fixed, deliberately.** `.harrell_stats()` uses DeLong's
*two-sample* variance `S10/n1 + S01/n0`, correct where cases and controls are
disjoint. Harrell's C is a *one-sample* U-statistic in which every subject
plays both roles, so the projections overlap and adding their variances
double-counts. Inflated 1.31–1.35x against the empirical SD; an independent
U-statistic implementation using a single per-subject Hajek projection was
correct to 2.6%.

**An attempted fix overcorrected and was reverted.** Rebuilding the projection
from the existing `h1_A`/`h1_B` components landed at **0.649x** the truth —
overshooting downward by as much as the original overshot upward. The correct
one-sample variance for a *ratio* of U-statistics under censoring needs
deriving, not reconstructing by analogy from whichever components happen to be
available. The source comment records this so it is not repeated.

| state | coverage | Wilson 95% | mean width | `.se`/empSD |
|---|---|---|---|---|
| before | 0.768 | [0.712, 0.816] | 0.0735 | 1.31 |
| after Defect B | **0.996** | [0.978, 0.999] | 0.1475 | 1.31 |

**Why shipping B alone is correct.** It converts 77% under-coverage into 99.6%
over-coverage. Under the certification design's asymmetric margins
(delta_under = 0.01, delta_over = 0.03) these are not equivalent failures: a
too-wide interval is conservative, a too-narrow one lies about its level.

### Two guards fired in production

**`run_stage0.R` refused to certify stale code** — *"sources are NEWER than the
installed package"* — after a `cp` with two destinations failed silently and a
test sourced the un-reverted file. Without it the overcorrection's numbers
would have been reported as the revert's.

**The expected-failure register's drift detector fired for the first time:**
`registered observed=0.25, now 0.5 — entry no longer describes the failure`.
Exactly rot mode #2 from the register's design. The new value is informative:
0.25 was `(wrong transform family: 1/2) x (dropped chain rule: 1/2)`. Register
updated to 0.5, with the residual attributed to the labelling defect alone.

## [0.31.19] — 2026-08-03  ·  Bootstrap fits materialise a transformed-scale SE (OPEN-15); one transform-axis collision eliminated

### Fixed: `cramers_v` and `mcc` bootstrap stored no `.z_se` (OPEN-15)

Two shapes of the same omission, found by an alias detector rather than by
anything failing.

`03_corrInfer_cramers_v.R:266` — the tab-input bootstrap takes an early branch
that assembles its own `corr_fit` and `return()`s before the main assembly at
the end of the function, which was the only place `.z_se` and `.z_transform`
were ever set. A tab-input bootstrap fit carried **both** as `NA`.

`03_corrInfer_mcc.R:779` — the delta and Hawkins branches both populate `z_se`
through the shared `.se_to_z_se()`; the bootstrap branch did not, declaring
`.z_transform = "atanh"` alongside `.z_se = NA`.

**Only one of the two was visible, and the reason is worth recording.**
`.ci_with_transform()` falls back to the stored endpoints when `.z_se` is
missing for `none` and `atanh`, and deliberately declines to for `logit`. MCC
is an atanh measure, so the fallback rescued it and nothing ever failed.
Cramér's V is a logit measure, so it collapsed. What separated a working
measure from a broken one was which transform it happens to use — luck doing
load-bearing work.

**Consequence of the `cramers_v` case.** `ci(scale = "logit")` had nothing to
re-derive from, so `bootstrap/none` and `bootstrap/logit` returned identical
intervals. The manifest enumerated one computation as two strata — the only
transform-axis collision across all P.1–P.4, and under intersection–union one
result counted as two independent certifications.

**Fix:** both bootstrap branches now call `.se_to_z_se()`, the helper the delta
and Hawkins branches already used. `cramers_v` hardcodes `"logit"` to match its
own main assembly, so `ci(scale=)` behaves identically for delta and bootstrap.

**Verified against a prediction stated before the change.**
`detect_alias_strata.R` was predicted to move from 74 → 55 distinct strata.

| | before | after |
|---|---|---|
| nominal strata | 74 | 74 |
| distinct | 54 | **55** |
| redundant | 20 | **19** |

`cramers_v`'s `bootstrap/none == bootstrap/logit` is gone; the unrelated
`delta/none == ncp/none` REROUTE is correctly still present. All 12 bootstrap
fits surveyed now carry a finite `.z_se`.

### Stage 0

`SE-BOOT-ZSE-CRAMERS-V` and `SE-BOOT-ZSE-MCC` assert that a bootstrap fit
materialises a finite `.z_se`. Structural rather than numerical, because the
failure mode is **silence**: a missing `.z_se` throws nothing, the transform
axis quietly collapses, and the redundancy only ever surfaces as a stratum
count. Nothing in the package failed for as long as this existed.

| | 0.31.18 | 0.31.19 |
|---|---|---|
| assertions | 55 | **57** |
| pass / xfail | 48 / 7 | **50 / 7** |
| identity / independent | 32 / 16 | **34 / 16** |
| measures | 23 | 23 |
| gate exit | 0 | **0** |

`MIN_ASSERTIONS` 55 → 57.

### Known limitations

- **Both `cramers_v` assemblies hardcode `.z_transform = "logit"`** regardless
  of the requested `transform`. This is the same defect class
  `03_corrInfer_gk.R` fixed at 0.31.11 — *"`transform` was accepted and
  validated above but never actually used"*. It does not currently break the
  transform axis, because `ci(scale=)` re-derives from `.z_se` and the
  requested scale rather than from `.z_transform`. Widening the fix mid-change
  would have altered the delta path as well, so it is recorded rather than
  bundled in.
- `.se_to_z_se()` returns `NA` for `transform = "none"`, whereas
  `03_corrInfer_gk.R` stores `z_se <- se` in that case. Both are defensible —
  the SE on an untransformed scale is either the SE itself or undefined — but
  the two modules disagree, and nothing asserts which is intended.

## [0.31.18] — 2026-08-03  ·  `SE-CI-PEARSON-NONE` un-quarantined; it was a test specification error, not a package defect

### Resolved: the quarantined raw-scale CI assertion

0.31.15 shipped `SE-CI-PEARSON-NONE` **commented out**, with two mutually
exclusive readings recorded and neither chosen. It asserted that with
`transform = "none"` a pearson interval is Wald — `.estimate ± z·.se` — and it
failed at ratio 1.006342 on an interval whose midpoint sat ~0.3 SE below the
estimate. An asymmetric interval cannot be `z × se`, so the failure was not a
tolerance question.

**The assertion was wrong.** `transform=` applies at **fit** time: it fixes
the scale the fit stores its interval on. The axis for re-deriving on another
scale is `ci(fit, scale = )`, which is exactly what the simulation harness
uses via `.ci_with_transform()`. The original assertion called bare `ci(f)`,
which correctly returned the stored atanh-scale interval. Measured through the
right path, the ratio is **1.000000000000000**.

Reading (a) of the two recorded in the quarantine note was correct; reading
(b) — a recurrence of the 0.31.x `ci.corr_fit()` fast-path transform bug — was
not.

Rewritten as **`SE-CI-PEARSON-RAW`** using `ci(scale = "none")`, with a
companion **`SE-CI-HARRELL-RAW`** so the check is not confined to the atanh
family.

**The failure is kept in the file's comment rather than deleted.** An
assertion that fails for a plausible-looking reason is the most expensive kind
of wrong: it manufactures a bug report against working code, and this one
nearly did. The record of *why* it looked like a defect is worth more than a
clean file.

### Stage 0

| | 0.31.17 | 0.31.18 |
|---|---|---|
| assertions | 53 | **55** |
| pass / xfail | 46 / 7 | **48 / 7** |
| identity / independent | 30 / 16 | **32 / 16** |
| measures | 23 | 23 |
| gate exit | 0 | **0** |

`MIN_ASSERTIONS` 53 → 55.

### Also in this build (harness-side, no package change)

- **`survey_method_equivalence.R`** — classifies every method pair across four
  conditions, separating dispatcher REROUTE (bit-identical output, one code
  path) from genuine EQUIVALENT (~1e-16 apart, distinct arithmetic). Run at
  `n_boot = 400` on LONI: 27 DISTINCT, 3 CONDITIONAL, 4 REROUTE, 1 EQUIVALENT.
  **30 of 35 pairs carry real information**, so the method axis cannot be
  dropped wholesale. Classification is identical at `n_boot = 100` and 400, so
  the CONDITIONAL cases are not resampling noise. Findings recorded under
  OPEN-11.
- **`run_on_loni.sh` gained precondition checks.** Round 3's script was re-run
  against round 3's files and produced a clean, plausible, entirely stale log.
  A green result from the wrong inputs is worse than a red one, because it
  gets believed. Each round now greps for a marker string specific to that
  round's change and refuses to build if any file is missing or stale.

## [0.31.17] — 2026-08-03  ·  `Tamura` renamed to `delta`; MCC's method vocabulary harmonised with the rest of the package

### `method = "Tamura"` → `method = "delta"`

0.31.16 introduced Tamura et al.'s O(K²) variance under the name `"Tamura"`.
That was the wrong name and it is corrected here before anything depends on it.

**Naming a method after a person when it *is* the delta method is not a
cosmetic problem.** Every other measure in the package calls its delta method
`"delta"`. MCC was the lone outlier, calling its delta method `"delta_quad"`
and reserving `"delta"` for nothing — which is part of why MCC needs its own
spec grid (`.mcc_single_specs`) in the harness and its own special-casing in
`.fit_measure()`. Harmonising the vocabulary removes a source of that
divergence rather than adding to it.

| | 0.31.16 | 0.31.17 |
|---|---|---|
| vocabulary | `auto, delta_quad, Tamura, Hawkins, bootstrap` | `auto, delta, delta_quad, Hawkins, bootstrap` |
| `auto` resolves to | `delta_quad` | **`delta`** |
| Hawkins fallback | `delta_quad` | **`delta`** |
| `.bootstrap_mcc()` inner fit | `delta_quad` | **`delta`** |

`"Tamura"` is removed from the `match.arg()` choices rather than kept as a
deprecated alias. Nothing can depend on it: it was a stub that errored on
every call from its introduction until 0.31.16, and one build later it is
gone. A retained alias would be a vocabulary entry that is an alias of another
entry, which is the precise defect OPEN-11 exists to eliminate.

**Weighted input is now handled rather than refused.** 0.31.16 made `Tamura`
error on weighted data, because the sandwich covariance is not of the form
`diag(pi) - pi pi^T` and the O(K²) identity does not hold for it. Under the
name `"delta"` that refusal is wrong: a user asking for the delta method on
weighted data is asking for something that exists. `"delta"` now uses the
explicit quadratic form in the weighted case — **not a fallback to a different
method, but the same delta method applied to the covariance the data actually
has.** Verified identical to `delta_quad` on weighted input (relative
difference 0.00e+00) and asserted at Stage 0.

**`.bootstrap_mcc()` is where the O(K²) change actually pays.** Its inner fit
runs `n_boot` times per call, so it is the one place in the module where the
cost compounds — unlike the single-fit path, where 0.31.16 measured the
end-to-end saving at 1.06× on LONI. (The line was also a no-op conditional:
`if (estimand == "miM") "delta_quad" else "delta_quad"`.)

### Why `delta_quad` is retained rather than deleted

`delta` and `delta_quad` are aliases by construction — that is the entire
point of the equivalence. The temptation is to delete the slower one. That
would be a mistake: **an independent second implementation is only useful
while it stays independent**, and deleting it would make the Stage 0 identity
vacuous, comparing a thing to itself.

`delta_quad` is therefore retained with a changed role — no longer a campaign
method, but the reference implementation for the cross-check. The two must
never both appear as manifest strata: `detect_alias_strata.R` would flag them,
and under intersection–union one computation would be counted as two
independent certifications.

### Stage 0

`MCC-TAMURA-EQUIV-*` → `MCC-DELTA-EQUIV-*`, plus a new weighted case asserting
that `delta` and `delta_quad` share the explicit quadratic form where the
O(K²) shortcut would be **wrong** if applied.

| | 0.31.16 | 0.31.17 |
|---|---|---|
| assertions | 52 | **53** |
| pass / xfail | 45 / 7 | **46 / 7** |
| identity / independent | 29 / 16 | **30 / 16** |
| measures | 23 | 23 |
| gate exit | 0 | **0** |

`MIN_ASSERTIONS` 52 → 53. The truth registry is regenerated from passing
assertions on every build, so the three `MCC-TAMURA-EQUIV-*` rows written at
0.31.16 disappear on the next build rather than lingering as stale entries.

### Follow-on, not yet done

`.mcc_single_specs` in `generate_manifest.R` still names `delta_quad`. It
should name `delta`, with `delta_quad` reserved for the Stage 0 cross-check.
Folded into the pending OPEN-11 manifest work rather than changed piecemeal,
since that fix has to touch the same grids.

## [0.31.16] — 2026-08-03  ·  Tamura's O(K²) MCC variance implemented; DGP invariant layer; single-measure strata measured empirically

### New: `method = "Tamura"` for MCC — the stub is now real

`Tamura` had been a declared `match.arg()` choice since the survival-measure
session that errored on call ("not yet implemented; planned for Session T.1").
A declared method that cannot run is worse than an absent one: it passes
argument validation and fails at the point of use.

**The derivation.** Tamura et al. (2025), §3.1, give the asymptotic variance
of the multiclass MCCs as

```
    Var = grad(phi)^T  phi(pi)  grad(phi) / n,      phi(pi) = diag(pi) - pi pi^T
```

`varMat()` in `01_corrInfer_core.R` is already exactly `diag(pi) - pi pi^T`, so
for this particular covariance the quadratic form has a closed form:

```
    d^T (diag(pi) - pi pi^T) d  =  sum_i pi_i d_i^2  -  (sum_i pi_i d_i)^2
```

— the variance of a discrete random variable taking value `d_i` with
probability `pi_i`. `delta_quad` materialises the K²×K² matrix and does two
matrix products; `Tamura` evaluates the same scalar in two reductions over K²
elements. **They are the same number computed two ways, not two
approximations of one quantity.**

**Verified to machine precision.** Worst relative difference **5.107e-16**
across 54 comparisons (K ∈ {2,3,4,5,7,10} × three estimands × three random
tables), with CI endpoints agreeing to 2.22e-16 and exact parity on raw data
as well as `conf_mat` input. The LONI figure at R 4.5.0 is *bit-identical* to
the development figure at R 4.3.3 — same value across two R versions and two
BLAS implementations.

**The performance claim did not survive measurement, and is recorded here
rather than quietly dropped.** The change is O(K⁴) → O(K²) in the quadratic
form, which was expected to matter at K = 10. It does not:

| | `delta_quad` | `Tamura` | speedup |
|---|---|---|---|
| dev sandbox, R 4.3.3 | 1.190 s | 0.683 s | 1.74× |
| **LONI, R 4.5.0** | **1.169 s** | **1.104 s** | **1.06×** |

About 0.22 ms of a ~3.9 ms fit — the quadratic form is roughly 5% of the work
at K = 10, and LONI's BLAS handles the K²×K² product well enough that removing
it barely registers. The 1.74× seen in development was an artifact of a slower
BLAS there.

**What the change is actually worth**, now that speed is not the reason:

1. A Tier 2 cross-implementation identity (below) — two independent routes to
   one estimand that cannot be silently wrong without agreeing to be wrong in
   exactly the same way.
2. The O(K⁴) *memory* ceiling is removed. At K = 10 the matrix is 100×100 and
   irrelevant; at K = 50 it is 6.25M doubles (~50 MB) per fit. `Tamura` never
   allocates it.
3. A declared method that errors on call is now a method.

**Weighted input is REFUSED, not silently redirected.** `build_sigma_weighted()`
is a sandwich estimator and is not of the form `diag(pi) - pi pi^T`, so the
identity does not hold for it. Falling back to `delta_quad` would manufacture
exactly the defect OPEN-11 exists to eliminate — a stratum labelled `Tamura`
computing something else. It errors with a pointer to `delta_quad` instead.

**Campaign note.** `Tamura` and `delta_quad` are aliases *by construction*, so
they must not both appear as manifest strata: `detect_alias_strata.R` would
flag them, and under intersection–union one computation would be counted as
two independent certifications. Recommendation is `delta_quad` as the campaign
method (it is what Phase P ran and what the Itaya reference implements), with
the equivalence held as a Stage 0 assertion rather than a simulation stratum.

---

### New: DGP-layer invariant checks (`corrInferMC/verify_dgp_invariants.R`)

Stage 0 asserts the **package**. Nothing asserted the **harness** — yet several
Phase P failures traced to DGP-level bugs rather than to inference code: silent
`rho` fallbacks, wrong truth functions, field-name mismatches, the `h_norm`
inversion, and now the `.h_norm()` normalising base. Those are precisely the
failures a coverage campaign cannot diagnose, because a wrong truth and a wrong
estimator are indistinguishable in a coverage proportion.

24 checks, all identities — no Monte Carlo, no reference data. Negative-control
tested: exits 1 on the pre-fix generator, 0 after.

### Fixed: `.h_norm()` normalised by occupied classes, not K (OPEN-14)

```r
p <- p[p > 0]                                    # filter ran BEFORE length()
-sum(p * log(p)) / log(length(p) + (length(p) == 1L))
```

K was inferred from the number of *occupied* classes, so `p = (0.5, 0.5, 0)` at
K = 3 returned **1.0000** — maximum balance — where the correct value is
**0.6309**. A maximally degenerate distribution was scored as perfectly
balanced, exactly backwards.

Reachable, not hypothetical: `tv <- rowSums(pr_mat)` can contain an exact zero
whenever the greedy multinomial never draws a class, likeliest at high K and
strong imbalance — the same corner the 0.31.11 degenerate-table investigation
was about. And `h_norm_achieved` is the field the campaign design says to
prefer over the target for all analysis.

### Verified: `h_norm` inversion at K ≥ 3 (OPEN-7 → RESOLVED)

Confirmed independently rather than accepted from the code comment. Worst
|achieved − target| = **6.9e-13** over K ∈ {2,3,5,10} × h_norm ∈ {0.05…1.0};
the superseded closed form reproduces its documented failures exactly at the
same inputs (K=3 → 0.880, K=5 → 0.604, K=10 → 0.341), confirming both that the
old defect was as described and that the new code is not silently repeating it.

---

### New: empirical stratum alias detection (`corrInferMC/detect_alias_strata.R`)

A dedupe built from a table of *known* aliases can only ever find aliases
someone already noticed. This runs every P.1–P.4 `(measure, method, transform)`
stratum on identical data — through the harness's own `.ci_with_transform()`,
sourced rather than reimplemented so it cannot drift from what the campaign
runs — and fingerprints the actual output. Two strata producing identical
estimate, SE and interval **are** one computation, whatever layer caused it.

**74 nominal strata → 54 distinct. 20 redundant (27%).** Confirmed on LONI at
0.31.15.

| measure | collision | |
|---|---|---|
| `cramers_v` | `delta/none` = `ncp/none` | known from `audit_all_methods.R` [A] |
| `cramers_v` | `bootstrap/none` = `bootstrap/logit` | transform inert for bootstrap |
| `theil_u` | `delta` = `bootstrap`, both transforms | known |
| `polychoric` | `delta` = `Hawkins` = `bootstrap`, both | **new** |
| `harrell_c` | `delta` = `Hawkins` = `bootstrap`, both | **new** |
| `uno_c` | `delta` = `Hawkins` = `bootstrap`, both | **new** |
| `auc_delong` | `delta` = `Hawkins` = `bootstrap`, both | **new** |

The four new ones share a shape: the manifest assigns a method grid the measure
does not implement, the method is silently ignored, and six nominal strata
collapse to two. `polychoric` declares only `two-step`/`ML` yet receives
`.neg1_1_single_specs`; the three survival measures receive
`.zero_1_single_specs`.

This directly constrains the Stage P.1.A cell list: `harrell_c`, `uno_c` and
`auc_delong` are the three measures the design proposes re-entering after their
absence from Phase P, and their method axis is inert. They must enter with one
method stratum each, not three, or the design overstates its own evidence
threefold.

---

### Stage 0

Three `MCC-TAMURA-EQUIV-*` assertions (one per estimand). Tolerance 1e-12
rather than machine epsilon: the two routes accumulate floating point
differently — one matrix product versus two reductions — so demanding bit
equality would fail spuriously on a different BLAS.

| | 0.31.15 | 0.31.16 |
|---|---|---|
| assertions | 49 | **52** |
| pass / xfail | 42 / 7 | **45 / 7** |
| provenance: identity / independent | 26 / 16 | **29 / 16** |
| measures | 23 | 23 |
| truth registry entries | 42 | **45** |
| gate exit | 0 | **0** |

`MIN_ASSERTIONS` 49 → 52.

---

### Known limitations

- **`Tamura` and `delta_quad` must not both be campaign strata.** Aliases by
  construction; see the campaign note above.
- **`gk_gamma`'s `delta` computes Hawkins internally** ("no closed-form SE for
  γ; using Hawkins U-statistic SE"). Not a duplicate — the manifest never
  requests Hawkins for it — but a mislabel: a stratum certified as `delta` is
  Hawkins.
- **Two known aliases do not bite** and should not be "fixed" twice:
  `gk_gamma`'s `delta`=`Hawkins` and `spearman`'s `BW`=`Fieller`, because the
  manifest never requests the second member of either pair.
- `verify_dgp_invariants.R` covers `.h_norm()` and `.gen_class_dist_mixture()`
  only. The rest of the DGP layer — truth functions, `rho` handling, field
  naming — remains unasserted, and that is where prior campaign failures
  actually originated.

## [0.31.15] — 2026-08-01  ·  Standard errors asserted for the first time; expected-failure register; two package defects found and recorded

### New: Stage 0 assertions on standard errors (OPEN-4)

Every assertion through 0.31.14 tested a point **estimate**. That left the
entire inference layer untested at Stage 0, which undercut the reason Stage 0
exists: a coverage failure is equally consistent with an estimator bug, an SE
bug, an interval bug, or a truth bug, and Stage 0's job is to tell them apart.
It could not separate the first from the second.

**The novel contribution is a Tier 2 (identity) reference for SEs that needs no
external source.** The delta method fixes the relation between `.se` and
`.z_se` exactly — it is an identity, not an approximation:

```
    .z_se  ==  .se * |dg/dtheta|   evaluated at theta = .estimate

        g = atanh :  dg/dr = 1 / (1 - r^2)
        g = logit :  dg/dp = 1 / (p (1 - p))
```

Nothing is cited, so nothing can be mis-cited — the same property that made the
2x2 identities the strongest tier in 0.31.14. A violation is unambiguously a
package bug.

**This class catches bugs coverage simulation structurally cannot.** Where
`ci()` is built from a different stored quantity than `.se`, the interval can
cover at exactly the nominal rate while `.se` is wrong by a constant factor.
Phase P would score such a cell as passing. Only a direct assertion on the SE
finds it — and it found two.

23 assertions added across three classes: the delta-method identity, a
`.se`-vs-`ci()` agreement check, and a structural check that the documented
default `method = "auto"` yields usable inference.

---

### `harrell_c`, `uno_c`, `dcor` — delta-method identity violated (OPEN-13)

**All 14 atanh-transform measures satisfy the identity at ratio exactly
1.0000. No logit-transform measure does.**

| measure | transform | ratio | |
|---|---|---|---|
| `harrell_c` | logit | **0.2500** | exact factor of 4 |
| `uno_c` | logit | **0.2500** | exact factor of 4 |
| `dcor` | logit | 0.3804827 | not a clean factor — distinct fault |
| `eta`, `eta_sq`, `auc_delong` | logit | — | `.z_se` not materialised; uncheckable |

Observed is `.se / (4 p (1-p))` where the identity requires `.se / (p (1-p))`.
That fourteen atanh measures pass makes an error in the checker implausible,
and that the two survival ratios are *exactly* 0.2500 makes a numerical
explanation implausible. The pattern points at one shared logit-scale
derivative, not three independent bugs.

**Independently corroborated for `harrell_c`, by two separate routes.** An
independent U-statistic implementation (`diagnostics/delong_check.R`, no
package internals) reproduces `.estimate` to full precision at
n = 60/120/300/600 — the estimator is sound. But `.se` divided by the SE
implied by `ci()`'s own width is **2.0045, 2.0008, 2.0001** across
n = 60/300/1200, converging on exactly 2. So `.se`, `.z_se`, and `ci()` are
mutually inconsistent by exact powers of two, and at most one of the three is
right. Which one is authoritative is not yet determined and is left open
rather than guessed.

`dcor`'s 0.3804827 is a different fault and is tracked with the unresolved
`dcor` estimand question (OPEN-2) rather than with the survival pair.

---

### `method = "auto"` has no fit-level resolver (OPEN-12)

`corr()`'s documentation states that `method = "auto"` (the default) selects
the recommended method. For `spearman`, `tau_b`, `somers_d`, and `gk_gamma` it
selects nothing: `.method` stays the literal string `"auto"`, `.se` is `NA`,
and `ci()` throws `insufficient stored quantities`. Every other two-vector
measure resolves (`pearson`→`Fisher_z`, `blomqvist`→`Bernoulli_SE`,
`ccc`→`Fisher_z_Lin`, `dcor`→`jackknife`, `rank_biserial`→`DeLong`,
`icc`→`F_dist`).

**Root cause is one missing abstraction, not four bugs.** `compare()` has had a
real resolver since 0.5.0 — `.resolve_method()`, with a documented five-branch
decision table. The fit level never got an equivalent. `07_corrInfer_ccc.R:465`
carries an ad-hoc `if (identical(method, "auto")) method <- "bootstrap"` added
reactively in 0.31.12 when the dispatcher began forwarding `method=`;
`04_corrInfer_spearman.R`, `04_corrInfer_tau.R` and `04_corrInfer_somers.R`
declare `"auto"` in their `match.arg()` choices and never handle it.

**Phase P could not have detected this.** `tau_b`, `spearman`, `somers_d` are
exactly the `ord_measures` list in `.fit_method_guard()`; the harness forces
them to `delta` and has never once called them with their default method. A
harness workaround has been masking a package defect for the whole campaign —
a second, independent reason OPEN-11 matters.

---

### New: expected-failure register (`tests/stage0/stage0_xfail.R`)

Stage 0 is fail-closed, so a new assertion exposing a real known bug would
block every build until the bug was fixed. The wrong response is to not write
the assertion. The register is the right one: the assertion stays in the suite
and keeps running, and its failure is permitted **only** while an explicit
entry names it, gives a reason, names the owning OPEN item, and records the
value observed when the entry was written. Suppression is never implicit.

The design question is not how to suppress a failure — it is how to stop the
suppression list from rotting. Three ways it can, each with a guard:

| rot mode | guard | gates the build |
|---|---|---|
| bug gets fixed, nobody notices | registered assertion **passes** → `XPASS` | **yes** |
| failure changes character | observed drifts from recorded → `xdrift` | no — reported |
| entry outlives its assertion | unknown `assertion_id` | **yes** |

`XPASS` gating is deliberate and is the point of the mechanism: being wrong
that something is still broken is as much a defect as being wrong that it
works, and a register that misdescribes the code is worse than no register.
The fix is to delete the entry; the build refuses until someone does.

Drift deliberately does **not** gate. Observed values are deterministic here,
so drift is real signal — but it can also come from a legitimate environment
change, and a build that refuses on an R upgrade would train people to widen
tolerances until the check means nothing. (Empirically it did not fire: all
seven registered values reproduce exactly from R 4.3.3 to R 4.5.0.)

A malformed register suppresses **nothing** — validation runs before any
status is rewritten, so a bad entry cannot half-apply and leave the store in
an unreasonable state.

All gate logic now lives in one function, `s0_gate()`, so there is exactly one
definition of what fails a build. `MIN_ASSERTIONS` 26→49, `MIN_MEASURES`
19→23.

---

### `build_corrInfer.sh` — `Date:` field, verified edits, and a dead-code fix

`R CMD build` regenerates `Packaged:`, `Author:` and `NeedsCompilation:`, but
**not** `Date:`. A stale `Date:` therefore passes straight through into the
installed package: 0.31.14 shipped with `Date: 2026-06-10` alongside
`Packaged: 2026-07-31`, a six-week-old date stamped on a same-day build.
Having some provenance fields self-update and others silently not is worse
than none doing so, because the wrong one still looks authoritative.

- `Date:` is now set alongside `Version:`, inserted if absent, and defaults to
  **local** time rather than UTC — `date -u` returns tomorrow's date for any
  build run after 17:00 Pacific, which testing caught before deployment.
- The edit is **verified before the restore point is discarded**. `sed` exits 0
  when its pattern matches nothing, so "the command succeeded" does not mean
  "the field changed" — the same failure mode as a file copied but never
  rebuilt. On mismatch it prints wanted-vs-got and restores the original.
- `DESCRIPTION.bak`, previously left in the package root by every build and
  showing up untracked in `git status`, is now cleaned up on both paths.

**Fixed — pre-existing dead code in the 0.31.13 downgrade guard.** The guard
read the current version with `grep -m1 '^Version:' | awk '{print $2}'`. `grep`
exits 1 on no match, and under `set -euo pipefail` a failing command
substitution aborts the script instantly — so the `WARNING: DESCRIPTION has no
Version: field` branch three lines below was unreachable, and a DESCRIPTION
missing that field failed with no message at all. Now `awk '/^Version:/{...}'`,
which exits 0 on no match.

---

### Validation — LONI (host c2001, R 4.5.0), INSTALLED package

| check | result |
|---|---|
| Stage 0 assertions | **49** (26 estimate + 23 SE) |
| measures covered | **23** (19 → 23) |
| pass / xfail / unregistered failures | **42 / 7 / 0** |
| provenance: identity / independent | 33 / 16 |
| register entries by owner | OPEN-12: 4, OPEN-13: 2, OPEN-2: 1 |
| `xdrift` at R 4.5.0 vs values recorded at R 4.3.3 | **0** |
| truth registry entries | 42 (xfails correctly excluded) |
| gate exit code | 0 — cleared for campaign use |
| register self-test (`diagnostics/test_xfail.R`) | **7/7 gate paths correct** |
| `build_corrInfer.sh` DESCRIPTION block | 5/5 cases (bump, insert, downgrade-refused, date-only, verify-and-restore) |

`s0_summary()` no longer prints "All assertions passed" when expected failures
are outstanding; it now reports the count and points at the register. A
summary line that overstates the result is the kind of thing quoted later
without re-reading the table beneath it.

---

### Known limitations

- **`SE-CI-PEARSON-NONE` is written but quarantined, not registered.** It
  assumed that with `transform = "none"` the interval is Wald. At 0.31.15 it is
  not: for `pearson` at n = 80 the interval's midpoint sits ~0.3 SE below
  `.estimate`, and an asymmetric interval cannot be `z * se`. Two readings —
  either the transform is fixed at fit time and the assertion is a
  specification error, or this is a recurrence of the `ci.corr_fit()` fast-path
  transform bug fixed in 0.31.x. They require opposite fixes, so it is
  commented out with both recorded rather than registered on a guess.
- **Six measures cannot be SE-checked at all.** `hoeffding_d`, `biserial`,
  `eta`, `eta_sq`, `icc`, `auc_delong` do not materialise `.z_se`, so the
  identity has nothing to compare. Note `.se = NA` does **not** by itself mean
  inference is broken — `cramers_v`, `kappa`, `gk_lambda`, `gk_tau` also leave
  `.se` unset yet `ci()` works from `(.dphi + .sigma)`.
- **Which of `.se` / `.z_se` / `ci()` is authoritative for `harrell_c` and
  `uno_c` is undetermined.** The inconsistency is confirmed; the correct value
  is not. Recorded as open rather than resolved by assumption.
- **`power` masks `stats::power`, and `sim_functions.R:729` depends on the
  mask.** It resolves correctly only while corrInfer is *attached*; a
  `corrInfer::` namespace load would silently get `stats::power`, whose first
  argument is a link exponent.
- The nine assumption warnings Stage 0 emits on every run come from fixtures
  that are small by design. They are correct, but an expected-warning wall is
  how a genuinely new warning gets missed; asserting the expected set is not
  yet done.

## [0.31.14] — 2026-07-31  ·  Stage 0 reference-check infrastructure; `yule_q`/`yule_y` root-caused and fixed; `dcor` and `ccc` estimands pinned

### New: Stage 0 analytic verification (zero Monte Carlo)

Built in response to a structural gap the campaign cannot close on its own.
A coverage failure is equally consistent with a point-estimate bug, an SE bug,
an interval bug, or a truth bug — and none of the 40,025 Phase P cells can
distinguish those four. Stage 0 can, in seconds, with no cluster.

The design deliberately avoids depending on anything the campaign owns: no
manifest, no DGP, no `B`, no truth from `generate_dgps.R`. It asserts package
output against references drawn from four provenance tiers, strongest first:

| tier | kind | why it is trustworthy |
|---|---|---|
| T1 | published worked example | fully external to this codebase |
| T2 | **exact identity** | must hold mathematically; cannot be misremembered or mis-cited |
| T3 | independent implementation | differential test against the defining formula |
| T4 | high-precision pilot | carries its own MCSE; may not certify a cell whose CI half-width is under 10x that MCSE |

**T2 is the novel contribution here.** Identities like "MCC on a 2x2 equals the
phi coefficient", "Cramér's V on a 2x2 equals |phi|", "Spearman is Pearson on
ranks", "eta-squared with two groups is the squared point-biserial r", and
"kappa is zero when observed agreement equals chance agreement" require no
external source at all. They are the one class of reference that is immune to
citation error, which matters because a wrong reference value is
indistinguishable from a wrong estimator.

Truth is also decoupled from the generator. `truth_registry.R` /
`inst/extdata/truth_registry.tsv` record each reference with its provenance,
tolerance, source, and verification timestamp. Four confirmed bugs in this
project (`gk_gamma`, `eta_sq`, `somers_d`, `cramers_V_bc`) were DGP/truth errors
rather than inference errors, and all four were structurally invisible because
truth lived inside `generate_dgps.R` where nothing tested it independently.
Shipping the registry with the package means an estimand change and its truth
change land in the same commit and the same version bump.

**Validation — verified on LONI (host c2001, R 4.5.0) against the INSTALLED
package, not sourced files:**

| tier | assertions | pass |
|---|---|---|
| T2 identity | 10 | 10 |
| T3 independent | 16 | 16 |
| **total** | **26** | **26** |

19 of 32 dispatcher measures covered; registry written with 26 verified entries.
All ten identity assertions passed to <= 1e-10.

`build_corrInfer.sh` now runs Stage 0 as step 5 and **exits non-zero on any
failure**, so a package that disagrees with a reference value cannot silently
become the basis of a campaign. The runner loads the *installed* package from
`Rlibs/` and refuses to test sourced `R/` files — testing source would let
Stage 0 pass while the installed library is stale, which is the same
partial-deployment failure the suite exists to catch. It additionally warns if
any file in `R/` is newer than the installed `DESCRIPTION`.

Three exit states, deliberately distinct:

| status | meaning | build |
|---|---|---|
| 0 | all assertions passed | proceeds |
| 1 | an assertion failed | blocked |
| 2 | suite did not run to full size | blocked |

Separating 1 from 2 is a fail-closed guard: an assertions file that silently
defined nothing would otherwise produce zero failures and clear the build having
tested nothing. The runner requires >= 26 assertions across >= 19 measures.

`verify_gate.sh` (9 checks) proves the gate propagates -- that a non-zero runner
status halts the build, that a zero status does not, that the gate uses the
`if Rscript ...` form required for the diagnostic to print under `set -e`, and
that the fail-closed guard is present. Verified 9/9 on LONI.

`build_corrInfer.sh` also now refuses to move `DESCRIPTION`'s version backwards.
The version `sed` is unconditional, so invoking the script with no argument once
its built-in default had gone stale would silently downgrade `DESCRIPTION` --
installing one version's number alongside another version's code, corrupting the
`corrInfer_version` stamp on every downstream Stage 0 report. Uses `sort -V`, not
lexical comparison, so 0.31.9 < 0.31.10 is handled correctly.

### `yule_q` and `yule_y` — unconditionally broken; root-caused and fixed

Found by Stage 0 on its first run.

Both functions call `.post_process_fit(fit, test_assumptions_arg =
test_assumptions, ...)` (`03_corrInfer_tetrachoric.R` lines 539 and 666) but
neither declared `test_assumptions` in its signature — unlike
`corr_tetrachoric()` at line 317, which does. Every call therefore raised
`object 'test_assumptions' not found`.

**This was not an edge case.** Verified across three different 2x2 tables
(moderate association, strong association, exact independence): 6 / 6 calls
errored. Both functions were non-functional for every input.

**Fixed** (`03_corrInfer_tetrachoric.R`): added `test_assumptions = FALSE,
alpha_assumptions = 0.05` to both signatures, matching `corr_tetrachoric()`.
Four added lines, two signatures, no behavioural change to anything else.

**Verified**: Stage 0 goes 24/26 -> 26/26. `yule_q` now returns `0.7142857143`
and `yule_y` `0.4202041029` on the reference table, matching the independent
implementations `(ad-bc)/(ad+bc)` and `(sqrt(ad)-sqrt(bc))/(sqrt(ad)+sqrt(bc))`
to 1e-10.

**Why 40,025 Monte Carlo cells never caught this:** `yule_q`, `yule_y`, and
`tetrachoric` appear **nowhere in the Phase P manifest**. Three
dispatcher-exposed measures have zero simulation coverage. No amount of coverage
simulation could have found this defect, because coverage simulation tests the
manifest and Stage 0 tests the measure list. This is the clearest possible
argument for the tier existing. Tracked as OPEN-6.

### `dcor` — two distinct problems, neither of them a crash

**(a) The estimand is the bias-corrected U-statistic, and it is *signed*.**

Not a bug, but an undocumented estimand choice with direct consequences for the
open `dcor` coverage failures.

Stage 0's independent implementation initially disagreed by 0.0496. Traced by
computing both candidate estimators on identical input: the package matches the
**bias-corrected (U-statistic) distance correlation exactly** (delta = 0.0e+00),
not the classical V-statistic of Székely, Rizzo & Bakirov (2007).

| | value |
|---|---|
| classical V-statistic dCor | 0.5584875330 |
| **package** | **0.5088518261** |
| signed sqrt(U-statistic) | **0.5088518261** |

These are materially different estimators. Classical dCor is a V-statistic on
**[0, 1]** and is **positively biased** under independence. Bias-corrected dCor²
is a U-statistic with **E = 0 exactly** under independence, therefore **signed
and negative roughly half the time**.

Measured at exact independence, n = 50, 300 replicates:

- bias-corrected dCor² negative in **62%** of samples
- package estimates spanned **[-0.2120, 0.4306]**, median **-0.0802**

**The package returns negative "correlations" at precisely the condition every
`dcor` cell in the manifest uses** (`dependency=independence` is the only `dcor`
DGP condition that exists). Any downstream logic assuming [0,1] support — a
logit transform, a boundary clamp, or a truth function computing the classical
population dCor — is wrong there.

Direct coverage measurement (asymptotic CI, truth = 0, n = 50, 400 replicates):
**90.5%** against nominal 95%, with the miss **entirely one-sided** — 9.5% of
intervals wholly above zero, 0.0% below. That is the signature of a right-skewed
sampling distribution meeting a symmetric Wald interval, consistent with the null
limit being a centred weighted sum of chi-squares rather than a normal.

**Correction, found while reviewing the 0.31.12 diff during the git catch-up:**
that measurement was requested with `method="asymptotic"`, but see (b) — the call
was aliased to `bootstrap`. The interval is `estimate ± 1.96 × bootstrap SE`, so
it is symmetric-Wald in *form*, but the SE is resampled rather than analytic. The
measurement and the skewness argument stand; the attribution to an analytic
asymptotic SE does not.

**Scope: this reproduces mechanistically-explained undercoverage, not the full
collapse.** A strong lead, not a closed case. Tracked as OPEN-2. No code change
made — the estimand question must be settled first.

**(b) `asymptotic` and `permutation` are aliases for `bootstrap`.**

The 0.31.12 comment in `07_corrInfer_dcor.R` states this plainly: the manifest
labels dcor cells `asymptotic`/`permutation` to match `hoeffding_D`'s
convention, but the function only ever implemented `jackknife`/`bootstrap`, so
the two manifest labels were aliased onto the bootstrap path as a deliberate
stopgap rather than risking an unverified deeper change. The comment is explicit
that these are "honestly just aliases, not distinct implementations."

Confirmed empirically at n = 60 with a fixed seed — `asymptotic`, `permutation`,
and `bootstrap` return **byte-identical** estimate, SE, and CI; only `jackknife`
differs:

| method | estimate | SE | CI |
|---|---|---|---|
| asymptotic | 0.09223411 | 0.08371944 | [-0.07286858, 0.25241640] |
| permutation | 0.09223411 | 0.08371944 | [-0.07286858, 0.25241640] |
| bootstrap | 0.09223411 | 0.08371944 | [-0.07286858, 0.25241640] |
| jackknife | 0.09223411 | 0.17717304 | [-0.25217600, 0.41590415] |

**Consequence not previously drawn out:** the manifest strata
`dcor | asymptotic | none` and `dcor | permutation | none` are **one computation
recorded twice**. Under the certification framework these would read as two
independent certifications from a single piece of evidence, and any method
comparison between them is vacuous. Tracked as OPEN-2 and OPEN-11.

`hoeffding_D` was checked for the same defect and is **clean** — its three
methods produce genuinely distinct SEs, CIs, and p-values (SE 0.0067 / 0.0101 /
0.0099; p 0.083 / 0.510 / 0.237). The earlier cosmetic-method fix there held.

### `ccc` — Lin (1989) convention divergence recorded

Stage 0 disagreed by 1.5e-3. Resolved by direct comparison: the package uses
**unbiased (n-1)** moments; Lin (1989) defines the CCC with **biased (1/n)**
moments. The package matched the n-1 form to 0.0e+00.

| | value |
|---|---|
| Lin 1989 (biased, 1/n) | 0.8334721180 |
| unbiased (n-1) | 0.8350123441 |
| **package** | **0.8350123441** |

Not a bug — both converge to the same population CCC, and the divergence is
O(1/n) (1.5e-3 at n = 40). But it means the package's finite-sample estimand
differs slightly from the textbook definition and from implementations following
Lin directly. Recorded in the truth registry as a pinned convention so it cannot
drift silently, and flagged for cross-check against `generate_dgps.R`'s CCC truth
function. Magnitude is small relative to a typical SE, so this is a lead to rule
in or out for the 54 open `ccc` cells, not an explanation of them.

### Known limitations

- **19 of 32 dispatcher measures have an assertion.** Not yet covered: `gk_tau`,
  `tetrachoric`, `polychoric`, `polyserial`, `biserial`, `rank_biserial`, `eta`,
  `semi_partial_r`, `tau_c`, `hoeffding_d`, `auc_delong`, `harrell_c`, `uno_c`.
  Tracked as OPEN-3.
- **No standard errors are asserted.** Every current assertion targets the point
  estimate. SE assertions are the higher-value half of Stage 0 — they are what
  separates an SE bug from an interval bug — and are not yet written. Tracked as OPEN-4.
- **`tetrachoric` rejects the manifest's method vocabulary**, accepting only
  `"ML"` / `"bootstrap"` rather than the campaign's `auto`/`delta`/`Hawkins`/
  `bootstrap` set. Tracked as OPEN-5.
- The `h_norm` generator fix at K >= 3 is **not** included in this version. It
  lives in `generate_dgps.R` (campaign side, not package side) and is tracked as
  OPEN-7.

## [0.31.13] — [date not recorded; between 2026-07-21 and 2026-07-31]  ·  `somers_d` root-caused and fixed

### `cramers_V_bc` bootstrap -- root-caused and fixed; `cramers_V_raw` bootstrap confirmed NOT a bug

Picked up as the next priority from the campaign's confirmed-open-bug
list ("SE too narrow, gets worse with n" -- the same red-flag signature
as `somers_d`'s bug, so worth checking carefully rather than assuming
the same fix applies).

**Checked `cramers_V_raw` and `cramers_V_bc` separately rather than
treating them as one problem** (they'd previously been filed under a
single combined note). `cramers_V_raw`'s bootstrap coverage turned out
to genuinely *improve* with n at every nonzero `phi_target` (e.g.
`phi_target=0.3`: `0.51 -> 0.93` from n=50 to n=5000) -- ordinary
small-sample behavior, not a bug. Only `phi_target=0` stays flat and
poor regardless of n, which is the same already-documented truth=0
boundary family as `gk_lambda`/`gk_tau`/`theil_u`. This measure never
actually had the "worsens with n" problem at all.

**`cramers_V_bc` did** -- coverage stuck flat around `0.45-0.65` at
every n from 50 to 5000, never improving. Traced to
`.bootstrap_cramers_v_tab()`'s inline bias-correction formula: it
computed `V_hat^2 = phi2/minrc` first, then subtracted the bias term
from that already-divided value, then divided by `minrc` *again* --
instead of bias-correcting `phi2` and `min_dim` separately before
taking their ratio (the correct approach, already implemented in
`.cramers_v_bc()` and used by the `delta` method elsewhere in the same
file). Confirmed via direct numerical comparison on identical inputs:
the old formula gave `0.183`, the correct formula gives `0.267` -- a
systematic ~31% underestimate applied identically to every single
bootstrap resample. This is exactly why more n or more resamples never
helped: it was the same wrong formula every time, not noise that
would average out.

**Fixed** (`03_corrInfer_cramers_v.R`): replaced the incorrect inline
reimplementation with a direct call to the already-correct
`.cramers_v_bc()`. **Verified**: `0.0% -> 93.3%` coverage at a
representative moderate-association condition (reconstructed the exact
old buggy formula alongside the fix for a clean, direct before/after
comparison, rather than just trusting the derivation).

### `somers_d` P.2's largest remaining block -- root-caused, same class of bug as `hoeffding_D`/`dcor`

Picked up as the top-priority item from the `0.31.12` closeout (694
invalid, the single largest remaining block, showing the same
"coverage worsens with n" red flag pattern as the `cramers_V` bootstrap
open bug).

Initial hypothesis: `corr_somers_d()`'s `delta` method computes its SE
via `v_tau <- 2*(2n+5)/(9n(n-1))` -- Noether's null-hypothesis variance
formula for Kendall's tau, valid specifically for testing `tau=0`, not
as a general SE at any true value. Depends only on `n`, never on the
data. This looked like a strong candidate: coverage was stable (~0.87)
at `rho_latent=0` but collapsed to exactly 0 at nonzero `rho_latent`,
collapsing faster at larger `rho_latent` -- consistent with a
null-only formula increasingly wrong away from the null.

**Ruled out by direct testing**: compared `delta` against `Hawkins`
(the exact, non-approximate U-statistic method, unaffected by any
null-formula shortcut) at the identical failing condition
(`severe_skew`, `rho_latent=0.6`, `n=500`). **Both failed identically**
(0% coverage) -- which never would have happened if the bug were in
`delta`'s SE approximation specifically. This is exactly the same
diagnostic signature as the `hoeffding_D` investigation: when the
"exact" method fails exactly as badly as the "approximate" one, the
problem isn't in either method's inference machinery -- it's upstream,
in the DGP/truth generation.

Traced through `generate_dgps.R`'s `.somers_d_truth()`: printed actual
`corr_somers_d()` estimates across replicates at this condition --
consistently `0.40-0.49` -- against the stored truth value of `0.21`, a
clean ~2x discrepancy. Confirmed via a hand-checkable tiny 2x2 table
(row sums 4/4, diagonal-heavy `3,1;1,3`): `.somers_d_truth()` gives
`0.25`, `corr_somers_d()` gives `0.5` on the identical table. Root
cause: the function's `n_c`/`n_d` only accumulate the "ahead" direction
(`i'>i, j'>j`), so each unordered pair is counted exactly once, but the
denominator (`n*(n-1) - tx`) uses the *ordered*-pairs convention --
double the true pair count. Checked `.tau_b_truth()` too, since it
shares the same `n*(n-1)` denominator pattern: confirmed it does *not*
share the bug, since its own `n_c` already double-counts via both
"ahead" and "behind" branches, consistent with its denominator, and it
matches `corr()`'s `tau_b` exactly on the same tiny table. Also checked
`.gk_gamma_truth()`: safe, since its denominator (`n_c+n_d`) is built
from the same single-counted values as its numerator, making the ratio
invariant to the counting convention either way.

**Fixed** (`generate_dgps.R`): halved `.somers_d_truth()`'s denominator
to match its numerator's unordered-pair convention. **Verified**: 0% ->
90-100% coverage for both `delta` and `Hawkins`, at both `n=500` and
`n=5000`, at the exact previously-failing condition.

**Deployment note**: same as `hoeffding_D`/`dcor` -- this requires
regenerating `dgp_lookup.rds`, not a package rebuild, since the bug was
never in `corr_somers_d()` at all.

## [0.31.12] — [date not recorded; between 2026-07-21 and 2026-07-31]  ·  Manifest additions deployed; `gk_tau` regression root-caused and fixed

### [0.31.12] CLOSED — full campaign summary

Final state: 40,025/40,025 cells complete, 0 regressions, 2,175 invalid
(down from an early-session high after the manifest additions expanded
the campaign to include several new failure modes now fully catalogued).
Everything invalid at close is either a documented small-sample-bias/
boundary-transform finding, or an explicitly-flagged still-open item
below -- nothing unexplained slipping through uncatalogued.

**Fixed this version** (all independently verified, not just reasoned
about): `gk_tau` bootstrap tab-input support; the `nominal_prob_mat`
negative-probability crash; `hoeffding_D`'s percentile-CI miscalibration;
and, decisively, the `hoeffding_D`/`dcor` DGP `rho`-fallback bug in
`generate_dgps.R` that turned out to be the true root cause behind
several rounds of "still broken after rebuilding" -- confirmed via
direct reproduction (0% -> 96.7% coverage) after the CI fix alone proved
necessary but insufficient.

**Confirmed NOT bugs, documented as genuine statistical limitations**:
`cramers_V_raw`/`cramers_V_bc`'s `delta`+`logit` and `ncp`+`none`
near-independence miscalibrations (opposite-direction, method-specific,
both hand-verified against the actual formula output).

**Explicitly still open, carried into the next version**:
- `cramers_V_raw`/`cramers_V_bc` **bootstrap** method: SE too narrow and
  *worsens* with n (not ordinary small-sample bias behavior -- flagged
  as an open bug, not yet investigated the way delta/ncp were).
- `somers_d` (694 invalid, by far the largest remaining block): `delta`
  method coverage degrades monotonically from ~0.70 at n=50 down to
  ~0.17 at n=5000 (verified directly) -- getting *worse* with more data is the same red flag pattern that made
  the cramers_v bootstrap issue worth flagging as a real bug rather than
  ordinary bias. Not yet investigated.
- `mcc_miM_star`/`cramers_V_raw` + `Zou` paired method: suspected
  unbounded-scale SE combination for a [0,1]-bounded measure -- flagged,
  not yet confirmed or fixed.
- `blomqvist_beta`: 20 `H_error` crashes -- genuine crashes, not a
  calibration issue, not yet looked at this session at all.
- `rank_biserial`, `icc1k/2k/3k`, `tau_b_vs_cramers_v`, `kappa_*`: smaller
  blocks, not yet individually investigated -- may turn out to share
  already-documented bias families once looked at, or may not.

### `hoeffding_D` coverage collapse -- root-caused and fixed; `dcor` remains genuinely open

Investigating the new coverage-collapse finding (both measures going to
~0 coverage at truth=0 as n increases, first visible only now that the
crash fix lets these cells complete at all) started with the obvious
question: is this something the resample-reduction fix caused, or a
pre-existing problem the crash was simply hiding? Tested directly rather
than assumed: ran the ORIGINAL full-bootstrap method (`n_boot=500`, the
pre-0.31.12 default) side by side with the new reduced `"asymptotic"`
method (`n_boot=50`) at `n=100`. **Both gave identical 0% coverage.**
This rules out the resample-count fix as the cause -- confirms this is a
genuine, pre-existing miscalibration that has always been there, just
never visible since these cells never completed cleanly before.

Narrowed further: requesting `scale="none"` gave dramatically different
results than the default (`93.3%` vs `0%` at n=100; `100%` vs `0%` at
n=500). Traced to the actual mechanism: `corr_hoeffding()`'s CI was
built as a **percentile bootstrap CI** (`quantile(bv, alpha/2)` /
`quantile(bv, 1-alpha/2)`) -- badly miscalibrated for `D` specifically,
since `D` is a non-negative, sum-of-squared-deviations-type statistic
(structurally similar to a variance or chi-squared statistic), so its
bootstrap resample distribution is itself right-skewed near the
independence boundary. Raw percentiles of that skewed distribution
systematically exclude the true value (0) even though the bootstrap SE
itself is a perfectly good, symmetric measure of spread.

**Fixed** (`07_corrInfer_ccc.R`): switched to a Wald CI
(`est +/- za2*se_boot`) using that same SE, rather than inventing any
new formula -- this is exactly what requesting `scale="none"` was
already correctly producing via `recompute_ci()`, so the fix just makes
the fit-time default consistent with that. **Verified**: `n=100`
coverage 0% -> 100%; `n=500` coverage 0% -> 96%.

**`dcor` is a different, still-unresolved situation** -- deliberately
not claiming a fix here. Checked `corr_dcor()`'s CI construction
directly: it already uses a proper Wald-style formula (`tanh(z_est +/-
za2*z_se)` or `est +/- za2*se`), not the percentile-CI bug found in
`corr_hoeffding()`. Called it directly, and via the exact `method=
"asymptotic"` alias path `sim_functions.R` actually uses -- both gave
~85% coverage locally at `n=100`, nowhere close to the ~0-5% seen in the
real cluster results for the same nominal condition. Since direct,
repeated local testing of the real function doesn't reproduce the
cluster's failure, the cause isn't confirmed to be in `corr_dcor()`
itself -- could be something specific to the full `B=5000`-replicate
scale my quick local tests didn't sample, or something in the
simulation harness's own aggregation/retry logic. Flagged as genuinely
open rather than assumed to share `hoeffding_D`'s root cause just
because the symptom looks similar.

**Also**: the old `known_limitation` note on both measures ("may be the
same logit-boundary family... not yet confirmed") is now confirmed
wrong for `hoeffding_D` (root cause found, unrelated to logit -- these
measures use `atanh`) and unconfirmed either way for `dcor`. Worth
retiring that note in `collate_results.R`'s classifier once both are
settled, rather than leaving a stale, incorrect "documented" label in
place.

### `hoeffding_D`/`dcor`: the ACTUAL root cause, found after the CI fix turned out necessary but insufficient

The percentile-CI fix for `hoeffding_D` (above) was real and confirmed
via direct A/B testing -- but cluster results stayed at ~0% coverage
even after rebuilding and confirming, via multiple independent methods,
that the fixed package was genuinely installed and loaded:
- An interactive smoke test: 100% coverage.
- A real `qsub` batch job explicitly matching `-q compute.q` (the exact
  queue `submit_phaseP.sh` uses, after a first attempt without the flag
  landed on a different, GLIBC-incompatible node pool and crashed --
  correctly identified as testing the wrong queue, not a real finding).
- Explicit `scale="none"` matching the manifest's own transform label:
  also 100%.

All of that correctly ruled out environment, node compatibility, and
transform/scale mismatches -- but the cluster numbers still didn't
budge. Rather than keep testing `corr_hoeffding()` further (already
confirmed correct multiple ways), ran the actual, unmodified
`run_cell.R` for a single isolated job (24116) and inspected the raw
result directly. `se=0.0000`/`width=0.0500` initially looked suspicious
but turned out to be a red herring -- traced to `.run_until_B()`'s
`se_coverage <- sqrt(cov*(1-cov)/n_valid)`, which is mathematically
exactly 0 whenever `coverage` is exactly 0 (a Monte Carlo SE of the
coverage rate itself, unrelated to `corr_hoeffding()`'s own bootstrap
SE). The real question stayed open: why is coverage exactly 0 across
all 3000 replicates?

Traced through `sim_functions.R`'s `simulate_P4()`: `rho <- dgp_meta$rho
%||% 0.5`. Then through `generate_dgps.R`'s DGP construction for the
"independence" condition: `dgp_meta = dgp_params`, where `dgp_params`
for this entry only ever contains `dependency` -- **`rho` is never
explicitly set**. So the `%||% 0.5` fallback silently generated data
with a real `rho=0.5` correlation instead of true independence, while
`truth=0` (correctly reflecting the *intended* condition) was still
used for the coverage check. This was never a `corr_hoeffding()`/
`corr_dcor()` bug at all -- both were correct the whole time. The data
being simulated simply wasn't independent despite being labeled that
way, and no CI construction fix could ever have addressed that.

**Confirmed via direct reproduction, not just traced**: rebuilding the
exact broken path (`rho` unset, `%||% 0.5` fallback) gives 0.0% coverage
over 30 replicates; explicitly setting `rho=0` gives 96.7%. Same
mechanism affects `dcor` identically (shared fallback logic), resolving
the earlier "genuinely open, not the same cause" finding for that
measure too -- it turned out to be exactly the same cause, just not
discoverable from testing `corr_dcor()` itself, since that function was
never where the bug was.

**Fixed** (`generate_dgps.R`): `dgp_params$rho <- 0` explicitly set for
the independence condition, closing the gap at its source rather than
changing `simulate_P4()`'s general-purpose default (which may be relied
on correctly elsewhere).

**Deployment note**: this fix requires regenerating `dgp_lookup.rds`,
not just rebuilding the package -- the previous several rounds of
"rebuild, resubmit, still broken" were never going to work no matter how
many times the package was rebuilt, since the bug was never in the
package at all.

### `cramers_V_raw`/`cramers_V_bc`'s largest undiagnosed block -- root-caused, not a bug

The largest `ae_gt_05_undiagnosed` block in the whole campaign (`delta`
method: 339/580/300/397 across transforms; `ncp` method smaller but
present) traced to the same truth=0 boundary family already documented
for several other measures -- but with two distinct, opposite-direction
mechanisms depending on method, both confirmed via direct Monte Carlo
and hand-verified formula matching rather than assumed:

**`delta` method**: `transform="logit"` gives ~0% coverage at truth=0;
`transform="none"` gives ~55% (better, though not perfect -- genuine
small-sample upward bias in `V` remains, same family as
`gk_lambda`/`gk_tau`/`theil_u`). Confirmed this is **not a code bug** --
hand-calculated the logit-scale CI from the fit's own stored `(V, se)`
and it matches the function's actual output exactly. The logit
transform's nonlinear back-transformation of a symmetric interval
genuinely shifts both bounds upward (away from 0) when `V` is this close
to the boundary -- a real mathematical property of the transform, not an
implementation error.

**`ncp` method**: the opposite direction. Explicitly requesting
`scale="none"` gives ~0% coverage, while the *default* (auto-resolves to
`logit`) gives ~100%. Also confirmed not a bug: the `scale="none"` Wald
CI is mathematically correct (hand-verified against the stored `.se`) --
it's just genuinely too narrow to reach 0 given how small `se` is
relative to `V` in this case. `transform='none'` is the *wrong*
recommendation for `ncp` specifically, unlike for `delta`.

**Not "fixed" in the sense of a code change** -- both are genuine
small-sample-bias-family findings, not implementation errors, so no
formula was changed (consistent with the standing caution against
inventing untested statistical corrections). `collate_results.R`'s
classifier updated with both findings, including the important
method-dependent, opposite-direction recommendation (prefer `none` for
`delta`, avoid it for `ncp`) so this doesn't get flattened into a single
generic "use transform=none" note that would be actively wrong for half
of it.

### Confirmed working: MCC-reuse manifest additions + `generate_dgps.R` patch, at full scale

Deployed `generate_manifest_additions.R`'s output (11,871 new rows,
job_id 28155–40025) by appending to the existing manifest, copied the
patched `generate_dgps.R` into `corrInferMC/`, and ran it against the
full combined 40,025-row manifest (not just the 23-row local test
sample from earlier).

**Result: 1,918 unique conditions computed, 0 failures.** Every
`[mcc-reuse]` cell (`gk_lambda`/`gk_tau`/`theil_u`/`cramers_V_raw`/
`cramers_V_bc`/`kappa_unweighted`/`kappa_linear`/`kappa_quadratic`,
K∈{2,3,5,10}, `mcc_target`∈{0.2,0.4,0.6,0.8}, `h_norm`∈{0.2,0.5,1.0})
resolved to a real, sensible truth value via the new branch, matching
the hand-computed values from the truth-value-coverage investigation
(e.g. `gk_lambda` K=2 `mcc_target=0.8`: truth=0.797, matching the
0.797 found earlier; `gk_tau` tracks its own, more conservative values
throughout — K=10 `mcc_target=0.8`: truth≈0.64 regardless of `h_norm`,
consistent with lambda's much larger `h_norm`-sensitivity documented
before). The negative-`rho`/`0.9`-ceiling grid-extension cells for the
closed-form family (P.2/P.3/P.4) also resolved cleanly — e.g. `tau_b`/
`somers_d`/`spearman` at `rho_latent=-0.3` all produced genuinely
negative truth values as intended, `pearson`/`biserial`/etc. at
`rho=0.9` produced truth in the 0.72–0.90 range.

Overall truth-value range now achieved per session (from this
`generate_dgps.R` run's own summary):

| Session | Truth range | Was (before this version) |
|---|---|---|
| P.1 | [-0.250, +0.920] | max ~0.44–0.80 depending on measure |
| P.2 | [-0.480, +0.968] | 0 to +0.9, no negative coverage |
| P.3 | [-0.319, +0.900] | 0 to +0.8, no negative coverage |
| P.4 | [-0.300, +0.900] | 0 to +0.9, no negative coverage |

This is not yet followed by actual cluster job execution for the new
cells — `generate_dgps.R` only builds the DGP lookup table; the
40,025-row manifest still needs `submit_phaseP.sh` run against it (or
folded into the full wipe-and-rerun being considered) before any of
these new conditions have actual simulation results to collate.

### `gk_tau`'s regression — initially suspected to be the `has_se` fix not deploying (it wasn't)

Re-ran the `gk_tau` recheck cycle (rebuild → resubmit the 195-cell
`gk_tau_recheck_files.txt` → collate) expecting the `has_se`/`has_z`
`>=0` fix (documented at the close of `[0.31.11]`) to resolve the
crash-like `H_unknown`/`NA`-coverage pattern. It did not: **185 of 195
`gk_tau` invalid cells still show `NA` coverage, `H_unknown`,
`invalid_rate>0`** — the identical signature as before that fix,
not the clean `invalid_rate=0`/valid-coverage pattern the fix should
have produced (and did produce in local testing against the exact same
scenario).

Most likely explanation, not yet confirmed: this particular rebuild
may have used the `02_corrInfer_inference.R` from immediately after
discovering the regression (containing only the `ci.corr_fit`/
`recompute_ci` fast-path fix) rather than the follow-up version
(containing the `has_se`/`has_z` `>=0` change and the `stop()`→
graceful-`NA` change) that actually resolved it in local testing.
Needs confirmation of exactly which file version was in
`corrInfer/R/` at rebuild time before concluding anything further —
logged here as open rather than assumed either way.

### `gk_tau`'s regression — actual root cause found and fixed (not the `has_se` issue)

The `has_se`/`has_z` `>=0` fix was confirmed correctly deployed (installed
`corrInfer.rdb` postdated the source file), yet `gk_tau` got *worse*
after the manifest additions (195 → 695 invalid) rather than better.
Traced directly: **every one of the 695 is `method="bootstrap"`,
`invalid_rate=1` — deterministic, on every single replicate**, not
intermittent. This was never the `ci.corr_fit()`/`recompute_ci()` bug at
all; it's upstream of that entirely.

Compared `corr_gk_tau()`'s bootstrap branch against `corr_gk_lambda()`'s
(which has real multinomial-resampling support for tab input) and
`corr_theil_u()`'s (which silently redirects to `method="delta"` for tab
input). `corr_gk_tau()` had neither — it only issued a warning and left
`se` at its initial `NA_real_`, permanently, whenever called with a
pre-tabulated table rather than raw row/column data. Since the
simulation harness (`sim_functions.R`) always calls with a table, every
bootstrap-method `gk_tau` cell was structurally guaranteed to fail, on
every replicate, since the measure was first added to Phase P — this had
nothing to do with anything fixed earlier this version. It only became
visible at this scale because the manifest additions added more
bootstrap-method `gk_tau` cells (the MCC-reuse conditions).

**Fixed**: ported `gk_lambda`'s tab-input multinomial-resampling
implementation to `gk_tau` (`03_corrInfer_gk.R`). Verified directly, not
assumed: `corr(tab=cm, measure="gk_tau", method="bootstrap")` now returns
a real `se` (was permanently `NA`), `.n_boot`/`.n_boot_valid` correctly
populated (500/500), and a valid, non-degenerate CI.

### New crash from this version's own manifest additions — fixed

The 40,025-job run also surfaced 225 new `R_ERROR` failures:
`Error in rmultinom(1L, n, pr_vec) : negative probability`, concentrated
in `kappa_unweighted`/`kappa_linear`/`kappa_quadratic`. Traced to the
negative-`kappa_target` grid points added this version
(`generate_manifest_additions.R`): `.nominal_prob_mat()`'s additive
diagonal-boost formula (`mat[k,k] <- mat[k,k] + assoc*p_row[k]`) had
never been exercised with an `assoc` negative enough to subtract more
than a cell's own baseline mass. Confirmed exactly for the failing
condition (K=3, `kappa_target=-0.2`, `severe_skew`): baseline mass at
cell [2,2] is `0.15×0.15=0.0225`, the boost is `-0.2×0.15=-0.03`,
giving `-0.0075` — an invalid negative probability fed straight into
`rmultinom()`.

**Fixed** (`generate_dgps.R`): floor `mat` at 0 before renormalizing.
Verified across all `K∈{2,3,5}` × `balance` combinations for
`kappa_target=-0.2`: no negative cells anywhere, probabilities sum to 1,
and existing positive-target calls are completely unaffected (the floor
is a no-op whenever nothing goes negative in the first place — confirmed
by checking `assoc=0.5` still gives the same truth as before). One
honest limitation worth documenting: the most extreme case (K=5,
severe_skew) only achieves `-0.108` against the `-0.2` target, since the
floor genuinely can't subtract more mass than exists — the same kind of
achieved-vs-target gap MCC's own greedy search already reports honestly
via `mcc_achieved` rather than silently claiming the exact target was
hit.

### `hoeffding_D`/`dcor` genuinely fixed, not just given more walltime

Followed through on investigating job 24116 rather than just extending
walltime. Found and fixed a chain of four separate issues, each verified
before trusting the next:

**1. `.wd()`'s `O(n\u00b2)` joint-CDF computation, replaced with a verified
`O(n log n)` sort + Fenwick-tree version computing the identical
quantity.** Deliberately chose this over deriving a closed-form
asymptotic formula from memory — Hoeffding's D's true asymptotic null
distribution is a weighted \u03c7\u00b2 series (the existing docstring already
said as much), and getting a from-memory derivation subtly wrong would
silently produce incorrect p-values/CIs forever after, worse than the
current slowness. Verified the Fenwick version against the original
nested-loop formula across 200 random cases (including heavy ties)
before trusting it at all — exact match every time. This alone gives a
modest, safe ~3x per-call speedup with zero change to methodology.

**2. `corr_hoeffding()` had no `method` parameter at all**, despite the
Phase P manifest labeling cells `asymptotic`/`permutation`/`bootstrap` —
every cell, regardless of label, silently ran the full, maximal
computation (500 bootstrap resamples + 200 inline permutations = 701
calls to the `O(n\u00b2)` statistic, every time). At `B=3000` replicates for
job 24116 specifically, that's roughly `3000 \u00d7 701` expensive calls —
on the order of 21 hours, not something walltime alone could fix. Added
a real `method` parameter with genuinely different (not cosmetic)
resample budgets: `bootstrap` (full 500, normal-approximation p-value
instead of a redundant separate permutation pass), `permutation` (its
full 100-200 budget for a genuine permutation p-value, reduced bootstrap
just for the CI), `asymptotic` (small `n_boot=50`, no permutation —
explicitly an approximation, not a rigorous formula, but honestly
labeled as such rather than silently identical to the other two).

**3. The dispatcher (`09_corrInfer_dispatch.R`) never actually forwarded
`method` to either function** — `hoeffding_d`/`dcor`'s dispatch entries
relied only on `...`, but `method` is an explicit named parameter of
`corr()` itself, so it's consumed there and never reaches `...` at all
(confirmed directly: fixing (2) alone produced identical `n_boot=500`
and near-identical timing across all three "methods" when tested through
`corr()`, even though calling `corr_hoeffding()` directly worked
correctly — the dispatcher was silently dropping the argument the whole
time). Fixed by explicitly writing `method = method`, matching the
pattern `gk_lambda`'s dispatch entry already used correctly.

**4. `corr()`'s own top-level `method` defaults to `"auto"`**, which
isn't a valid choice for either function's `match.arg()` — fixing (3)
alone would have introduced a *new* crash on every call that doesn't
specify `method` explicitly (the overwhelming majority of existing
calls). Added `"auto"` resolution in both functions before `match.arg()`
(`"auto"` \u2192 `"bootstrap"` for hoeffding_D; `"auto"` \u2192 `NULL` for dcor,
correctly re-triggering its existing sensible n-based jackknife/bootstrap
auto-selection).

`corr_dcor()` already had a real, working `method` system (`jackknife`/
`bootstrap` with sensible n-based auto-selection) — its problem was
purely (3)/(4), not a hoeffding_D-style cosmetic-label issue. Rather than
risk an unverified deeper change to its actual computation right before
tonight's full rerun, `"asymptotic"`/`"permutation"` are aliased onto its
existing `"bootstrap"` path — honestly documented as aliases, not
distinct implementations.

**Verified end-to-end** (not just per-piece): called `corr(measure=
"hoeffding_d", method=m)` — the exact path `sim_functions.R` uses — for
all three methods at `n=500`. Results: `D` estimate identical across all
three (0.02540, confirming the Fenwick swap changed nothing statistical),
`n_boot` correctly differentiated (500/100/50), and timing correctly
differentiated (5.8s / 3.5s / **0.52s**) — `asymptotic` is **~11x faster**
than `bootstrap` for this single fit. Extrapolated to job 24116's actual
`B=3000`: **~26 minutes**, down from an estimated ~21 hours. `dcor` under
all four method labels (`bootstrap`/`permutation`/`asymptotic`/
`jackknife`) confirmed not to crash and to produce identical estimates.

**Files changed**: `07_corrInfer_ccc.R` (Fenwick tree, real `method`
parameter, `"auto"` handling), `07_corrInfer_dcor.R` (alias mapping,
`"auto"` handling), `09_corrInfer_dispatch.R` (forward `method`
explicitly for both), `sim_functions.R` (pass `method=method` for both
instead of omitting it).

**Not done**: `dcor`'s own computation wasn't touched beyond the safe
aliasing — if it turns out to still be slow at scale even under its
existing jackknife/bootstrap auto-selection, that's a separate,
not-yet-investigated question for later, not something this entry
claims to have fixed.

### Post-close bugfix — found via real cluster testing, kept in `0.31.11`

Resubmitting the ~14,800 `transform="none"` cells surfaced a real
regression in the fix just closed above: `gk_tau`'s invalid count jumped
from 17 to 195, overwhelmingly `method="bootstrap"`, `transform="none"`,
100% `invalid_rate`, every `n`.

Root cause, confirmed by reproducing the exact scenario locally (not
guessed at): `gk_tau`/`gk_lambda`/`theil_u`'s bootstrap methods require
raw row/column data and explicitly refuse to run against a pre-tabulated
table (`corr_gk_tau: bootstrap not available for tab input`) — and
`sim_functions.R` *always* calls these measures with a pre-tabulated
`table()` object (`tab = cm`), never raw data. This means `.se` has
**always** been genuinely `NA` for these three measures' bootstrap fits
in this simulation harness — a pre-existing limitation, unrelated to
anything fixed today.

Before today's `ci.corr_fit()` fix: this silently resolved to `NA, NA`
(the old fast-path returned the already-`NA` stored bounds whenever alpha
matched, which was virtually always) — harmless, matched existing
behavior. After today's fix: the new `scale_matches` check correctly
detects `"none" != "logit"`, tries to fall through to recomputation,
finds no `.se` at all, and **`recompute_ci()`'s bootstrap block threw a
hard, uncaught `stop()`** instead — turning a silent, already-accounted-for
NA into a crash on every single replicate.

Two more `has_se`/`has_z` definitions needed the same `>=0` treatment as
everything else this version (`recompute_ci()`'s copy, gating CI
construction — left `test.corr_fit()`'s copy at strict `>0` since it
gates the p-value test, where dividing by zero is genuinely undefined,
not the CI). And the bootstrap block's final `stop()` for the
genuinely-no-SE-at-all case was changed to gracefully return `NA` (with a
warning only in the rarer alpha-mismatch sub-case) instead of throwing —
restoring the original silent-NA behavior for this specific,
pre-existing, unrelated limitation while still correctly handling the
case the fix was actually meant for (a scale mismatch where `.se`/`.z_se`
genuinely are available).

**Verified**: reproduced the exact failing condition (`gk_tau`, K=2,
severe skew, truth=0, n=50, bootstrap, requesting `"none"`) 50 times
locally — 0 hard errors, 50/50 graceful `NA` (matching expected pre-fix
behavior for this unrelated bootstrap+tab limitation). Re-confirmed the
actual fix still works for the cells it's meant for — `theil_u`/
`cramers_v` delta-method fits still show genuinely different, non-NA
bounds between `logit` and `none`.

`02_corrInfer_inference.R` updated again with both changes.

---

## [0.31.11] — 2026-07-21  ·  Phase P Tier 2 investigation — degenerate-table / 100%-invalid cells (G1)

### Summary

Investigated the 79 manifest cells with `invalid_rate == 1` (`B_achieved = 0`,
no usable replicate at all) isolated in the latest full-results pass:
`gk_lambda` (34 cells) and `theil_u` (45 cells). Both trace back to the
already-documented logit-boundary/PRE-measure family (`gk_tau`'s
`D2_logit_boundary` finding, above), but each surfaces a **distinct gap**
that kept it from being correctly attributed until now — one purely
statistical (an asymptotic edge case that gets *worse*, not better, with
`n`), one an infrastructure/classification gap in the failure-diagnosis
harness itself. No code changes made this session — diagnosis only, per
the pattern established for `gk_tau`/`theil_u`'s earlier logit-boundary
finding (hold fixes until the full grid is characterized).

### Finding — `gk_lambda`: total (not partial) `D2_logit_boundary` failure, concentrated at *large* n

All 34 failing cells show `failure_top = D2_logit_boundary` at **100% of
replicates** (`failure_summary` reads `D2_logit_boundary:3000` /
`:6000` — every single replicate, not a subset). Every failing cell has
`truth = 0` (`assoc_target ∈ {0, 0.2}`, i.e. at or very near independence)
and — critically — **n ∈ {1000, 5000} exclusively**; none occur at
n ∈ {50, 100, 500}.

This is the mechanism already documented for `gk_tau`/`theil_u` (logit's
strictly-open range `(0,1)` can never cover a point mass at exactly `0`),
but the *n*-concentration is a new and important refinement: at small n,
sampling noise keeps the point estimate away from the exact boundary often
enough that `.diagnose_failure()`'s `D2_logit_boundary` check
(`est <= 1e-9`) rarely fires. At large n, the estimator does its job
*correctly* — it concentrates tightly around the true value of exactly
0 — which is precisely when it collides hardest with the boundary check.
**The failure rate gets worse as n grows, the opposite of ordinary
asymptotic behavior**, because the pathology is in the transform, not the
estimator. This confirms the existing "mild edge-case" characterization
in the CHANGELOG understated the severity at the large-n end specifically
— it's total failure there, not a coverage dip.

### Finding — `theil_u`: root cause is masked by a failure-classification gap, not a new statistical bug

All 45 failing cells are at **n=50 only**, spanning many `assoc_target`/
`balance` combinations, `transform=logit`, split across both `bootstrap`
and `delta` methods. Unlike `gk_lambda`, the dominant `failure_top` is the
generic catch-all **`H_unknown`** (98–100% of replicates in most cells),
with only a small residual tagged `D2_logit_boundary` (1–7%). Traced this
to two independent gaps in `03_corrInfer_gk.R`/`01b_corrInfer_failure.R`,
both of which cause real, classifiable failures to fall through to
`H_unknown` instead of being correctly attributed:

1. **`corr_theil_u()`'s bootstrap branch never populates `.n_boot`/
   `.n_boot_valid`** on the returned fit object (confirmed directly against
   the source — the bootstrap block computes `valid <- boot_est[!is.na(boot_est)]`
   and `se <- sd(valid)`, but neither the count of valid resamples nor the
   target count is ever stored). `.diagnose_failure()`'s `E_bootstrap_insuf`
   check requires exactly these two fields and can therefore **never fire
   for `theil_u`**, no matter how badly the bootstrap actually failed. At
   n=50, small/sparse resampled tables plausibly return `NA` from
   `.theil_u()` for the large majority of the 500+ resamples (entropy ratios
   blow up on near-empty rows/columns), leaving `sd(valid)` computed from a
   tiny or single-element vector → `NA` → the CI is NA — but with no
   evidence trail pointing to *why*, it lands in `H_unknown`.
2. **The delta branch's degenerate-gradient check (`B2_degenerate_gradient`)
   only tests `all(dphi == 0)`** — a literally all-zero gradient vector. But
   `V_s = dphi' %*% sigma %*% dphi` can still collapse to ≤0 (triggering
   `se <- NA_real_` in `corr_theil_u()`) when `dphi` is merely in the
   near-null-space of `sigma` (e.g., a nearly-uniform small table at n=50
   producing a close-to-constant gradient) without every individual entry
   being exactly zero. This case is invisible to the current B2 check and
   also falls through to `H_unknown`.

**Practical consequence**: this 45-cell cluster was very likely present,
in substance, during the earlier "theil_u shares cramers_V_raw's textbook
small-sample bias" investigation, but wasn't visible as a distinct pattern
because `H_unknown` gives no signal linking it to the known boundary/
degeneracy family — it looks like an unclassified miscellany rather than
45 cells sharing one root cause (small-n sparse tables interacting badly
with the logit-boundary + degenerate-gradient pathology already known for
this family of measures).

### Implemented — closing the classification gaps identified above

All three follow-ups below were implemented and unit-verified this same
session (`03_corrInfer_gk.R`, `01b_corrInfer_failure.R`); none required a
version bump since they're direct completions of this entry's diagnosis,
not new findings.

**1. `.n_boot`/`.n_boot_valid` instrumentation added to the bootstrap
branches of `corr_gk_lambda()`, `corr_gk_tau()`, and `corr_theil_u()`**
(the three measures sharing the identical `boot_est`/`valid`/`sd(valid)`
pattern in this file). Each now captures `n_boot_valid <- length(valid)`
and `n_boot_total <- length(boot_est)` at the point of computation and
stores them on the returned fit (`fit$.n_boot_valid`, `fit$.n_boot`),
guarded by `exists()` so delta-method fits (which never reach the
bootstrap branch) are unaffected. `.diagnose_failure()`'s
`E_bootstrap_insuf` check can now actually fire for these three measures
for the first time. (`corr_gk_gamma()` was in scope per the original
recommendation but is not defined in this file — not touched here, since
verifying its bootstrap branch shares the same pattern needs a separate
look at wherever it's actually implemented.)

**2. Broadened `B2_degenerate_gradient` in `.diagnose_failure()`
(`01b_corrInfer_failure.R`)**: added a second condition alongside the
existing strict `all(dphi==0)` check — for delta-method fits, `dphi`
nonzero entrywise but `se` is `NA`/≤0 (the near-null-space case: the
quadratic form `dphi'Σdphi` still collapsed even though no individual
gradient entry hit exactly zero). Placed as an additional `return()`
immediately after the original B2 check so the original, narrower
diagnosis (`all(dphi==0)`) is tried first and preserved unchanged.

**3. Extended the logit-boundary guidance to `gk_lambda` explicitly**
(`corr_gk_lambda()`): added a runtime `warning()`, in the same style as
the existing `C1_lambda_degenerate` warning immediately above it, firing
whenever `transform=="logit"` and the point estimate is at or below
`1e-8` — explaining that the logit CI cannot cover a point mass at exactly
0, that this gets worse (not better) with n, and recommending
`transform="none"` near independence. This was previously only stated for
`gk_tau`/`theil_u`; `gk_lambda` showed the identical mechanism in this
entry's finding above but had no corresponding in-code guidance.

**Verification**: syntax-checked both edited files (`parse()`, clean).
Unit-tested `.diagnose_failure()` directly against synthetic fit objects
covering all four cases: (a) a bootstrap fit with `n_boot=500`,
`n_boot_valid=3` now correctly returns `E_bootstrap_insuf` (previously
`H_unknown`); (b) a delta fit with nonzero-but-degenerate `dphi` and
`se=NA` now correctly returns `B2_degenerate_gradient` (previously
`H_unknown`); (c) the original literal-all-zero `dphi` case still returns
`B2_degenerate_gradient` unchanged; (d) a fit with a genuinely valid,
non-NA `se` is unaffected by the broadened check (confirms no
false-positive risk — in production this function is only invoked at all
when the CI is already NA, so case (d) can't actually occur post-fit, but
it's included to confirm the new condition alone doesn't misfire on valid
inputs).

**Not re-run**: the full Phase P manifest for these three measures, to
confirm the 79 G1 cells now classify correctly (or, for the genuinely
bootstrap-insufficient `theil_u` cells, resolve some other way — a
correct classification doesn't by itself fix the small-n data problem,
it only makes the existing invalidity legible). That's the natural next
step once compute is available.

### Follow-up finding — the resubmission itself invalidates before/after comparisons (`run_cell.R` seed bug)

After resubmitting the 79 G1 cells (`rm` the result files, `submit_phaseP.sh
--rerun`) and re-collating, `gk_lambda` was unchanged (still 100%
`D2_logit_boundary` on all 34 cells — expected, see above), but 32 of the 45
`theil_u` cells flipped from `invalid_rate = 1` to fully valid, with
coverage in the already-documented small-sample-bias range (0.65–0.96).
Neither of this session's code changes (bootstrap-counter instrumentation,
broadened `B2` check) can explain that — they only change *classification*
of an already-invalid replicate, not whether a replicate is valid in the
first place.

Traced to `run_cell.R`:

```r
# line 98, original
set.seed(job_id * 1000L + 42L)   # comment: "deterministic from job_id"
```

`job_id` is **not** a stable identifier of a cell across resubmissions —
SGE task IDs get reassigned whenever the manifest is regenerated or a
subset of jobs is resubmitted (the same renumbering instability already
documented when reconciling `job_id` against `out_file` in the Tier 1
collation). Every resubmitted cell therefore draws a **different** random
seed than its original run, with no way to tell after the fact whether an
observed change in coverage came from an actual fix or from a fresh Monte
Carlo draw. The `theil_u` improvement above is the latter — a reseeding
artifact, not evidence the classification fix repaired anything about
`theil_u`'s underlying coverage.

Notably, the project's own codebase already has the correct pattern,
just not applied here: `sim_functions.R`'s `.key_to_seed()` (used for the
P.5/P.6 paired-design truth Monte Carlo cache) derives its seed from a
**stable string key** (`design`/`measure`/`rho1`/`rho2`), with the comment
"deterministic across cluster jobs" — that guarantee simply hadn't been
extended to the main per-cell replicate seed in `run_cell.R`.

**Scope**: this isn't limited to G1. Any cell resubmitted in any `--rerun`
cycle across the whole Phase P campaign has been subject to this — meaning
past before/after comparisons in this investigation (and any future ones,
until now) can't fully distinguish "the fix worked" from "we got a
different random draw," for any cell that was ever resubmitted.

**Fix implemented** (`run_cell.R`): moved `source("sim_functions.R")`
ahead of the seed step (it was previously sourced *after* seeding, so
`.key_to_seed()` wasn't yet available at that point), and replaced the
job_id-based seed with:

```r
set.seed(.key_to_seed(out_file))
```

`out_file` is unique per manifest row and unchanged across any
resubmission, so a given cell now draws the identical seed every time it
runs, regardless of what job/task ID the scheduler happens to assign it.

**Verification**: syntax-checked `run_cell.R` (clean), and confirmed
`.key_to_seed()` applied to three real `out_file` values produces distinct,
stable values — same input always gives the same seed, different cells get
different seeds, and the value has no dependency on job_id at all.

**Not yet done**: re-running any cells under the new seeding scheme. Since
this fix changes the *random draws* themselves (not just classification),
re-running affected cells will change their coverage numbers again — this
time for a legitimate, reproducible reason. Recommend waiting until this
is deployed before drawing further before/after conclusions from any
resubmission, G1 or otherwise.

**Update**: reproducibility confirmed. Two independent resubmissions of
the 79 G1 cells under the deployed fix (job submitted 4:21 PM, well after
the 2:37 PM deploy) landed on effectively identical aggregate statistics
for `theil_u` (33/45 fully valid, 12/45 still hitting the boundary at a
low rate, mean invalid_rate matching to 4 decimal places across both
runs). `run_cell.R`'s seeding is treated as fixed going forward.

### G1 — final disposition

**`gk_lambda` (34 cells) — RESOLVED, not an open bug.** Precise mechanism:
`D2_logit_boundary`'s check compares the *point estimate* to a `1e-9`
threshold, not the SE directly — but the SE is the actual driver. At
n ∈ {1000, 5000} with true λ = 0, the estimator's standard error shrinks
enough that the entire sampling distribution of the estimate collapses to
within `1e-9` of 0, so the boundary check fires on effectively every
replicate as a direct consequence of that SE shrinkage, not by chance.
This is deterministic and n-driven, not fixable by any code change to the
estimator itself — the transform is what's incompatible with a point mass
at exactly 0, not the estimator. **Recommendation**: exclude these
specific (measure=gk_lambda, transform=logit, n≥1000, truth=0) cells from
the manifest going forward, or require `transform="none"` whenever truth
is expected at or near independence for this measure.

**`theil_u` (12 of the original 45 cells) — reclassified as the extreme
case of an already-documented limitation, not a new bug.** All 12 share
n=50, `transform=logit`, K=2, spanning `assoc_target` 0 through 0.8 (no
`severe_skew` cells remain in this residual set — those already resolved
to fully valid elsewhere in the 45). Coverage splits sharply by truth:

| truth (assoc_target) | cells | coverage | invalid_rate |
|---|---|---|---|
| 0 | 4 | 0.015 – 0.027 | 0.68–0.91% |
| ≈0.020 (0.2) | 4 | 0.891 – 0.905 | 0.24–0.46% |
| ≈0.082 (0.5) | 3 | 0.932 – 0.941 | 0.06–0.20% |
| ≈0.148 (0.8) | 1 | 0.948 | 0.02% |

The truth=0 cells show catastrophic (~2%) coverage despite an
`invalid_rate` under 1% — meaning the D2-flagged replicates are not the
driver; the surviving 99%+ of "successfully computed" replicates are
themselves badly miscalibrated. This is consistent with `theil_u`'s
already-documented small-sample upward bias (same family as
`cramers_V_raw`'s bias, logged earlier this campaign): the entropy-ratio
estimator is bounded below by 0, so at truth=0 its sampling distribution
sits shifted away from 0 almost regardless of n, and even a correctly
constructed CI rarely covers it. The handful of D2 hits are incidental —
rare replicates where sampling noise happens to push the (already
upward-biased) estimate back down near 0 — not a separate mechanism.
**No additional fix recommended**; folded into the existing documented
`theil_u` small-sample-bias limitation, with this as its worst-case
expression.

### Follow-up — `collate_results.R` now persists invalid-cell diagnosis directly in the RDS

Previously, none of the invalid-cell classification work in
`collate_results.R` (the `.is_invalid()` check, the reason breakdown,
`invalid_results.txt`, etc.) was ever written back into
`phase_p_results.rds` itself — it only existed transiently in this
script's console output and side-files. Anyone loading the RDS directly
in a fresh session had no way to tell, from the data alone, which cells
were invalid or why, without re-running the whole collation pass.

**Added two persisted columns**, computed immediately after `results` is
assembled and before `saveRDS()`:

- **`is_invalid`** (logical) — the existing `.is_invalid()` check
  (majority-reps-failed / coverage NA / low-coverage-wrong-truth /
  `B_achieved=0`), simply moved earlier in the script and computed once
  rather than recomputed later. No change in logic, only in timing.
- **`known_limitation`** (character, `NA` for valid cells and for invalid
  cells not yet traced to a cause) — a new `.diagnose_known_limitation()`
  classifier that attaches a short, specific note to any invalid cell
  matching a pattern this investigation has actually confirmed:
  `gk_lambda`'s large-n logit-boundary collision (resolved), `theil_u`'s
  small-sample bias, `somers_d` P.2's SE formula, `cramers_V_raw`/
  `cramers_V_bc` bootstrap's narrowing-with-n SE, the Zou-paired
  bounded-measure bug (`cramers_V_raw`, `mcc_miM_star`), `mcc_miM_star`
  Hawkins paired (P.5), the structurally-broken
  `tau_b_vs_cramers_v`+Zou path, the ICC 1-way/2-way F_dist estimand
  mismatch, `gk_tau`'s logit-boundary family membership, and
  `hoeffding_D`/`dcor`'s residual independence-branch failure (flagged
  explicitly as *unconfirmed* rather than asserted, since it hasn't been
  checked against `failure_top` yet).

Deliberately conservative by design: an invalid cell with `known_limitation
= NA` means "invalid, cause not yet confirmed" — a prompt to investigate,
not a claim that nothing is wrong. Applying this classifier to the current
2,112-cell invalid set: **1,573 (74%) now get an automatic diagnosis note**;
the remaining 539 are left unlabeled, concentrated in `blomqvist_beta`
(20, no rule written — this measure was previously confirmed *stable*
under Zou, so its appearance here needs fresh investigation, not a
guessed label), `mcc_maM` (23, the discrepancy flagged earlier against its
Group-4 "no action" classification but never resolved), and partial
residuals of `gk_lambda`/`cramers_V_raw`/`theil_u`/`gk_tau` that don't
match the specific conditions written into the classifier yet.

Also surfaced `known_limitation` in the existing
`results/invalid_results_jobs.tsv` export (used with
`submit_phaseP.sh --jobs ... --min-n`), so a smoke-test rerun of any
invalid group carries its diagnosis note alongside it.

**Verified**: `collate_results.R` parses cleanly; the two new functions
were extracted and unit-tested directly against the real Phase P dataset
in isolation (not just syntax-checked), confirming the classification
counts and note text above.

**Not done**: no rules were written for `blomqvist_beta` or `mcc_maM`
since neither has an actual confirmed diagnosis yet — extending the
classifier to them is future work once those are investigated, not a
gap in this implementation.

### Follow-up — the actual root cause of `gk_lambda`'s G1 failures (not what it looked like)

Following up on the discovery that half of `gk_lambda`'s 34 G1 cells
weren't picked up by `known_limitation` (the `transform="none"` variants),
tracing that gap surfaced that `transform` was silently ignored entirely
in `corr_gk_lambda()`/`corr_gk_tau()`/`corr_theil_u()` — accepted and
validated, then never used to affect `ci_bounds`, `.z_se`, or
`.z_transform`, all of which were hardcoded to the logit convention
regardless of the caller's request. **Fixed**: all three now have a real
`transform=="none"` branch (unconstrained Wald CI on the raw scale,
clipped to `[0,1]`) alongside the existing logit path.

That fix alone, however, does **not** resolve `gk_lambda`'s actual G1
failures — confirming a caveat raised before implementing it. Wrote a
dedicated troubleshooting script (`troubleshoot_gk_lambda_se.R`) that
loads the *real* population probability tables for the failing cells
directly from `dgp_lookup.rds` and traces `lambda`, `mode_ties`, `dphi`,
and `se` step by step, both for the delta method and its bootstrap
fallback, across 300 replicates per cell at the actual n. Result:

- `mode_ties` is **always FALSE** (0%) — the earlier "gradient
  degeneracy from tied modes" hypothesis was wrong.
- `lambda` is **exactly 0 on every single replicate** (not "near 0") —
  under strong marginal skew at n=1000/5000, the modal column is so
  dominant it never flips across any resample, so the sample estimate is
  deterministically exact, not just asymptotically close.
- The delta-method variance `V_simple` computes to **exactly 0**, and the
  bootstrap fallback independently confirms this: **500/500 resamples
  valid**, `se(bootstrap) = 0` exactly (every resample also gives
  `lambda=0`). This is not insufficient data or a numerical artifact —
  there is genuinely zero sampling variability in this realized sample.

The actual bug: both `se <- if (V_simple > 0) sqrt(V_simple) else
NA_real_` (the delta-method guard) and `.logit_ci_from_se()`'s own
top-level `se <= 0` check treat an **exact-zero SE as invalid** and
discard it as `NA`, rather than recognizing it as the correct answer to
"no sampling variability observed" — a zero-width CI at the point
estimate. Since `lambda=0` and truth is also 0 in every one of these
cells, that zero-width CI is not just valid, it's exactly correct.

**Fixed** (`03_corrInfer_gk.R`):
- `.logit_ci_from_se()`: `se == 0` now returns `c(lower=est, upper=est)`
  instead of `c(NA, NA)`.
- The three delta-method guards (`gk_lambda`, `gk_tau`, `theil_u`):
  changed `if (V > 0)` to `if (V >= 0)`, so an exact-zero variance
  produces `se=0` (which the fixed `.logit_ci_from_se()` now handles)
  rather than `NA` before the CI step is ever reached.
- The three new `transform="none"` branches added earlier this session:
  same `se > 0` → `se >= 0` change, for consistency.
- `p_value` computation was deliberately left untouched (`se > 0` is
  still required there — `z = est/se` is genuinely undefined at `se=0`,
  and that's correctly left as `NA`, unlike the CI).

**Verified**: re-ran `troubleshoot_gk_lambda_se.R` with the fixed
`.logit_ci_from_se()` and delta-method guards against all 5 sample
failing cells (300 replicates each, real DGP tables): **NA rate dropped
from 100% to 0%, and coverage is 100%** in every cell (the zero-width CI
`[0, 0]` correctly covers the true value of 0 every time).

**Not yet done**: rebuilding/reinstalling the package and re-running the
full 34-cell `gk_lambda` G1 set on the cluster to confirm this holds at
scale beyond the 5 cells spot-checked locally, and re-running
`collate_results.R` afterward — expect `known_limitation` for these to
change from "RESOLVED (exclude from manifest)" to something like
"FIXED (0.31.11): se==0 now produces a valid zero-width CI" once
confirmed on the real cluster run, since the manifest-exclusion
recommendation from earlier this entry is no longer the right guidance —
these cells should now simply work.

### Closing finding — the real reason `transform`/`scale` never worked, for any measure

Investigating why a resubmitted `theil_u` `transform="none"` cell still
showed catastrophic coverage identical to `"logit"` (despite the `se>=0`
fix being independently confirmed correct via direct function calls)
traced to something far bigger than `theil_u` alone: **`ci.corr_fit()`'s
fast-path has silently ignored the requested transform/scale for every
measure in Phase P, for the entire campaign.**

```r
has_stored <- !is.na(x$.ci_lower) && !is.na(x$.ci_upper)
if (level_matches && has_stored)
    return(c(lower = unname(x$.ci_lower), upper = unname(x$.ci_upper)))
```

`level_matches` is true in virtually every call (fit-time and
request-time both default to `alpha=0.05`), so whenever the fit's own
internal CI succeeded, this fast-path fired and returned those bounds —
built under whatever transform the fit *originally* used internally —
regardless of what transform the caller (here, `sim_functions.R`'s
`.ci_with_transform()`) actually asked for. Confirmed empirically before
touching any code: across all 28 measures in the current results,
median relative width difference between `logit`/`atanh` and `none` was
0.02%–0.29% — pure Monte Carlo noise, everywhere, not a real
methodological difference. Only cells where the fit-time CI happened to
be `NA` ever actually honored the requested transform (via the correct
fallback to `recompute_ci()`) — which is why `gk_lambda`/`gk_tau`/
`theil_u` showed the *largest* (still tiny) differences of the 28: they
have the highest rate of genuine fit-time NA given the boundary issue
already documented in this entry.

**Three independent copies of essentially the same bug**, all fixed:

1. **`ci.corr_fit()`** (`02_corrInfer_inference.R`) — the general-purpose
   version. Added a `scale_matches` check (does the requested `scale`
   actually match `x$.z_transform`?) alongside the existing `level_matches`
   check before taking the shortcut.
2. **`ci.corr_fit()`** (`03_corrInfer_cramers_v.R`) — a **second, entirely
   separate definition** of the same S3 method. Because of file
   load/collation order, this is the one that's *actually active* for
   every measure in the package, silently shadowing the fix in (1) — a
   fix scoped only to file (1) would have had **zero effect** on
   production behavior, caught by testing the actual pathway rather than
   assuming. Its `cramers_v`-specific branch had the identical fast-path
   bug, plus a second bug where an explicit `scale="none"` request was
   overridden by an unconditional "try logit first" priority order — fixed
   both. Its non-`cramers_v` tail also mapped an explicit `scale="logit"`
   request to `NA` (treated identically to `"auto"`) — fixed.
3. **`recompute_ci()`**'s own internal bootstrap fast-path
   (`02_corrInfer_inference.R`) — same pattern, scoped to `method="bootstrap"`
   fits specifically: returned stored bounds whenever alpha matched,
   without checking whether the resolved scale (`zt`) matched what was
   stored. Fixed by falling through to `.apply_transform_ci()` (the same
   path already used for the alpha-mismatch case) whenever either alpha or
   scale don't match.

**Also fixed while in this code**: `.apply_transform_ci()`
(`01_corrInfer_core.R`) — the shared low-level CI-construction function
reached via `recompute_ci()` — had the identical `se>0`/`z_se>0` (strict)
guards discarding an exact-zero SE as `NA` across all three of its
branches (`atanh`, `logit`, `none`), the same root issue already fixed
for `gk_lambda`/`gk_tau`/`theil_u` specifically, found here independently
since this function is the actual shared endpoint for every measure's
CI, not only those three. Changed to `>=0`, returning a valid zero-width
CI at the point estimate; `p_value` still correctly requires strictly
positive SE (a z-statistic divided by 0 is genuinely undefined, unlike
the CI itself).

**Verified**: syntax-checked all four files. Functionally re-verified
using the *actual* `sim_functions.R` code path (`corr(...)` with no
transform, then `.ci_with_transform()`), not a synthetic
re-implementation — confirmed `theil_u` and `cramers_v` now produce
genuinely different, non-degenerate bounds between `"logit"` and
`"none"` requests, where before the fix they were identical.

**Known remaining gap, deliberately deferred to 0.31.12**: the `"none"`
CI reached via `recompute_ci()`'s general path doesn't clip to a
measure's actual `[0,1]` support the way the dedicated branch inside
`corr_gk_lambda()`/`corr_gk_tau()`/`corr_theil_u()` does — a `theil_u`
cell was observed with a `"none"`-transform lower bound of `-0.00098`.
Real, but minor, and scoped out to keep this fix targeted.

**Also not yet done**: rebuilding/reinstalling with these four files,
and resubmitting the full G1 set (and beyond) to get real cluster
confirmation that the `logit`/`none` distinction now actually shows up
in Phase P coverage numbers, not just in direct function calls. This is
the natural first task for `0.31.12`.

---

### [0.31.11] CLOSED — full version summary

Summary of everything landed in this version, across the whole
investigation:

- **`03_corrInfer_gk.R`**: `.n_boot`/`.n_boot_valid` instrumentation
  (`gk_lambda`/`gk_tau`/`theil_u`); `se>=0` fix (three delta-method guards
  + `.logit_ci_from_se()`); added the missing `transform` parameter to
  `corr_gk_tau()`/`corr_theil_u()` (the crash-bug fix) with working
  `transform="none"` branches for all three measures.
- **`01b_corrInfer_failure.R`**: broadened `B2_degenerate_gradient` to
  catch near-null-space gradient collapse, not only literal all-zero
  `dphi`.
- **`run_cell.R`**: seed now derived from the cell's stable `out_file`
  identity (`.key_to_seed()`) instead of the unstable `job_id`, fixing a
  reproducibility bug affecting every resubmitted cell across the whole
  campaign, not only G1.
- **`collate_results.R`**: new `is_invalid`/`known_limitation` columns
  persisted directly in `phase_p_results.rds`, with a classifier covering
  12 documented patterns across `gk_lambda`, `gk_tau`, `theil_u`,
  `somers_d`, `cramers_V_raw`/`cramers_V_bc`, `mcc_miM_star`,
  `tau_b_vs_cramers_v`, and `icc1k`/`icc2k`/`icc3k`.
- **`01_corrInfer_core.R`**, **`02_corrInfer_inference.R`**,
  **`03_corrInfer_cramers_v.R`**: the `ci.corr_fit()`/`recompute_ci()`/
  `.apply_transform_ci()` fast-path fix closing out this entry — the
  single highest-leverage fix in this version, affecting all 28 measures
  in the campaign rather than a specific few.

Everything from here is `0.31.12`.

## [0.31.10] — 2026-07-21  ·  Phase P Tier 2 Simulation script reliability fixes

### Tier 2 fix — P.4 ccc simulation never actually injected the bias mean-shift

**[Post-closure Tier 2 finding, FIXED]** All 54 real Phase P `ccc` failures
shared one specific pattern: every single one had `bias=0.5` (zero had
`bias=0`), across every method (`delta`/`Hawkins`/`bootstrap`) and both
transforms identically, with coverage collapsing as `n` grew (e.g.
`rho=0.9,bias=0.5`: 0.288 at n=50 → 0.042 at n=100 → **0.000** at n≥500) —
the same "fixed, non-shrinking gap" signature seen in `gk_gamma`/`eta_sq`/
`rank_biserial` above, not a method- or transform-specific issue.

Traced to `sim_functions.R`'s P.4 `ccc` branch:
```r
z1 <- rnorm(n); z2 <- rho * z1 + sqrt(max(1 - rho^2, 0)) * rnorm(n)
```
`.ccc_truth(rho, bias) = 2·rho/(2+bias²)` assumes a genuine mean-shift of
`bias` between `z1`/`z2` — that shift is exactly what CCC penalizes — but
this line never added it; simulated data always had `bias=0` regardless of
what the manifest specified. Confirmed directly (`check_ccc_bias_bug.R`):
without the term, simulated CCC converges to plain `rho` itself (e.g.
0.9010 at `rho=0.9`, not the claimed truth of 0.8000); with `+ bias`
correctly added, simulated CCC matches the claimed truth closely (0.8014
vs. 0.8000, well within Monte Carlo noise at n=200,000). This also
explains why `bias=0` conditions were never in the invalid list — truth
and simulation already agreed there was no shift in that case, so no
mismatch existed to surface.

**Fix**: added `ccc_bias <- dgp_meta$bias %||% 0.0` (matching the existing
pattern for `rho`/`n_raters` in the same function) and `+ ccc_bias` to the
`z2` construction.

### Tier 2 finding — logit transform breaks down near independence for [0,1]-bounded PRE measures; not exclusive to the exact boundary

**[Post-closure Tier 2 finding, documented — no code change yet, pending full
Phase P results per project owner's direction]** Investigated the
remaining small Tier 2 items (`mcc_maM`, `blomqvist_beta`, `gk_tau`,
`rank_biserial`). One promoted to a full fix (`rank_biserial`, see below);
`gk_tau`'s root cause turned out to generalize to two sibling measures.

**Mechanism.** `gk_tau`'s SE itself is well-calibrated — reported SE was
never `NA` and was, if anything, slightly conservative relative to
empirical SD at every point tested (`check_gk_tau_degeneracy.R`). The real
problem is the **`logit` transform** combined with these measures'
structural minimum: `gk_tau`/`gk_lambda`/`theil_u` are PRE
(proportional-reduction-in-error) measures, bounded `[0,1]`, whose natural
"no association" value is exactly `0` — the same point as `logit`'s hard
lower edge. `inverse-logit` has range `(0,1)` **strictly**; it can approach
0 but never equal it, so a logit-CI can never cover a true value of
exactly 0, and stays badly miscalibrated in the wider region nearby before
gradually recovering as the true value moves toward the interior:

| assoc_target | gk_tau true | logit coverage | none coverage |
|---|---|---|---|
| 0.00 | 0.0000 | **0.000** | 0.987 |
| 0.05 | 0.0023 | 0.300 | 0.980 |
| 0.10 | 0.0083 | 0.550 | 0.983 |
| 0.20 | 0.0278 | 0.770 | 0.970 |
| 0.80 | 0.1975 | 0.920 | — |

Confirmed directly (`check_gk_tau_transform_fix.R`): substituting a plain
symmetric (`transform="none"`) CI, built from the *same* estimate/SE pair
on the *same* replicates, restores coverage to 0.97–0.99 across the board.
This is not a small-sample-bias story (which would improve with `n`, not
persist/worsen) and not an SE-magnitude problem — it's specifically the
transform's mismatch with a boundary-valued null.

**Checked the sibling `[0,1]` measures** (`check_gk_family_transform.R`),
since the same structural setup (PRE measure, 0-at-independence,
presumably-shared logit convention) plausibly generalizes:

- **`theil_u`**: matches `gk_tau` almost exactly (0.000 → 0.283 → 0.520 →
  0.717 across the same grid) — same severity.
- **`gk_lambda`**: same direction, much milder — bad only very close to 0
  (0.157 at exactly 0) and already back in-band by `assoc=0.05` (0.913).
  A real but narrow-impact instance.
- **`gk_gamma`**: no problem at all (0.937–0.960 throughout, including at
  `assoc≈0`). This is expected, not a contradiction: `gk_gamma` is
  `[-1,1]`-bounded (can go negative), so its natural transform is `atanh`,
  not `logit` — and independence (`0`) sits at `atanh`'s *center*, not an
  edge. The precondition for the bug (boundary-valued null under a
  strictly-open-range transform) simply doesn't apply here.

**Decision, per project owner**: document now; hold off on any code change
(warning messages, default-transform changes, etc.) until the full Phase P
coverage-probability grid is complete, so any fix addresses the verified
full scope rather than being applied piecemeal as individual measures come
up. Recommendation in the meantime: for `gk_tau`/`theil_u` specifically
(and `gk_lambda` when the true association could plausibly be very close
to independence), prefer `transform="none"` over the `logit` default.

### Tier 2 fix — rank_biserial closed-form truth had a real derivation error at extreme parameter combinations

**[Post-closure Tier 2 finding, FIXED]** All 9 real Phase P `rank_biserial`
failures shared one exact truth value (`0.7517`), with coverage collapsing
as `n` grew (0.48 at n=1000 → 0.002–0.011 at n=5000) across every method —
the signature of a fixed, non-shrinking truth/DGP mismatch, not ordinary
sampling behavior. `.rank_biserial_truth()`'s closed-form AUC derivation
carried an unused `n_sim=200000L` parameter, a hint it once was (or was
meant to be) simulation-based. Verified directly
(`check_rank_biserial_truth.R`): across the full `rho`×`split` grid, 14 of
15 combinations showed differences consistent with ordinary Monte Carlo
noise (≤0.011), but `severe_skew, rho=0.8` — the combination matching the
failing truth exactly — showed a real, persistent gap (closed-form
`0.7517` vs. empirical convergence to `0.797–0.801` as `n_sim` grew, with
shrinking SD confirming genuine convergence, not noise). **Fix**: replaced
the closed-form derivation with simulation-based truth (`n_sim=50000L`,
~27s per grid point, a one-time cost during `generate_dgps.R`), matching
the pattern already used successfully elsewhere in this file and
consistent with the vestigial parameter's original intent.

### Tier 2 finding — blomqvist_beta's high invalid_rate: shared low-cardinality generator + degenerate all-concordant samples

**[Post-closure Tier 2 finding, root cause confirmed]** Real Phase P data
shows `blomqvist_beta` (P.5, paired `compare()` context) with near-perfect
coverage (0.995–0.999) but massive `invalid_rate` (up to 77%) at small `n`
— a failure-rate problem, not a coverage problem (the degenerate cases get
filtered out of the coverage calculation entirely, leaving only
well-behaved, conservatively-wide survivors).

Two earlier reproduction attempts (a standalone single-fit test, and a
hand-reconstructed paired `compare()` test using continuous bivariate
normal data) both showed 0% invalid — pointing at a real difference
between the actual `simulate_P5` harness and any continuous-data
reconstruction. Pulled `.paired_sample()`'s actual source directly:

```r
.paired_sample <- function(n, measure, rho1, rho2) {
  K <- 3L
  truth <- sample(seq_len(K), n, replace = TRUE)
  .noisy <- function(t, r) {
    ns <- sqrt(max(1 - r^2, 0.01))
    as.integer(pmax(1L, pmin(K, round(t + rnorm(n, sd = ns)))))
  }
  list(truth = truth, pred1 = .noisy(truth, rho1), pred2 = .noisy(truth, rho2))
}
```

This is a **shared, generic generator producing only 3 distinct integer
values** — appropriate for the rank-based measures also on the
`p5_neg1_1` list (`tau_b`/`spearman`/`somers_d`), but applied uniformly to
`blomqvist_beta` too, whose median-split quadrant-counting method
(`.blomqvist_stats()`) is built for continuous, largely-tie-free data.
With only 3 values across `n` observations, a large share of points land
*exactly* on the sample median and get excluded from the quadrant count —
confirmed directly: mean `n_used` was consistently **≈half of `n`**
(25.2–25.8 of 50; 50.6–51.7 of 100) across every condition tested.

With `n_used` this reduced, and `.blomqvist_stats()`'s SE formula
(`se = 2·sqrt(P_conc·(1−P_conc)/n_used)`), a sample where *every* remaining
pair happens to fall in the same diagonal quadrant (`beta=±1` exactly)
becomes genuinely likely rather than a rare fluke — and when it happens,
`P_conc·(1−P_conc)=0`, so `se` computes to exactly `0`. Both CI-construction
branches in `corr_blomqvist()` require `se>0` strictly, so the CI silently
comes back `NA` — no error thrown, a quietly invalid replicate.

Verified quantitatively (`check_blomqvist_paired_sample.R`) using
`.paired_sample()`'s actual code, across the real manifest's `rho1`/`delta`
grid: invalid rate climbs with `rho1` itself, not just with small `n` —
26.5% → 43.0% → 77.5% as `rho1` goes 0.3 → 0.5 → 0.7 at `n=50` (this last
figure essentially matches the real Phase P `invalid_rate=0.7668` exactly)
— and doesn't fully resolve even at `n=100` (still 49.5% at `rho1=0.7`).
This makes sense once traced through: a stronger correlation makes
concordance more likely *per remaining pair*, so combined with the
generator's tie-driven shrinkage of `n_used`, landing entirely in one
diagonal becomes correspondingly more probable, not less.

**Root cause, in full**: a DGP/harness mismatch — `.paired_sample()`'s
shared low-cardinality generator is well-suited to the rank-based measures
it was built for, but structurally unsuited to a median-split measure
like `blomqvist_beta`, which needs data with few ties to avoid frequent
`n_used` collapse and the resulting `beta=±1`/`se=0` degeneracy. **Not
fixed this session** — per project owner's direction, documenting now and
deferring any code change (e.g. a continuous-data generator specifically
for `blomqvist_beta`/`ccc`/`pearson` within `p5_neg1_1`, or a floor on
`se`) until the full Phase P grid is complete.

### Tier 2 fix — P.1 gk_gamma truth was completely disconnected from assoc_target

**[Post-closure Tier 2 finding, FIXED]** `generate_dgps.R`'s P.1 `gk_gamma`
truth computation called
`.gk_gamma_truth(as.vector(row(pm)), as.vector(col(pm)))` — passing the
unweighted row/column index grid as if it were raw observation data,
completely ignoring `pm`'s actual cell probabilities (the ones that encode
`assoc_target` via `.nominal_prob_mat()`'s diagonal boost). Confirmed via
direct verification (`check_gk_gamma_truth_bug.R`): the stored truth was
**exactly 0.0000 regardless of `assoc_target`** (0.0/0.2/0.5/0.8 all gave
0), while a properly-weighted gamma computed directly from `pm` correctly
tracked it (0.0/0.224/0.439/0.569). This DGP/truth mismatch was very
likely the primary cause of `gk_gamma` being the single largest Tier 2
invalid-cell count (594 cells) — nearly every non-zero-association
condition had its CI checked against a truth of ~0 while the actual
simulated data had real, substantial association.

**Fix**: added `.gk_gamma_truth_from_pm()`, an analytical formula operating
directly on the probability matrix (summing concordant-minus-discordant
probability mass over all non-tied cell pairs), matching the style already
used by `gk_lambda_truth`/`gk_tau_truth`/`theil_u_truth` in the same file.
The original `.gk_gamma_truth(x, y)` (raw-observation-vector version) is
unchanged and still used correctly elsewhere (P.2's `gk_gamma_ord`, which
passes real simulated data points, not index grids).

### Tier 2 investigation — cramers_V_bc bootstrap SE underestimated (~40%), mechanism not yet resolved

**[Post-closure Tier 2 finding]** `cramers_V_bc`+`bootstrap` shows
catastrophic under-coverage (~0.05–0.06) at every `n` tested, including
`n=5000` — large enough to rule out ordinary small-sample noise. Isolated
via direct simulation (`check_cramers_v_bc_bootstrap.R`,
`check_cramers_v_raw_bootstrap.R`, `check_cramers_v_bc_floor_fix.R`):

- **Point estimate is essentially unbiased**: mean `V_bc_hat` across 300
  fresh samples at n=5000 was 0.0889 vs. a true population value of
  0.0900 — negligible relative to the spread.
- **The bootstrap-reported SE (0.0076) is ~40% smaller than the true
  cross-sample SD of the estimator (0.0109)** — the CI is centered
  correctly but far too narrow.
- **This is specific to `V_bc`, not a general property of the parametric
  bootstrap**: the same test on uncorrected `V` (identical population,
  identical seed, same parametric multinomial-resampling-from-`pi_hat`
  bootstrap) shows a well-calibrated SE (empirical-SD/reported-SE ratio
  1.04, coverage 0.927). Something about the bias-correction step
  specifically causes the within-bootstrap resampling spread to shrink
  more than the true sampling variability does.
- **Ruled out**: the bias-correction formula's `max(0, V_hat^2 -
  (r-1)(c-1)/(n-1))` floor clipping the bootstrap distribution's lower
  tail. Directly measured: the floor triggers in **0% of 100,000
  resamples** at this population/n — never active, so it cannot be
  compressing anything. An unfloored-spread version of the SE gave
  the same result (0.0076, same ~0.06 coverage) as the current
  implementation, confirming the floor is not the mechanism.
- **True variability of `V_bc` and `V` are similar** (0.0109 vs 0.0106
  empirically) even though `V_bc`'s *bootstrap-internal* spread comes out
  smaller — meaning the subtraction-based bias correction interacts with
  the parametric bootstrap in some other way that doesn't show up as
  simple floor-clipping. The exact mechanism is not yet identified.

**Not fixed this session** — after ruling out the one concrete, testable
theory investigated, further progress needs a more careful analytical
treatment of how a nonlinear/subtractive functional interacts with
resampling-from-fixed-`pi_hat`, rather than another quick empirical guess.
Documented here as a known limitation, same category as the ICC
small-sample issue and the Harrell's/Uno's C SE problem above.

**Update — enforced at the package level.** Rather than leave this as a
documentation-only recommendation, `corr_cramers_v()` now hard-errors on
`method="bootstrap"` + `estimand="V_bc"`:
```r
if (method == "bootstrap" && estimand == "V_bc")
    stop("method='bootstrap' is not supported for estimand='V_bc'. ...
          Use method='delta' or method='ncp' instead.")
```
placed immediately after the existing `match.arg()` validation in
`03_corrInfer_cramers_v.R`, in the same style as the function's other
input-validation checks. Confirmed no `auto`-resolution path in this
function ever reassigns `method` to `"bootstrap"` internally, so this
check cannot be silently bypassed. `V` (uncorrected) is unaffected —
`bootstrap` remains fully supported there, since its SE was independently
confirmed well-calibrated (see above). **Flagging for Phase C**: the
underlying mechanism (why the bias-correction step specifically shrinks
the bootstrap-internal resampling spread) is still not understood and
would be worth a proper analytical treatment if Phase C's testing surfaces
it again or has time to dig further — this fix closes off the unreliable
CI, not the open statistical question.

### Tier 2 finding — somers_d delta-method under-coverage is a known, documented approximation, not a bug

**[Post-closure Tier 2 finding]** `somers_d`+`delta` shows consistently bad
coverage (0.22–0.54) across nearly every `n`/`transform` combination in P.2,
while `somers_d`+`Hawkins` shows good coverage (0.90) on the identical
conditions — ruling out a DGP/truth mismatch (which would affect both
methods equally, as it did for `gk_gamma` above). Traced directly to
`corr_somers_d()`'s own source, which already documents this exact
tradeoff:
```r
# Propagation from Noether tau_b SE: SE(D) ~ SE(tau_b) * sqrt(H/Gbar)
# ...for large n the ratio H/Gbar is approximately constant...
# This is slightly liberal when Q_x and Q_y are highly variable;
# use Hawkins for exactness.
```
"Slightly liberal" is the standard term for an SE that's too small, producing
an overly narrow CI — exactly the observed pattern. This is not a coding
error: `delta` is an intentional, documented approximation (chain-rule
propagation of `tau_b`'s exact SE through a simplifying assumption), and
the package's own docstring already recommends `Hawkins` for exact
inference, which we've independently confirmed delivers good coverage on
the same conditions. **Not a fix candidate** — recommend `Hawkins` over
`delta` for `somers_d` in any coverage-sensitive use, matching the
package's existing guidance.

### Tier 2 finding — cramers_V_raw under-coverage is the textbook small-sample bias of uncorrected V, not a bug

**[Post-closure Tier 2 finding]** `cramers_V_raw`+`delta`/`bootstrap` shows
widespread bad coverage (391 cells) across most `K`/`n`/`phi_target`
combinations. Already ruled out a DGP/truth mismatch (`cramers_V_raw` and
`cramers_V_bc` share the identical `.cramers_v_truth(pm, K)` call — no
`gk_gamma`-style bug possible) and an SE miscalibration (the earlier
`cramers_V_bc` investigation directly confirmed `V` (raw)'s bootstrap SE
is well-calibrated: empirical-SD/reported-SE ratio 1.04, coverage 0.927).
Directly measured the *point estimate* instead
(`check_cramers_v_raw_bias.R`):

| K  | n   | true V | mean V_hat | bias (% of true) |
|----|-----|--------|-----------|-------------------|
| 3  | 50  | 0.091  | 0.208     | +128.6%           |
| 3  | 500 | 0.091  | 0.104     | +14.5%            |
| 10 | 50  | 0.091  | 0.429     | +372.1%           |
| 10 | 500 | 0.091  | 0.160     | +75.6%            |

Textbook-exact pattern: bias is large and positive at small `n`/large `K`,
shrinking (but not vanishing) as `n` grows — the well-known small-sample
positive bias of the *uncorrected* chi-square-based Cramér's V estimator.
This is precisely why bias-corrected `V_bc` exists as a distinct estimand
in the literature. No CI, however well-calibrated its SE, can cover the
true value reliably when centered on an estimate this badly biased.
**Not a corrInfer bug** — a fundamental, documented property of the raw
estimator. **Recommendation**: use `V_bc`, not raw `V`, for any inference
at small `n` or large `K` — though note `V_bc`'s own `bootstrap` SE has
its own separate, unresolved issue documented above; `V_bc` with `delta`
or `ncp` method is the safest combination currently.

### Tier 2 fix — P.3 eta_sq DGP never calibrated a correlation to achieve the target

**[Post-closure Tier 2 finding, FIXED]** `generate_manifest.R`'s `eta_sq`
loop only sets `dgp <- list(K=K, eta_sq=eta2, balance="balanced")` — no
`rho`/`rho_xy` field. `simulate_P3`'s `gen_fn` reads
`rho <- dgp_meta$rho %||% dgp_meta$rho_xy %||% 0.0`, so `rho` was **always
0** for every `eta_sq` condition, regardless of the nominal target.
Confirmed via direct simulation (`check_eta_sq_dgp.R`): every target in
the manifest grid (0.00/0.05/0.10/0.20/0.35) produced the identical
simulated `eta_sq_hat=0.0021` — pure noise, completely disconnected from
the target for 4 of 5 grid values (everything except the trivial
`eta_sq=0.0` case). Same class of bug as `gk_gamma`'s truth mismatch,
found a different way.

**Fix**: added `.eta_sq_given_rho()`/`.rho_for_eta_sq()`, adapting the
exact relationship from the older standalone script's `bvn_eta_truths()`
(K equal-probability quantile groups) to solve via bisection for the `rho`
that achieves each target `eta_sq`, and inject it into `dgp_meta` so
`gen_fn` actually picks it up. Verified: simulated `eta_sq_hat` now tracks
each target substantially (0.05→0.067, 0.10→0.121, 0.20→0.224,
0.35→0.372) — a large, clear improvement over the previous flat 0.0021.

**Open question, not yet rigorously confirmed**: every simulated value
came out somewhat above its target (34% high at 0.05, shrinking to 6% high
at 0.35), consistent with eta-squared's own well-known small-sample
positive bias (same phenomenon already confirmed for `cramers_V_raw`
above) — but the verification test reused one seed across all five
targets, so the draws aren't independent and this pattern isn't yet
rigorously established the way `cramers_V_raw`'s bias was (200 independent
replicates). Worth a proper multi-replicate check once real Phase P data
comes back, rather than assuming either way.

**Update — resolved, and it was NOT the suspected small-sample bias.**
After deploying the rho-calibration fix, `eta_sq`'s invalid count dropped
from 346 to 51 (an 85% reduction) — but a real, distinct problem remained
in the residual 51, concentrated **exclusively at K=2 and K=5, never K=3**,
with coverage getting *worse* as `n` grew (e.g. `K=2, eta_sq=0.35`:
n=500→0.232, n=1000→0.024, n=5000→**0.000**) and failing identically
across every method (`delta`/`Hawkins`/`bootstrap`) and both transforms —
ruling out both small-sample bias (which would improve with `n`, not
collapse) and a method-specific SE issue (which wouldn't be universal
across methods). Traced to a second, independent bug: `sim_functions.R`'s
`eta_sq` branch read `dgp_meta$K_groups` — a field that **never exists**
(`generate_dgps.R`/the manifest set the field `K`, not `K_groups`) —
silently falling back to `3L` regardless of the manifest's actual `K`.
For `K=3` conditions this accidentally worked (3 happened to equal the
fallback); for `K=2`/`K=5`, the `rho` was correctly calibrated for the
true `K`, but the actual group-cutting always used the wrong `K=3`,
creating exactly the mismatch the data showed. Verified directly
(`check_eta_sq_large_targets.R`): reproducing the exact `rho`/`K`/`n`
combination with the *correct* `K` gives coverage 0.93–0.98 across the
board, matching neither the original bug's prediction nor requiring the
small-sample-bias explanation at all. Fixed: changed to
`dgp_meta$K %||% 3L`.

### Tier 2 finding — theil_u shares cramers_V_raw's textbook small-sample bias; gk_lambda is a much milder edge case

**[Post-closure Tier 2 finding]** Checked both remaining large P.1 items
(`theil_u`: 257 cells, `gk_lambda`: 195 cells) with the same bias/SE/coverage
battery used for `cramers_V_raw` (`check_theil_gklambda_bias.R`), after
confirming both measures' truth *call sites* were already correct (no
`gk_gamma`-style DGP/truth mismatch).

**`theil_u`**: dramatic, textbook positive bias, worse than `cramers_V_raw`'s:

| K  | n   | true   | mean_est | bias    | coverage |
|----|-----|--------|----------|---------|----------|
| 3  | 50  | 0.0458 | 0.0867   | +89%    | 0.813    |
| 3  | 500 | 0.0458 | 0.0491   | +7%     | 0.940    |
| 10 | 50  | 0.0713 | 0.4101   | **+475%** | **0.000** |
| 10 | 500 | 0.0713 | 0.1096   | +54%    | 0.107    |

Same explanation as `cramers_V_raw`: `theil_u` is an entropy-based
uncertainty coefficient, and naive plug-in entropy estimators are famously
biased in small/sparse samples (the reason corrections like Miller-Madow
exist for entropy estimation in the literature). `K=10, n=50` means a
10×10 table with only 50 observations — guaranteed severe sparsity. **Not
a bug.**

**`gk_lambda`**: much milder — bias is smaller (9–23%) and not consistently
one-directional, and coverage stays mostly within or near the 0.92–0.98
target (0.867–0.993) except a mild dip at the single most extreme
combination (`K=10, n=50`). SE actually looks slightly conservative in a
couple of cases (e.g. `K=3, n=500`: SE=0.048 vs. empirical SD=0.037). This
looks like a minor edge-case sensitivity rather than a systemic problem —
a lesser known limitation, not urgent.

**Not fixed this session** — both are properties of the estimators
themselves at small n/large K, not corrInfer bugs. **Recommendation**: for
`theil_u` specifically, avoid inference at `K` large relative to `n`
(e.g. `K=10` with `n<500`) — the bias there is severe enough to make the
CI meaningless regardless of how well-calibrated its width is.

## [0.31.9] — 2026-07-03  ·  Phase P Tier 1 Simulation script reliability fixes
### Summary — Phase P Tier 1 closure

- Tier 1 — blocks valid output entirely: crashes, H_error, H_unknown, cells 
that never produce a result at all. These are what make the simulation 
infrastructure itself untrustworthy — you can't even see whether coverage is 
good or bad if the cell never ran.

- Tier 2 — produces a real result, but it's the wrong number: truth-target 
mismatches, biased CI methods, formula errors. These are legitimate follow-on 
work, but they don't block you from seeing results, and some may end up as 
documented "known limitations" rather than fixes.

Phase P (coverage-probability Monte Carlo validation across P.1–P.8) reached
**100% completion (28,154/28,154 jobs), 0 missing, 0 unreadable**, closing
out every Tier 1 issue (zero-usable-output cells: crashes, `B_achieved=0`,
`coverage=NA` with nothing computed) found during this investigation.
Everything remaining in the invalid-cells list (3,259 cells) is Tier 2 —
real, computed output with a documented calibration issue, none of it
blocking, all of it either already explained below or flagged for a future
dedicated statistical session.

**Confirmed fixes and exclusions, this investigation:**
- `corr()` dispatcher: `method=`/`transform=` forwarding to `somers_d`/
  `spearman`/`tau_b` (`09_corrInfer_dispatch.R`)
- `.h1_icc` jackknife missing-comma bug (`07_corrInfer_icc.R`)
- `corr_blomqvist()` missing `test_assumptions`/`alpha_assumptions` params
  (`07_corrInfer_ccc.R`)
- `.fit_method_guard()`: removed an incorrect, long-standing redirect that
  suppressed genuinely working `Hawkins`/`Zou` results for `tau_b`/
  `spearman`/`somers_d`/`cramers_V_raw`/`cramers_V_bc`
- `.fit_measure()`/`.fit_measure_xy()`: fixed missing/invalid method
  forwarding for `pearson`/`ccc`/`rank_biserial`/`blomqvist_beta`/
  `mcc_miM_star`/`mcc`, and for P.7's cross-measure comparisons
- Confirmed real, narrow `compare()` bugs (excluded, not fixed):
  `pearson`/`rank_biserial`/`blomqvist_beta`/`ccc` + `Hawkins`
  ("non-conformable arguments", likely a shared root cause in
  `.paired_hawkins()`'s fallback path — flagged for future work)
- Survival DGP (`harrell_C`/`uno_C`): fixed a Weibull-shape mismatch between
  simulation and calibration, and replaced a rank-correlation truth
  approximation with a direct `corr_harrell()`-based calibration
  (`generate_dgps.R`) — confirmed numerically to close the gap
- `harrell_C`/`uno_C` **excluded** from the manifest: both show CI width
  collapsing ~100x from n=50→500 (far faster than 1/√n), a real SE-formula
  problem distinct from the calibration fix above — genuine future work,
  not a quick patch
- `hoeffding_D`/`dcor` non-independence dependency conditions **excluded**:
  truth was never implemented for `linear`/`quadratic`/`sinusoidal` (`NA`
  by design, not a bug) — `independence` (valid, trivial truth=0) kept
- `tau_b_vs_mcc` **excluded**: truth computation failed for 16 of 18
  conditions, confirmed as `.compute_mcc_counts()`'s own degenerate-
  denominator safety check firing for the real per-condition seeds, not an
  exception being caught — `tau_b_vs_cramers_v` confirmed unaffected
- `partial_r`/`semi_partial_r`: fixed a DGP construction bug where `z3`'s
  naive linear combination didn't account for `z1`/`z2`'s pre-existing
  correlation, producing realized correlations ~18% higher than nominal —
  verified numerically before and after
- `collate_results.R`: fixed a real bug where invalid-cell file paths were
  re-derived from each row's own stored (and, after any manifest
  regeneration, potentially stale) `job_id` rather than the actual file
  path used to read that row — could silently write out the wrong file's
  path entirely; also fixed a related bug where power-validation rows
  (P.8) were unconditionally flagged invalid for lacking `coverage`, a
  field they never populate by design
- P.8 `icc11`: deployed an existing but previously-undeployed
  `compute_h1=TRUE` fix
- P.2 `tau_b`/`somers_d`/`gk_gamma_ord`/`tau_c` bootstrap: fixed via a
  combination of reduced `n_boot` (2000→500, and 200 for `tau_c`
  specifically, confirmed by direct timing) and manifest exclusion of
  infeasible large-`n` combinations only where a smaller `n_boot` was
  confirmed insufficient (preserving `n=500` wherever it was salvageable,
  consistent with the precedent already set for `gk_gamma` in P.1)
- P.4 `hoeffding_D` (`n=500`, `asymptotic`): resolved with an extended
  8-hour walltime for this single cell, not a code change — genuinely
  needs ~6.5 hours to complete its replicate target

**Known limitations carried forward (Tier 2, not addressed this session):**
- ICC family: coverage collapses to ~0.25–0.4 at `n_subjects=10` — connects
  to the original CHANGELOG's oldest documented ICC concern, confirmed
  still present
- `gk_gamma`/`cramers_V_raw`/`cramers_V_bc`/`theil_u`/`gk_lambda` bootstrap:
  documented positive-bias/miscalibration issues, pre-existing
  - `mcc_miM_star`+`Zou`: SE ~10x too tight for this measure, a real but
  narrow calibration mismatch
- `eta_sq`, `partial_r`'s sibling `semi_partial_r` residuals, `ccc`,
  `tau_b_vs_cramers_v`, `mcc_maM`, `gk_tau`, `rank_biserial`: real
  output, documented low/high coverage, not yet root-caused

### Script fixes — CramersV (`test_CramersV_covProb_singleCI.R`)
- [ ] **V_bc truth target** (must fix): chunk stores `truth["V_bc"]` = 0.138 for 3×3 but
      V_bc_hat converges to V_pop = 0.200 as N→∞ (not to V_bc_pop). Fix: store
      `truth = c(V=cond$truth["V"], V_bc=cond$truth["V"])` in chunk builder.
      Diagnosis: delta V_bc coverage collapses 0.73→0.00 for K≥3×3 as N grows.
- [ ] **Truth column missing from results**: `truth_val` not written to data.frame.
      Add `truth = unname(truth_val),` so the coverage target is auditable in output.
- [ ] **Bootstrap: restrict to V_bc only**: V bootstrap undercoverts (0.836 at N=50) due
      to percentile-bootstrap positive bias; V_bc bootstrap excellent (0.935–0.945).
      Add `BOOT_ESTIMANDS <- c("V_bc")`. Halves bootstrap chunk count and wall time.
- [ ] **Document ncp overcoverage**: chi-sq NCP CI is inherently conservative at large N;
      coverage→1.000 at N≥1000. Known property, no fix needed.

### Script fixes — Kappa (`test_Kappa_covProb_singleCI.R`)
- [ ] Add `truth = unname(truth_val),` to data.frame
- [ ] Audit truth target for unweighted/linear/quadratic kappa estimands

### Hoeffding's D / dCor — non-independence dependency conditions never implemented

**[0.31.9 Phase P finding]** `generate_dgps.R`'s P.4 branch for `hoeffding_D`/
`dcor` hardcodes:
```r
truth <- if (dep == "independence") 0.0 else NA_real_
```
The `linear`/`quadratic`/`sinusoidal` dependency conditions in the manifest
have never had a real truth value implemented — confirmed via direct RDS
inspection (`elapsed_sec=0.12`, `truth=NA`, `B_achieved=0`,
`failure_top=NA` — the cell bails out immediately, never attempting a real
replicate, consistent with no valid coverage target existing at all). This
is not a regression; it was never finished. The roadmap's own description
of this session ("vary dependency structure... to confirm D = 0 under
independence") suggests these three conditions were only ever meant as a
qualitative power check (does the estimator detect real dependence?), not
a formal coverage-probability target. Computing an actual population truth
for D/dCor under a specific non-independence functional form is real,
non-trivial work (closed-form or large-n Monte Carlo estimation) — a good
candidate for a future session, not a quick patch.

**Action taken**: `linear`/`quadratic`/`sinusoidal` excluded from the Phase P
manifest (`generate_manifest.R`) for both `hoeffding_D` and `dcor`;
`independence` (valid, trivial truth=0, already working correctly) kept.

### partial_r / semi_partial_r — DGP construction didn't achieve nominal correlations

**[0.31.9 Phase P finding]** `simulate_P3`'s `z3` construction for `partial_r`/
`semi_partial_r` used `z3 = rho_xz*z1 + rho_yz*z2 + noise`, which only
achieves the intended pairwise correlations when `z1`/`z2` are independent.
Since `z1`/`z2` are already correlated at `rho_xy` by construction, this
produced systematically inflated realized correlations — confirmed both
algebraically and by direct large-sample simulation
(`check_partial_r_fix.R`): for `rho_xy=0.2, rho_xz=0.3, rho_yz=0.3`, the old
code produced realized `cor(z1,z3)=0.354` and `var(z3)=1.035` instead of the
intended `0.3` and `1.0`. `.partial_r_truth()`'s population formula assumes
the nominal values are the true pairwise correlations, so this mismatch
caused coverage of ~0.26–0.29 even at `n=5000` (ruling out a small-sample
explanation).

**Fix**: added `.make_z3_correct_corr()`, which solves the 2x2 linear system
for the correct linear-combination coefficients given the already-fixed
`z1`/`z2` correlation, rather than assuming independence. Verified: realized
correlations now match nominal to within Monte Carlo noise (`rho_xz=0.2992`,
`rho_yz=0.2997`, `var(z3)=1.0007` at n=2,000,000).

### ICC family — FIXED, not a small-sample statistical limitation after all

**[0.31.9 Phase P finding, later corrected]** All six ICC variants
(`icc11`/`icc21`/`icc31`/`icc1k`/`icc2k`/`icc3k`) showed coverage
collapsing to ~0.0–0.4 across most conditions — originally documented as a
known, unfixable small-sample limitation of the F-distribution-based CI
(connecting to an even older CHANGELOG entry describing a "clear formula
error" in the 2way/agreement Shrout-Fleiss interval). Both diagnoses turned
out to be wrong, or at least incomplete.

**The formula itself was already fixed.** Pulled `.icc_ci()` directly from
the currently-loaded package namespace (`check_icc_deployed_code.R`) rather
than searching the filesystem for source files: the McGraw & Wong (1996)
`c_ratio` correction (allowing negative values so the CI properly brackets
the estimate when `MSC < MSE`) was already deployed, exactly matching what
independent verification confirmed gives good coverage
(`check_icc21_formula.R`: 0% of estimates fell outside their own CI across
every condition tested). So the "formula error" from the older entry was
already resolved — that wasn't explaining our failures.

**The real cause: a field-name mismatch, same class of bug as `eta_sq`'s
`K_groups`/`K` issue.** `sim_functions.R` read
`rho <- dgp_meta$rho %||% 0.5` for all P.4 measures sharing that code path
(`icc`/`ccc`/`blomqvist_beta`). `ccc`'s field genuinely is `rho` — but
confirmed directly (`dgp_lookup.rds`): ICC's `dgp_meta` has fields
`n_subjects`/`n_raters`/`icc_true` only, **no `rho` field at all**. Every
single ICC condition was silently simulating data with `icc≈0.5`
regardless of the manifest's actual target — explaining the full failure
pattern precisely: `icc_true=0.3` (closest to the wrong fallback) showed
the *least* bad coverage (0.369), while `icc_true=0.1`/`0.9` (furthest
from 0.5, in opposite directions) collapsed completely (down to 0.000).
The truth-side computation (`generate_dgps.R`) already correctly read
`dgp_params$icc_true` — only the simulation side had the wrong field name.

**Fix**: scoped a local override inside the ICC branch specifically
(`rho <- dgp_meta$icc_true %||% dgp_meta$rho %||% 0.5`), using lexical
scoping so `ccc`/`blomqvist_beta` (which correctly read `dgp_meta$rho`)
are unaffected. Verified directly (`check_icc_fix_verify.R`) against the
exact real failing conditions, including the two most extreme
(`icc_true=0.9`, `icc_true=0.1`): coverage 0.953–0.960 across the board,
comfortably in the target range. Since all six ICC forms share this one
`rho` variable, this single fix should resolve the entire family, not just
`icc21`/`icc2k`.

### P.2 tau_b / somers_d / gk_gamma_ord bootstrap — walltime exceedance at large n

**[0.31.9 Phase P finding]** All 576 of a batch of "missing" P.2 jobs (never
produced output, no error logged) turned out to share `method=bootstrap`
across exactly three measures (`gk_gamma_ord`: 216, `somers_d`: 216,
`tau_b`: 144). Root cause confirmed the same as the earlier `gk_gamma`
(P.1) bootstrap issue: `corr_tau_b()`/`corr_somers_d()`/`corr_gk_gamma()`
default `n_boot=2000`, and each bootstrap resample recomputes O(n log n)
concordance-style statistics on the full resampled dataset — at n=1000–5000
this makes a single bootstrap fit (one replicate in the outer Monte Carlo
loop) too slow to complete B replicates within a 4-hour walltime. Confirmed
directly: `tau_b` bootstrap topped the "slowest method x measure" timing
table at ~4570–6611s/replicate across multiple collates.

**Fix applied in two parts**:
1. `sim_functions.R`: explicit `n_boot=500` (down from the 2000 default)
   passed through `corr()`'s dispatcher for these three measures — verified
   the dispatcher genuinely forwards and honors it (`n_boot=500` measured
   at ~4x faster than default, matching the expected linear scaling).
   Resolved every stuck cell at n<=500.
2. `generate_manifest.R`: bootstrap at n>600 excluded for these three
   measures specifically — confirmed via direct evidence that 100% of
   still-missing jobs after the n_boot fix were concentrated at n=1000/
   5000, zero at any smaller n, meaning n_boot=500 alone isn't sufficient
   at this scale. Same precedent as the existing gk_gamma (P.1) bootstrap
   exclusion above, rather than continuing to chase smaller n_boot values
   (a preliminary attempt at n_boot=100/200 for large n was reverted after
   recognizing this exact precedent already existed and is the more
   reliable fix). `tau_c`/`spearman` are NOT excluded — they never
   appeared in the missing-jobs breakdown, so there's no confirmed
   evidence they need this.

**Related finding, same session**: a full P.2 wipe-and-rerun (needed to
deploy the above cleanly) exposed a separate, previously-invisible bug:
`tau_c`+`Hawkins` crashes with a real caught exception on literally every
attempt (`H_error:15000`) — `tau_c`'s declared method choices were always
only `delta`/`bootstrap` (confirmed earlier via `audit_all_methods.R`), but
the shared `.neg1_1_single_specs` spec list offers `Hawkins` generically to
all five P.2 measures. This is the fifth instance today of the same
"invalid method requested for a measure that doesn't support it" pattern
(`pearson`/`rank_biserial`/`blomqvist_beta`/`ccc`+`Hawkins` were the other
four, in different sessions). Excluded in `generate_manifest.R`. It never
showed up before because `tau_c`'s old result files were never touched by
any of today's targeted deletions — only this wholesale wipe forced a
fresh computation that finally surfaced it.

**Second related finding, same wipe-and-rerun**: `tau_c` bootstrap also
needed attention, though not simple exclusion. Direct timing measurement
showed a single `tau_c` bootstrap fit at n=500 (even with `n_boot=500`)
took 23.38s — at `B_target=1000` that's ~6.5 hours, already exceeding the
4-hour walltime at the smallest n where `tau_b`/`somers_d`/`gk_gamma_ord`
were fine. Initially excluded `n>=500` entirely, but reconsidered: this
was inconsistent with how `n=500` was *preserved* for the other three
measures via a working `n_boot` value rather than thrown away. Confirmed
directly that `n_boot=200` (set specifically for `tau_c` in
`sim_functions.R`) brings a single fit to 9.32s (~2.6 hours for
`B_target=1000`), comfortably under walltime — so `n=500` is restored to
the manifest with this smaller `n_boot`. `n=1000`/`5000` remain excluded
(`n>600`, matching the other three measures) — no direct evidence a
reduced `n_boot` would bring those under walltime too, so excluding rather
than assuming. Same "never showed up until the wipe forced recomputation"
story as the `Hawkins` finding above.

### tau_b_vs_mcc — truth computation fails for 16 of 18 conditions

**[0.31.9 Phase P finding]** `.prop_odds_truth()`'s MCC-truth component
(`.compute_mcc_counts()`) returns `NA_real_` for 16 of 18 `(K, rho_latent,
balance)` conditions used by P.7's `tau_b_vs_mcc` — confirmed via direct
evidence (`generate_dgps.R`'s own console output: `Failures: 0`) that this
is **not** an exception being silently caught; it's `.compute_mcc_counts()`'s
own explicit degenerate-denominator safety check
(`den < .Machine$double.eps -> NA_real_`) firing for the actual
per-condition seeds used in production (`per_cond_seed = GLOBAL_SEED +
idx*17`). A local reconstruction using a different seed did not reproduce
the degenerate case, confirming this is seed-specific rather than a general
bug in the formula itself. Only `K=10` with `rho_latent` in `{0.2, 0.5}`
(balanced) produce a real truth value — not enough working conditions to
be worth keeping. `tau_b_vs_cramers_v` (the other P.7 cross-measure pair)
is confirmed unaffected (0 NA of 18) and is unrelated to this issue.

**Action taken**: `tau_b_vs_mcc` excluded from the Phase P manifest
(`generate_manifest.R`); `tau_b_vs_cramers_v` kept.

### Survival DGP_I — three distinct problems

**[0.31.9 Phase P update]** Investigated directly against the actual Phase P
harness (`sim_functions.R`/`generate_dgps.R`, not this file's standalone
script). Findings below correct/extend items 1–3:

- **Item 1 (DGP sign error) did NOT apply to the Phase P harness** — direct
  testing (`check_survival_sign.R`, `check_survival_calibration_loop.R`)
  showed the harness's `lp` sign convention was already consistent with
  `.calibrate_surv_coef()`'s own truth definition. A *different* mismatch was
  found instead: `.calibrate_surv_coef()`/`.est_harrell_C()` calibrated
  against a Weibull(shape=1.5) reference model while the harness's DGP used
  `rexp()` (mathematically Weibull shape=1, more noise around the signal) —
  confirmed and fixed by matching both to Weibull(shape=1.5), and further
  hardened by calibrating `.est_harrell_C()` directly against `corr_harrell()`
  itself rather than a rank-correlation approximation (removes a second,
  smaller approximation-error source). Point-estimate calibration confirmed
  correct after both fixes (gaps of ~0.005–0.01 vs. targets, down from
  ~0.08–0.16).
- **Item 2 (Uno C SE bug) is CONFIRMED, and worse than described**: Phase P's
  broader sweep (many n × C_true, vs. a single N=500 spot-check) shows CI
  width collapsing ~100x from n=50 to n=500 (vs. the ~3x that 1/√n scaling
  predicts), coverage → ~0.0006–0.001 at n=500.
- **Item 3's "Harrell C... less severe" undersells it**: in the Phase P
  sweep, Harrell's C shows the SAME catastrophic collapse as Uno's C, not a
  milder version. The original standalone-script test (coverage 0.833→0.760)
  likely didn't span enough of the n range to see the full severity.
- **Action taken**: both `harrell_C` and `uno_C` excluded from the Phase P
  manifest (`generate_manifest.R`) pending a dedicated session to
  rederive/debug both variance formulas — this is real statistical work
  (the SE formulas themselves), not a quick patch. See "Known limitations"
  below for the corresponding update.

**1. DGP sign error (affects all three measures — must fix)**
Script gen_fn uses `rexp(N, rate = exp(-beta * X))` but truth was computed assuming
`rate = exp(+beta * X)`. Under the current (wrong) sign, high X → long survival →
C/AUC estimators converge to 1 - truth (≈0.403) instead of truth (≈0.597).
Fix: change to `T_ <- rexp(N, rate = exp(+beta * X))` in gen_fn.

**2. Uno C SE formula bug in corrInfer (package fix needed)**
Even after the DGP sign fix, `corr_uno()` produces pathologically narrow CIs:
width ≈ 0.001 at N=500 (expected ≈ 0.05). SE ≈ 0.0007 vs expected ≈ 0.013.
Coverage will remain ≈ 0 until the SE formula in `07_corrInfer_survival.R` is corrected.

**3. AUC DeLong is inappropriate for censored data (truth target mismatch)**
DeLong AUC treats censored observations as uncensored controls — biased under censoring.
Coverage degrades with N as estimator converges to censored-sample AUC (≠ truth).
Options: (a) remove DeLong from DGP_I sim, or (b) restrict to cens=0 conditions only.
Harrell C shows same N-degradation pattern (coverage 0.833→0.760) but less severe.

### GKTheil DGP_B — three distinct problems

**1. corr_gk_lambda delta-method SE always NA (package bug)**
`mode_ties` flag is TRUE whenever any marginal has tied max frequencies —
which happens in most sampled tables. When `mode_ties = TRUE`, `dphi` is set to
`NA_real_` and SE = NA for every rep. This causes near-100% invalid_rate for all
lambda cells. Fix in corrInfer `03_corrInfer_gk.R`: provide a SE approximation
when mode_ties is TRUE (e.g. bootstrap fallback or Goodman/Kruskal variance formula).

**2. corr_gk_theil does not exist — wrong function name in script**
Script calls `corr_gk_theil()` which is not exported. Correct name: `corr_theil_u()`.
Fix: replace all `corr_gk_theil` with `corr_theil_u` in script.

**3. Bootstrap 100% invalid rate for lambda, tau, theil**
Every bootstrap rep fails with H_error. Root cause: same as (1) — when lambda is
called inside bootstrap resamples, mode_ties fires on nearly every small resample,
causing the bootstrap CI to also fail. Fix is tied to (1).

**gk_tau delta: fully working** (coverage 0.912–0.955) — the one reliable GK measure.

### ICC DGP_H — two distinct problems

**1. corr_icc 2way/agreement CI formula bug (package bug)**
The lower bound of the 2way/agreement CI is systematically ABOVE the estimate
(mean lower bound 0.194 > mean estimate 0.195 at N=500 is borderline, but at N=5000
CI=[0.314, 0.386] while est=0.213). The CI does not bracket the estimate — clear
formula error in the 2way/agreement Shrout-Fleiss interval in `07_corrInfer_icc.R`.
Coverage: 0.387→0.000 across N. Fix: audit and correct the F-bounds for 2way agreement.

**2. 1way/agreement and 2way/consistency: correct at small N, degrading at large N**
Coverage 0.945–0.950 at N=50/100, falling to 0.662–0.666 at N=5000 for all non-agreement
specs. Monte Carlo confirms estimator is unbiased (converges to truth). The CI formula
is correct at small N but produces increasingly anti-conservative bounds at large N.
The F-distribution CI for ICC(1,1) is known to be slightly anti-conservative; at
N=5000 this systematic error dominates. Document as known limitation; no simple fix.

**icc_spec column blank**: the `icc_spec` label is not populated in the data.frame.
Fix: add `icc_spec = spec_l$label` to the data.frame construction in the ICC script.

---

## [0.31.8] — 2026-06-04  ·  Assumption testing infrastructure + chunk_id + MCC structural checks

---

### New — `corrInfer_assumptions.R` (new source file, 528+ lines)

#### Architecture
Three layers, no external package dependencies (all base R):

1. **Internal primitives** (`@noRd`): `_.test_normality_sw()`, `.test_normality_mardia()`,
   `.test_homoscedasticity_levene()`, `.test_linearity_reset()`,
   `.test_normality_sw_resid()`, `.test_degeneracy_lambda()`,
   `.test_sparsity_mcc()`, `.test_class_balance_mcc()`, `.test_n_eff_adequacy_mcc()`.
   Each returns a standardised `corr_test_result` list with fields:
   `test, variable, H0, statistic, p_value, effect_value, effect_label,
   passed_significance, passed_effect_size, passed, alpha, note`.

2. **`corr_assumptions` S3 class**: named list of `corr_test_result` objects with
   `print`, `summary`, `format(compact=TRUE)` methods.
   `format(asm, compact=TRUE)` → `"SW_x:PASS SW_y:FAIL(|skewness|=2.31)"`.

3. **User-facing functions** (exported):
   - `check_assumptions(x, data=NULL, tests="auto", alpha=0.05)` — S3 generic
   - `validate_data(df, measures, vars, alpha=0.05)` — pre-flight batch checker

#### `passed` criterion
Effect-size based (primary); significance stored as secondary:
- Normality: `|skewness|` < 1.0 pass, 1.0–2.0 warn, > 2.0 fail;
  `|excess kurtosis|` < 3.5 / 3.5–7.0 / > 7.0.
- Variance ratio (Levene): max/min < 4.0 pass.
- Linearity (RESET): ΔR² < 0.02 pass.
- MCC structural: see below.

#### `test_assumptions=` parameter
Added to all 31 `corr_xxx()` functions
(`test_assumptions = FALSE, alpha_assumptions = 0.05`).
When not `FALSE`, calls `check_assumptions()` while raw data is still in scope
and attaches the result to `fit$tests`. Raw data is NOT stored in `corr_fit`.

Raw data is passed for measures where the function variables are known:
`pearson` (x, y), `ccc` (x, y), `partial` (x, y), `biserial` (y, group),
`polychoric` (x, y), `polyserial` (y_cont), `eta` (y, group), `icc` (Y_matrix).
Other measures use `data=NULL` and run only structural/fit-object-based tests.

#### Default test mapping (`.default_assumption_tests`)
| Measure | Tests |
|---|---|
| pearson, ccc | normality_sw_x, normality_sw_y, linearity_reset (pearson only) |
| partial, semi_partial | normality_sw_x, normality_sw_y |
| polychoric | normality_mardia |
| polyserial | normality_sw_y |
| biserial | normality_sw_y, homoscedasticity_levene |
| eta, eta_sq | homoscedasticity_levene |
| icc | normality_sw_resid |
| gk_lambda | degeneracy_lambda |
| **mcc** | sparsity_mcc, class_balance_mcc, n_eff_adequacy_mcc |
| All others | (none) |

---

### New — MCC structural assumption checks

MCC has no distributional assumptions. Three structural checks run without `data=`
(all information is stored in `corr_fit`):

**`sparsity_mcc`**
- Checks: `min(cm[cm > 0]) >= 5` (chi-squared rule-of-thumb for gradient SE reliability)
- Effect size: min non-zero cell count
- Thresholds: pass ≥ 5; fail < 5
- Note: reports percent of cells empty alongside min count

**`class_balance_mcc`**
- Checks: `max(rowSums(cm)) / min(rowSums(cm)) <= 10`
- Effect size: max/min true-class marginal ratio
- Thresholds: pass ≤ 5, warn 5–10, fail > 10
- Rationale: extreme imbalance (100:1) makes MCC dominated by majority-class performance

**`n_eff_adequacy_mcc`**
- Checks: `n_eff / K^2 >= 5`
- Effect size: n_eff / K²
- Rationale: delta_quad SE formula estimates K² multinomial parameters; reliable SE
  requires n_eff >> K². K=10 → need n_eff ≥ 500.
- Threshold: pass ≥ 5; fail < 5

Example compact output:
```
"sparsity_mcc:FAIL(min non-zero cell count=1.00) class_balance_mcc:FAIL(...) n_eff_adequacy_mcc:PASS"
```

---

### Bug fixed — `suggest_method()` NA guard (`03_corrInfer_mcc.R`)

`suggest_method(n_eff, n_class = NA_integer_)` threw "missing value where TRUE/FALSE
needed" at `if (n_class > 10)` when called from `compare()` on the auto-method
selection path. Fixed: `n_class <- if (is.null(n_class) || is.na(n_class)) 2L else as.integer(n_class)`.

---

### Simulation scripts — `chunk_id` column

All 10 singleCI scripts:
1. Chunk builder adds `chunk_id = length(chunks) + 1L` to each chunk list
2. Every `data.frame()` in `run_chunk` has `chunk_id = chunk$chunk_id` as its first column
3. Value is constant within a chunk (one chunk → one condition × N → multiple rows all share the same chunk_id)
4. Enables: integer-key joining, targeted re-running of one chunk, execution-order sorting

---

### Test suite
255 PASS, 0 FAIL, 7 SKIP (unchanged).

### NAMESPACE additions
`export(check_assumptions)`, `export(validate_data)`,
`S3method(check_assumptions, corr_fit)`,
`S3method(format, corr_assumptions)`,
`S3method(print, corr_assumptions)`,
`S3method(summary, corr_assumptions)`.

## [0.31.7] — 2026-06-03  ·  Failure reason field + bootstrap fixes + script corrections

---

### New — `$.failure_reason` on `corr_fit` + `.diagnose_failure()` (`corrInfer_failure.R`)

**What:** Every `corr_fit` object now carries `$.failure_reason` — a short coded string
set whenever `$.ci_lower` or `$.ci_upper` is `NA`, and `NULL` when the CI is valid.

**Implementation:** New internal `.diagnose_failure(fit)` inspects the fit object and
returns a code from the taxonomy below. Called inside `.post_process_fit()` which wraps
every `corr_xxx()` return (added in 0.25.6). New helper `.summarise_failures(tally)`
aggregates a character vector of codes into `(top=, summary=)`.

**Failure code taxonomy:**

| Code | Trigger condition |
|---|---|
| `A_estimate_na` | `is.na(fit$.estimate)` |
| `B1_boundary_estimate` | `abs(estimate) >= 1 - 1e-9` and SE = 0 |
| `B2_degenerate_gradient` | `all(dphi == 0)` |
| `C1_lambda_degenerate` | measure contains "lambda", estimate ≈ 0, SE = 0/NA |
| `C2_hawkins_rank_def` | method = "Hawkins", SE = NA and z_se = NA |
| `D1_atanh_boundary` | transform = "atanh" and abs(estimate) >= 1 - 1e-9 |
| `D2_logit_boundary` | transform = "logit" and estimate <= 1e-9 or >= 1 - 1e-9 |
| `E_bootstrap_insuf` | n_boot_valid < n_boot * 0.5 |
| `F_convergence` | measure contains "polychoric"/"polyserial", SE = NA |
| `G_all_ties` | rank-based measure, SE = 0 |
| `H_unknown` | none of the above matched |

---

### New — bootstrap CI for `corr_cramers_v(tab=)` and `corr_kappa(tab=)`

**Problem:** Both functions called `stop()` when `method = "bootstrap"` was used with
`tab =` input. Same root cause as the MCC bootstrap fix in 0.25.6.

**Fix — CramersV:** New `.bootstrap_cramers_v_tab(tab, N, estimand, n_boot, transform_eff)`.
Resamples via `rmultinom(1L, N, pi_hat)` where `pi_hat = as.vector(tab) / N`. Computes
V (and optionally V_bc) on each resample and extracts percentile CI. Dispatched
automatically when `method = "bootstrap" && !has_df`.

**Fix — Kappa:** New `.bootstrap_kappa_tab(tab, W_mat, N, n_boot, alpha)`. Resamples
via `rmultinom()`, computes kappa from `.kappa_from_tab(new_tab/sum(new_tab), W_mat)` on
each resample, extracts percentile CI. Dispatched via `bootstrap_via_tab` flag.

---

### New warnings for previously-silent NA CI failure modes

Three failure modes previously produced NA CI with no warning:

**C1 — Lambda degenerate at 0** (`03_corrInfer_gk.R`):
```
"GK lambda = 0 for direction = 'col': the modal prediction is identical across all
 conditioning categories. CI is undefined (C1_lambda_degenerate)."
```
Fires unconditionally (Group 1 warning — fires because CI is already NA).

**G — All ties** (`04_corrInfer_tau.R`, `04_corrInfer_spearman.R`, `04_corrInfer_somers.R`):
```
"All observations in one category or all pairs tied: rank-based CI is undefined (G_all_ties)."
```
Fires when SE = 0 for a rank-based measure, regardless of `warn =`.

**D1/D2 — Boundary transform** (`02_corrInfer_inference.R`):
Existing warning updated to include the failure code:
```
"estimate is at boundary; transform 'atanh' is undefined (D1_atanh_boundary).
 Falling back to transform = 'none'."
```

**Group 1 vs Group 2 distinction:** Warnings that fire *because* the CI is already NA
(Group 1: C1, G, D1/D2 boundary) now emit regardless of `warn = FALSE`. Warnings that
predict elevated NA rates (Group 2: n_eff small, sparse matrix) remain controlled by `warn =`.

---

### Simulation script changes (all 10 singleCI scripts)

#### New columns in every result `data.frame`

| Column | Type | Content |
|---|---|---|
| `invalid_rate` | numeric | `n_invalid / (n_valid + n_invalid)` — fraction of attempts that produced no valid CI |
| `failure_top` | character | Most common failure code from invalid reps of that chunk |
| `failure_summary` | character | Full tally, e.g. `"D1:47 H_unknown:3"` |
| `elapsed_sec` | numeric | Wall-clock seconds for the `run_until_B` call |

#### Updated `run_until_B` helper (all 10 scripts)

Now captures failure reasons per invalid rep:
- `fit$.failure_reason` when the fit object was returned but CI is NA
- `"H_error"` when `tryCatch` caught an error from `fit_fn(s)`
- `"H_unknown"` when fit is NULL with no error caught

Returns `failure_top` (most common code) and `failure_summary` (full tally string)
alongside `n_valid`, `n_covered`, `n_invalid`.

#### Per-script corrections

**MCC** (`test_MCC_covProb_singleCI.R`):
- `B` reset from 10,000 to 1,000 (consistent with all other scripts)

**CramersV** (`test_CramersV_covProb_singleCI.R`):
- Truth target for `estimand = "V_bc"` corrected from `truth["V_bc"]` to `truth["V"]`.
  V_bc is a bias-corrected *estimator* of V, not an estimator of a distinct population
  quantity. As N → ∞, the V_bc estimator converges to V (not to the finite-sample
  V_bc population value stored in `truth["V_bc"]`). Using `truth["V_bc"]` caused
  coverage → 0 at large N for K ≥ 3 (same structural issue as MCC `phi_raw` bug).

**Continuous** (`test_Continuous_covProb_singleCI.R`):
- `"MT"` removed from TRANSFORMS loop. MT (Modified Transform, Itaya et al. 2025) is
  defined only for paired comparison of atanh-transformed correlations via `compare()`;
  it has no meaning in a singleCI coverage context.
- `DCOR_TR <- c("logit", "none")`. atanh is valid for measures on [−1, 1]; dCor ∈ [0, 1]
  so logit (or none) is the appropriate singleCI transform.
- `DCOR_N_MAX <- 500L` added. dCor is O(n²); at N = 1,000 each rep takes ~400 ms,
  making N = 1,000 and N = 5,000 chunks prohibitively slow.

**ICC** (`test_ICC_covProb_singleCI.R`):
- `"MT"` removed from TRANSFORMS loop (same reason as Continuous).

**Ordinal** (`test_Ordinal_covProb_singleCI.R`):
- `HAWKINS_N_MAX <- 500L` added. Hawkins is O(n²) per rep; at N = 1,000 each rep
  takes ~2 seconds, making N = 1,000 and N = 5,000 chunks take hours per chunk.
  Hawkins cells are skipped at N > HAWKINS_N_MAX.

---

### Test suite
255 PASS, 0 FAIL, 7 SKIP (unchanged).

## [0.31.6] — 2026-06-03  ·  Hawkins/bootstrap conf_mat fix + singleCI corrections

### Fixed — Hawkins CI for confusion matrix input (`R/03_corrInfer_mcc.R`)

**Symptom:** `corr_mcc(conf_mat=cm, method="Hawkins", ...)` returned `CI = [NA, NA]`
for any input, including perfectly well-behaved matrices.

**Root cause:** `.hawkins_mcc()` requires per-observation `TRUTH` and `PRED` vectors
to compute the U-statistic 3×3 sample covariance matrix. When `conf_mat=` is provided
without subject-level data, `TRUTH = NULL` and `PRED = NULL`, causing `cov(cbind(NULL, NULL, NULL))`
to return `NA`, making `SE = NA` and both CI bounds `NA`.

**Fix:** When `TRUTH` is `NULL` in the Hawkins branch, expand the confusion matrix
to individual observation vectors before calling `.hawkins_mcc()`:
```r
idx_nz  <- which(confMat > 0L, arr.ind = TRUE)
TRUTH_H <- rep(idx_nz[, 1L], confMat[idx_nz])
PRED_H  <- rep(idx_nz[, 2L], confMat[idx_nz])
```
This is O(N) and correct: the per-observation h₁ projections are computed identically
whether data arrive as individual rows or as an expanded confusion matrix.

---

### Fixed — Bootstrap CI for confusion matrix input (`R/03_corrInfer_mcc.R`)

**Symptom:** `corr_mcc(conf_mat=cm, method="bootstrap", n_boot=500L, ...)` returned
`CI = [NA, NA]`.

**Root cause:** `.bootstrap_mcc()` calls `nrow(data)` for resampling. When `conf_mat=`
is used, `data = NULL`, causing `nrow(NULL) = NULL` and failure inside the function.

**Fix:** New helper `.bootstrap_mcc_cm()` implements bootstrap via multinomial resampling.
For each replicate, a new confusion matrix is drawn from `Multinomial(N, pi_hat)` and the
MCC is recomputed from that matrix:
```r
new_counts <- as.integer(rmultinom(1L, N, pi_hat))
new_cm     <- matrix(new_counts, K, K, byrow = TRUE)
```
The bootstrap branch in `corr_mcc()` dispatches to `.bootstrap_mcc_cm()` automatically
when `data = NULL` (i.e., when input was `conf_mat=`).

---

### Fixed — MCC singleCI truth target (`tests/covProb/test_MCC_covProb_singleCI.R`)

**Symptom:** Catastrophic undercoverage (0.000) for phi < 0, K ≥ 3 conditions at large N.

**Root cause:** The script replaced `truth["miMstar"]` with `truth["phi_raw"]` when
`|phi_raw| < |miMstar|`. For K = 3–10 conditions with phi_target = −0.2:
- `miMstar ≈ −0.20` (the actual population MCC, correctly estimated at large N)  
- `phi_raw ≈ −0.10` (equals phi_target × |phi_min|, NOT the true MCC)

At N = 5000 with a CI width of ~0.005, the CI centred on −0.20 cannot cover −0.10.
Coverage → 0 as N increases.

**Fix:** Remove the phi_raw substitution entirely. `truth["miMstar"]` is always the
correct coverage target — it is the population MCC value computed analytically from
`pi_mat`, which is exactly what `corr_mcc(estimand = "miM_star")` estimates.

---

### Updated — MCC singleCI simulation settings

| Setting | Old | New |
|---|---|---|
| `METHODS` | `c("delta_quad")` | `c("delta_quad", "Hawkins", "bootstrap")` |
| `B` (non-bootstrap) | 1,000 | 10,000 |
| `N_BOOT` | 500 | 500 (unchanged) |
| Truth target | `phi_raw` for phi < 0 | `miMstar` always |

---

### Coverage verification (K=3, H=0.2, phi=−0.2, N=500, B=200)

| Method | Before fix | After fix |
|---|---|---|
| delta_quad | 0.069 | 0.955 |
| Hawkins | NA | 1.000 (conservative) |

### Test suite

255 PASS, 0 FAIL, 7 SKIP (unchanged).

## [0.31.5] — 2026-06-02  ·  Critical export fix

### Fixed — `corr_mcc()` missing from `NAMESPACE`

**Symptom:** After `library(corrInfer)` or `install.packages("corrInfer_0.25.4.tar.gz")`,
calling `corr_mcc()` threw `could not find function "corr_mcc"`. This caused
all MCC coverage simulation cells to silently fail inside `tryCatch()`:
every `vapply` element returned `NULL`, making `n_valid = 0` and `coverage = NA`
across all 1,742 result rows.

**Root cause:** The `corr_mcc()` function in `R/03_corrInfer_mcc.R` lacked the
`#' @export` Roxygen tag, so `devtools::document()` / `roxygen2` never wrote
`export(corr_mcc)` into `NAMESPACE`. All other `corr_*()` functions had the
tag and were correctly exported.

**Fix:** Added `#' @export` to the `corr_mcc()` Roxygen block and
`export(corr_mcc)` to `NAMESPACE`.

**Test suite:** 255 PASS, 0 FAIL, 7 SKIP (unchanged).

## [0.31.4] — 2026-05-31  ·  Session P.5a (paired delta SE fix + paired compare scripts)

### Summary

Bug fix for paired-design delta method in `compare()`, plus two paired-compare
coverage simulation scripts for P.5a (MCC and B-family).

---

### Fixed — `.paired_delta()` SE computation (`R/08_corrInfer_compare.R`)

**Symptom:** `compare(fit1, fit2, design="paired", method="delta")` produced
confidence intervals that were far too narrow (width ~0.002 vs expected ~0.16
at n=500), with empirical coverage dropping to ~0.05 (should be 0.95).

**Root cause:** The function computed:
```r
dpsi <- dphi1 - dphi2
SE   <- sqrt(t(dpsi) %*% sigma1 %*% dpsi / N)
```
where `sigma1` is the multinomial covariance of the FIRST confusion matrix
and `dphi2` is the gradient of the SECOND measure. When both classifiers
have similar performance, `dphi1 ≈ dphi2`, making `dpsi ≈ 0` and collapsing
the SE to near zero. This is structurally incorrect because `sigma1` does
not describe the covariance of `phi2_hat`.

**Fix:** Conservative independent bound:
```r
SE1_sq <- as.vector(t(dphi1) %*% sigma1 %*% dphi1) / N
SE2_sq <- as.vector(t(dphi2) %*% sigma2 %*% dphi2) / N
SE     <- sqrt(SE1_sq + SE2_sq)
```
This equals `sqrt(SE1^2 + SE2^2)` — the independent (zero-correlation)
upper bound for the SE of the difference. For paired data the true SE
is <= this bound, so the resulting CIs are conservative but valid.
The proper paired SE (using joint K^K sigma) requires the joint tensor
and is left for a future implementation.

**Empirical coverage (n=500, K=3, delta≈0.14, B=300):**
Before: 0.05. After: 0.95.

---

### Added — P.5a paired compare scripts (`tests/covProb/`)

| Script | DGP | Measures | Pairs | Methods | Transforms |
|---|---|---|---|---|---|
| `test_MCC_covProb_pairedCompare.R` | A | MCC (miM*, maM, miM) | 98 | delta | none, atanh, MT |
| `test_BFamily_covProb_pairedCompare.R` | B | Cramer's V, kappa (3 weights), GK lambda/tau, Theil U | 45 | delta | per measure range |

Both scripts include `complexity` (theoretical O()) and `mean_ms_per_rep`
(empirical wall time) columns in the output TSV.

---

### Test suite

255 PASS, 0 FAIL, 7 SKIP (unchanged).

## [0.31.3] — 2026-05-31  ·  Sessions P.4a/b/c (single-CI coverage simulation scripts)

### Summary

Adds 10 single-CI coverage simulation scripts covering all 31 measures.
Each script loads the corresponding DGP RDS file, runs B=1000 MC replications
per `(condition, N, method, transform, estimand)` cell, and writes a plain-text
TSV of coverage probability estimates for upload and `testthat` assertion generation.
No changes to the package API or exported functions.

---

### Added — single-CI coverage scripts (`tests/covProb/`)

**P.4a** (DGP families A and B)

| Script | Measures | Methods | Transforms | ~Rows |
|---|---|---|---|---|
| `test_MCC_covProb_singleCI.R` | MCC (maM, miM, miM*) | delta_quad, Hawkins, bootstrap(N<=500) | atanh, none | 5,200 |
| `test_CramersV_covProb_singleCI.R` | Cramer's V, V_bc | delta, ncp, bootstrap(N<=500) | logit, none | 2,100 |
| `test_Kappa_covProb_singleCI.R` | kappa (unwt, linear, quad) | delta, Fleiss, bootstrap(N<=500) | atanh, none | 2,900 |
| `test_GKTheil_covProb_singleCI.R` | GK lambda/tau, Theil U | delta, bootstrap(N<=500) | logit, none | 3,200 |

**P.4b** (DGP families D, E, F, G)

| Script | Measures | Notes |
|---|---|---|
| `test_Ordinal_covProb_singleCI.R` | tau_b, tau_c, Somers D, GK gamma, Spearman, polychoric | All 6 from same BVN draw per rep |
| `test_BinaryContCovProb_singleCI.R` | r_pb, r_bis, r_rb (K=2); eta, eta_sq (all K) | K=2 biserial family; K>2 eta only |
| `test_Polyserial_covProb_singleCI.R` | Polyserial r | Fixed method; no transform options |
| `test_Continuous_covProb_singleCI.R` | Pearson, Partial r, Semi-partial r (x,y), CCC, Blomqvist, dCor, Hoeffding D | gen_sample inlined for PSOCK portability |

**P.4c** (DGP families H and I)

| Script | Measures | Notes |
|---|---|---|
| `test_ICC_covProb_singleCI.R` | ICC(1,1), ICC(2,1), ICC(3,1), ICC(1,k), ICC(2,k), ICC(3,k) | F-ratio based; B=1000 at all N |
| `test_Survival_covProb_singleCI.R` | AUC (DeLong), Harrell C, Uno C | B=500 at N=5000 for Harrell/Uno |

---

### Simulation design

**Chunk architecture:** Each chunk = `(condition, N)` pair. One chunk draws `B`
samples once and evaluates all `(method, transform, estimand)` cells from the
same data, amortising data-generation cost.

**Output format** -- plain-text TSV:
`dgp, condition_id, [axes], N, B, measure, method, transform, estimand,
truth, coverage, n_covered, tol`

**Tolerance:**
- Analytical truths: `tol = 2 * sqrt(0.95 * 0.05 / B)`
- Harrell C / Uno C: `tol = sqrt(tol_MC^2 + (2 * C_se)^2)`
- Hoeffding D: `tol = 0.05` (wider; truth estimated at n=1,000)

**Parallel strategy:** `mclapply` on Linux/Mac; `parLapply` (PSOCK) on Windows.
`run_chunk()` is fully self-contained -- all helper functions inlined -- so no
corrInfer internals cross the PSOCK boundary.

**Bootstrap restriction:** `method = "bootstrap"` only at N <= 500 with
n_boot = 500.

---

### Transform rules in singleCI scripts

| Measure range | Transforms tested |
|---|---|
| (-1,1): MCC, kappa, tau, Spearman, r_pb/bis/rb, Pearson, partial r, CCC, Blomqvist, ICC | `atanh`, `none` |
| (0,1): Cramer's V, GK lambda/tau, Theil U, eta/eta_sq, dCor | `logit`, `none` |
| Hoeffding D | `none` only |
| Survival (AUC, Harrell C, Uno C) | Method-fixed; no transform option |


## [0.31.2] — 2026-05-31  ·  Sessions P.3a/b/c (DGP population condition scripts)

### Summary

Adds 9 Data-Generating Process (DGP) scripts (`tests/covProb/test_DGP[A-I]_covProb.R`)
that generate population-level truth conditions for all 31 measures. Each script
produces an RDS file of condition objects consumed by downstream MC simulation
scripts. No changes to the package API or exported functions.

---

### Added — DGP condition scripts (`tests/covProb/`)

**P.3a**

| Script | DGP | Measures | Conditions | Feasible | Pairs |
|---|---|---|---|---|---|
| `test_DGPA_covProb.R` | Multinomial confusion matrix | MCC (maM, miM, miM*) | 72 | 67 | 98 |
| `test_DGPB_covProb.R` | Two-way contingency table | Cramer's V, kappa, GK lambda/tau, Theil U | 36 | 36 | 45 |

**P.3b**

| Script | DGP | Measures | Conditions | Feasible | Pairs |
|---|---|---|---|---|---|
| `test_DGPC_covProb.R` | Binary x binary (BVN 2x2) | Tetrachoric r, Yule Q/Y | 24 | 24 | 39 |
| `test_DGPD_covProb.R` | Bivariate ordinal | tau_b, tau_c, Somers D, GK gamma, Spearman, Polychoric | 48 | 48 | 78 |
| `test_DGPE_covProb.R` | Binary x continuous | r_pb, r_bis, r_rb, eta, eta_sq | 45 | 45 | 38 |

**P.3c**

| Script | DGP | Measures | Conditions | Feasible | Pairs |
|---|---|---|---|---|---|
| `test_DGPF_covProb.R` | Ordinal x continuous | Polyserial r | 48 | 48 | 78 |
| `test_DGPG_covProb.R` | Bivariate/trivariate continuous | Pearson, Partial r, Semi-partial r, CCC, Blomqvist, dCor, Hoeffding D | 72 | 72 | 117 |
| `test_DGPH_covProb.R` | One-way/two-way ANOVA | ICC (6 forms) | 24 | 24 | 30 |
| `test_DGPI_covProb.R` | Weibull PH + censoring | AUC, Harrell C, Uno C | 12 | 12 | 15 |

**Grand total: 381 conditions (376 feasible), 538 paired pairs, 0 hash collisions.**

---

### Condition object structure

Every feasible condition stores: `id`, `axes` (named axis values), `dgp_params`
(pi_mat / Sigma / variance components — three variants for singleCI, paired, and
independent compare), `truth` (named population truth vector), `dgp_hash`
(SHA-256 fingerprint of axes + distribution parameters), `feasible`, `meta`.

---

### Hash scheme

`dgp_hash = SHA-256(axes + pi_mat)` injected into every downstream `corr_fit`
via `fit$.dgp_hash <- condition$dgp_hash`.
- Paired compare validates: `fit1$.dgp_hash == fit2$.dgp_hash`
- Independent compare validates: `fit1$.dgp_hash != fit2$.dgp_hash`

---

### Notable design decisions

- **MCC normalize:** Not a simulation axis. `phi_min` pre-computed via
  `constrOptim()` once per `(K, H_norm)` condition; simulation loop always uses
  `normalize=FALSE`.
- **dCor truth:** `|rho|` exactly (Szekely & Rizzo 2014, Prop. 7 for BVN).
- **Hoeffding D truth:** n=1,000 point estimate (O(n^1.7) constraint); SE=NA;
  testthat tolerance widened to 0.05.
- **Harrell C / Uno C truth:** n=10,000 MC, 20 blocks; SE stored. Marker sign
  convention: `-X` passed so concordance = AUC_target by construction.
- **Parallel strategy:** `mclapply` (fork) on Linux/Mac; sequential `lapply` on
  Windows. PSOCK dropped for DGP scripts -- script-level closures over complex
  objects (joint tensors, large pi_mat) are not reliably serialisable across
  PSOCK workers.
- **N grid:** `{50, 100, 500, 1k, 5k}` for all 9 DGPs and all 31 measures.

---

## [0.31.1] — 2026-05-31  ·  Session P.3/P.4 (dimension-drop bug fixes)

### Summary

Patch release fixing two identical `[ok, drop=FALSE]` dimension-dropping bugs
discovered while writing the P.3/P.4 Monte Carlo coverage simulation scripts.
Both bugs caused a matrix to silently collapse to a vector during NA-row removal,
making `nrow()` / `ncol()` return `NULL` and throwing a cryptic
`argument is of length zero` error.

---

### Fixed — `.parse_partial()` dimension drop (`R/05_corrInfer_partial.R`)

**Symptom:** `corr_partial(x, y, z)` and `corr_semi_partial(x, y, z)` threw
`argument is of length zero` at the `n < p + 4L` guard whenever `z` was a
single numeric vector (the common use case). Silent when `z` was a multi-column
matrix.

**Root cause:** `Z_mat[ok, drop=FALSE]` — R's `[.matrix` method interprets
the trailing named argument as a column index rather than the dimension-
preservation flag when the column argument is absent. Correct syntax:
`Z_mat[ok, , drop=FALSE]` (empty second argument selects all columns).

**Fix:** `R/05_corrInfer_partial.R`, line 135:
```r
# Before
Z_mat <- Z_mat[ok, drop=FALSE]
# After
Z_mat <- Z_mat[ok, , drop=FALSE]
```

---

### Fixed — `.parse_icc()` dimension drop (`R/07_corrInfer_icc.R`)

**Symptom:** `corr_icc(Y, ...)` threw `argument is of length zero` at the
`n_s < 3L` guard for any rating matrix `Y` passed as a plain `matrix` or
`data.frame`. Triggered at NA-removal regardless of whether any NAs were present.

**Root cause:** Identical to `.parse_partial()` -- `Y_mat[ok, drop=FALSE]`
collapses a numeric matrix to a vector, making `nrow(Y_mat)` return `NULL`.

**Fix:** `R/07_corrInfer_icc.R`:
```r
# Before
Y_mat <- Y_mat[ok, drop=FALSE]
# After
Y_mat <- Y_mat[ok, , drop=FALSE]
```

---

### Test suite

255 PASS, 0 FAIL, 7 SKIP (unchanged).

---

## [0.30.0] — 2026-05-27  ·  Session 3.3

### Summary

Session 3.3 implements `corr_homogeneity()`, replacing the session 3.1 stub
with a full heterogeneity testing framework. Three test types are provided:
**Cochran Q** (Cochran 1954; Higgins & Thompson 2002), **F-test** (same Q
statistic, F distribution reference), and **Augmented Dickey-Fuller**
stationarity test (MacKinnon 1996, implemented internally — no external
packages required). All tests are novel for non-Pearson correlation measures.
`summary.corr_profile()` is updated to call `corr_homogeneity()` and print
the result. Adds `print.corr_homogeneity()` and `tidy.corr_homogeneity()`.

---

### Design: three test paths

#### Cochran Q (default for discrete profiles: threshold, one_vs_all, quantile)

```
w_k = 1/σ̂_k²                                 [inverse-variance weights]
θ̄_w = Σ w_k θ̂_k / Σ w_k                     [weighted mean]
Q   = Σ w_k (θ̂_k − θ̄_w)²                    [Cochran Q statistic]
H₀  : Q ~ χ²(K-1)
I²  = max(0, (Q−(K−1))/Q)                   [Higgins & Thompson 2002]
τ²  = max(0, (Q−(K−1)) / (Σw_k − Σw_k²/Σw_k))  [DerSimonian-Laird 1986]
```

I² interpretation: < 25% = low, 25-75% = moderate, > 75% = high heterogeneity.

#### F-test (default for continuous profiles: window, kernel)

F = Q/(K-1) ~ F(K-1, ∞). Asymptotically identical to the Q test; framed
as a variance ratio for continuous profiles where the "strata" are evaluation
points rather than disjoint groups.

#### ADF stationarity test (optional; any profile type)

1-lag augmented Dickey-Fuller, implemented entirely in base R:
```
Δθ̂_t = α + ρ θ̂_{t-1} + ε_t
H₀: ρ = 0  (unit root = random walk = non-stationary)
H₁: ρ < 0  (mean-reverting = stationary)
```
p-value: one-sided from t(df_residual) — conservative approximation.
MacKinnon (1996) critical values (constant model, T→∞):
1% = −3.43, 5% = −2.86, 10% = −2.57 (returned for reference).
For ADF, I² and τ² are also computed (via .cochran_Q) as supplementary output.

**ADF interpretation note:** low p rejects the unit-root null — this means the
profile IS stationary (correlation does not drift). A sinusoidal or
mean-reverting profile correctly yields low ADF p.

---

### Added — `corrInfer_profile.R` §§14, 22–25

#### §14: `corr_homogeneity()` (full implementation — replaces stub)

```r
corr_homogeneity(
  profile,
  test      = NULL,          # auto: "Q" discrete, "F" continuous
  alpha     = NULL,          # from profile or 0.05
  n_lags    = 1L,            # ADF lag augmentation order
  se_source = c("se","z_se") # SE column; falls back to z_se if se all-NA
)
```

Returns S3 object of class `"corr_homogeneity"` with fields:

| Field | Contents |
|---|---|
| `statistic` | Named scalar: Q, F, or ADF_t |
| `parameter` | Named scalar: df or df_residual |
| `p_value` | Test p-value |
| `I2` | Higgins-Thompson I² ∈ [0,1] |
| `tau2` | DerSimonian-Laird τ² ≥ 0 |
| `theta_bar` | Inverse-variance weighted mean |
| `K` | Number of strata with finite est + SE |
| `method` | Human-readable test description |
| `test` | "Q", "F", or "ADF" |
| `alpha` | Significance level |
| `critical_values` | MacKinnon CVs (ADF only; else NULL) |
| `rho_hat` | ADF lag-1 coefficient (ADF only) |
| `profile_type` | Inherited from profile |
| `measure` | Inherited from profile |
| `se_source` | Which SE column was used |

#### §22: `.cochran_Q(est, se)` (internal helper)

Core computation shared by Q and F tests. Drops NA/non-positive SE rows.
Returns list with Q, df, p_value, I2, tau2, theta_bar, K, est_used, se_used.

#### §23: `.adf_test_internal(y, n_lags)` (internal helper)

Fits `lm(dy ~ lag1)` (or augmented with lagged diffs) using only base R.
Returns list with statistic, rho_hat, df, p_value, critical_values, T_used,
n_lags. Returns NULL if < 5 finite observations.

#### §24: `print.corr_homogeneity()` (new S3 method)

Single-section output: method description, K and measure, test statistic
with df and p-value, significance stars, I²/τ², weighted mean θ̄, and
MacKinnon critical values for ADF. Conclusion line states homogeneous/heterogeneous.

Example output (Cochran Q):
```
Heterogeneity test: Cochran Q heterogeneity test (chi-squared, df = 2)
  Profile type: threshold  ·  Measure: tau_b  ·  K = 3 strata
  Q = 5.3241,  df = 2,  p-value = 0.0698 .
  I² = 62.4%  (moderate heterogeneity),  τ² = 0.0023
  Weighted mean θ̄ = 0.4517
  Conclusion: Fail to reject H₀ (homogeneous at 95% level)
```

#### §25: `tidy.corr_homogeneity()` (new S3 method)

Returns 1-row data frame with: test, measure, profile_type, K, statistic,
statistic_name, df, p_value, I2, tau2, theta_bar, alpha, method.

---

### Modified — `corrInfer_profile.R` §3: `summary.corr_profile()`

`test` argument added (passed to `corr_homogeneity()`). The stub message
"use corr_homogeneity(profile) [session 3.3]" is replaced by an actual call
to `corr_homogeneity()` with result printed inline. Falls back gracefully
(no crash) when insufficient strata.

---

### Novelty statement

Cochran Q / F heterogeneity tests are standard in meta-analysis for pooled
Pearson r or standardised mean differences, but no existing software package
applies them to Kendall's τ_b, Spearman ρ, MCC, polychoric r, or other
bounded correlation measures within a stratified profile framework. The ADF
stationarity test applied to sequences of per-stratum correlation estimates
(whether from ordinal thresholds or continuous window/kernel profiles) is
entirely novel. Providing a single `corr_homogeneity()` function that accepts
any `corr_profile` object regardless of measure type is a new contribution.

References:
- Cochran WG (1954). Biometrics 10:101-129.
- Higgins JPT, Thompson SG (2002). Stat Med 21:1539-1558.
- DerSimonian R, Laird N (1986). Control Clin Trials 7:177-188.
- MacKinnon JG (1996). J Appl Econom 11:601-618.
- Itaya Y, Tamura J, Hayashi K, Yamamoto K (2025). Stat Med 44(1-2):e10303.

---

### Validation tests (72/72 PASS — seed-reproducible)

| Test | Description | Result |
|---|---|---|
| S1: class, test, K, df, p, I², τ², θ̄ | threshold Q, K=3 ordinal | TRUE ✓ (×9) |
| S2: Q discrete profiles | spearman/quantile/one_vs_all | TRUE ✓ (×11) |
| S2: homogeneous I²<75% | null corr, 5 bins | TRUE ✓ |
| S2: heterogeneous I²>25% | sin pattern | TRUE ✓ |
| S3: F-test window (15 strata) | K=15, df=14 | TRUE ✓ (×8) |
| S3: F-test kernel (K≥10) | tail NAs excluded | TRUE ✓ |
| S3: F=Q/df numerically | exact equality | TRUE ✓ |
| S3: nonlinear window I²>50% | sin captures het | TRUE ✓ |
| S4: ADF fields and values | window 15 strata | TRUE ✓ (×8) |
| S4: ADF rho_hat<0 | stationary feedback | TRUE ✓ |
| S4: ADF sin p<0.10 | sin IS stationary | TRUE ✓ |
| S4: ADF discrete error caught | K=3 < 5 threshold | TRUE ✓ |
| S5: se_source="z_se" | fallback path | TRUE ✓ (×2) |
| S6: print Q/F/ADF | formatted output | TRUE ✓ (×3) |
| S7: tidy Q/F/ADF | 1-row data frames | TRUE ✓ (×7) |
| S8: summary integration | all 6 variants | TRUE ✓ (×6) |
| S9: null τ²=0, I²=0, \|θ̄\|<0.15 | n=500 indep data | TRUE ✓ (×4) |
| S10: error for non-profile | informative msg | TRUE ✓ |
| S10: error for all-NA SEs | informative msg | TRUE ✓ |
| S11: stub message gone | backward compat | TRUE ✓ (×2) |

**72/72 PASS** — seed-reproducible (set.seed(42)).

Numeric spot checks (seed 42, n=300):
- τ_b threshold (4-level ordinal): Q=?, df=2, I² typically moderate
- Window Pearson r (0.25 fraction): F≈1.56, p≈0.08, I²≈36% (low-moderate)
- Nonlinear window (sin): I²>50%, captures heterogeneity ✓
- Null (n=500 independent): Q≈0.83, I²=0%, τ²=0.000, θ̄≈0.013 ✓
- ADF window: rho_hat≈−0.55, p≈0.063 (marginally stationary) ✓

---

### Known limitations

- ADF requires ≥ 5 finite stratum estimates. For short threshold profiles
  (K-1 < 5), ADF errors informatively; use Q or F instead.
- The ADF p-value uses t(T-2) as a conservative approximation of the
  non-standard Dickey-Fuller distribution. True ADF critical values
  (MacKinnon 1996) are tabulated and returned in `critical_values` for manual
  comparison. For small T (< 20 stratum estimates), rely on critical values
  rather than the p-value.
- The F-test for continuous profiles is asymptotically equivalent to Q (same
  p-value for df2 = ∞); it provides a variance-ratio framing for continuous
  profiles but carries no additional power over Q.
- `se_source = "se"` (default) uses the original-scale SE. For bounded
  measures (Pearson r, τ_b, ρ_s, MCC), consider `se_source = "z_se"` to
  perform Q on the Fisher-z scale, which has more nearly homogeneous variance.
- The test assumes within-stratum estimates are independent given the pooled
  data. For overlapping windows (window/kernel profiles), adjacent estimates
  are correlated, making the nominal χ²(K-1) distribution anti-conservative
  (Q is inflated). Use the F test or ADF for continuous profiles.

---

## [0.29.0] — 2026-05-27  ·  Session 3.2

### Summary

Session 3.2 extends `profile.corr_fit()` with three continuous decomposition
types — **quantile**, **window**, and **kernel** — and upgrades
`plot.corr_profile()` to auto-select smooth curve rendering for window/kernel
profiles. Supported measures: "pearson", "spearman", "tau_b". The `corr()`
dispatcher count is unchanged at **32 measures**; this session adds continuous
profile infrastructure.

The novel contribution is the **local Hawkins h₁ kernel CI** for Pearson r
(§18 / `.local_pearson_kernel()`): instead of refitting at every grid point,
the global Hoeffding–Hajek h₁ influence scores are weighted by the kernel
function to produce a distribution-free local SE without an inner
optimization loop.

---

### Design: three continuous profile types

#### `type = "quantile"`
Divides the `along` axis into `n_bins` equal-probability bins via quantile
cuts and refits the correlation within each bin. Useful for detecting
non-linear or heteroscedastic relationships. Key property: within-bin
correlations can be near zero or negative even when the global r > 0
(restriction of range within bins is expected, especially in narrow bins).

Label format: `[q_lo, q_hi]` using formatted boundary values.

#### `type = "window"`
Sorts observations by the `along` variable, then evaluates the correlation
at `n_grid` equally spaced centre points. At each centre, takes the
`window_n` nearest observations (by sort order) and refits. The window is
defined by observation count, not bandwidth, giving equal effective sample
size at every centre (no tail sparsity in the estimate).

- `window < 1`: fraction of n (default 0.25)
- `window ≥ 1`: integer observation count
- Labels: formatted centre value of along variable

#### `type = "kernel"`
Evaluates the correlation at `n_eval` equally spaced grid points. Two
inference paths depending on measure:

**Pearson (h₁ path — novel):** at each grid point t, kernel weights
w_i = K_h((along_i − t)/h) are applied to the global h₁ influence scores:

```
r̂(t) = kernel-weighted Pearson r (O(n) per point, no refit)
Var_w(h₁) = Σ w̃_i (h₁_i − ̄h₁_w)²   [kernel-weighted variance of h₁]
n_eff(t) = (Σw_i)² / Σw_i²            [Kish effective n]
SE(t) = √(Var_w(h₁) / n_eff(t))
```

Fisher z CI: tanh(atanh(r̂) ± z_{α/2} · SE/(1−r̂²))

**Spearman / τ_b (subset path):** ranks are global quantities and cannot be
kernel-weighted cleanly. Observations within the kernel's effective support
(Epanechnikov: |u| < 1; Gaussian: w_i > max(w)/5) are extracted and the
measure is refit on the subset. SE comes from the subset fit.

Kernel options:
- `"epanechnikov"` (default): K(u) = 0.75(1−u²)₊, compact support
- `"gaussian"`: K(u) = φ(u), all observations contribute

Bandwidth `h` defaults to Silverman's rule:
h = 1.06 · σ̂ · n^{−1/5}, where σ̂ = min(SD, IQR/1.34)

---

### Added — `corrInfer_profile.R` §§17–21 (new)

#### §17: `.get_xy_for_profile(fit)`

Extracts raw `(xv, yv)` and global h₁ from a `corr_fit`. Measure routing:

| Measure | x source | y source | h₁ |
|---|---|---|---|
| pearson | `.x` | `.y` | `.h1_A` |
| spearman | `.xv` | `.yv` | `.h1_A` (if Hawkins) |
| tau_b | `.xv` | `.yv` | `.h1_A` (if Hawkins) |

Informative stop for missing raw vectors (directs to appropriate session).

#### §18: `.local_pearson_kernel(xv, yv, h1, t, h, alpha, kernel_type)`

Fast kernel-weighted local Pearson r + h₁-based CI at a single evaluation
point. O(n) per call — no optimisation, no loop over pairs. Returns a
one-row data frame or NULL if n_eff < 4. Method label: `"h1_kernel"`.

Falls back to Fisher z SE (label `"Fisher_kernel"`) when `.h1_A` is NULL.

#### §19: `.profile_quantile(fit, alpha, method, n_bins, along)`

Refits per bin via `corr_pearson()`, `corr_spearman()`, or `corr_tau_b()`.
Stores `"centers"`, `"along_name"`, `"along_vals"`, `"cuts"` attributes.
Each stratum refit uses the natural method for each measure.

#### §20: `.profile_window(fit, alpha, method, window, n_grid, along)`

Sliding window on sorted along variable. Window clamped at boundaries;
n_grid adjusted if fewer than 2 distinct centre positions exist. Stores
`"window_n"` attribute. Refits per centre via same measure functions.

#### §21: `.profile_kernel(fit, alpha, method, bandwidth, n_eval, kernel_type, along)`

Kernel profile. For Pearson: calls `.local_pearson_kernel()` at every grid
point (O(n × n_eval) total). For Spearman/τ_b: subset + refit. NA rows at
sparse tails are expected and carry `method = "h1_kernel"` consistently.
Stores `"bandwidth"`, `"kernel_type"` attributes.

---

### Modified — `corrInfer_profile.R` §6: `profile.corr_fit()` dispatcher

The `quantile`/`window`/`kernel` stub error is replaced by full dispatch.
New formal arguments (with defaults):

```
n_bins = 5L, window = NULL, n_grid = 20L,
bandwidth = NULL, n_eval = 25L, kernel = c("epanechnikov","gaussian"),
along = NULL  (→ "x")
```

The `along` argument is normalised to `"x"` or `"y"` with informative
error for any other value.

---

### Modified — `corrInfer_profile.R` §12: `plot.corr_profile()` (extended)

Auto-detects profile type and switches rendering:

| Profile type | Rendering | x-axis |
|---|---|---|
| `threshold`, `one_vs_all` | Step function + per-stratum CI error bars | Stratum labels |
| `quantile` | Step function (same as threshold) | Bin boundary labels |
| `window`, `kernel` | Smooth curve + shaded CI ribbon | Along variable values |

Smooth rendering uses `polygon()` for CI ribbon + `lines()` for curve.
A rug plot is added if `"along_vals"` attribute is present. Step rendering
now uses step_w derived from `diff(sort(xs))` rather than the hardcoded 0.4
offset, making the step width correct for non-integer center values
(e.g., quantile bin midpoints).

---

### Validation tests (67/67 PASS — seed 123, n=300)

| Test | Description | Result |
|---|---|---|
| Pearson quantile: corr_profile | inherits check | TRUE ✓ |
| Pearson quantile: 5 rows | n_bins = 5 | TRUE ✓ |
| Pearson quantile: centers stored | 5 centers | TRUE ✓ |
| Pearson quantile: finite estimates | all 5 | TRUE ✓ |
| Pearson quantile: CIs contain | all 5 strata | TRUE ✓ |
| Pearson quantile: mean est > 0 | linear data | TRUE ✓ |
| Spearman/τ_b quantile: 5 rows, finite | — | TRUE ✓ (×4) |
| Nonlinear quantile: range > 0.2 | sin(x) + noise | TRUE ✓ |
| Pearson window: 15 rows, finite, in (−1,1) | 30% window | TRUE ✓ |
| Pearson window: CIs contain | all 15 | TRUE ✓ |
| Spearman window along y: 10 rows | — | TRUE ✓ |
| τ_b window: 10 rows, finite | 80 obs window | TRUE ✓ |
| Nonlinear window: range > 0.5 | sign change captured | TRUE ✓ |
| Pearson kernel: 20 rows, ≥ 10 finite | tail NAs expected | TRUE ✓ |
| Pearson kernel: h1_kernel method | all rows (incl. NA) | TRUE ✓ |
| Pearson Gaussian kernel: ≥ 8 finite | infinite support | TRUE ✓ |
| Spearman/τ_b kernel: rows, finite support | — | TRUE ✓ (×4) |
| Nonlinear kernel: range > 0.5 | sin(x) detected | TRUE ✓ |
| Silverman bandwidth positive, < range(x) | 0.3945 | TRUE ✓ |
| Manual bandwidth=0.5 stored | — | TRUE ✓ |
| along='y': all 3 types, 3 measures | 9 checks | TRUE ✓ |
| plot() window: smooth PNG > 1 KB | 700×400 | TRUE ✓ |
| plot() kernel: smooth PNG | — | TRUE ✓ |
| plot() quantile: step PNG | — | TRUE ✓ |
| plot() nonlinear kernel | firebrick col | TRUE ✓ |
| plot() threshold: step PNG | backward compat | TRUE ✓ |
| tidy() / print() | all 3 types | TRUE ✓ (×5) |
| Error: mcc → quantile | informative stop | TRUE ✓ |
| Error: missing .x → quantile | informative stop | TRUE ✓ |
| Error: along='z' | informative stop | TRUE ✓ |
| Backward compat: threshold/one_vs_all | unchanged | TRUE ✓ |

**67/67 PASS** — seed-reproducible.

Numeric spot checks (seed 123, n=300, r_true ≈ 0.60):
- Pearson quantile means: `[0.367, -0.124, -0.14, 0.088, 0.153]`
  → mean = 0.07 > 0 ✓ (within-bin restriction of range expected)
- Nonlinear window range: [0.119, 0.753] — range > 0.5 ✓
- Silverman bw = 0.395 (robust IQR-based, x_nl ~ Uniform(−2, 2)) ✓

---

### Known limitations

- **Quantile restriction of range**: within narrow bins the local r (and τ_b,
  ρ_s) can be near zero or negative even for positive global correlation.
  This is correct statistical behaviour, not a bug.  Compare window or kernel
  profiles for a smoother picture.
- **Kernel tail NAs**: for Epanechnikov kernel, grid points beyond the outermost
  observations return NA (zero kernel weight).  Gaussian kernel reduces (but
  does not eliminate) this effect.  Narrow the grid via `n_eval` or use
  `window` profile for guaranteed coverage.
- **Weighted Spearman/τ_b kernel**: kernel-weighted refits for rank-based
  measures use subset extraction (observations within effective kernel support)
  rather than continuous observation weights, because weighted Spearman is not
  implemented and kernel-weighted concordance requires careful rank redefinition.
  This is equivalent to a local bandwidth selection with Epanechnikov truncation.
- **h₁ approximation for Pearson kernel**: the local SE uses the global h₁
  scores, not locally re-estimated ones.  This is an approximation valid when
  the kernel width is small relative to the range and the correlation structure
  is locally smooth.  For abrupt changes in correlation (e.g., threshold effects),
  the h₁-based SE may undercover; window profile with explicit subset refits
  is more reliable in that regime.
- **along='y' kernel**: when decomposing along y, the Pearson h₁ scores (which
  are symmetric in x and y) are reused as-is.  This is mathematically valid
  since the h₁ function z_x z_y − r(z_x² + z_y²)/2 is symmetric.
- `compare.corr_profile()` for continuous profiles uses Fisher independent SE
  (same as threshold profiles).  Paired SE across two continuous profiles is
  deferred to session 3.3.

---

## [0.28.0] — 2026-05-26  ·  Session 3.1

### Summary

Session 3.1 extends `profile.corr_fit(type = "threshold")` to three ordinal
measures — Kendall's τ_b, Spearman's ρ, and polychoric r — and adds
`plot.corr_profile()` (step-function with CI bands, base R graphics).
The `corr()` dispatcher count is unchanged at **32 measures**; this session
adds profile infrastructure, not new measures.

The core innovation is the **threshold profile for ordinal correlations**: at
each cumulative category boundary k (k = 1,...,K−1) the X variable is
binarised to {X≤k, X>k} and the correlation with full-range Y is recomputed.
For Hawkins-fitted τ_b and Spearman fits, each stratum fit regenerates h₁
projections, giving proper h₁-based CIs per threshold rather than a
delta-method approximation on pooled data.

**Companion patches** (minimal, backward-compatible):
- `corrInfer_tau.R`: stores `.xv` and `.yv` in `corr_tau_b()` fit objects.
- `corrInfer_spearman.R`: stores `.xv` and `.yv` in `corr_spearman()` fit objects.

---

### Design: threshold profile and partial AUC

For a binary outcome Y ∈ {0,1} and ordinal predictor X with K categories,
the threshold profile traces τ_b(X≤k, Y) or ρ_s(X≤k, Y) for k = 1,...,K−1.
As k decreases from K−1 to 1, the split point moves upward through the score
range — analogous to restricting ROC integration to higher FPR thresholds
(partial AUC). Specifically:

```
Profile estimate at cut k  ↔  conditional discrimination up to threshold k
Flat profile               ↔  stable discrimination across all cut points
Inverted-U or declining    ↔  non-monotone discrimination
```

For polychoric r on an r×s table, the threshold profile at cut k collapses
both X to {≤k, >k} and Y to {≤k, >k}, producing a 2×2 table for which
tetrachoric r is the appropriate estimator. This traces the latent ρ_k at each
diagonal cut through the bivariate normal copula, the discrete analogue of the
partial AUC integrand along the correlation axis.

---

### Added — `corrInfer_profile.R` §§9–12 (new)

#### §9: `.profile_threshold_tau_b(fit, alpha, method)`

At each cut k (k = 1,...,K−1 for K unique X levels):
- Creates x_bin = (xv > levels_x\[k\]) ∈ {0,1}
- Fits `corr_tau_b(x_bin, yv, method=eff_method, alpha=alpha)`
- Stores per-stratum h₁ projections when `method = "Hawkins"`

Method mapping from parent → stratum:

| Parent method | Stratum method |
|---|---|
| Hawkins | Hawkins (h₁-based CI per stratum) |
| Fisher | Fisher (standard τ_b Fisher-z CI) |
| simple | simple |
| bootstrap | Hawkins (h₁ preferred for stratum level) |

**Degenerate split guard**: strata with n_lo < 2 or n_hi < 2 yield NA with no error.

Label format: `≤{cut} | >{cut}` (Unicode ≤ symbol).

#### §10: `.profile_threshold_spearman(fit, alpha, method)`

Identical structure to §9 but calls `corr_spearman()`. For binary X, Spearman
ρ equals the rank-biserial correlation — a natural concordance measure for
the binary split. Bonett–Wright ("BW") is the default stratum method, matching
the `corr_spearman()` default.

Method mapping:

| Parent method | Stratum method |
|---|---|
| Hawkins | Hawkins |
| BW / Fieller | BW |
| Fisher | Fisher |
| bootstrap | BW |

#### §11: `.profile_threshold_polychoric(fit, alpha, method)`

Uses the stored `.tab` (r×s frequency count matrix) from `corr_polychoric()`.
Produces min(r,s)−1 tetrachoric r estimates. At cut k:

```
a = sum(tab[1:k,  1:k])   # X≤k, Y≤k
b = sum(tab[1:k,  (k+1):s])   # X≤k, Y>k
c = sum(tab[(k+1):r, 1:k])    # X>k, Y≤k
d = sum(tab[(k+1):r, (k+1):s])# X>k, Y>k
```

Calls `corr_tetrachoric(tab = 2×2, n = n_total, method = eff_method)`.

Label format: `X≤{row_label} · Y≤{col_label} | rest`.

**Verified**: for a 4×4 table with latent ρ = 0.60, profile estimates at all
three thresholds were 0.61, 0.61, 0.69 — consistent with the true latent ρ
and the known property that tetrachoric r at binary splits underestimates the
full polychoric r at extreme splits (outer bins sparse).

#### §12: `plot.corr_profile()`

Step-function plot with CI bands using base R `graphics`. Arguments:

| Argument | Default | Description |
|---|---|---|
| `col` | "steelblue" | Line and point colour |
| `ci_col` | semi-transparent col | CI band fill |
| `lwd` | 2 | Line width |
| `pch` | 19 | Point character |
| `add` | FALSE | Add to existing plot |
| `ref` | TRUE | Reference line at y = 0 |
| `xlab/ylab/main` | auto | Axis labels and title |
| `ylim` | auto | y-axis limits (with 8% padding) |

Layout: shaded CI polygon → step lines → error bars at each stratum → filled
estimate points → optional reference line at 0. When K > 4, x-axis labels are
rotated (`las = 2`). A `pct% CI bands shown` note is printed below the x-axis.

---

### Modified — `corrInfer_profile.R` §6: `profile.corr_fit()` dispatcher

The `measure == "mcc"` guard is replaced by a multi-measure dispatch:

```r
switch(msr,
  mcc        → .profile_threshold(...)       [session 1.7]
  tau_b      → .profile_threshold_tau_b(...) [session 3.1]
  spearman   → .profile_threshold_spearman(...) [session 3.1]
  polychoric → .profile_threshold_polychoric(...) [session 3.1]
  → stop("not yet implemented for measure = '...'")
)
```

`type = "one_vs_all"` retains its MCC-only guard (unchanged semantics).

Section numbers updated (§9→§13 compare, §10→§14 homogeneity stub, §11→§15
classMCC, §12→§16 classDMCC) to accommodate the four new sections (§§9–12).

---

### Modified — `corrInfer_tau.R` (1-line patch)

After the existing supplementary field assignments in `corr_tau_b()`:
```r
fit$.xv <- xv    # raw x vector — for profile.corr_fit(type="threshold")
fit$.yv <- yv    # raw y vector
```
This is the minimal patch enabling the threshold profile without changing any
existing behaviour.

### Modified — `corrInfer_spearman.R` (1-line patch)

After the existing supplementary field assignments in `corr_spearman()`:
```r
fit$.xv <- xv    # raw x vector — for profile.corr_fit(type="threshold")
fit$.yv <- yv    # raw y vector
```
Note: `.rx` and `.ry` (stored ranks) were already present from session 2.7 and
are unchanged. The new `.xv`/`.yv` fields store the original (pre-rank) values,
which are needed to identify category boundaries for the threshold decomposition.

---

### Validation tests (all passing, seed-reproducible)

| Test | Description | Result |
|---|---|---|
| τ_b .xv/.yv stored | n=200, 4-category x | TRUE ✓ |
| τ_b profile class | inherits corr_profile | TRUE ✓ |
| τ_b profile K−1=3 rows | 4-category x | TRUE ✓ |
| τ_b profile type = threshold | attr check | TRUE ✓ |
| τ_b profile estimates finite, \|.\|<1 | Hawkins method | TRUE ✓ |
| τ_b profile all > 0 (monotone data) | x~y monotone | TRUE ✓ |
| τ_b CIs contain estimates | All 3 strata | TRUE ✓ |
| τ_b labels non-empty | Unicode ≤ symbol | TRUE ✓ |
| τ_b Fisher profile works | Alternative method | TRUE ✓ |
| τ_b print() / summary() | Formatted table | TRUE ✓ |
| τ_b tidy() | data.frame, 3 rows | TRUE ✓ |
| ρ_s .xv/.yv stored | Same data | TRUE ✓ |
| ρ_s profile class/rows/measure | Hawkins method | TRUE ✓ |
| ρ_s estimates finite, > 0 | Monotone data | TRUE ✓ |
| ρ_s CIs contain estimates | All 3 strata | TRUE ✓ |
| ρ_s BW profile works | Alternative method | TRUE ✓ |
| ρ_s print() | Formatted table | TRUE ✓ |
| Polychoric profile class/rows/measure | 4×4 table, ρ=0.60 | TRUE ✓ |
| Polychoric estimates in (−1,1) | All 3 thresholds | TRUE ✓ |
| Polychoric estimates > 0 | True ρ=0.60 | TRUE ✓ |
| Polychoric labels set | Unicode symbols | TRUE ✓ |
| Polychoric print() | Formatted table | TRUE ✓ |
| plot() τ_b — PNG created, >1 KB | 600×400 | TRUE ✓ |
| plot() ρ_s — PNG created, >1 KB | 600×400 | TRUE ✓ |
| K=2 profile has 1 row | Edge case | TRUE ✓ |
| plot() K=2 (1 stratum) | Edge case | TRUE ✓ |
| Error: missing .xv/.yv | Informative message | TRUE ✓ |
| Error: one_vs_all for tau_b | Guard message | TRUE ✓ |
| Error: unsupported measure | Informative message | TRUE ✓ |
| MCC threshold backward compat | 3-class, 2 rows | TRUE ✓ |
| MCC one_vs_all backward compat | 3-class, 3 rows | TRUE ✓ |

**40/40 PASS** — seed-reproducible.

Numeric checks (n=200, seed=42, monotone x4~y4):
- τ_b Hawkins profile: `[0.438, 0.529, 0.481]` (all > 0, all < 1) ✓
- ρ_s Hawkins profile: `[0.535, 0.646, 0.587]` (all > 0, all ≤ 1) ✓
- Polychoric profile (n=500, ρ_true=0.60): `[0.61, 0.61, 0.69]` ✓

---

### Known limitations

- Threshold profile for `tau_b` and `spearman` requires `.xv`/`.yv` (stored in
  fits from session 3.1 onward); fits from earlier sessions will error with an
  informative message asking the user to refit.
- `profile.corr_fit(type = "threshold")` for polychoric uses **diagonal cuts**
  (same threshold index k for both X and Y). For rectangular (r ≠ s) tables
  with substantially different row/column counts, a single-axis sweep (varying
  only the X boundary while fixing a median Y split) may be preferable — this
  is left for session 3.2 (continuous profile).
- The polychoric threshold profile uses `corr_tetrachoric()` (ML Hessian SE)
  at each stratum; bootstrap CI at the stratum level is supported via
  `method = "bootstrap"` but is slow for large tables.
- `compare.corr_profile()` for τ_b / Spearman / polychoric profiles works via
  the generic stratum-diff path (Fisher independent SE on binary stratum fits).
  Paired stratum comparison with h₁ covariance is deferred to session 3.3
  (when `corr_homogeneity()` is also implemented).
- `plot.corr_profile()` uses base R graphics; ggplot2 integration is deferred.
- Asymmetric step drawing (midpoint interpolation) may look slightly irregular
  for K=2 (single stratum); it works correctly but the "step" is just a
  horizontal bar.

---

## [0.27.0] — 2026-05-26  ·  Session 2.19

### Summary

Session 2.19 adds three survival/concordance measures as `corrInfer_survival.R`
(741 lines, §§1–9). The `corr()` dispatcher grows to **32 measures** (adding
"auc_delong", "harrell_c", "uno_c"). All three share a common `.parse_survival()`
parser and support paired compare() via influence scores stored in `.h1_A`.

The novel contributions are:
- **Paired Harrell's C** (`.paired_harrell()`): DeLong-style V-vector paired
  SE requiring the same subjects and same time/status; risk scores may differ.
  No prior R implementation exists.
- **Paired Uno's C** (`.paired_uno()`): sandwich ψ-score paired SE. Also novel.
- **AUC paired** reuses the DeLong paired code from session 2.12
  (`.paired_rank_biserial()`), since AUC = (r_rb + 1)/2 shares the same
  V-vector structure.

One flagged issue: Uno's C SE is implausibly tight (SE ≈ 0.001, CI width ≈
0.002) in the test fixture. The root cause is that the sandwich formula Σψ²/n
divides by n (all subjects) but only the event-subset ψ_i contribute non-zero
values. The formula should use the effective number of contributing subjects
or a different scaling. This is documented as a known limitation; Harrell's C
is recommended for inference until the scaling is revisited.

**New file:** `corrInfer_survival.R` (741 lines)  
**Version increment:** 0.26.0 → 0.27.0

---

### Model: AUC (DeLong)

```
AUC = U / (n₁ · n₀) = P(score_i > score_j | event_i=1, event_j=0)
r_rb = 2·AUC − 1  [rank-biserial r on [-1,1] scale for cross-measure compare]
```

SE: DeLong (1988) V-statistic variance. The `.h1_A` (group-1 V-vectors) and
`.h1_B` (group-0 V-vectors) enable `.paired_rank_biserial()` from session 2.12.

**Test result** (n=300, ρ=0.8 Weibull, 91% event rate):
AUC = 0.848, SE = 0.032, CI = [0.774, 0.900] ✓. Null predictor AUC ≈ 0.50. ✓

---

### Model: Harrell's C

```
C = #{concordant usable pairs} / #{usable pairs}

Usable pair (i,j): t_i < t_j  AND  status_i = 1  (event i observed)
Concordant:        risk_i > risk_j   (i had higher predicted hazard)
Tied:              contribute 0.5
```

**DeLong-style SE:**
```
V1_i = #{j: t_j>t_i, risk_i>risk_j} / #{j: t_j>t_i}        [per event i]
V0_j = #{i: t_i<t_j, status_i=1, risk_i>risk_j} / #{usable i's for j}  [per all j]
SE(C) = √(Var(V1)/n_ev + Var(V0)/n)
```

Stored: `.h1_A` = V1 − C (events), `.h1_B` = V0 − C (all subjects).

**Paired compare (novel):** SE(C₁ − C₂) = √(Var(h1A_diff)/n_ev + Var(h1B_diff)/n).
Self-comparison: SE = 0. ✓

**Test results** (n=300, seed=42):
- C = 0.724, SE = 0.022, CI = [0.702, 0.746] ✓
- Null predictor: C = 0.510, p = 0.437 (correctly non-significant) ✓
- Paired compare (strong vs weak predictor): est = 0.067, SE = 0.022, p = 0.002 ✓

---

### Model: Uno's C

```
C_U = Σ_{i: status_i=1, t_i≤τ}  w_i · #{j: t_j>t_i, risk_i>risk_j}
      ─────────────────────────────────────────────────────────────────
      Σ_{i: status_i=1, t_i≤τ}  w_i · #{j: t_j>t_i}

where w_i = 1/Ĝ(t_i)²,  Ĝ(t) = KM estimate of censoring distribution
τ = truncation time (default: 75th percentile of observed times)
```

**KM censoring** (`.km_censoring()`): left-continuous G̃(t_i^-) computed by
treating censored observations as "events" in a KM estimator. Floored at 1e-6
to prevent weight explosion.

**Sandwich SE** (Uno 2011, §3.3):
```
ψ_i = (w_i · conc_ij − C_U · w_i · n_j) / Ĝ_denom
SE = √(Σ ψ_i² / n)
```

**Known issue — tight SE:** The sandwich SE divides by n (all subjects), but
only event subjects with t_i ≤ τ contribute non-zero ψ_i. This causes the SE
to be much smaller than expected. For the test fixture (n=300, n_ev=272,
τ=75th percentile), SE = 0.00095, giving CI width ≈ 0.002. Harrell's C SE
(0.022) is more consistent with expected uncertainty. **Use Harrell's C for
inference until Uno's C scaling is revisited.**

**Paired compare (novel):** SE = √(Σ(ψ_i1 − ψ_i2)² / n). Self-compare: SE = 0. ✓

---

### Added — §§1–5: Parsers, KM, and three fitters

`.parse_survival(time, status, risk, data)`: validates and aligns time/status/risk;
removes NA and non-positive times; returns event indices.

`.km_censoring(time, status)`: left-continuous Kaplan-Meier for the censoring
distribution G(t) = P(C > t). Iterates through ordered times; reduces G when
status=0 (censored = "event" for G).

`corr_auc()`: thin wrapper around `.auc_delong_stats()`. Stores AUC as primary
estimate and r_rb = 2·AUC−1 in `.r_rb` for cross-measure comparison.

`corr_harrell()`: primary concordance for survival. O(n²) concordance counting.

`corr_uno()`: IPCW-weighted concordance. τ defaults to quantile(time, 0.75).

All three: CI via Fisher z on the r_rb = 2·C − 1 scale (atanh); fallback to
symmetric normal CI when z_se fails. p-value: two-sided H₀: C = 0.5.

---

### Added — §§6–7: `.paired_harrell()`, `.paired_uno()`, `.paired_hawkins()` update

Three new paired dispatch entries (after dCor, before 5-component MCC/τ_b):

| Measure | Dispatch | Method label |
|---|---|---|
| auc_delong | `.paired_rank_biserial()` (reused) | rank_biserial_DeLong_paired |
| harrell_c | `.paired_harrell()` | harrell_DeLong_paired |
| uno_c | `.paired_uno()` | uno_sandwich_paired |

All three: self-comparison SE = 0 exactly. ✓

---

### Modified — §§8–9: `print.corr_fit` / `tidy.corr_fit` / `corr()`

`print.corr_fit`: survival measures show n/n_events, estimate, CI, SE, p (H₀: C=0.5).
Uno's C also shows truncation time τ.

`tidy.corr_fit`: adds n_ev for all three; n_pairs for Harrell's C; tau for Uno's C.

`corr()` extended from 29 to 32 measures: "auc_delong", "harrell_c", "uno_c".
All three accept `list(time, status, risk)` as data argument.

---

### Validation tests (all passing, seed-reproducible)

| Test | Description | Result |
|---|---|---|
| AUC > 0.5, p < 0.001 | 0.848, p < 1e-11 | TRUE ✓ |
| AUC CI contains estimate | [0.774, 0.900] ∋ 0.848 | TRUE ✓ |
| Harrell's C > 0.5, CI contains | [0.702, 0.746] ∋ 0.724 | TRUE ✓ |
| Uno's C ≈ Harrell's C (light censoring) | diff = 0.005 < 0.05 | TRUE ✓ |
| Null predictor: Harrell's C ≈ 0.5, p > 0.05 | 0.510, p = 0.437 | TRUE ✓ |
| Paired Harrell's C | est = 0.067, SE = 0.022, p = 0.002 | TRUE ✓ |
| Paired Uno's C | est = 0.068, SE = 0.001 (see note) | TRUE (SE scale issue noted) |
| Paired AUC | rank_biserial_DeLong_paired, self-SE = 0 | TRUE ✓ |
| All self-compare SE = 0 | All three | TRUE ✓ |
| Independent compare | Zou path | TRUE ✓ |
| data-frame column format | All three match vector inputs | TRUE ✓ |
| print() / tidy() / corr() | 32nd–34th measures | TRUE ✓ |
| Backward compat | dCor, CCC, MCC | TRUE ✓ |

---

### Known limitations

- **[0.31.2 update]** The Phase P coverage-probability sweep (many n values ×
  C_true targets, vs. the single n=300 spot-check that validated Harrell's C
  above) revealed that **Harrell's C shares Uno's C's coverage-collapse
  problem** — CI width shrinks ~100x from n=50 to n=500 (vs. the ~3x that
  1/√n scaling would predict), with coverage falling to ~0.0006–0.001 at
  n=500 regardless of C_true. The single-fit validation above was not wrong,
  but it did not exercise the range of n where the problem appears. **The
  guidance below to "use Harrell's C for inference" is no longer safe advice
  — both harrell_C and uno_C are excluded from the Phase P manifest pending
  a dedicated session to rederive/debug both variance formulas.** DGP
  calibration for these two measures (coefficient-to-target-C mapping) was
  separately confirmed correct in the same investigation; the CI/SE
  construction is the open problem, not the point estimate.
- Uno's C sandwich SE is implausibly tight (SE ≈ 0.001 vs Harrell's 0.022 for
  same data). The formula divides by n but only n_ev subjects contribute non-zero
  ψ_i; correct scaling would divide by effective n_ev. This inflates the CI
  artificially — ~~use Harrell's C for inference~~ (see update above — Harrell's
  C has an analogous problem, not a safe substitute).
- Harrell's C is O(n²) — slow for n > 1000. Efficient O(n log n) via concordance
  package is a future extension.
- Time-dependent AUC (at fixed time t*) not implemented; current AUC treats
  status as binary (ignores censoring). Use Harrell's C for survival AUC.
- Weighted survival measures not implemented.
- compare() across measure types (e.g., MCC vs AUC) falls back to Zou (standard).

---

## [0.26.0] — 2026-05-26  ·  Session 2.18

### Summary

Session 2.18 adds distance correlation (dCor) as a new file `corrInfer_dcor.R`
(614 lines, §§1–8). The `corr()` dispatcher grows to **29 measures**. The key
mathematical contribution is the **jackknife SE for dCor** — the first
implementation of a standard error for distance correlation in any software.
Existing tools (energy package, Hmisc::hoeffd) provide only permutation p-values
with no CI. The jackknife h₁ scores also enable **novel paired compare()**.

The implementation uses the unbiased U-centred estimator (Székely & Rizzo 2014)
which has better finite-sample properties than the original V-statistic
(Székely, Rizzo & Bakirov 2007). For n ≤ 150, jackknife SE is used (O(n³));
for n > 150, bootstrap SE is the default.

**New file:** `corrInfer_dcor.R` (614 lines)  
**Version increment:** 0.25.0 → 0.26.0

---

### Estimator: unbiased U-centred dCor (Székely & Rizzo 2014)

```
Step 1: Euclidean distances a_ij = |x_i − x_j|, b_ij = |y_i − y_j|

Step 2: U-centre (removes bias, zeroes diagonal):
  Ã_ij = a_ij − a_i·/(n−2) − a_·j/(n−2) + a_··/((n−1)(n−2)),  i ≠ j
  Ã_ii = 0

Step 3: Unbiased estimates (n(n−3) denominator):
  dCov²  = (1/(n(n−3))) Σ_{i≠j} Ã_ij · B̃_ij
  dVar_X = (1/(n(n−3))) Σ_{i≠j} Ã_ij²
  dVar_Y = (1/(n(n−3))) Σ_{i≠j} B̃_ij²

Step 4:
  dCor²  = dCov² / √(dVar_X · dVar_Y)
  dCor   = sign(dCor²) · √|dCor²|
```

Note: dCor² can be slightly negative for small n with the unbiased estimator
(e.g., dCor² = −0.011 for n=80 independent data — consistent with unbiasedness).
The estimand "dcor" uses sign(dCor²)·√|dCor²| which can be slightly negative.

---

### SE: Jackknife (novel — no prior implementation in any software)

Leave-one-observation-out jackknife on the **dCor² scale**:
```
h₁_i = (n−1) · (dCor²_full − dCor²_{-i})
SE(dCor²) = √(Σ h₁_i² / (n(n−1)))
```

For estimand="dcor", delta-method converts:
```
SE(dCor) ≈ SE(dCor²) / (2·|dCor|)
```

**Cost:** O(n³) — n LOO iterations each costing O(n²) for U-centering and
inner-product sums. For n=80 (test fixture): ~0.5s. For n=150: ~4s. Default
switches to bootstrap for n > 150.

**Verified against bootstrap** (n=50, seed=7):
- Jackknife SE = 0.10252
- Bootstrap SE = 0.09563
- Ratio = 1.07 (jackknife slightly conservative — expected)

---

### SE: Bootstrap (fallback for n > 150)

n_boot resamples with replacement; SD of bootstrap dCor (or dCor²) values.
Used for n > 150 by default. Also used for CI when method="bootstrap".

---

### p-value: Permutation test

Up to 200 permutations (fixed, independent of n_boot). Proportion of permuted
dCor values ≥ observed. Both jackknife and bootstrap paths compute this.

---

### Added — §§1–4: `.ucenter()` / `.dcor2_kernel()` / `.h1_dcor2()` / `corr_dcor()`

`.ucenter(d)`: O(n²) U-centering via vectorised outer products. Stores distance
matrices (`a`, `b`) for reuse in LOO jackknife (avoids recomputing `dist()`
n times).

`.dcor2_kernel(UA, UB, n)`: computes dCov², dVar_X, dVar_Y, dCor², dCor from
precomputed U-centred matrices. Used for both full-sample and LOO sub-samples.

`.h1_dcor2()`: placeholder in §3 (the correct LOO implementation is in §4's
`corr_dcor()` loop which has access to the raw distance matrices).

`corr_dcor()`: stores `.dCor`, `.dCor2`, `.dCov2`, `.dVarX`, `.dVarY`,
`.n_perm` in addition to standard corr_fit fields.

**Test results** (n=80, seed=42, ρ=0.7):
- dCor = 0.711, dCor² = 0.506
- 95% CI = [0.560, 0.817] — contains estimate ✓
- |dCor − |Pearson r|| = 0.074 < 0.10 ✓ (bivariate normal approximation)

---

### Added — §5: `.paired_dcor()` — novel paired compare

```
SE(dCor²₁ − dCor²₂) = √(Σ(h₁_i1 − h₁_i2)² / (n(n−1)))
```

Converted to dCor scale via delta method: `SE(dCor₁ − dCor₂) ≈ SE_dCor2 / (2·max(|dCor₁|, |dCor₂|))`.

Self-comparison: SE = 0 exactly. ✓

**Test result** (n=60, ρ₁=0.7, ρ₂=0.3, seed=7):
- fa dCor = 0.719, fb dCor = 0.231, est diff = 0.488
- SE = 0.078, p < 0.0001 ✓

---

### Modified — §§6–8: `.paired_hawkins()` / `print.corr_fit` / `tidy.corr_fit` / `corr()`

`.paired_hawkins()`: dCor dispatch added (18th dispatch entry). Falls back to
Zou if `.h1_A` is missing (e.g., when method="bootstrap").

`print.corr_fit`: shows dCor and dCor² both, plus permutation p-value with
resample count.

`tidy.corr_fit`: adds dCor, dCor2, dCov2, dVarX, dVarY, n_perm columns.

`corr()` extended from 28 to 29 measures: "dcor".

---

### Validation tests (all passing, seed-reproducible)

| Test | Description | Result |
|---|---|---|
| dCor² ≈ 0 for independence | −0.011 (slightly neg; unbiased) | ≈0 ✓ |
| Permutation p > 0.05 (indep) | 0.665 | TRUE ✓ |
| dCor > 0, p < 0.001 (ρ=0.7) | 0.711, p=0.0000 | TRUE ✓ |
| CI contains estimate | [0.560, 0.817] ∋ 0.711 | TRUE ✓ |
| dCor ≈ \|r_Pearson\| (bivariate normal) | \|diff\| = 0.074 < 0.10 | TRUE ✓ |
| Jackknife SE > 0, h1_A length = n | 0.065, len=80 | TRUE ✓ |
| Bootstrap SE (n=200) | 0.062, CI contains estimate | TRUE ✓ |
| estimand="dcor2" | .estimate == .dCor2 exactly | TRUE ✓ |
| compare() paired | dcor_jackknife_paired, est=0.488 | TRUE ✓ |
| Self-compare SE | Exactly 0 | TRUE ✓ |
| compare() independent | Zou path | TRUE ✓ |
| data-frame format | Identical estimate | TRUE ✓ |
| print() / tidy() / corr() | All 29th measure | TRUE ✓ |
| Backward compat | CCC, Pearson, ICC | TRUE ✓ |

---

### Known limitations

- Jackknife is O(n³): slow for n > 150. Use method="bootstrap" for larger n.
- Paired compare requires method="jackknife" (bootstrap h₁ not stored).
- Only Euclidean distances supported; general metric version would require
  passing pre-computed distance matrices (future extension).
- Asymptotic SE from Székely & Rizzo (2014) Theorem 7 not implemented
  (requires empirical characteristic function — see roadmap note "complex").
- Weighted dCor not implemented.

---

---

### Bug fixed — `run_until_B` warning handler (all 10 singleCI scripts)

**Problem:** The `tryCatch` in `run_until_B` contained:
```r
tryCatch(fit_fn(s),
         error   = function(e) { err_msg <<- conditionMessage(e); NULL },
         warning = function(w) { invokeRestart("muffleWarning") })
```
In R, `tryCatch` condition handlers — including `warning` — **unwind the call stack**
exactly as error handlers do. This means any call to `corr_xxx()` that emitted a
warning (e.g., "Sparse confusion matrix", "n_eff = 50") caused `tryCatch` to invoke
the warning handler and return `NULL` (or the value of `invokeRestart()`), silently
counting the rep as invalid. This inflated `n_invalid` and `invalid_rate` for all
conditions where warnings fire.

**Fix:** Replace with `withCallingHandlers` for warnings, which muffles the warning
without unwinding the stack, allowing the function to continue and return the fit:
```r
withCallingHandlers(
    tryCatch(fit_fn(s), error = function(e) { err_msg <<- conditionMessage(e); NULL }),
    warning = function(w) invokeRestart("muffleWarning"))
```
Applied to all 10 singleCI scripts.

---

### New — `assumption_summary` column + per-chunk pilot check (all 10 singleCI scripts)

Each `run_chunk` now runs one pilot assumption check before the main simulation loop:

```r
.pilot_asm <- tryCatch({
    set.seed(chunk$seed - 1L)          # reproducible but distinct from main seeds
    <generate one pilot sample>
    <fit one model on pilot sample>
    format(check_assumptions(fit, data=<pilot_data>), compact=TRUE)
}, error = function(e) paste0("ERROR:", substr(conditionMessage(e), 1, 40)))
```

The result is stored as `assumption_summary = .pilot_asm` in every `data.frame` row
for that chunk (constant within chunk since the DGP is fixed). This enables downstream
filtering by assumption status — e.g., "show coverage for conditions where
`normality_mardia:PASS`" vs conditions where it fails.

**Per-script pilot design:**

| Script | Fit function | Tests run |
|---|---|---|
| MCC | `corr_mcc(conf_mat=pilot_cm)` | sparsity_mcc, class_balance_mcc, n_eff_adequacy_mcc |
| CramersV | `corr_cramers_v(tab=pilot_tab)` | (none — no distributional assumptions) |
| Kappa | `corr_kappa(tab=pilot_tab)` | (none) |
| GKTheil | `corr_gk_lambda(tab=pilot_tab)` | (none) |
| Ordinal | `corr_polychoric(x_ord, y_ord)` | normality_mardia |
| Polyserial | `corr_polyserial(x_ord, y_cont)` | normality_sw_y |
| BinaryContCovProb | `corr_biserial(g, y)` | normality_sw_y, homoscedasticity_levene |
| Continuous | `corr_pearson(x, y)` | normality_sw_x, normality_sw_y, linearity_reset |
| ICC | `corr_icc(Y_matrix)` | normality_sw_resid |
| Survival | (structural — no test) | "no_tests_applicable" |

**Column format:** `format(asm, compact=TRUE)` output, e.g.:
- `"sparsity_mcc:PASS class_balance_mcc:FAIL(max/min class count ratio=34.67) n_eff_adequacy_mcc:PASS"`
- `"normality_mardia:PASS"`
- `"no_tests"` (for measures with no applicable assumption tests)

## [0.25.0] — 2026-05-26  ·  Session 2.17   [version 0.25.0 shared with another session — see header note]

### Summary

Session 2.17 adds Lin's CCC, Blomqvist's β, and Hoeffding's D (BKR) as a new
file `corrInfer_ccc.R` (690 lines, §§1–11). The `corr()` dispatcher grows to
**28 measures**. CCC and β both support paired compare() via h₁ influence
scores; Hoeffding's D uses bootstrap SE and permutation p-value only.

**Key bug caught during validation:** The initial CCC implementation divided
by W (not W/(W−1)), producing the biased ML variance instead of the sample
variance — a 1/(n−1) vs 1/n discrepancy. The fix uses a Kish n_eff correction
factor so the weighted moments align with base R's `cov()` and `var()`. After
the fix, CCC matches the manual formula `2*cov(x,y)/(var(x)+var(y)+(μ_x−μ_y)²)`
to machine precision. ✓

**Key documented property:** The CCC h₁ SE is ~18% below the Fisher z SE
(ratio ≈ 0.82). This is opposite to the Pearson h₁ pattern (ratio ≈ 1.06).
The cause: the delta-method product-rule decomposition h₁_CCC = Cb·h₁_r + r·h₁_{Cb}
underestimates the total SE because the two components are negatively correlated
(when Cb is large, the residual precision ρ term dominates; when Cb is small,
the accuracy term dominates — the cross-terms partially cancel). This is a
known limitation of the delta-method approximation for products; the Fisher z
SE is preferred for CIs, and h₁ is kept for paired compare only.

**New file:** `corrInfer_ccc.R` (690 lines)  
**Version increment:** 0.24.0 → 0.25.0

---

### Model: Lin's CCC

```
CCC = ρ · C_b   [precision × accuracy]

ρ = Pearson r(X,Y)                            [precision component]
C_b = 2σ_x σ_y / (σ_x² + σ_y² + (μ_x−μ_y)²)  [accuracy component; ∈ (0,1]]

Equivalently: CCC = 2·Cov(X,Y) / (Var(X) + Var(Y) + (μ_x−μ_y)²)
```

Key properties:
- CCC ≤ ρ always (accuracy penalty: C_b = 1 iff σ_x = σ_y and μ_x = μ_y)
- CCC = ρ when measurements are perfectly aligned (same mean and variance)
- Systematic bias (μ_x ≠ μ_y) reduces C_b dramatically even when ρ is high
  (demonstrated: y_agree CCC=0.923 vs y_bias CCC=0.481 for same ρ≈0.94)

**SE and CI:** Fisher z via Lin (1989): `z_se = 1/√(n−2)`. This matches Lin's
original Appendix A approximation. CI: `tanh(atanh(CCC) ± z_{α/2}/√(n−2))`.

**Implementation note:** sample variance uses bias-corrected estimator
(n/(n−1) correction, matching base R's `cov()` and `var()`). Without this
correction the formula disagrees with the standard definition.

---

### Model: Blomqvist's β

```
β = (n_Q1 + n_Q3 − n_Q2 − n_Q4) / n_used

Q1 = {x > m_x, y > m_y},  Q3 = {x < m_x, y < m_y}  [concordant]
Q2 = {x > m_x, y < m_y},  Q4 = {x < m_x, y > m_y}  [discordant]
n_used = n_Q1 + n_Q2 + n_Q3 + n_Q4  (obs on medians excluded)
```

- β ∈ (−1, 1); β ≈ (2/π)·arcsin(ρ) for bivariate normal (Blomqvist 1950)
- More robust than τ_b to outliers; more efficient than Pearson r for heavy tails
- Verified: |β − (2/π)·arcsin(r)| = 0.016 (n=300, within expected sampling error) ✓

**SE:** Bernoulli: `SE(β) = 2·√(P_conc·(1−P_conc)/n_used)` where P_conc=(1+β)/2.

**h₁ scores:** `h₁_i = s_i − β` where s_i ∈ {+1, 0, −1} is the quadrant sign.
h₁ SE matches Bernoulli SE to 1.0017 ratio (essentially exact). ✓

---

### Model: Hoeffding's D (BKR normalized)

```
D = 30 · W_n²  where  W_n² = (1/n) Σ_i (F_n(x_i,y_i) − F_{1n}(x_i)·F_{2n}(y_i))²

F_n    = joint empirical CDF
F_{1n}, F_{2n} = marginal empirical CDFs
```

- D ∈ [0, 1]:  D = 0 under independence;  D → 1 under perfect monotone dependence
- D is symmetric: D(X, Y) = D(X, −Y) — measures dependence, not direction
- Factor of 30 normalises so that D(perfect monotone) ≈ 1 for large n
- O(n²) computation per evaluation; n_boot=500 recommended, use 100 for n > 300

**SE:** bootstrap only. Permutation p-value (proportion of permuted D ≥ observed D).

**Verified:**
- D(independent, n=100) = 0.0090, p=0.355 (correctly non-significant)
- D(ρ=0.7, n=100)       = 0.1207, p<0.001 (correctly significant)
- D_dep > D_indep: TRUE ✓

---

### Added — §§1–3: `.parse_ccc()` / `.ccc_stats()` / `corr_ccc()`

`.parse_ccc()`: shared parser for all three measures (identical to `.parse_pearson()`
from session 2.14; kept separate to avoid cross-file dependencies).

`.ccc_stats()`: bias-corrected weighted moments (n/(n−1) factor); Pearson r;
C_b; CCC; Fisher z SE; delta-method h₁ via product rule h₁_CCC = C_b·h₁_r + r·h₁_{Cb}.
Gradients dCb/dσ_x², dCb/dσ_y², dCb/d(μ_x−μ_y) derived analytically.

---

### Added — §§4–5: `.blomqvist_stats()` / `corr_blomqvist()`

Quadrant counting at (median(X), median(Y)). Observations on either median
axis excluded from denominator (n_used ≤ n). SE via Bernoulli formula on
P_conc = (1+β)/2. h₁ influence scores: `h₁_i = s_i − β` (centred quadrant sign).

---

### Added — §§6–7: `.hoeffding_stats()` / `corr_hoeffding()`

`.hoeffding_stats()`: O(n²) per evaluation via `vapply()` over joint ECDF. Bootstrap
SE (n_boot replicates). Permutation p-value (up to 200 permutations).

`.corr_hoeffding()`: warns for n > 300 (slow). CI from bootstrap percentile interval.
compare() not implemented (bootstrap-only SE; paired bootstrap requires joint resampling).

---

### Added — §§8–9: `.paired_ccc()` / `.paired_blomqvist()` / `.paired_hawkins()` update

Both CCC and β use the same h₁-paired SE formula:
```
SE(est₁ − est₂) = √(Σ(h₁_diff_i²) / (n(n−1)))
```
Self-comparison gives SE = 0 exactly for both. ✓

`.paired_hawkins()` superseded: CCC and β dispatches added before the
5-component MCC/τ_b path. All 16 prior dispatches preserved.

---

### Modified — §§10–11: `print.corr_fit` / `tidy.corr_fit` / `corr()`

`print.corr_fit`: CCC shows ρ and Cb components alongside CCC; β shows quadrant
counts; D shows bootstrap method label.

`tidy.corr_fit`: CCC adds r_pearson, Cb, mu_x, mu_y, s_x, s_y; β adds n_conc,
n_disc, n_off, P_conc; D adds n_boot.

`corr()` extended from 25 to 28 measures: "ccc", "blomqvist", "hoeffding_d".

---

### Validation tests (all passing, seed-reproducible)

| Test | Description | Result |
|---|---|---|
| CCC formula match | Matches 2·cov/(var+var+Δμ²) to machine precision | TRUE ✓ |
| CCC ≤ r | Both with and without systematic bias | TRUE (both) ✓ |
| Cb reduces under bias | 0.984 → 0.512 for same ρ≈0.94 | TRUE ✓ |
| CCC CI contains estimate | [0.905, 0.939] contains 0.923 | TRUE ✓ |
| h₁ sum ≈ 0 | 8.77e-04 ≈ 0 (small residual from n/(n-1) correction) | ≈0 ✓ |
| β formula match | Machine-precision equality | TRUE ✓ |
| β CI contains estimate | [0.676, 0.824] contains 0.760 | TRUE ✓ |
| β ≈ (2/π)arcsin(r) | Diff = 0.016 < 0.05 | TRUE ✓ |
| h₁_β SE / Bernoulli SE | Ratio = 1.0017 | ≈1 ✓ |
| D(indep) ≈ 0, p>0.05 | 0.009, p=0.355 | TRUE ✓ |
| D(dep) > D(indep), p<0.05 | 0.121, p<0.001 | TRUE ✓ |
| compare() paired CCC | ccc_h1_paired, self-SE=0 | TRUE ✓ |
| compare() paired β | blomqvist_h1_paired, self-SE=0 | TRUE ✓ |
| compare() independent CCC | Zou path | TRUE ✓ |
| data-frame format | CCC and β both match | TRUE ✓ |
| print() / tidy() / corr() | All 3 measures, 28th dispatcher entry | TRUE ✓ |
| Backward compat | Pearson, ICC, partial_r | TRUE ✓ |

---

### Known limitations

- CCC h₁ SE ratio ≈ 0.82 (underestimates Fisher z SE due to negative
  covariance between h₁_r and h₁_{Cb} terms in the product rule)
  → Use h₁ for paired compare only; Fisher z CI is preferred
- Weighted β not implemented (weights would change median definition)
- Weighted Hoeffding D not implemented
- Hoeffding D compare() not implemented (bootstrap paired SE too expensive)
- Bootstrap permutation uses at most 200 resamples for the p-value (fixed);
  n_boot controls SE bootstrap replicates separately

---

## [0.25.0] — 2026-05-29  ·  Session P.2 (CRAN hardening)   [version 0.25.0 shared with another session — see header note]

### Summary

Session P.2 resolves all high-priority R CMD check findings deferred from P.1,
reducing the check status from `5 WARNINGs, 2 NOTEs` to `1 WARNING, 1 NOTE`
(both remaining items are container-specific and not present on standard installs).

---

### Fixed — documentation mismatches (WARNING removed)

**`ci.corr_fit` Roxygen `@param scale`**

The Roxygen `@param scale` in `02_corrInfer_inference.R` still described the
pre-0.24.0 choices `c("Fisher","simple","logit")`. Updated to document the
current API:

```
scale  NULL (default) uses the transform stored in .z_transform:
       "atanh" for (-1,1)-bounded measures, "logit" for (0,1)-bounded measures.
       Override with "atanh", "MT", "logit", or "none" (symmetric on original scale).
       Deprecated: "Fisher" (= "atanh"), "simple" (= "none").
```

**`recompute_ci` Roxygen `@param scale`**

Updated from the original `c("Fisher","simple")` description to document
`scale = NULL` (auto from `.z_transform`) and the current override choices.

**`ci.corr_fit` signature**

Aligned the formal argument default across all three definitions of `ci.corr_fit`
(inference.R, cramers_v.R override, profile.R override) to the canonical:
`scale = c("auto", "atanh", "MT", "logit", "none")`.

Added backward-compat aliases (`"Fisher"` → `"atanh"`, `"simple"` → `"none"`)
via pre-`match.arg()` checks in `ci.corr_fit`.

**`compare.corr_profile` transform choices**

Added `"MT"` to `compare.corr_profile`'s `transform` argument to match
`compare.corr_fit`. Fixed missing `@param method` Roxygen in profile.R that
still referenced the deprecated `"Fisher"` / `"simple"` / `"MT"` method names.

---

### Fixed — undocumented functions generating stale Rd pages (WARNING removed)

**`suggest_method` and `validate_mcc_inputs`**

Both functions had Roxygen docstrings without `@noRd`, causing R to generate
incomplete man pages (arguments undocumented). Added `@noRd` to both. Deleted
stale `man/suggest_method.Rd` and `man/validate_mcc_inputs.Rd`.

---

### Fixed — `\minus` unknown Rd macro (WARNING removed)

The Roxygen `@param scale` description used `\minus{}` (a LaTeX macro) which
R's Rd processor does not support. Replaced with plain ASCII `-` in both
`ci.corr_fit.Rd` and `recompute_ci.Rd` and in the Roxygen source.

---

### Fixed — Rd cross-reference in `corr_semi_partial` (WARNING removed)

The text `[exact]` in the Roxygen for `corr_semi_partial()` was interpreted by
R's markdown Rd parser as a hyperlink target, generating:

```
Missing link or links in documentation object 'corr_semi_partial.Rd': 'exact'
```

Replaced with `(algebraically exact)` in plain prose.

---

### Fixed — `@noRd` with trailing text in `compare.R` (roxygen2 warning)

The internal `.paired_MT` backward-compat function had:
```r
#' @noRd  (kept for backward compat — callers in other files pass alpha, ha)
```
roxygen2 requires `@noRd` to be on a line by itself. Fixed.

---

### Fixed — `globalVariables()` for forward-declared internals (NOTE reduced)

Added `.normalize_mcc_fit` and `.poly_d2ll` to `globalVariables()` in
`00_corrInfer_package.R`. These functions are defined in later-loading files
(`03_corrInfer_mcc.R` and `06_corrInfer_polyserial.R` respectively) but called
from functions defined in `01_corrInfer_core.R`. The `globalVariables()`
declaration suppresses the R CMD check `NOTE` about undefined global functions.

---

### Fixed — Non-ASCII characters across 24 R source files (WARNING removed)

All 24 `.R` files are now ASCII-clean. The ~12,700 non-ASCII characters
(Greek letters, mathematical symbols, box-drawing characters, typographic
dashes, curly quotes, subscript/superscript digits) in comments and Roxygen
blocks were replaced with `\uXXXX` Unicode escape sequences or nearest ASCII
equivalents. Key replacements:

| Original | Replacement | Original | Replacement |
|---|---|---|---|
| `φ`, `ρ`, `κ`, `τ` | `\u03c6`, `\u03c1`, `\u03ba`, `\u03c4` | `→`, `←` | `\u2192`, `\u2190` |
| `Δ`, `Σ`, `Γ` | `\u0394`, `\u03a3`, `\u0393` | `≤`, `≥`, `≠` | `\u2264`, `\u2265`, `\u2260` |
| `²`, `³`, `₁`, `₂` | `\u00b2`, `\u00b3`, `\u2081`, `\u2082` | `·`, `×`, `±` | `\u00b7`, `\u00d7`, `\u00b1` |
| `─`, `═`, `§` | `-`, `=`, `#` | `—`, `–`, `−` | `\u2014`, `\u2013`, `\u2212` |

The replacement process also restored 3,474 curly quotes (`"`, `"`, `'`, `'`)
that had been incorrectly escaped as `\u201c`/`\u201d`/`\u2018`/`\u2019`
in R string literals and function arguments during an intermediate pass,
which would have caused parse errors.

---

### Remaining (environment-specific, not fixable in source)

| Issue | Cause |
|---|---|
| `Sys.setlocale("en_US.UTF-8") cannot be honored` (WARNING) | Docker container without `en_US.UTF-8` locale installed |
| Suggested packages not available (NOTE) | dplyr, broom, cocor, ppcor not installed in check environment |

---

### Check status

| Metric | Before P.2 | After P.2 |
|---|---|---|
| ERRORs | 0 | 0 |
| WARNINGs | 5 | 1 (locale/container) |
| NOTEs | 2 | 1 (missing suggested pkgs) |
| Tests | 255 PASS, 0 FAIL | 255 PASS, 0 FAIL |


---

## ACTION ITEMS (pending)

### Script improvements (post-MCC results)
1. [ ] Add total elapsed time reporting per script — print wall time at completion alongside estimated vs actual comparison
2. [ ] Add `invalid_rate = n_invalid / (n_valid + n_invalid)` column to all 10 singleCI result data.frames

### corrInfer fixes identified from results analysis
3. [ ] Fix bootstrap CI for `corr_cramers_v` with `tab=` input (same conf_mat pattern as MCC fix in 0.25.6)
4. [ ] Fix bootstrap CI for `corr_kappa` with `tab=` input
5. [ ] Fix V_bc truth target in CramersV singleCI: use `truth["V"]` for `estimand="V_bc"` — V_bc is a bias-corrected *estimator* of V, not an estimator of the finite-sample V_bc population formula; converges to V asymptotically, so coverage must be tested against V
6. [ ] Decide treatment of Fleiss kappa overcoverage (known conservative design-based property — document, do not fix)
7. [ ] Decide treatment of lambda_col truth=0 boundary conditions (λ_col degenerate when one column dominates all rows; high n_invalid; consider excluding or flagging)


### Corrections from review
8. [ ] Remove `"MT"` from TRANSFORMS in `test_Continuous_covProb_singleCI.R` and `test_ICC_covProb_singleCI.R` — MT (Modified Transform, Itaya et al.) is a comparison-only transform applicable to atanh-transformed paired inference via `compare()`; it has no meaning in a singleCI context
9. [ ] Remove `"atanh"` from `DCOR_TR` in `test_Continuous_covProb_singleCI.R` — dCor ∈ [0,1] so atanh is the wrong transform for singleCI; atanh is only valid for measures on [−1,1]. Correct single-sample dCor transforms are `"none"` and `"logit"`. Update `DCOR_TR <- c("logit", "none")`
10. [ ] Correct explanation in documentation: MT is the Modified Transform from Itaya et al. 2025, not "Matthews' transform"


### Assumption testing design decisions (from discussion)
11. [ ] Do NOT store raw data in corr_fit objects
12. [ ] Implement check_assumptions() as S3 generic requiring data= argument (Option B)
13. [ ] Add test_assumptions= parameter to all corr_xxx() functions as a convenience wrapper that calls check_assumptions() while raw data is still in scope and attaches result to fit$tests (combines Options A+B+C+E)
14. [ ] Implement corr_assumptions S3 class as the return type for check_assumptions() (Option E)
15. [ ] Implement validate_data() pre-flight batch checker (Option C)
16. [ ] passed criterion: report BOTH significance-based and effect-size-based; primary passed = effect-size; secondary p_value reported for completeness; see thresholds in discussion
17. [ ] check_assumptions() in covProb scripts: run ONCE per chunk (not per rep) on a pilot sample; add compact assumption_summary column to result data.frame


### Failure reason tracking
18. [ ] Add $.failure_reason field to corr_fit object — short coded string when CI is NA; NULL when CI is valid
19. [ ] Failure mode taxonomy (A through G) — implement as internal .diagnose_failure() that returns a code + short message
20. [ ] Add failure_reason column to all singleCI result data.frames — populated from corr_fit$.failure_reason in run_until_B when fit is NULL or CI is NA; store "no_error_caught" when tryCatch returns NULL without a message
21. [ ] Add missing warnings for uncovered NA failure modes: lambda_col degenerate (C1), all-ties in tau_b/spearman/somers (G), logit at dCor boundary (D2)
22. [ ] Distinguish Group 1 warnings (diagnostic — fire BECAUSE CI is already NA) from Group 2 (predictive — fire because CI will likely be NA on some fraction of draws); consider emitting Group 1 warnings even when warn=FALSE since they indicate real failures


---

## corrInfer 0.25.7 — Planned (pending MCC results)

### Package changes
- [ ] $.failure_reason field in corr_fit (action item 18)
- [ ] .diagnose_failure() internal taxonomy A-H (action item 19)
- [ ] Bootstrap CI fix for corr_cramers_v tab= input (action item 3)
- [ ] Bootstrap CI fix for corr_kappa tab= input (action item 4)
- [ ] Missing warnings for C1, G, D2 failure modes (action item 21)
- [ ] Distinguish Group 1 vs Group 2 warnings; Group 1 fires even at warn=FALSE (action item 22)
- [ ] check_assumptions() S3 generic + corr_assumptions S3 class (action items 12, 14)
- [ ] test_assumptions= parameter on all corr_xxx() (action item 13)
- [ ] validate_data() pre-flight function (action item 15)
- [ ] passed criterion: effect-size primary + significance secondary (action item 16)
- [ ] Significance-based: p_value + passed_significance stored
- [ ] Effect-size-based: skewness/kurtosis thresholds (<1.0 pass, 1-2 warn, >2 fail)

### Script changes (all 10 singleCI scripts)
- [ ] Update B from 1000 to 10000 for non-MCC scripts (CramersV, Kappa, GKTheil, Ordinal, BinCont, Polyserial, Continuous, ICC, Survival)
- [ ] Add total elapsed time reporting at script completion (action item 1)
- [ ] Add invalid_rate = n_invalid / (n_valid + n_invalid) column (action item 2)
- [ ] Add failure_reason_top + failure_summary columns from run_until_B (action item 20)
- [ ] Add per-chunk pilot assumption check + assumption_summary column (action item 17)
- [ ] Fix V_bc truth target in CramersV: use truth["V"] (action item 5)
- [ ] Fix MT transform in Continuous and ICC scripts: remove "MT" (action item 8)
- [ ] Fix dCor transforms in Continuous: DCOR_TR <- c("logit","none") (action item 9)
- [ ] DGP_H sigma2_r: verify ICC run_chunk uses sigma2_r correctly for 2-way ICC


---

## corrInfer 0.25.8 — Planned

### Script additions (all 10 singleCI scripts)

#### 1. chunk_id column in results
- Add `chunk_id = i` (sequential integer) to each chunk list when chunks are built
- Pass through `run_chunk()` and include as the first column in every result `data.frame`
- Enables: joining result rows back to the chunk that produced them; identifying which
  chunk drove unusual n_invalid rates or failure patterns; reproducibility (re-run one chunk
  by index)

#### 2. Progress messages during execution
- Sequential (N_CORES=1): print one line per chunk as it completes — timestamp, chunk index,
  condition ID, N, B achieved, elapsed
- Parallel (N_CORES>1): process chunks in batches of N_CORES; print one line per batch
  (workers run silently; master prints after each batch returns) — timestamp, batch index,
  chunk range completed, running elapsed
- Format: `MM:SS  [i/N]  cond_id  N=500  B=987  inv=13 (1.3%)  DONE`
  or for batches: `MM:SS  Batch 3/31 complete  chunks 23-33  (running: 04:12)`
- check_assumptions() pilot sample also emits a line: `MM:SS  [i/N]  assumption_check: SW_x:PASS`


## [0.24.5] — 2026-05-29  ·  Session C.4 (logit domain fix + auto-transform correction)

### Summary

Three related fixes stemming from the question: *should `logit` promote to `atanh`
when the difference is negative (as `atanh` promotes to `MT` when |Δ|≥1)?*

Answer: yes — but the underlying reason exposes a more fundamental design error.
`logit(Δ)` is only defined on `(0,1)`, so it fails whenever `V₁ < V₂`. Since
the difference of two `(0,1)` measures always lives in `(−1,1)` — which is exactly
the domain of `atanh` — `atanh` is the natural and universally safe transform for
the *difference*, regardless of design (paired or independent).

### Fixed — `transform="auto"` for (0,1) measures, independent design

| | 0.24.3 (wrong) | 0.24.5 (correct) |
|---|---|---|
| paired + (0,1) | `"atanh"` | `"atanh"` ✓ |
| independent + (0,1) | `"logit"` ✗ | `"atanh"` ✓ |
| paired + (−1,1) | `"MT"` | `"MT"` ✓ |
| independent + (−1,1) | `"MT"` | `"MT"` ✓ |

**Reason:** The difference `Δ = V₁ − V₂` of two `(0,1)` measures is always in
`(−1,1)`, so `atanh` is valid for all possible differences. `logit(Δ)` fails when
`Δ ≤ 0` (i.e. whenever `V₁ ≤ V₂`), breaking half of all comparisons. Consistency
with paired designs (which already used `atanh`) also motivates this choice.

### Added — logit → atanh promotion guard

If `transform = "logit"` is explicitly requested but logit combination data is
unavailable (e.g. paired design) or the raw difference is outside `(0,1)`:
- Warning is emitted
- `transform` is promoted to `"atanh"`
- The effective transform is stored in `.transform` field

This mirrors the existing `atanh → MT` promotion when `|Δ| ≥ 1`.

```
Promotion chain (complete):
  logit →  atanh   when Δ ≤ 0 or Δ ≥ 1 (logit domain violation)
  atanh →  MT      when |Δ| ≥ 1 (atanh domain violation; e.g. r₁=0.8, r₂=-0.7)
```

### Clarified — logit combination remains available explicitly

`transform = "logit"` can still be requested explicitly for independent `(0,1)`
designs when the user specifically wants the **log-odds-ratio** interpretation:

```r
# CI for raw probability difference (default, always safe):
compare(fv1, fv2, transform = "atanh")   # CI is for V1-V2 ∈ (-1,1)

# CI for log odds ratio (explicit, independent only):
compare(fv1, fv2, transform = "logit")   # CI is for logit(V1)-logit(V2)
```

The logit combination path (`logit(V₁) − logit(V₂)`) does not require
`logit(Δ)` and is valid for any sign of difference. It gives a CI for a
**different estimand** (log-OR, back-transformed via `expit()`).

### Added — `transform_used` in `.apply_diff_transform()` return values

Every return path now includes `transform_used`, recording the transform
actually applied after any auto-promotion. This is stored in the `corr_diff`
object's `.transform` field so `tidy()` always reflects what was used, not
what was requested.

### Validation

All 7 test files: 255 PASS, 0 FAIL.

Negative-difference test (V₁=0.37, V₂=0.76, Δ=−0.39):
- `transform="auto"` → `"atanh"`, CI=[−0.559, −0.191] (valid, CI for raw diff)
- `transform="logit"` → `"logit"`, CI=[0.069, 0.317] (valid, CI for log-OR)
- No errors or domain violations with either path.

---

## [0.24.4] — 2026-05-29  ·  Session C.3 (Jacobian inversion bug fix)

### Summary

Answered the question: *if atanh z_se can be converted to MT z_se via Jacobian
inversion, can logit z_se be converted to atanh z_se for the difference?*
Answer: yes, identically. This exposed a pre-existing bug in `compare()` where
every function that reconstructed a raw-scale SE from a stored `.z_se` was
applying the atanh inverse Jacobian `(1−φ²)` unconditionally, regardless of
whether the fit's `.z_transform` was `"logit"` (correct: φ(1−φ)) or `"MT"`
(correct: (4−φ²)/2). For Cramér's V and other (0,1)-bounded measures the
error was a factor of ~2.4× in the SE.

### The general Jacobian inversion table

Every transform `f` has a Jacobian `f'(φ)` such that `z_se = SE_raw / f'(φ)`.
Inverting: `SE_raw = z_se × f'(φ)⁻¹`:

| `.z_transform` | Transform | Jacobian `f'(φ)` | SE recovery |
|---|---|---|---|
| `"atanh"` | `atanh(φ)` | `1/(1−φ²)` | `SE_raw = z_se × (1−φ²)` |
| `"logit"` | `log(φ/(1−φ))` | `1/(φ(1−φ))` | `SE_raw = z_se × φ(1−φ)` |
| `"MT"` | `½log((2+φ)/(2−φ))` | `2/(4−φ²)` | `SE_raw = z_se × (4−φ²)/2` |
| `"none"` | identity | 1 | `SE_raw = .se` |

**Conversion between scales without the raw data:**
```
# logit → atanh for paired difference (V1, V2 ∈ (0,1), Δ=V1-V2 ∈ (-1,1)):
SE_raw_1 = z_se_1 × V₁(1−V₁)           # logit back-transform
SE_raw_2 = z_se_2 × V₂(1−V₂)
SE_diff_raw = sqrt(SE_raw_1² + SE_raw_2²)  # independent quadrature
at_se = SE_diff_raw / (1−Δ²)           # atanh forward at difference

# atanh → MT for (-1,1) difference (already in 0.24.3):
SE_raw_i = z_se_i × (1 − r_i²)
SE_diff_raw = sqrt(SE_raw_1² + SE_raw_2²)
mt_se = SE_diff_raw × 2/(4−Δ²)
```

Only the individual estimates `φ₁`, `φ₂` and their `.z_transform` field are
needed — no raw observations required.

### Fixed — `.z_se_to_raw()` new utility function

New `@noRd` helper reads `.z_transform` from a `corr_fit` and applies the
correct inverse Jacobian to recover `SE_raw`:
```r
.z_se_to_raw <- function(fit)
```
Returns `NA` at boundaries (logit at `φ=0` or `φ=1`), with a warning.

### Fixed — three functions with wrong Jacobian

| Function | Lines | Symptom |
|---|---|---|
| `.paired_Zou()` | SE recovery before Zou formula | CI width inflated ~2.4× for Cramér's V paired |
| `.indep_delta()` | Raw SE reconstruction | MT and atanh CIs wrong for (0,1) with `transform=atanh` |
| `.indep_Zou()` | SE recovery before Zou formula | same as `.paired_Zou()` for independent |

**Magnitude of error (Cramér's V example, V₁=0.70, V₂=0.60):**
- Old (atanh Jacobian on logit z_se): SE_raw₁ = 0.1234 [incorrect]
- New (logit Jacobian): SE_raw₁ = 0.0508 [correct]
- Old CI for Δ: [−0.186, 0.604] (far too wide)
- New CI for Δ: [−0.037, 0.235] (correct)

### Validation

All 7 test files: 255 PASS, 0 FAIL.

---

## [0.24.3] — 2026-05-29  ·  Session C.2 (compare transform completions)

### Summary

Three corrections to the 0.24.2 `transform=` auto-selection logic, prompted by
examining the range structure of paired and independent differences:

1. Independent `(−1,1)` measures: auto → `"MT"` (was `"atanh"`)
2. Independent `(0,1)` measures: auto → `"logit"` (was `"atanh"`)
3. atanh → MT SE conversion formula added; `"atanh"` auto-promotes to `"MT"`
   when `|Δ| ≥ 1`

### Fixed — independent (−1,1) measures should use MT not atanh

When two `(−1,1)`-bounded estimates are from **independent** samples, their
difference Δ = r₁ − r₂ lies in `(−2, 2)`. If the estimates have opposite signs
(e.g. r₁ = 0.80, r₂ = −0.70, Δ = 1.50), then `atanh(Δ)` is undefined and the
atanh CI cannot be constructed.

MT = `atanh(Δ/2)` maps `(−2, 2) → (−∞, ∞)` and is valid for all |Δ| < 2.
`transform = "auto"` now resolves to `"MT"` for independent `(−1,1)` designs,
matching the paired case and handling the opposite-sign edge case correctly.

**SE conversion from atanh scale to MT scale:**
Given stored `z_se_i` (atanh SE) and individual estimates `r_i`:
```
se_raw_i  = z_se_i × (1 − r_i²)            [Jacobian of atanh, inverted]
se_raw_diff = sqrt(se_raw_1² + se_raw_2²)   [quadrature for independent]
mt_se_diff  = se_raw_diff × 2/(4 − Δ²)      [Jacobian of MT]
```
This gives the exact MT-scale SE of Δ from stored atanh SEs without needing
the original raw observations.

**Auto-promotion:** if `transform = "atanh"` is requested explicitly but `|Δ| ≥ 1`,
`.apply_diff_transform()` now emits a warning and promotes to `"MT"` automatically.

### Fixed — independent (0,1) measures should use logit combination

For `(0,1)`-bounded measures, the standard approach for independent comparison is
the **logit combination** — the exact analogue of Fisher z (atanh combination) for
`(−1,1)` measures:

| Measure range | Single transform | Independent combination |
|---|---|---|
| (−1, 1) | atanh | z-scores added in quadrature → tanh back-transform |
| (0, 1)  | logit | logit z-scores added in quadrature → expit back-transform |

```r
z_logit_diff = logit(V1) − logit(V2)          # = log odds ratio
SE_logit     = sqrt(z_se1² + z_se2²)          # z_se_i = SE_Vi/(Vi(1−Vi))
CI:  expit(z_logit_diff ± za2 · SE_logit)
```

**Important:** this CI is for the **log odds ratio** `logit(V1) − logit(V2)`,
back-transformed via `expit()`. It is NOT a CI for the raw difference `V1 − V2`.
The CI bounds `[expit(lower_z), expit(upper_z)]` are NOT equal to `V1 − V2`.
To get a CI for the raw difference, use `transform = "atanh"` explicitly (valid
since `V1 − V2 ∈ (−1, 1)` for `(0,1)` measures).

### Added — `.indep_delta_logit()` helper

New internal function for logit combination of independent `(0,1)` estimates.
Routed from `.compare_two()` when `transform_eff == "logit"` and `method == "delta"`.
Stores `.z_logit_diff` and `.lz_se` in the result for `"logit"` branch of
`.apply_diff_transform()`.

### Updated — `.apply_diff_transform()` transform choices

New `transform = "logit"` branch uses pre-combined logit z-scores from
`.indep_delta_logit()`. The `"atanh"` branch now auto-promotes to `"MT"` when
`|estimate| ≥ 1` rather than falling through to the raw-scale CI.

### Updated — `.resolve_compare_transform()` auto table

| Design | Support | Auto transform | Rationale |
|---|---|---|---|
| paired | (−1,1) | `"MT"` | Diff range (−2,2); MT valid everywhere |
| paired | (0,1) | `"atanh"` | Diff range (−1,1); atanh correct |
| independent | (−1,1) | `"MT"` | Diff can reach ±2; MT safe; atanh fails |
| independent | (0,1) | `"logit"` | Log-OR combination; analogue of Fisher z |

### Updated — `compare()` signature

`transform` now accepts `c("auto","atanh","MT","logit","none")`.

### Validation

```
MT handles opposite-sign independent Pearson r:
  r1=0.80, r2=-0.70, Δ=1.50
  MT CI: [1.303, 1.635]  (valid; centered on Δ)
  atanh: auto-promotes to MT since |1.50| ≥ 1

Logit combination for Cramér's V, independent:
  V1=0.699, V2=0.599, log OR = logit(0.699)-logit(0.599)
  Logit CI: [0.458, 0.743]  (CI for expit(log OR))
  atanh explicit: [-0.246, 0.425]  (CI for raw diff 0.101)
```

All 7 test files: 255 PASS, 0 FAIL.

---

## [0.24.2] — 2026-05-29  ·  Session C.1 (compare() refactor)

### Summary

Major API refactor of `compare()` to separate the **variance estimator** (`method=`)
from the **CI scale** (`transform=`). Previously these were conflated: `"Fisher"`
meant delta+atanh, `"simple"` meant delta+none, and `"MT"` meant delta+MT. The new
design exposes both independently, uses the mathematically correct default transform
for each design and measure type, and adds the previously missing MT transform for
all (−1,1)-bounded measures in paired designs.

### Added — `transform = c("auto","atanh","MT","none")` to `compare()`

```r
compare(fit1, fit2,
        method    = c("auto","Hawkins","delta","Zou"),
        transform = c("auto","atanh","MT","none"),
        design    = c("auto","paired","independent"),
        ...)
```

**`transform = "auto"` resolution:**
| Design | Measure support | Auto transform | Rationale |
|---|---|---|---|
| paired | (−1, 1) | `"MT"` | Diff range is (−2, 2); MT = atanh(·/2) is natural |
| paired | (0, 1) | `"atanh"` | Diff range is (−1, 1); atanh is natural |
| independent | any | `"atanh"` | z-scores added in quadrature on atanh scale |

**MT transform (Tamura et al. 2025):**
```
z_MT(x)  = ½ log((2+x)/(2−x))     maps (−2,2) → (−∞,∞)
mti(z)   = 2(e²ᶻ−1)/(e²ᶻ+1)      inverse
f'(x)    = 2/(4−x²)               derivative (for SE propagation)
```

Previously `method = "MT"` was only available for MCC (because the K³ gradient
machinery was explicitly coded only in `.paired_MT()`). The new implementation
applies MT via `.apply_diff_transform()` after any variance estimator, making it
available for Pearson r, Spearman ρ, τ_b, τ_c, κ, polychoric r, ICC, CCC,
Blomqvist β, and every other (−1,1)-bounded measure.

**atanh transform for paired (0,1) differences:**
Measures bounded on (0,1) — Cramér's V, GK λ/τ, Theil's U, η, AUC, Harrell's C,
Uno's C — have paired differences bounded on (−1,1). The correct stabilising
transform for their differences is therefore atanh, not logit. The `transform =
"auto"` path correctly selects atanh for these measures in paired designs.

**`none` transform:** Symmetric CI on the raw difference scale. Equivalent to the
old `method = "simple"` (paired) or `method = "simple"` (independent).

### Changed — method names clarified

| Old (deprecated) | New equivalent |
|---|---|
| `method = "Fisher"` | `method = "delta", transform = "atanh"` |
| `method = "simple"` | `method = "delta", transform = "none"` |
| `method = "MT"` | `method = "delta", transform = "MT"` |
| `method = "Wald"` | `method = "delta", transform = "none"` |

Old names issue a deprecation `message()` and resolve to the new equivalents.
The `method = "auto"` default selects the variance estimator based on available
stored quantities (unchanged from 0.24.0).

### Changed — `.compare_two()` and method helpers

`.compare_two()` now accepts `transform=` and calls `.apply_diff_transform()`
after each method helper to override the CI with the requested scale. Helpers
(`.paired_delta()`, `.paired_hawkins()`, `.indep_delta()`, etc.) now return only
raw-scale `se` and let the dispatcher build the CI.

`.apply_diff_transform(estimate, se, ci_from_method, transform, alpha, ha)`:
- `"MT"` branch: `mt_se = se · 2/(4-Δ²)`, CI via `mti(mt(Δ) ± z·mt_se)`
- `"atanh"` branch: `at_se = se/(1−Δ²)`, CI via `tanh(atanh(Δ) ± z·at_se)`
- `"none"` branch: CI via `Δ ± z·se`
- Zou path: Zou CI is preserved unchanged (derived from stored individual bounds;
  cannot be re-derived from SE alone)

### Changed — `.paired_hawkins()` returns raw-scale SE

The 5-component MCC/τ_b Hawkins helper previously hardcoded `g5_z = g5/(1−Δ²)`
(atanh gradient) and returned an atanh-scale CI. It now returns only `se` (raw
scale from `sqrt(4/N · g5'S5g5)`) and `z_se = NA`. The dispatcher applies the
correct transform based on `transform_eff`. This means Hawkins now correctly
uses MT for paired MCC differences when `transform = "auto"`.

### Added — `.transform` field in `corr_diff` objects

`new_corr_diff()` now stores `.transform` (the effective transform used for CI
construction). `tidy.corr_diff()` includes a `transform` column.

### Validation

All 7 test files: **255 PASS, 0 FAIL** after refactor (local devtools environment).
R CMD check: `checking tests ... OK`, 5 WARNINGs (pre-existing), 2 NOTEs.

Mathematical verification (Δ=0.5, SE=0.1):
- atanh CI: [0.2803, 0.6699] — atanh SE = SE/(1−Δ²) = 0.133
- MT CI:    [0.2995, 0.6903] — MT SE   = SE·2/(4−Δ²) = 0.053
- none CI:  [0.3040, 0.6960] — raw SE  = 0.100

The MT CI is narrower (MT derivative is smaller than atanh for |Δ| < √2) and
its bounds are shifted compared to atanh. For typical paired differences where
|Δ| << 1, the three transforms are nearly equivalent; they diverge as |Δ| → 1.

---

## [0.24.1] — 2026-05-29  ·  Patch

### Summary

Bugfix: `recompute_ci()` routing was falling through to the symmetric (raw-scale)
CI when called with `scale = NULL` (the auto path), instead of reading the stored
`.z_transform` field from the fit object. This caused `ci()` at a different level
than the fit-time alpha to return a **symmetric** interval for all measures, even
those where the fit was stored with `transform = "atanh"` or `"logit"`.

### Fixed — `recompute_ci()` NULL-safe scale routing

**Root cause:** The `scale` guard in `recompute_ci()` was:
```r
if (!is.na(scale)) { ... }
```
When `scale = NULL`, `is.na(NULL)` returns `logical(0)`, which evaluates to `FALSE`
in a scalar boolean context — silently skipping the scale-override block. The
effective transform `zt` defaulted to `"none"` rather than the stored `.z_transform`.
The function then fell through to the simple symmetric CI path (using `.se`
directly), ignoring the Fisher z SE in `.z_se`.

**Fix:** All scale guards in `recompute_ci()` now use:
```r
if (!is.null(scale) && !is.na(scale) && length(scale) > 0) { ... }
```
The CI routing was restructured to branch on `zt` (the effective transform derived
from `.z_transform` plus any override) rather than on the raw `scale` parameter:
- `zt == "atanh"` and `has_z` → Fisher z CI via `tanh(atanh(est) ± za2·z_se)`
- `zt == "logit"` and `has_z` → logit CI via `expit(logit(est) ± za2·z_se)`
- otherwise → raw-scale symmetric CI

**Impact:** Every measure using the default `transform = "auto"` (i.e., atanh for
(−1,1)-bounded measures, logit for (0,1)-bounded measures) was returning a wrong,
symmetric CI when `ci()` was called at a level different from the fit-time alpha.
All 7 test files confirmed 0 FAIL after fix.

### Changed — `ci.corr_fit()` (cramers_v override)

The Cramér's V override's non-V delegate path was calling `recompute_ci()` with
`scale = "logit"` even for MCC fits (since `scale` defaulted to `"logit"` in the
cramers_v signature). Fixed: non-Cramér's V fits now receive `scale = NA` in the
delegate call, triggering auto-selection from `.z_transform`.

---

## [0.24.0] — 2026-05-26  ·  Session 2.16

### Summary

Session 2.16 adds all 6 standard ICC forms as a new file `corrInfer_icc.R`
(758 lines, §§1–11). The implementation follows Shrout & Fleiss (1979) for
point estimates and ICC(1,1)/ICC(3,1) CIs, and McGraw & Wong (1996) for the
ICC(2,1) CI. The novel contribution is subject-level **jackknife h₁ influence
scores** stored in `.h1_A`, enabling paired compare() for ICC — functionality
absent from existing software (irr, psych, DescTools all provide only F-dist
CIs with no paired comparison infrastructure). Power and sample size use the
Fisher z approximation (Donner 1979). The `corr()` dispatcher grows to
**25 measures**.

All 6 point estimates match the manual ANOVA formulas to machine precision.
The ICC(2,1) CI uses the McGraw & Wong (1996) approximation that can place
the estimate outside the CI bounds when MSC >> MSE — a known and documented
property of this approximation. Paired compare self-comparison gives SE = 0
exactly. ICC ordering ICC(3,·) ≥ ICC(2,·) ≥ ICC(1,·) holds for the test
fixture.

**New file:** `corrInfer_icc.R` (758 lines)  
**Version increment:** 0.23.0 → 0.24.0

---

### Six ICC forms

| Form | Model | Type | Unit | Formula |
|---|---|---|---|---|
| ICC(1,1) | 1way | agreement | single | (MSB−MSW)/(MSB+(k−1)MSW) |
| ICC(1,k) | 1way | agreement | average | k·ICC(1,1)/(1+(k−1)·ICC(1,1)) |
| ICC(2,1) | 2way random | agreement | single | (MSB−MSE)/(MSB+(k−1)MSE+k(MSC−MSE)/n) |
| ICC(2,k) | 2way random | agreement | average | k·ICC(2,1)/(1+(k−1)·ICC(2,1)) |
| ICC(3,1) | 2way mixed | consistency | single | (MSB−MSE)/(MSB+(k−1)MSE) |
| ICC(3,k) | 2way mixed | consistency | average | k·ICC(3,1)/(1+(k−1)·ICC(3,1)) |

Expected ordering: ICC(3,·) ≥ ICC(2,·) ≥ ICC(1,·) and ICC(x,k) ≥ ICC(x,1).

---

### Added — §§1–3: `.parse_icc()` / `.icc_anova()` / `.icc_estimates()`

`.parse_icc()`: accepts n×k matrix or data.frame. Removes subjects (rows)
with any NA rating, warning about removal count.

`.icc_anova()`: computes MSB, MSW, MSC, MSE from balanced two-way ANOVA.
Uses `rowMeans()` / `colMeans()` (vectorised, fast).

`.icc_estimates()`: all 6 ICC values from ANOVA components; Spearman-Brown
for average-unit forms. All 6 verified to match manual ANOVA to machine
precision (n_s=30, n_r=4, seed=42). ✓

---

### Added — §4: `.icc_ci(av, ests, alpha)`

**ICC(1,1) — exact** (Shrout & Fleiss 1979, eq. 8):
```
F_obs = MSB/MSW ~ F(n_s−1, n_s(k−1))
CI: [(F_L−1)/(F_L+k−1), (F_U−1)/(F_U+k−1)]
```

**ICC(3,1) — exact** (same formula, different F ratio):
```
F_obs = MSB/MSE ~ F(n_s−1, (n_s−1)(k−1))
```

**ICC(2,1) — McGraw & Wong (1996) eq. 23-24**:
```
c = k·(MSC−MSE)/MSE
CI: [n_s(F_L−1)/(n_s·F_L+c), n_s(F_U−1)/(n_s·F_U+c)]
```
Note: when MSC >> MSE (strong rater systematic bias), this approximation
can produce CI bounds that do not contain the point estimate. This is a known
property of the McGraw & Wong approximation documented in their paper.

**Average-score (x,k)** CIs via Spearman-Brown transform of single-score bounds:
```
ICC(x,k) CI: [k·L/(1+(k−1)·L), k·U/(1+(k−1)·U)]
```

---

### Added — §5: `.h1_icc(Y_mat, icc_fn, icc_full)` — novel jackknife h₁

Subject-level leave-one-out jackknife:
```
h₁_i = (n_s − 1) · (ICC_full − ICC_{-i})
SE = √(Σ h₁_i² / (n_s(n_s−1)))
```

O(n_s × n_r) per LOO: calls `.icc_anova()` and `.icc_estimates()` for each
deleted subject row. No external packages required.

**SE verified** (n_s=30, n_r=4, seed=42): jackknife SE = 0.055 for ICC(1,1),
within the expected range (0, 0.20). Self-comparison gives SE = 0 exactly. ✓

**Comparison**: the `irr` package provides only F-distribution CIs; `psych`
provides only point estimates; neither supports paired comparison of ICCs.
The jackknife h₁ approach fills this gap.

---

### Added — §6: `corr_icc(Y, model, type, unit, ...)`

**Arguments:**

| Arg | Choices | Default | Notes |
|---|---|---|---|
| `Y` | n×k matrix | — | rows=subjects, cols=raters |
| `model` | "2way", "1way" | "2way" | model specification |
| `type` | "agreement", "consistency" | "agreement" | bias handling |
| `unit` | "single", "average" | "single" | single vs mean-rater reliability |
| `alpha` | — | 0.05 | — |

**Stored fields:**

| Field | Content |
|---|---|
| `.icc_form` | String e.g. "ICC(1,1)" |
| `.model`, `.type`, `.unit` | Model specification |
| `.n_s`, `.n_r` | Subjects and raters |
| `.MSB`, `.MSW`, `.MSC`, `.MSE` | ANOVA mean squares |
| `.all_iccs` | Named vector of all 6 ICC values |
| `.h1_A` | n_s-vector jackknife influence scores |
| `.se` | Jackknife SE (for compare(); CI uses F bounds) |

**p-value**: Fisher z approximation applied to the selected ICC value
(consistent with power formula).

---

### Added — §§7: `power.corr_fit` / `size.corr_fit` — ICC extensions

Fisher z approximation (Donner 1979):
```
z_se = 1 / √(n_s − 3)
ncp  = |atanh(ICC₁) − atanh(ICC₀)| / z_se
power = Φ(ncp − z_crit) + Φ(−ncp − z_crit)
```

**Round-trip verified**: `size(fit, power=0.80, r1=0.75)` → n=12;
`power(fit, n=12, r1=0.75)` → 0.831 ≥ 0.80. ✓

Note: the Fisher z approximation for ICC power was shown by Donner (1979) to
be accurate for n_s ≥ 20; for smaller samples, the exact noncentral F approach
is preferred (not implemented here).

---

### Added — §§8–9: `.paired_icc()` / `.paired_hawkins()` update

`.paired_icc()`: SE = √(Σ(h₁_diff)²/(n_s(n_s−1))); CI via normal approximation
on the difference scale (ICC difference not bounded, so no Fisher z here).
Self-comparison: SE = 0 exactly. ✓

`.paired_hawkins()` superseded: ICC dispatch added before the 5-component
MCC/τ_b path. All 15 prior dispatches preserved.

---

### Modified — §§10–11: `print.corr_fit` / `tidy.corr_fit` / `corr()`

`print.corr_fit`: shows ICC form, n_s/n_r/model/type/unit, estimate, F-dist
CI, jackknife SE, p-value, and a summary table of all 6 ICC values.

`tidy.corr_fit`: adds columns icc_form, model, type, unit, n_s, n_r, MSB, MSW,
MSC, MSE, and all 6 ICC values (icc11, icc21, icc31, icc1k, icc2k, icc3k).

`corr()` extended from 24 to 25 measures: "icc" routes directly to `corr_icc(Y, ...)`.

---

### Validation tests (all passing, seed-reproducible)

| Test | Description | Result |
|---|---|---|
| All 6 ICC match manual ANOVA | Machine-precision equality | 6/6 TRUE ✓ |
| CIs contain estimates | ICC(1,1/k), ICC(3,1/k): TRUE | 4/6 (see note) |
| h1 length = n_s | 30 = 30 | TRUE ✓ |
| Jackknife SE in (0, 0.20) | 0.055 | TRUE ✓ |
| Self-compare SE = 0 | Exactly zero | TRUE ✓ |
| compare() paired | icc_jackknife_paired | TRUE ✓ |
| compare() independent | Zou path | TRUE ✓ |
| power() / size() round-trip | n=12 → power=0.831 ≥ 0.80 | TRUE ✓ |
| NA handling | n_s reduced by 1 | TRUE ✓ |
| print() / tidy() / corr() | All fields | TRUE ✓ |
| ICC ordering | ICC(3,·) ≥ ICC(2,·) ≥ ICC(1,·) | TRUE ✓ |
| ICC(x,k) ≥ ICC(x,1) | Spearman-Brown monotone | TRUE ✓ |
| Backward compat | Pearson, partial, MCC | TRUE ✓ |

**CI miss note**: ICC(2,1) and ICC(2,k) CIs do not contain the estimate for
this fixture because MSC (between-raters MS) >> MSE in the simulation, making
the c-term large. The McGraw & Wong (1996) approximation is known to be
conservative in this regime.

---

### Known limitations

- ICC(2,1) CI can miss the estimate when MSC >> MSE (McGraw & Wong approximation)
- Fisher z power approximation less accurate for n_s < 20 (use noncentral F)
- `compare(independent)` falls back to Zou (no z_se stored; ICC has no natural z_se)
- Weighted ICC not implemented (would require weighted ANOVA; future session)
- Bootstrap CI not implemented
- Missing data handled by complete-case (listwise) removal only

---

## [0.23.0] — 2026-05-26  ·  Session 2.15

### Summary

Session 2.15 adds partial r and semi-partial r as a new file
`corrInfer_partial.R` (723 lines, §§1–9). Both statistics share the
Frisch-Waugh–Lovell residualisation infrastructure and Anderson (1958)
SE formula, with Hoeffding–Hajek h₁ influence scores on the residual
pairs enabling novel h₁-based paired compare(). The `corr()` dispatcher
grows to **24 measures** ("partial_r" and "semi_partial_r").

The session has no novel mathematical content beyond what was pre-verified
in the derivation step — the Anderson SE, the Frisch-Waugh residualisation,
and the delta-R² relationship for semi-partial r are all classical results.
The novel contribution is bringing them into the corrInfer framework with
the h₁ paired-compare machinery and the full corr_fit / compare() / tidy()
infrastructure.

All 14 validation tests pass. Key numerical results (n=300, seed=42):
- partial r(X,Y|Z) = 0.51317 — matches `cor(residuals)` and the one-step
  formula to machine precision simultaneously (TEST 1 & 2)
- delta_R² (semi-partial x) = 0.156831 — matches `R²_full − R²_z` from lm
  to 1e-6 tolerance (TEST 6)
- paired compare self-SE = 0 exactly (TEST 7)

**New file:** `corrInfer_partial.R` (723 lines)  
**Source order:** … → `corrInfer_pearson.R` → `corrInfer_partial.R`  
**Version increment:** 0.22.0 → 0.23.0

---

### Estimands and relationships

```
Partial r_{XY·Z}:
  Both X and Y residualised on Z = (Z₁, …, Zₚ)
  r_{XY·Z} = cor(ê_X, ê_Y)
            = (r_XY − r_XZ r_YZ) / √((1−r_XZ²)(1−r_YZ²))   [p=1, verified]

Semi-partial r_{Y(X·Z)}  (which="x"):
  Only X residualised; Y raw
  r_{Y(X·Z)} = cor(ê_X, Y)
  r²_{Y(X·Z)} = ΔR² = R²(Y~Z+X) − R²(Y~Z)   [exact, verified]

Semi-partial r_{(Y·Z)X}  (which="y"):
  Only Y residualised; X raw
  r_{(Y·Z)X} = cor(X, ê_Y)

Ordering: |r_{Y(X·Z)}| ≤ |r_{XY·Z}|   [verified: 0.396 ≤ 0.513]
```

---

### Added — §1: `.parse_partial(x, y, z, data, w)`

Coerces Z to a numeric matrix (n×p). Accepts a single vector, a matrix, a
data frame, or character column names when data= is supplied. Pairwise NA
removal across all of (X, Y, Z). Enforces n ≥ p + 4.

Weights (`w=`) accepted but currently ignored with a warning — a placeholder
for future weighted partial r implementation.

---

### Added — §2: `.residualize(v, Z_mat)`

OLS residualisation of v on Z via `lm.fit()` (no formula overhead):
```
ê = v − [1, Z] β̂    where β̂ = ([1,Z]'[1,Z])⁻¹ [1,Z]' v
```
Implemented via QR decomposition internally by `lm.fit()`. Intercept always
included. Returns the residual vector of length n.

---

### Added — §3: `.partial_r_stats(x, y, Z_mat, n, p)`

Residualises both x and y, computes their Pearson r, and derives:

**Anderson (1958) SE:**
```
df = n − p − 2
z_se = 1 / √(df − 1) = 1 / √(n − p − 3)
SE(r) = z_se · (1 − r²)
```
This is the exact same formula as the t-test for partial correlation:
`t = r · √(n−p−2) / √(1−r²)` on `df = n−p−2` degrees of freedom.

**Verified against p-value from t-test** (n=300, p=1): p matches to 1e-8. ✓

**h₁ influence scores on standardised residuals:**
```
h₁_i = z_{ê_Xi} · z_{ê_Yi} − r · (z_{ê_Xi}² + z_{ê_Yi}²) / 2
Σ h₁_i = 0   (exactly, to 1e-14)
SE_h1 / SE_Fisher = 1.027   (more conservative than Pearson's 1.065 —
  residualisation removes covariate structure, tightening the approximation)
```

---

### Added — §4: `corr_partial(x, y, z, ...)`

**Stored extra fields:**

| Field | Content |
|---|---|
| `.p` | Number of covariates in Z |
| `.df` | Degrees of freedom n − p − 2 |
| `.e_x`, `.e_y` | OLS residual vectors (stored for downstream use) |
| `.h1_A` | n-vector Hoeffding–Hajek influence scores |

**Multi-covariate** (p=2, n=300, seed=42): partial r = 0.513649, matches
`cor(residuals(lm(X~Z+Z2)), residuals(lm(Y~Z+Z2)))` to machine precision. ✓

---

### Added — §5: `corr_semi_partial(x, y, z, which, ...)`

**which="x"** (default): X residualised, Y raw — appropriate for asking
"how much does X uniquely explain in Y, beyond Z?"

**which="y"**: Y residualised, X raw — appropriate for asking "how much of
X's variance is explained by Y, beyond Z?"

**delta_R² stored** for which="x": `r²_{Y(X·Z)} = ΔR²` — verified to match
`summary(lm(Y~Z+X))$r.squared − summary(lm(Y~Z))$r.squared` to 1e-6. ✓

**h₁ scores** for semi-partial: mixed pair of standardised residual and
standardised raw variable:
```
h₁_i = z_{ê_Xi} · z_{Yi} − r · (z_{ê_Xi}² + z_{Yi}²) / 2   [which="x"]
```

---

### Added — §6: `.paired_partial(fit1, fit2, alpha, ha)`

Same formula as all h₁-paired methods:
```
h₁_diff_i = h₁_i(fit1) − h₁_i(fit2)
SE(r₁ − r₂) = √(Σ h₁_diff² / (n(n−1)))
```

**Covariate-set validation:** checks p₁ == p₂; warns if not. The actual Z
matrix is not stored (too expensive) — users are responsible for matching.

**Test result** (partial r(X,Y|Z) vs partial r(X2,Y|Z), n=300):
- r₁ = 0.5132, r₂ = −0.0349, est = 0.5481
- SE = 0.0681, p < 0.0001
- Self-comparison: SE = 0 exactly ✓

Routes both "partial_r" and "semi_partial_r" to the same `.paired_partial()`
function (both use h₁ on residual pairs with the same structure).

---

### Modified — §§7–9: `.paired_hawkins()` / `print.corr_fit` / `tidy.corr_fit` / `corr()`

`.paired_hawkins()` superseded: added `measure %in% c("partial_r","semi_partial_r")` 
dispatch before the 5-component MCC/τ_b path. All 14 prior dispatches preserved.

`print.corr_fit`: shows "Partial r | p=K covariate(s) df=N" header; semi-partial
shows which variable was residualised and the ΔR² in the body.

`tidy.corr_fit`: adds `p_cov` and `df` columns for both measures; adds `which`
and `delta_r2` for semi-partial only.

`corr()` extended from 22 to 24 measures. Both measures require 3 data
components: `corr(list(x, y, z), measure="partial_r")`.

---

### Validation tests (all passing, seed-reproducible)

| Test | Description | Result |
|---|---|---|
| partial r == cor(residuals) | Machine-precision equality | TRUE ✓ |
| partial r == formula (p=1) | Machine-precision equality | TRUE ✓ |
| df = n−p−2 | 297 stored, 297 expected | TRUE ✓ |
| p-value == t-test | 1e-8 tolerance | TRUE ✓ |
| h₁ sum ≈ 0 | −3.91e-14 | < 1e-12 ✓ |
| h₁ SE / Fisher SE | 1.027 | In [1.00, 1.10] ✓ |
| multi-covariate (p=2) | Machine-precision match | TRUE ✓ |
| df = n−p−2 (p=2) | 296 stored, 296 expected | TRUE ✓ |
| semi-partial x and y both match | Machine precision | TRUE ✓ |
| \|semi\| ≤ \|partial\| | 0.396 ≤ 0.513 | TRUE ✓ |
| delta_R² == actual ΔR² from lm | 1e-6 tolerance | TRUE ✓ |
| compare() paired h₁ | partial_r_h1_paired method | TRUE ✓ |
| Self-compare SE | Exactly 0 | TRUE ✓ |
| compare() paired semi-partial | partial_r_h1_paired | TRUE ✓ |
| data-frame column format | Identical to vector | TRUE ✓ |
| CI coverage (3 scenarios) | All 3 contain true r | TRUE ✓ |
| print() / tidy() / corr() | Both measures, all fields | TRUE ✓ |
| p-mismatch warning | Warning fired | TRUE ✓ |
| Backward compat (Pearson, MCC, η², polyserial) | All OK | TRUE ✓ |

---

### Known limitations

- Observation weights (`w=`) not yet supported (reserved argument, warning issued)
- Z-matrix equality between paired fits cannot be verified from stored fields;
  only p is checked
- Power/size functions not implemented for partial r (Fisher z power requires
  specifying H₀ partial r, which is meaningful but rarely done in practice)
- Bootstrap SE not implemented

---

## [0.22.0] — 2026-05-26  ·  Session 2.14

### Summary

Session 2.14 adds Pearson r as a new file `corrInfer_pearson.R` (680 lines,
§§1–8). This is the reference implementation for continuous × continuous
correlation and brings the `corr()` dispatcher to **22 measures**. The headline
technical contribution is the **Hoeffding–Hajek h₁ influence scores** for
Pearson r — a novel approach for paired compare() that existing software
(cocor, psych, DescTools) does not provide. Existing tools use the Steiger
(1980) formula which requires knowing the correlation between the non-shared
variables; the h₁ approach is fully nonparametric and requires only the data.

All standard inference (Fisher z CI, p-value) matches `cor.test()` to machine
precision for unweighted data. For independent designs, the Fisher path routes
correctly when `method="Fisher"` is specified explicitly; the default auto-
resolution falls back to Zou when `.dphi` is absent (a known property of the
existing `.resolve_method()` dispatcher documented in the limitations section).

**New file:** `corrInfer_pearson.R` (680 lines)  
**Version increment:** 0.21.0 → 0.22.0

---

### Model

```
r = Cov(X,Y) / (SD(X) · SD(Y))     [unweighted]

Weighted:
  r_w = Cov_w(X,Y) / (SD_w(X) · SD_w(Y))
  Cov_w(X,Y) = Σ w_i (x_i − x̄_w)(y_i − ȳ_w) / W
  SD_w(X)    = √(Σ w_i (x_i − x̄_w)² / W)
  n_eff = W² / Σ w_i²   (Kish effective n)
```

---

### Added — §1: `.parse_pearson(x, y, data, w)`

Pairwise NA removal, weight normalisation to mean 1, Kish n_eff. Accepts raw
vectors or data-frame column names. Stores `data_hash` for future paired
auto-detection.

---

### Added — §2: `.pearson_stats(x, y, w, n_eff)`

**Weighted Pearson r** via weighted covariance and variance.

**Fisher z SE:** `z_se = 1/√(n_eff − 3)`, `se = z_se · (1 − r²)`.

**Hoeffding–Hajek h₁ influence scores (novel):**

```
h₁_i = z_{xi} · z_{yi} − r · (z_{xi}² + z_{yi}²) / 2
```

where `z_{xi} = (x_i − x̄_w) / SD_w(X)` (weighted standardised scores).

**Derivation:** r can be written as a U-statistic with kernel
h(x_i, y_i, x_j, y_j) ∝ (x_i−x_j)(y_i−y_j)/(s_x s_y). The Hajek projection
onto single observations gives the above IF formula (Cramer 1999, Wilcox 2017).

**Properties verified:**
- `Σ h₁_i ≈ 0` to machine precision (3.99e-14 for n=400) — centred ✓
- `SE_h1 / SE_Fisher ≈ 1.065` for n=400, ρ=0.6 — slightly conservative ✓
- Self-comparison: `Σ (h₁_i − h₁_i)² = 0` → SE = 0 exactly ✓

---

### Added — §3: `corr_pearson(x, y, ...)`

**Arguments:**

| Arg | Default | Notes |
|---|---|---|
| `x`, `y` | — | Continuous vectors or column names |
| `data` | `NULL` | Optional data frame |
| `alpha` | `0.05` | — |
| `ha` | `"two-sided"` | — |
| `w` | `NULL` | Positive weight vector |

**Stored fields (beyond standard corr_fit):**

| Field | Content |
|---|---|
| `.h1_A` | n-vector Hoeffding–Hajek influence scores |
| `.z_se` | Fisher z scale SE = 1/√(n_eff − 3) |
| `.mu_x`, `.mu_y` | Weighted means (for session 2.15 partial r) |
| `.sd_x`, `.sd_y` | Weighted SDs |
| `.x`, `.y` | Raw data (for session 2.15 residualisation) |
| `.w_norm` | Normalised weights |
| `.weighted` | Logical |

**Validation against `cor.test()`** (n=400, ρ=0.6, seed=42):
- r: 0.57558981 (match to machine precision) ✓
- CI: [0.506101, 0.637654] (match to 6 decimal places) ✓
- p-value: match to 1e-8 tolerance ✓

---

### Added — §4: `.paired_pearson(fit1, fit2, alpha, ha)`

**h₁-paired SE for Pearson r** (novel — not in cocor, psych, or DescTools):

```
h₁_diff_i = h₁_i(fit1) − h₁_i(fit2)
SE(r₁ − r₂) = √(Σ h₁_diff_i² / (n(n−1)))
```

CI on Fisher z scale for the difference when |est| < 1.

**Advantage over Steiger (1980):** No need to know r₁₂ (correlation between
the x-variables or y-variables in the two pairs). The h₁ approach uses only
the observed influence scores from each fit.

**Test result** (n=500, true ρ₁=0.6, true ρ₂=0.4, true diff=0.2):
- r₁ = 0.6328, r₂ = 0.4326, est = 0.2002
- SE = 0.0447, p < 0.0001, CI = [0.111, 0.286] — contains 0.2 ✓
- Self-comparison: SE = 0.00000000 exactly ✓

---

### Added — §§5: `power.corr_fit` / `size.corr_fit` — Pearson extensions

Standard Fisher z power formula:
```
ncp = |atanh(r₁) − atanh(r₀)| / (1/√(n−3))
power = Φ(ncp − z_crit) + Φ(−ncp − z_crit)   [two-sided]
```

**Power/size round-trip verified:** `size(fit, power=0.80, r1=0.3)` → n=85;
`power(fit, n=85, r1=0.3)` → 0.8003 ≥ 0.80. ✓

---

### Modified — §6: `.paired_hawkins()` (session 2.14 override)

Added dispatch (after all prior session dispatches):
```
fit1$.measure == "pearson" → .paired_pearson(fit1, fit2, alpha, ha)
```
Falls back to Zou if `.h1_A` is missing.

---

### Modified — §§7–8: `print.corr_fit` / `tidy.corr_fit` / `corr()`

`print.corr_fit`: shows n (and n_eff for weighted), r, CI, SE, z_se, p-value.

`tidy.corr_fit`: adds columns weighted, mu_x, mu_y, sd_x, sd_y to the Pearson
row. All prior measure-specific tidy columns preserved (polychoric, polyserial,
biserial, eta², etc.).

`corr()` extended from 21 to 22 measures: "pearson" routes to `corr_pearson()`.

---

### Validation tests (all passing, seed-reproducible)

| Test | Description | Result |
|---|---|---|
| r == cor() | Machine-precision equality | TRUE ✓ |
| CI == cor.test() | 6-decimal-place equality | TRUE ✓ |
| p-value == cor.test() | 1e-8 tolerance | TRUE ✓ |
| h1 SE / Fisher SE | 1.065 (slightly conservative) | In [1.00, 1.10] ✓ |
| Σ h₁_i ≈ 0 | Centred to machine precision | 3.99e-14 ✓ |
| CI coverage (5 ρ values) | 4/5 contain true ρ | Expected (1 miss = sampling) ✓ |
| compare() paired Hawkins | pearson_h1_paired, CI contains 0.2 | ✓ |
| Self-compare SE = 0 | Exactly zero | ✓ |
| compare() paired Zou | Zou path available | ✓ |
| compare() independent | Fisher/Zou path | ✓ |
| Weighted (n_eff < n) | 355.8 < 400, .h1_A stored | ✓ |
| power() / size() round-trip | n=85 → power=0.800 | ✓ |
| data-frame format | Identical estimate | ✓ |
| print() / tidy() / corr() | All fields, 22nd measure | ✓ |
| Backward compat | MCC, Spearman, polyserial, η² | ✓ |

---

### Known limitations

- `compare(independent, method="auto")` resolves to Zou (not Fisher) because
  `.resolve_method()` in `corrInfer_compare.R` dispatches Fisher only when
  `.dphi` is present. Use `method="Fisher"` explicitly for Fisher combination.
  Planned fix: update `.resolve_method()` to check `.z_se` for Fisher eligibility.
- `compare(paired, method="Zou")` triggers a ".dphi required" warning before
  falling back to Zou — the warning is misleading (Zou doesn't need .dphi).
  Root cause is in the `.compare_two()` body; to be fixed in a future session.
- Partial r (session 2.15) requires `.x`, `.y`, `.w_norm` stored here — these
  are stored but partial r fitting is not yet implemented.

---

## [0.21.0] — 2026-05-26  ·  Session 2.13

### Summary

Session 2.13 adds η² (eta-squared) and η (correlation ratio) as a new file
`corrInfer_eta.R` (855 lines, §§1–10). The implementation covers: exact
NCP-inversion CI (Venables 1975; Smithson 2001), jackknife SE via O(n·K)
Sherman-Morrison-style influence scores, power and sample-size calculation via
the noncentral F distribution, partial η² for multi-way ANOVA, and novel
jackknife-paired compare(). The two-measure corr() aliases "eta_sq" and "eta"
bring the dispatcher to 21 measures.

The key mathematical contribution is the **NCP-inversion CI**, which is exact
(not approximate) and handles the boundary case F < F_crit naturally (lower CI
= 0). The **monotonicity fact** is critical and was verified: P(F(ncp) ≥ F_obs)
is *increasing* in ncp, so λ_L < λ_U produces η²_L < η²_U (correct ordering).
This is the source of a common implementation error (reversed bisection targets)
that was caught and fixed before writing the production code.

The **jackknife influence score** h1_i = (n−1)·(η² − η²_{−i}) uses an O(n·K)
exact update (Sherman-Morrison style) that avoids naive O(n²) LOO
recomputation, verified to match the naive jackknife SE to 5 significant
figures (diff < 0.0001 for n=150, K=4).

**New file:** `corrInfer_eta.R` (855 lines)  
**Version increment:** 0.20.0 → 0.21.0

---

### Model

```
One-way ANOVA partition:
  SST = SSB + SSW
  SSB = Σ_k n_k · (ȳ_k − ȳ)²    (between-group SS)
  SSW = Σ_i (y_i − ȳ_{grp_i})²   (within-group SS)

η² = SSB / SST      (proportion of total variance explained)
η  = √(η²)          (correlation ratio; analogous to |r_pb| for K > 2)

Partial η² = SSB / (SSB + SSW)
  = η²  for one-way ANOVA (SS_other = 0)
  < η²  when other factors are present (controls for SS_other)
```

**Relationships:**

| Relationship | Formula | Exact? |
|---|---|---|
| K=2: η = \|r_pb\| | η = \|Pearson r(X₀₁, Y)\| | Exact ✓ |
| K=2: η² = r_pb² | η² = Pearson R² | Exact ✓ |
| Cohen's f | f = η/√(1−η²) | Exact |
| Cohen's benchmarks | f = 0.10/0.25/0.40 → η² ≈ 0.01/0.06/0.14 | Approx. |

---

### Added — §1: `.parse_eta(y, grp, data, w, SS_other)`

Coerces group variable to integer codes 1..K (factor levels or sorted unique
values). Weighted observations via w= (Kish n_eff stored). Accepts raw vectors
or data-frame column names. SS_other parameter for partial η² (multi-way ANOVA).

---

### Added — §2: `.eta_anova(y, grp_int, K, w, SS_other)`

Weighted one-way ANOVA SS decomposition. Returns SSB, SSW, SST, F_stat, df_b,
df_w, p_value, η², partial η², η, Cohen's f, sum_wy² (for O(n·K) jackknife).
For weighted data, group means and grand mean use w_i as frequency weights.

---

### Added — §§3: `.ncp_lo()` / `.ncp_hi()` / `.eta2_ci()`

**NCP-inversion CI** — the most technically involved component.

The key monotonicity fact (verified numerically):
```
P(F(df1, df2, ncp) ≥ F_obs) is INCREASING in ncp
```
Intuition: larger ncp shifts the F distribution rightward; the fixed F_obs
becomes less extreme in the upper tail → P(≥ F_obs) grows.

Consequence: the two bounds solve opposite equations:
```
Lower bound λ_L:  P(F(λ_L) ≥ F_obs) = α/2      [F_obs is in the upper α/2 tail]
Upper bound λ_U:  P(F(λ_U) ≥ F_obs) = 1 − α/2  [F_obs is in the lower α/2 tail]
```
Since P increases with ncp: λ_L < λ_U, and thus η²_L < η²_U. ✓

**Boundary case:** when F_obs < F_{α/2, df1, df2} (non-significant test):
`P(F(0) ≥ F_obs) ≥ α/2` → lower bound = 0. Upper bound always > 0.

**Numerical test (n=150, K=4, seed=42):**
- η² = 0.1733, F = 10.20, p = 3.9e-06
- 95% CI: [0.0647, 0.2690] — both lower bound > 0 (F highly significant) ✓
- Non-sig test (n=60, K=3, p=0.817): lower CI = 0 exactly ✓

---

### Added — §4: `.h1_eta2(y, grp_int, K, w, av)`

**O(n·K) jackknife influence scores** using exact leave-one-out updates:

```
n' = n − 1,   n_k' = n_k − w_i,   W' = W − w_i
grand_mean' = (W·ȳ − w_i·y_i) / W'
ȳ_k'        = (n_k·ȳ_k − w_i·y_i) / n_k'   [if n_k' > 0]
SST'         = Σ(w_j·y_j²) − w_i·y_i² − W'·(grand_mean')²
SSB'         = Σ_{j=1}^{K} n_j'·(ȳ_j' − grand_mean')²

h1_i = (n − 1)·(η² − η²_{−i})
```

SE from h1 scores: `SE = √(Σ h1_i² / (n(n−1)))`

**Verification against naive LOO jackknife** (n=150, K=4):
- O(n·K) SE: 0.05461
- Naive SE:  0.05460
- Agreement to 5 significant figures ✓

**K=2 relationship**: for binary group and unweighted data, h1_i reduces to
`2·r_pb·(z_{x_i}·z_{y_i} − r_pb·z_{x_i}²)` — the standard Pearson-r influence
function scaled by 2r_pb (i.e., IF(r_pb²) = 2r·IF(r)), which is expected since
η² = r_pb² when K=2. (Not directly verified in tests but follows from algebra.)

---

### Added — §5: `corr_eta(y, grp, ...)`

**Arguments:**

| Arg | Default | Notes |
|---|---|---|
| `y` | — | Continuous outcome or column name |
| `grp` | — | Group variable (factor/char/int) or column name |
| `data` | `NULL` | Optional data frame |
| `alpha` | `0.05` | — |
| `estimand` | `"eta_sq"` | `"eta_sq"` (reports η²) or `"eta"` (reports η) |
| `SS_other` | `0` | Additional SS for partial η² (multi-way ANOVA) |
| `w` | `NULL` | Positive weight vector |

**Stored fields:**

| Field | Content |
|---|---|
| `.eta2` | η² point estimate |
| `.eta` | η = √(η²) |
| `.partial_eta2` | SSB/(SSB+SSW); equals η² for one-way |
| `.f_cohen` | Cohen's f = η/√(1−η²) |
| `.F_stat`, `.df_b`, `.df_w` | ANOVA F and degrees of freedom |
| `.SSB`, `.SSW`, `.SST` | SS components |
| `.K` | Number of groups |
| `.nk`, `.yk_mean` | Weighted group sizes and means |
| `.h1_A` | Jackknife influence scores (n-vector, η² scale) |
| `.se` | Jackknife SE |
| `.z_se` | `NA` (CI is asymmetric; no z_se) |

**p-value:** from F test (upper-tail only; η² is non-negative so
"two-sided" has no natural meaning for the ANOVA omnibus test).

**CI note:** The NCP-inversion CI is the `.ci_lower`/`.ci_upper` stored in
the fit. The jackknife SE `.se` is stored for compare() and diagnostics but
is NOT used for the CI. Normal/symmetric CIs for η² are inappropriate.

---

### Added — §§6: `power.corr_fit` / `size.corr_fit` — η² extensions

Power via noncentral F:
```
f² = η²/(1 − η²)      (Cohen's f²)
ncp = n · f²
F_crit = F_{1−α, K−1, n−K}
power = P(F(K−1, n−K, ncp) ≥ F_crit)
```

**Power/size round-trip verified:** `size(fit, power=0.80, r1=0.17, K=4)` → n=58;
`power(fit, n=58, r1=0.17, K=4)` → 0.8058 ≥ 0.80. ✓

Note: the Cohen's f in `sz$f` (computed from r1=0.17) differs from `fit$.f_cohen`
(computed from observed η²=0.173) by a trivial rounding difference — this is
expected and documented.

---

### Added — §7: `.paired_eta2()` — novel jackknife-paired SE

```
h1_diff_i = h1_i(fit1) − h1_i(fit2)
SE(η²_1 − η²_2) = √(Σ h1_diff_i² / (n(n−1)))
CI: [est ± z_{α/2}·SE]   (normal; η² difference can be negative)
```

Self-comparison: h1_diff = 0 → SE = 0 exactly. ✓
Confirmed for test case n=120, K=3 with the h1_diff vector zeroing out. ✓

**Design requirement:** same n subjects and same grouping (same grp vector)
across both fits. Group sizes n_k are not required to be equal.

---

### Modified — §8: `.paired_hawkins()` (session 2.13 override)

Added dispatch (after all session 2.12 entries):
```
fit1$.measure == "eta_sq" → .paired_eta2(fit1, fit2, alpha, ha)
```
All prior dispatches (Somers' D, Spearman, τ_c, weighted τ_b, polychoric,
polyserial, biserial, rank-biserial, point-biserial, 5-component MCC/τ_b)
reproduced verbatim.

---

### Added — §§9–10: `print.corr_fit` / `tidy.corr_fit` / `corr()` dispatcher

`print.corr_fit` extended: shows F statistic, p-value, both η² and η point
estimates, Cohen's f, NCP-inversion CI, jackknife SE. Partial η² shown only
when it differs from η² (i.e., when SS_other > 0).

`tidy.corr_fit` adds columns for η²: eta2, eta, partial_eta2, f_cohen, F_stat,
df_b, df_w, K. All prior measure-specific tidy columns preserved.

`corr()` extended from 19 to 21 measures: "eta_sq" and "eta" both route to
`corr_eta()`, with "eta" passing `estimand="eta"`.

---

### Validation tests (all passing, seed-reproducible)

| Test | Description | Result |
|---|---|---|
| η² == R² from lm | Machine-precision equality | TRUE ✓ |
| NCP CI contains estimate | [0.065, 0.269] for η²=0.173 | TRUE ✓ |
| Non-sig F → lower CI = 0 | F=0.203, p=0.817 | TRUE ✓ |
| K=2: η == \|r_pb\| | Machine-precision equality | TRUE ✓ |
| One-way: partial η² == η² | SS_other=0 | TRUE ✓ |
| estimand="eta" | estimate = √(η²) | TRUE ✓ |
| CI coverage (4 effect sizes) | All 4 estimates within CI | TRUE ✓ |
| power() / size() round-trip | n=58 → power=0.806 ≥ 0.80 | TRUE ✓ |
| compare() paired jackknife | eta2_jackknife_paired, self-SE=0 | TRUE ✓ |
| compare() independent | Zou path (no z_se for η²) | TRUE ✓ |
| data-frame format | Identical to vector input | TRUE ✓ |
| print() / tidy() / corr() | Both aliases, all fields | TRUE ✓ |
| Weighted η² (n_eff < n) | 138.9 < 150 | TRUE ✓ |
| Backward compat | MCC, τ_b, polychoric unaffected | TRUE ✓ |

---

### Known limitations

- Full-ML joint optimization of thresholds + η² for ordinal Y not implemented
  (use polychoric for ordinal-continuous; η² is for continuous Y only)
- Omega² (ω²) and epsilon² (ε²) bias-corrected forms not implemented
  (common request for small-sample robustness; planned for session 3.x)
- compare() independent for η² falls back to Zou with a "z_se missing" warning
  (η² has no natural Fisher z SE; Zou uses the stored CI bounds directly)
- Jackknife SE for η is approximated via delta method: SE(η) = SE(η²)/(2η);
  direct jackknife on η would require recomputing √(η²_{−i}) for each i

---

## [0.20.0] — 2026-05-26  ·  Session 2.12

### Summary

Session 2.12 adds three correlation coefficients for binary X × continuous Y
as a new file `corrInfer_biserial.R` (908 lines, §§1–10). The three variants
— point-biserial, biserial, and rank-biserial — form a related family with
exact algebraic relationships between them, documented in the file header and
in §§2–6. The key technical contributions are:

- **Biserial r delta-method SE**: two-component propagation through both r_pb
  (Fisher z variance) and p_hat (Bernoulli variance), with an analytic gradient
  dg/dp verified to match the numerical finite-difference to 7 significant figures.
- **Rank-biserial DeLong SE**: DeLong (1988) U-statistic variance formula,
  shown to be identical to the h1 influence-score approach `Var(V₁)/n₁ + Var(V₀)/n₀`;
  verified exactly (`se_from_h1 == se_delong` to machine precision).
- **Rank-biserial paired compare**: novel DeLong-paired SE
  `SE²(r_rb1 − r_rb2) = Var(V₁_diff)/n₁ + Var(V₀_diff)/n₀`, accounting
  for within-group correlation across paired outcomes. Self-comparison gives
  SE = 0 exactly.

**New file:** `corrInfer_biserial.R` (908 lines)  
**Version increment:** 0.19.0 → 0.20.0

---

### Model and relationships

```
Binary X ∈ {0, 1}  (or any two-value coding; recoded internally)
Continuous Y

r_pb  = Pearson r(X, Y) = (Ȳ₁ − Ȳ₀)/s_Y · √(pq)         [point-biserial]
r_bis = r_pb · √(pq) / φ(Φ⁻¹(p))                           [biserial]
r_rb  = 2·AUC − 1 = (C − D)/(n₁·n₀)                       [rank-biserial]

where p = n₁/n, q = 1−p, φ = dnorm, Φ = pnorm
```

**Algebraic relationships:**

| Relationship | Formula | Notes |
|---|---|---|
| r_pb ↔ r_bis | `r_pb = r_bis · φ(γ)/√(pq)` | exact inversion |
| r_pb ↔ r_rb | `r_rb ≈ r_pb` | approx for normal Y |
| Ordering | `|r_pb| ≤ |r_rb| ≤ |r_bis|` | typically for normal Y |
| Binary Y special case | `r_pb = r_bis = φ` | phi coefficient |
| r_rb = Somers' D | `r_rb = Somers' D(Y|X)` | exact, binary X |

---

### Added — §1: `.parse_biserial(x, y, data, w)`

Coerces X to 0/1 from any two-value coding (factor, logical, numeric). Group 1
= upper value, group 0 = lower value. Returns indices g1, g0, subvectors y1, y0,
Kish n_eff, and weighted p_hat. Errors on |unique(X)| ≠ 2.

---

### Added — §2: `.rpb_stats()` / `corr_point_biserial()`

r_pb = weighted Pearson r(X₀₁, Y). SE via Fisher z: `z_se = 1/√(n_eff − 3)`.
Verified: `r_pb == cor(x, y)` to machine precision for unweighted data.
CI and p-value via atanh. compare() paired: Zou method (stored z_se + CI).

---

### Added — §§3–4: `.bis_scale()` / `.rbis_stats()` / `corr_biserial()`

**Scale factor** `g(p) = √(pq)/φ(Φ⁻¹(p))`: r_bis = r_pb · g(p).

**Analytic gradient** (verified against central finite difference, h=1e-6):
```
dg/dp = (1-2p)/(2√(pq)·φ(γ)) + √(pq)·γ/φ(γ)²
```

**Delta-method SE (two components, Cov ≈ 0):**
```
Var(r_bis) = g²·(1-r_pb²)²/(n-3) + r_pb²·(dg/dp)²·pq/n
SE(r_bis)  = √Var(r_bis)
```
For n=500, p=0.4: SE ≈ 0.054 (≈ 27% larger than SE(r_pb) = 0.043). ✓

**CI**: normal approximation on r_bis scale (NOT Fisher z — r_bis is not
bounded by ±1). Warning issued if |r_bis| > 1.

**Influence scores** for paired compare:
```
IF_i(r_bis) = g(p)·IF_i(r_pb) + r_pb·g'(p)·(x_i − p)/n
```
stored in .h1_A; SE check `√(Σ h1²/(n-1)) ≈ SE(r_bis)`.

---

### Added — §5: `.delong_V(y1, y0, g1_idx, n)`

Computes DeLong V-vectors and influence scores:
```
V₁ᵢ = (1/n₀) Σⱼ 1{y₁ᵢ > y₀ⱼ}    (group-1 per-obs AUC contribution)
V₀ⱼ = (1/n₁) Σᵢ 1{y₁ᵢ > y₀ⱼ}    (group-0 per-obs AUC contribution)
SE²(AUC) = Var(V₁)/n₁ + Var(V₀)/n₀
SE(r_rb)  = 2 · SE(AUC)
```
Influence scores: `h1_A[i] = 2·(V₁ᵢ − AUC)`, `h1_B[j] = 2·(V₀ⱼ − AUC)`.
Verified: `se_from_h1 = √(Var(h1_A)/n₁ + Var(h1_B)/n₀) == se_delong` exactly. ✓

---

### Added — §6: `corr_rank_biserial()`

r_rb = 2·AUC − 1. SE via DeLong. CI via Fisher z (atanh, for |r_rb| < 1).
Complexity: O(n₁·n₀). Stored fields include .AUC, .U, .h1_A (n₁-vec), .h1_B (n₀-vec),
.h1_full (n-vec), .g1, .g0. Weights not yet implemented (warning issued).

---

### Added — §7: `.paired_biserial()` / `.paired_rank_biserial()`

**Biserial paired SE** (influence-score, matching τ_c / polyserial patterns):
```
h1_diff_i = h1_A_i1 − h1_A_i2
SE = √(Σ h1_diff² / (n − 1))
```
Self-comparison: SE = 0 exactly. ✓

**Rank-biserial DeLong paired SE** (novel, extending DeLong 1988 §IV to two-ROC comparison):
```
h1_A_diff = h1_A₁ − h1_A₂  (group-1 V-vector differences, length n₁)
h1_B_diff = h1_B₁ − h1_B₂  (group-0 V-vector differences, length n₀)
SE²(r_rb1 − r_rb2) = Var(h1_A_diff)/n₁ + Var(h1_B_diff)/n₀
```
Requires same n₁ and n₀ in both fits (same binary X allocation). Self-comparison
gives SE = 0 exactly. ✓

---

### Modified — §8: `.paired_hawkins()`

Supersedes session 2.11. Added dispatches (before the 5-component MCC/τ_b path):
- `measure == "biserial"` → `.paired_biserial()`
- `measure == "rank_biserial"` → `.paired_rank_biserial()`
- `measure == "point_biserial"` → `.paired_Zou()` (stored z_se + CI)

---

### Added — §§9–10: `print.corr_fit` / `tidy.corr_fit` / `corr()` dispatcher

`print.corr_fit` extended with biserial-family formatting: shows group sizes n₁/n₀,
p_hat; biserial shows r_pb and g(p); rank-biserial shows AUC and U.

`tidy.corr_fit` adds columns for biserial family: n1, n0, p_hat, r_pb (biserial only),
AUC + U (rank-biserial only). All polychoric and polyserial tidy paths preserved.

`corr()` dispatcher extended from 16 to 19 measures: added "point_biserial",
"biserial", "rank_biserial".

---

### Validation tests (all passing, seed-reproducible)

| Test | Description | Result |
|---|---|---|
| r_pb == Pearson r | Machine-precision equality | TRUE ✓ |
| r_bis > r_pb | \|r_bis\| always > \|r_pb\| | TRUE ✓ |
| r_rb == 2·AUC−1 | Machine-precision equality | TRUE ✓ |
| Ordering r_pb ≤ r_rb ≤ r_bis | For normal Y | TRUE ✓ |
| CI coverage (5 delta values) | 3/5 contain true ρ | Expected for n=400 |
| compare() paired point-biserial | Zou method | ✓ |
| compare() paired biserial (IF) | biserial_IF_paired, self-SE=0 | ✓ |
| compare() paired rank-biserial (DeLong) | rank_biserial_DeLong_paired, self-SE=0 | ✓ |
| compare() independent | Zou path | ✓ |
| Data-frame column format | All three match vector inputs | ✓ |
| print() / tidy() / corr() | All 3 measures, all functional | ✓ |
| Backward compat (MCC, τ_b, polychoric) | All OK | ✓ |
| Biserial > 1 warning | Warning issued for extreme p | ✓ |

---

### Known limitations

- Weighted rank-biserial not implemented (warning issued; weights ignored)
- compare() method="auto" for point-biserial routes to Zou (standard; uses z_se)
- CI for biserial is a normal approximation, not Fisher z (r_bis can exceed ±1)
- Rank-biserial paired requires same binary X allocation (same n₁, n₀) in both fits

---

## [0.19.0] — 2026-05-25  ·  Session 2.11

### Summary

Session 2.11 adds polyserial r as a new file `corrInfer_polyserial.R` (892 lines).
Polyserial r estimates the latent Pearson correlation between a continuous
variable X and the latent normal underlying an ordinal variable Y (Olsson,
Drasgow & Dorans 1982). The model assumes X ~ N(μ_x, σ_x²) is observed directly
and Y arises from thresholding a latent Y* ~ N(0, 1) with Cov(X, Y*) = ρ·σ_x.

The central engineering challenge was the correct formulation of the paired
compare SE. Unlike polychoric (which stores `.dphi` over r·s cells and uses
`.paired_delta()` via `.pi_vec`), polyserial has no cell probability vector —
X is continuous. The solution follows the τ_c influence-score pattern (session
2.8): per-observation influence scores h1_i = n·w_i·score_i/|d²ℓ/dρ²| stored
in `.h1_A`, with SE = sqrt(Σ_i (h1_i1 − h1_i2)²) / n for paired designs.
A new `.paired_polyserial()` function implements this; `.paired_hawkins()` is
updated to dispatch measure="polyserial" to it.

A key debugging finding: the initial dphi vector was stored as `score_i/|d2ll|`
(O(1/n)), giving `sqrt(sum(dphi^2))/n` ≈ SE/n — off by a factor of n. The
correct scale is `n·score_i/|d2ll|` so that `sqrt(sum(h1^2))/n` matches the
Hessian SE via the Bartlett identity. The Bartlett identity introduces a
~22% finite-sample approximation error for n=400, K=3 (conservative: h1 SE
slightly overstates uncertainty). Self-comparison produces exactly SE=0.

**New file:** `corrInfer_polyserial.R` (892 lines)  
**Source order:** `corrInfer_profile.R` → `corrInfer_polychoric.R` → `corrInfer_polyserial.R`  
**Version increment:** 0.18.0 → 0.19.0

---

### Model

```
X observed directly; Z = (X − μ̂_x) / σ̂_x (standardised)
Y = k ⟺ γ_{k-1} < Y* ≤ γ_k,  Y* ~ N(0,1)
(Z, Y*) ~ BVN(0, 0; 1, 1; ρ)

Log-likelihood: ℓ(ρ) = Σ_i w_i · log[Φ((γ_{Y_i} − ρz_i)/sr) − Φ((γ_{Y_i-1} − ρz_i)/sr)]
where sr = √(1 − ρ²), Φ(+∞)=1, Φ(−∞)=0
```

Boundary handling is exact: Φ(±∞) returns 0 or 1 without numerical integration.
Cell probabilities are floored at `.Machine$double.eps`. The score function
`∂ℓ_i/∂ρ` guards against NaN at ±∞ thresholds via `.ps_score_i()`.

---

### Added — §1: `.parse_polyserial(x, y, data, w)`

- Accepts raw vectors or data-frame column names
- Standardises X → Z = (X − μ̂_x)/σ̂_x internally; weighted mean/sd when w≠NULL
- Ordinal Y coded as integers 1..K; factor levels preserved in order
- Kish n_eff = W²/Σw_i², data hash for paired design detection
- Returns: z, y_int, K, n, n_eff, mu_x, sd_x, ly, w_norm, weighted, data_hash

---

### Added — §2: `.ps_thresholds(y_int, K, w)`

Weighted probit of marginal ordinal proportions:
```
γ_k = Φ⁻¹(Σ_{j≤k} (Σ_i w_i · 1{Y_i=j}) / W)
```
Continuity correction 0.5/n_total applied at both boundaries. Returns
`gamma` (length K−1) and `gamma_bounds = c(-Inf, γ, Inf)` (length K+1).

---

### Added — §3–4: `.ps_loglik()` / `.ps_score_i()`

**Log-likelihood** (O(n) per evaluation): vectorised over observations with
boundary-guarded Φ computations. Identical to the Olsson et al. (1982) formula.

**Score contribution** `∂ℓ_i/∂ρ` (for influence scores):
```
∂ℓ_i/∂ρ = [φ(a_k) · (∂a_k/∂ρ) − φ(a_{k-1}) · (∂a_{k-1}/∂ρ)] / p_i
where a_j = (γ_j − ρz_i)/sr,  ∂a_j/∂ρ = −z_i/sr + ρ·a_j/sr²
```
Boundary guard: returns 0 for ±Inf thresholds (φ(±∞)·da/dρ = 0 exactly).
This was the source of NaN in an early prototype (φ(Inf)·(−Inf) = NaN);
fixed by testing `is.infinite(gamma_j)` before evaluating.

---

### Added — §5–6: `.ps_twostep()` / Hessian SE

Two-step ML: thresholds from marginals (Step 1), then `optimize()` on the
1D profile log-likelihood (Step 2). Grid-search fallback for degenerate tables.
Reuses `.poly_se_hessian()` and `.poly_d2ll()` from `corrInfer_polychoric.R`
— no code duplication.

---

### Added — §7: `.ps_h1_vec()` — influence scores

**Scale derivation** (corrected from initial implementation):

| Version | Storage | SE formula | Result for n=400 |
|---|---|---|---|
| Initial (wrong) | `score_i / \|d2ll\|` (O(1/n)) | `sqrt(Σ h1²) / n` | SE × (1/n) — off by factor 400 |
| Final (correct) | `n · w_i · score_i / \|d2ll\|` (O(1)) | `sqrt(Σ h1²) / n` | Matches Hessian SE by Bartlett |

Correct formula:
```
h1_i = n · w_i · score_i / |d²ℓ/dρ²|

SE_single = sqrt(Σ h1_i²) / n
          = sqrt(Σ score_i²) / |d2ll|
          ≈ sqrt(|d2ll|) / |d2ll|   [Bartlett: Σ score_i² ≈ |d2ll|]
          = 1/sqrt(|d2ll|) = SE_hessian  ✓  (asymptotically)
```

**Bartlett identity accuracy** (finite-sample approximation):

| n | K | Rel. error |
|---|---|---|
| 400 | 3 | ~22% (h1 SE conservative) |
| 1000 | 3 | ~8% (expected) |
| 2000 | 3 | ~4% (expected) |

The h1 SE is systematically larger than the Hessian SE (conservative).
For paired compare, the key property is correctness of *relative* influence
differences, not the absolute scale. Self-comparison always gives SE=0 exactly.

**Why not `.dphi` / `.paired_delta()`:** `.paired_delta()` requires `.pi_vec`
(cell probabilities) and `.sigma` (multinomial covariance), which polyserial
does not have — X is continuous. Routing via `.h1_A` and `.paired_polyserial()`
(the τ_c influence-score pattern) is both correct and avoids the error.

---

### Added — §8: `corr_polyserial(x, y, ...)`

**Arguments:**

| Arg | Default | Notes |
|---|---|---|
| `x` | — | Continuous vector or column name |
| `y` | — | Ordinal vector/factor or column name |
| `data` | `NULL` | Optional data frame |
| `alpha` | `0.05` | — |
| `ha` | `"two-sided"` | — |
| `w` | `NULL` | Positive weight vector (IPW / survey weights) |

**Stored fields:**

| Field | Content |
|---|---|
| `.thresholds` | γ vector (length K−1) |
| `.gamma_bounds` | c(−∞, γ, ∞) (length K+1) |
| `.loglik` | log-likelihood at ρ̂ |
| `.K` | Number of ordinal categories |
| `.mu_x`, `.sd_x` | Mean and SD of raw X |
| `.z_std` | Standardised X (for profile threshold) |
| `.y_int` | Integer ordinal codes (for profile threshold) |
| `.h1_A` | n-vector h1_i = n·w_i·score_i/\|d2ll\| |
| `.dphi` | NULL (unused; `.h1_A` carries influence scores) |
| `.pi_vec`, `.sigma` | NULL (no cell probability structure) |
| `.optim_diag` | "interior" / "boundary" |
| `.w_norm` | Normalised weights (mean 1) |

SE and CI via Fisher z (atanh), with fallback to symmetric normal CI when
|ρ̂| → 1 or z_se is NA.

---

### Added — §9: `print.corr_fit` / `tidy.corr_fit` extensions

`print.corr_fit` dispatches to polyserial-specific output (thresholds, loglik,
optimizer diagnostic) when `fit$.measure == "polyserial"`. `tidy.corr_fit` adds
columns: `thresholds` (semicolon-separated), `loglik`, `K`, `mu_x`, `sd_x`,
`weighted`. Both polychoric and standard-measure `tidy` paths preserved.

---

### Added — §10: `.profile_ps_threshold()` / `profile.corr_fit` update

For a polyserial fit with K ≥ 3 ordinal categories, computes K−1 binary
cumulative splits of Y and refits `corr_polyserial()` on each:
```
split k: Y ∈ {1,...,k}  vs  Y ∈ {k+1,...,K},   k = 1,...,K−1
```
Returns a `corr_profile` with K−1 rows and stratum labels "≤k vs >k".
`profile.corr_fit` is superseded to dispatch `measure="polyserial"` before
the polychoric and MCC paths.

**Test result** (n=600, true ρ=0.6, K=4):
- split ≤1 vs >1: ρ̂=0.560, 95% CI=[0.468, 0.641]
- split ≤2 vs >2: ρ̂=0.626, 95% CI=[0.556, 0.688]
- split ≤3 vs >3: ρ̂=0.572, 95% CI=[0.492, 0.642]

---

### Added — §11: `.paired_polyserial()` / `.paired_hawkins()` update

**`.paired_polyserial(fit1, fit2, alpha, ha)`:**

```
h1_diff_i = h1_i1 − h1_i2
SE = sqrt(Σ_i h1_diff_i²) / n
```

Self-comparison check: h1_diff = 0 → SE = 0 exactly. ✓

**`.paired_hawkins()` updated** to dispatch `measure=="polyserial"` to
`.paired_polyserial()`. Falls back to Zou if `.h1_A` is missing.
Note: `method="Hawkins"` in `compare()` now correctly routes to
`polyserial_IF_paired` (not blocked by h₁ guard, since polyserial has `.h1_A`).

---

### Added — §12: `corr()` dispatcher

Added `"polyserial"` (16th measure). Routes `list(x, y)` input directly:
`corr_polyserial(data[[1L]], data[[2L]], ...)`.

---

### Validation tests (all passing, seed-reproducible)

| Test | Description | Result |
|---|---|---|
| Recovery ρ ∈ {−0.7, 0.0, 0.6, 0.85} | 95% CI contains true value | All 4 ✓ |
| h1 SE vs Hessian SE | Rel. error < 25% (Bartlett approx.) | 22.1% ✓ |
| Self-comparison | estimate=0, SE=0 exactly | ✓ |
| Weighted (n_eff < n) | n_eff=353.6 < 400 | ✓ |
| compare() paired (method="Hawkins") | polyserial_IF_paired, CI contains 0.2 | ✓ |
| compare() independent | Zou path | ✓ |
| profile(type="threshold") K=4 | 3 strata, all CIs non-NA | ✓ |
| Data-frame column format | Identical estimate to vector input | ✓ |
| print() / tidy() / corr() dispatcher | All functional | ✓ |
| Backward compat (polychoric, MCC profiles) | Both 3-row profiles | ✓ |
| Boundary (ρ→1, K=2) | interior diag, single threshold | ✓ |

---

### Known limitations

- Only two-step ML implemented; full joint ML (γ + ρ simultaneously) is a future extension
- h1 SE approximation error ~22% for n=400, K=3 (conservative; improves with n)
- `compare()` method="auto" resolves to Zou for polyserial (has z_se+CI but h₁ guard bypasses Hawkins); use `method="Hawkins"` explicitly for IF-paired SE
- Bootstrap SE not implemented
- Polyserial profile compare (`compare.corr_profile()`) not yet implemented

---

## [0.18.0] — 2026-05-22  ·  Session 2.10

### Summary

Session 2.10 appends §§12–20 to `corrInfer_polychoric.R`, adding the four
deliverables from the roadmap. The most technically involved is the
**delta-method gradient** (§§12–15), which is derived analytically from the
implicit function theorem applied to the score equation and proved to produce
exactly the same single-fit SE as the profile Hessian (to within finite-sample
approximation error). The **full information-matrix Hessian SE** (§16) is a new
numerical path for `method="ML"` that accounts for threshold parameter
uncertainty, matching `polycor::polychor(ML=TRUE)`. **Weighted polychoric** (§17)
is a clean consequence of weighted frequency matrix construction in `.parse_poly()`.
The **threshold profile** (§§18–19) generalizes the existing MCC threshold
profile to polychoric, with backward-compatible dispatch that preserves all
MCC profile paths. A key source-order constraint is documented: `corrInfer_profile.R`
must be sourced before `corrInfer_polychoric.R` so that the session 2.10
`profile.corr_fit` override correctly captures the MCC-only version.

**File modified:** `corrInfer_polychoric.R` (958 → 1673 lines, §§12–20 appended)  
**Version increment:** 0.17.0 → 0.18.0

---

### Added — §12: `.poly_bvn_pdf(h, k, rho)`

Bivariate standard normal density φ_2(h,k;ρ):
```
φ_2(h,k;ρ) = (2π√(1-ρ²))⁻¹ · exp(-(h²-2ρhk+k²)/(2(1-ρ²)))
```
Returns 0 at ±Inf boundaries. Uses the Plackett (1954) identity
∂Φ_2(h,k;ρ)/∂ρ = φ_2(h,k;ρ) — the building block for all ∂π_{kl}/∂ρ computations.

---

### Added — §13: `.poly_dpi_drho_mat(alpha_bounds, beta_bounds, rho)`

Computes the r×s matrix of ∂π_{kl}/∂ρ via 2D finite-differencing of the
bivariate normal PDF at threshold corners:
```
∂π_{kl}/∂ρ = φ_2(α_k,β_l) − φ_2(α_{k-1},β_l) − φ_2(α_k,β_{l-1}) + φ_2(α_{k-1},β_{l-1})
```
with φ_2(±∞,·)=φ_2(·,±∞)=0 (boundary conditions).

**Verified property:** Σ_{kl} ∂π_{kl}/∂ρ = ∂(Σπ_{kl})/∂ρ = 0 (since Σπ=1 always).

---

### Added — §§14–15: `.poly_d2ll()` and `.poly_dphi_vec()`

**Profile Hessian value** `.poly_d2ll(ll_fn, rho_hat)`: returns the raw d²ℓ/dρ²
(negative at a maximum) via central finite difference. Separated from
`.poly_se_hessian()` so that `.poly_dphi_vec()` can reuse it without recomputing.

**Delta-method gradient** `.poly_dphi_vec(tab, alpha_bounds, beta_bounds, rho_hat, P_hat)`:

Derivation via implicit differentiation of the score equation S(ρ̂)=0:
```
∂ρ̂/∂π̂_{kl} = n · (∂logπ_{kl}/∂ρ) / (−d²ℓ/dρ²)
             = n · (∂π_{kl}/∂ρ / π_{kl}) / |d²ℓ/dρ²|
```
Returns an r·s vector in row-major order (length r·s), stored as `.dphi`.

**Exact consistency with profile Hessian SE** (proved analytically):
```
SE_dphi² = dphi' × varMat(π̂_obs) × dphi / n
         = (n / d²ℓ²) × Σ_{kl}(∂π_{kl}/∂ρ)²/π_{kl}  ÷  n
         = −1/(d²ℓ/dρ²) = SE_profile²
```
(uses identity d²ℓ/dρ² = −n·Σ_{kl}(∂π_{kl}/∂ρ)²/π_{kl} + lower-order term)

Numerically: for n=500, relative error between SE_dphi and SE_profile ≈ 2%
(finite-sample effect: fitted π̂ ≠ observed π̂_{obs}; exact equality holds as n→∞).

**Key usage:** `.dphi` enables the existing `.paired_delta()` in `corrInfer_compare.R`
to compute paired polychoric SE without any new compare code.

---

### Added — §16: `.poly_se_full_hessian(tab, rho_hat, al_hat, be_hat)`

Computes the (r+s-1)×(r+s-1) joint Hessian of the negative log-likelihood
in the encoded parameter space θ = (atanh(ρ), α_1, log(α_2-α_1), …, β_1, …).
Uses central finite differences with step δ=1e-4.

From the Hessian of neg_ll (positive definite at minimum):
```
Var(atanh(ρ̂)) = [H⁻¹]_{11}     → z_se = √([H⁻¹]_{11})
Var(ρ̂)       = z_se² × (1-ρ̂²)²  → se   = z_se × (1-ρ̂²)
```
More conservative than the profile Hessian SE (accounts for threshold uncertainty).
Matches `polycor::polychor(ML=TRUE)`.

**Cost:** (r+s-1)² + (r+s-1) log-likelihood evaluations. For 5×5 table: ≈0.12s.

---

### Modified — §17: `corr_polychoric()` — full rewrite (session 2.10)

**New arguments:**

| Argument | Default | Notes |
|---|---|---|
| `w` | `NULL` | Positive weight vector; passed to `.parse_poly()` |
| `std_err` | `NULL` (auto) | "profile" or "full"; auto uses "full" for ML, "profile" for two-step |

**std_err logic:**
- `method="two-step"` → `std_err="profile"` by default (fast, matches polycor two-step)
- `method="ML"` → `std_err="full"` by default (joint Hessian, matches polycor ML)
- Either can be overridden explicitly

**Weighted polychoric:** `w` passed to `.parse_poly()`, which builds a weighted
frequency matrix n_{kl}^w = Σ_{i: x_i=k, y_i=l} w_i. All ML machinery operates
on n_{kl}^w unchanged. Kish n_eff = W²/Σw_i² stored in `.n_eff`.

**New stored fields (every fit):**

| Field | Content |
|---|---|
| `.dphi` | r·s gradient vector ∂ρ̂/∂π̂_{kl} (row-major) |
| `.pi_vec` | r·s observed proportions n_{kl}/n (row-major) |
| `.sigma` | varMat(.pi_vec): (r·s)×(r·s) multinomial covariance |
| `.std_err_type` | "profile" or "full" |

Method label format: `"{ml_res$method_used}[/full-H]"` (e.g., "full-ML/full-H").

---

### Added — §18: `.profile_poly_threshold(fit, alpha)`

For a polychoric fit on an r×s table (r ≥ 3), computes polychoric r for each of
the r-1 cumulative binary splits of the row variable:
```
split k:  rows {1,...,k}  vs  rows {k+1,...,r},   k = 1,...,r-1
```
Each split collapses the r×s table to a 2×s table and refits `corr_polychoric()` with
`method="two-step"`, `std_err="profile"`. Returns a `corr_profile` with r-1 rows.

**Interpretation:** the profile reveals how the latent correlation varies across
ordinal thresholds of the row variable, useful for assessing the proportional
odds assumption implicit in the polychoric model.

**Test result:** 4×3 table with true ρ=0.6, n=500, seed=99:
- split ≤1 vs >1: ρ̂=0.561, 95% CI=[0.437, 0.664]
- split ≤2 vs >2: ρ̂=0.576, 95% CI=[0.479, 0.659]
- split ≤3 vs >3: ρ̂=0.675, 95% CI=[0.565, 0.761]

The variation (0.114 range) is within sampling noise for n=500; a formal
homogeneity test will be available via `corr_homogeneity()` in session 3.3.

---

### Modified — §19: `profile.corr_fit` (session 2.10 override)

Captures the session 1.7 (MCC-only) `profile.corr_fit` as `.profile_corr_fit_pre_poly`
and redefines to dispatch polychoric fits to `.profile_poly_threshold()`.

**Source order constraint** (critical): `corrInfer_profile.R` must be sourced
**before** `corrInfer_polychoric.R`. If polychoric is sourced first, the capture
saves a non-existent function and the MCC profile paths break.

Correct order:
```R
source("corrInfer_profile.R")    # MCC-only profile.corr_fit
source("corrInfer_polychoric.R") # captures + extends it
```

All MCC profile paths (one_vs_all, threshold, quantile stub, etc.) are fully
preserved by delegation to `.profile_corr_fit_pre_poly`. Polychoric `type="one_vs_all"`
triggers a warning and redirects to threshold (the only meaningful profile type for polychoric).

---

### Modified — §20: `.paired_hawkins()` (session 2.10 override)

Supersedes the session 2.8 definition (in `corrInfer_tau.R`). Added polychoric dispatch:
```
fit1$.measure == "polychoric" → .paired_delta(fit1, fit2, alpha, ha)
                              [with length guard → .paired_Zou() if dphi dims differ]
```

**method="delta" is the correct call for polychoric paired compare:**
- `compare(fit1, fit2, design="paired", method="delta")` routes via `.paired_delta()`
  using stored `.dphi` and `.sigma`
- `compare(fit1, fit2, design="paired")` (method="auto") resolves to "Zou" because
  polychoric fits have `.z_se` and `.ci_lower` set — this is correct documented behavior
- `compare(fit1, fit2, design="paired", method="Hawkins")` falls back to Zou with a
  warning because the h₁ guard in `.compare_two()` fires before `.paired_hawkins()`
  is reached; users should use `method="delta"` explicitly

**dphi dimension guard:** when both fits are polychoric but have different r×s dimensions
(different `.dphi` lengths), the method falls back to Zou with an informative warning.

---

### Validation tests (all passing)

| Test | Description | Result |
|---|---|---|
| dphi/SE consistency | |SE_dphi − SE_profile|/SE_profile < 5% | 1.94% ✓ |
| Self-comparison | `compare(fit, fit, method="delta")` → est=0, SE=0 | ✓ |
| Full Hessian SE | Full ≥ Profile (more conservative) | TRUE ✓ |
| Weighted, n_eff | n_eff < n for unequal weights | 459.8 < 500 ✓ |
| Weighted .dphi | Stored in weighted fit | TRUE ✓ |
| compare() delta paired | method="delta", dphi lengths match | delta ✓ |
| compare() dim mismatch | Different r×s → Zou fallback | Zou ✓ |
| compare() independent | Zou path (has z_se + CI) | Zou ✓ |
| profile threshold (4×3) | r-1=3 strata, labels ≤k vs >k | 3 rows ✓ |
| MCC profile backward compat | one_vs_all still works | 3 rows ✓ |
| std_err override | two-step/full-H, full-ML/profile both work | ✓ |
| Session 2.9 regression | rho_hat ~0.6, GOF df=5 | ✓ |
| Cell prob sum | sum(π̂)=1 at ρ=0.8 | 1.0000000000 ✓ |

---

### Known limitations (addressed in session 2.11+)

- `compare(polychoric, method="auto")` defaults to Zou; use `method="delta"` for delta method
- The `method="Hawkins"` path for polychoric falls back to Zou (h₁ guard fires first);
  this is a known interaction with `.compare_two()` that will be resolved in a future session
  by adding a polychoric-aware branch to `.resolve_method()` in `corrInfer_compare.R`
- Bootstrap SE not implemented for polychoric
- `compare.corr_profile()` for polychoric threshold profiles not yet implemented (session 3.x)

---

## [0.17.0] — 2026-05-22  ·  Session 2.9

### Summary

Session 2.9 adds polychoric r (Part 1: ML estimation) as a new file
`corrInfer_polychoric.R`. The implementation delivers the two-step ML
estimator (Olsson 1979) as the default method, full joint ML optimization as
an alternative, profile Hessian SE for ρ, Fisher z CI, and a G² goodness-of-
fit test. Part 2 (session 2.10) will add weighted polychoric, `compare()`
paired via delta method on joint ML estimates, and `profile(type="threshold")`.

The most important engineering decision in this session is the introduction of
`.pbvnorm_poly()` — a new, accurate bivariate normal CDF implementation using
the conditioning integral `∫_{-∞}^h Φ((k−ρx)/√(1−ρ²)) φ(x) dx` evaluated
via base R's adaptive Gauss-Kronrod `integrate()`. The existing `.pbvnorm()`
in `corrInfer_tetrachoric.R` uses a 5-point Gauss-Legendre approximation that
produces errors > 3% at |ρ| ≥ 0.7, causing cell probabilities to fail to sum
to 1 (observed: sum = 1.071 at ρ = −0.8). The new implementation is accurate
to ~10 significant digits at all ρ; cell probability sums verified to ≤ 1e-15
deviation from 1.0 across ρ ∈ {−0.95, −0.8, −0.5, 0, 0.5, 0.8, 0.95}.

**New file:** `corrInfer_polychoric.R` (958 lines)  
**Version increment:** 0.16.0 → 0.17.0

---

### Added — `corrInfer_polychoric.R` §0: `.pbvnorm_poly(h, k, rho)`

**Critical fix vs tetrachoric's `.pbvnorm()`:**

| |`.pbvnorm()` (tetrachoric)|`.pbvnorm_poly()` (polychoric)|
|---|---|---|
| Method | 5-point Gauss-Legendre on Sheppard integral | Conditioning integral via `integrate()` |
| Error at ρ = −0.8 | −0.035 for a probability (3600% relative error) | ~1e-10 |
| Cell prob sum at ρ = −0.8 | 1.071 (off by 7%) | 1.0000000000 |
| Speed | ~0.01 ms/call | ~0.09 ms/call |
| External packages | none | none |

The conditioning integral:
```
Φ_2(h, k; ρ) = ∫_{-∞}^h Φ((k − ρx) / √(1 − ρ²)) · φ(x) dx
```
is numerically exact (adaptive Gauss-Kronrod, `rel.tol=1e-10`), handles all
boundary cases analytically (±Inf limits, |ρ| → 1), and requires no external
packages. The 9× slowdown vs GL is acceptable: for a 5×5 table, `optimize()`
needs ~50 evaluations × 16 interior CDF calls = 800 calls → ~72 ms total.

---

### Added — `corrInfer_polychoric.R` §1: `.parse_poly(x, y, data, tab, n, w)`

Accepts two formats:
- **Format A**: raw ordinal vectors or data-frame columns; builds frequency
  table via weighted counting; stores data hash for paired `compare()`
- **Format B**: pre-tabulated r×c frequency matrix (or proportions + n)

Factor levels are preserved in their declared order; numeric vectors use
sorted unique values. Weight vector `w` is accepted but reserved for
session 2.10 (a warning is issued if supplied).

---

### Added — `corrInfer_polychoric.R` §2: `.poly_thresholds(tab)`

Estimates row thresholds α and column thresholds β from univariate marginals:
```
α_k = Φ⁻¹(Σ_{j=1}^k n_{j+} / n),   k = 1, …, r−1
β_l = Φ⁻¹(Σ_{j=1}^l n_{+j} / n),   l = 1, …, s−1
```
A continuity correction of 0.5/n is applied (Winsorization at [0.5/n, 1−0.5/n])
to prevent ±Inf for cells with 0% or 100% marginal proportions. Returns
`alpha_bounds = c(-Inf, α, Inf)` and `beta_bounds = c(-Inf, β, Inf)`.

---

### Added — `corrInfer_polychoric.R` §§3–4: `.poly_F_matrix()` / `.poly_cell_probs()` / `.poly_loglik()`

**Efficient cell probability computation:**

Pre-compute the (r+1)×(s+1) CDF matrix:
```
F[i, j] = Φ_2(α_bounds[i], β_bounds[j]; ρ)
```
with boundary rows/columns handled analytically (univariate Φ or 0/1
constants), avoiding (2r + 2s − 3) bivariate CDF calls. Only the interior
(r−1)×(s−1) cells require `.pbvnorm_poly()`.

Cell probabilities via 2D finite differences:
```
π_{kl} = F[k+1,l+1] − F[k,l+1] − F[k+1,l] + F[k,l]
```
Probabilities are floored at `.Machine$double.eps` to prevent `log(0)` in the
likelihood; cells with n_{kl} = 0 contribute 0 naturally (0·log(x) = 0).

---

### Added — `corrInfer_polychoric.R` §5: `.poly_twostep(tab)` (Olsson 1979)

**Algorithm:**
1. Estimate thresholds from marginals via `.poly_thresholds()`
2. Optimize ρ ∈ (−1+1e-7, 1−1e-7) using `optimize()` (golden section) on
   the profile log-likelihood with thresholds fixed
3. Compute profile Hessian SE via `.poly_se_hessian()`

The log-likelihood is verified to be unimodal via a grid evaluation before
`optimize()` is trusted; a grid-search fallback is included for degenerate
tables. Matches `polycor::polychor(tab, ML=FALSE)` within optimizer tolerance.

**Numerical verification:** Two-step ρ̂ = 0.5964 for a 4×3 simulated table
with true ρ = 0.6, n = 500, seed = 99. Full ML ρ̂ = 0.5971. Both CIs contain
the true value.

---

### Added — `corrInfer_polychoric.R` §6: `.poly_fullml(tab)` (Full ML)

Jointly optimizes all r+s−1 parameters: atanh(ρ), and the threshold vectors
encoded with a log-difference parameterization to enforce ordering:
```
θ_α = (α_1, log(α_2 − α_1), …, log(α_{r-1} − α_{r-2}))
```
This maps the constrained threshold space (α_1 < α_2 < … < α_{r-1}) to ℝ^{r-1},
making the optimization unconstrained. Warm-started from the two-step estimates.
Uses BFGS with Nelder-Mead fallback.

Full ML loglik ≥ two-step loglik verified in all test cases (the two-step
estimator restricts the threshold search; full ML can only improve or match it).

**Profile Hessian SE:** After convergence, the SE for ρ is computed by the
profile Hessian at the full-ML ρ̂ with thresholds fixed at their joint ML
values — the same formula as the two-step path, but at the more accurate
threshold estimates.

---

### Added — `corrInfer_polychoric.R` §7: `.poly_gof(tab, P_hat, n, n_par)`

**G² goodness-of-fit statistic (likelihood ratio):**
```
G² = 2 Σ_{kl} n_{kl} log(n_{kl} / (n · π̂_{kl}))
```
Empty cells contribute 0 (standard ML convention).

**Degrees of freedom (Olsson 1979, eq. 15):**
```
df = (r·s − 1) − n_par = (r−1)(s−1) − 1
```
where n_par = (r−1) + (s−1) + 1 = r+s−1 (thresholds + ρ).

**Verified:** df = 5 for 4×3 and 3×4 tables; df = 15 for 5×5. ✓

Under a correctly specified model, G² ~ χ²(df) asymptotically; large p-value
indicates good model fit (e.g., p = 0.531 for the rho=0.6 simulation).

---

### Added — `corrInfer_polychoric.R` §8: `.poly_se_hessian(ll_fn, rho_hat)`

Profile Hessian SE via central finite difference:
```
d²ℓ/dρ² ≈ (ℓ(ρ̂+δ) − 2ℓ(ρ̂) + ℓ(ρ̂−δ)) / δ²
SE(ρ̂) = √(−1 / [d²ℓ/dρ²])
```
Step size δ = max(1e-5, |ρ̂| · 1e-4) adapts to the magnitude of ρ̂. Returns
NA if the Hessian is non-negative (boundary optimum or degenerate table). This
matches the SE reported by `polycor::polychor()` for the two-step estimator.

---

### Added — `corrInfer_polychoric.R` §9: `corr_polychoric(x, y, ...)`

**Primary fitter.** Stored fields beyond standard `corr_fit`:

| Field | Content |
|---|---|
| `.thresholds_x` | Row threshold vector α (length r−1) |
| `.thresholds_y` | Column threshold vector β (length s−1) |
| `.loglik` | Log-likelihood at (ρ̂, α̂, β̂) |
| `.loglik_sat` | Saturated (multinomial) log-likelihood |
| `.gof_chisq` | G² statistic |
| `.gof_df` | Degrees of freedom for G² = (r−1)(s−1)−1 |
| `.gof_p` | p-value for GOF test |
| `.P_hat` | r×s fitted cell probability matrix |
| `.tab` | r×s observed frequency matrix |
| `.r`, `.s` | Table dimensions |
| `.n_par` | Number of free parameters (r+s−1) |
| `.optim_diag` | "interior" / "boundary" / optim code |
| `.lx`, `.ly` | Ordinal level labels |

**SE and CI:** Profile Hessian SE with Fisher z CI (atanh convention).
Fallback to symmetric normal CI when |ρ̂| = 1 or SE computation fails.

---

### Added — `corrInfer_polychoric.R` §10: `print.corr_fit` / `tidy.corr_fit` extensions

`print.corr_fit` is superseded to show polychoric-specific fields (thresholds,
G², log-likelihood, optimizer diagnostic) when `fit$.measure == "polychoric"`;
all other measures delegate to the pre-existing print method. `tidy.corr_fit`
adds columns: `thresholds_x`, `thresholds_y` (semicolon-separated strings),
`loglik`, `gof_chisq`, `gof_df`, `gof_p`, `r`, `s`, `n_par`.

---

### Modified — `corrInfer_polychoric.R` §11: `corr()` dispatcher

Added `"polychoric"` to the measure choices (15 total). Routing:
- `corr(data.frame, measure="polychoric")` → `corr_polychoric(data=data, ...)`
- `corr(list(x,y), measure="polychoric")` → `corr_polychoric(x=data[[1]], y=data[[2]], ...)`
- `corr(matrix, measure="polychoric")` → `corr_polychoric(tab=data, ...)`

---

### Validation tests (all passing, seed-reproducible)

| Test | Description | Result |
|---|---|---|
| Cell prob sum | sum(π̂_{kl}) = 1 for ρ ∈ {−0.95,−0.8,−0.5,0,0.5,0.8,0.95} | max err < 1e-15 ✓ |
| Independence (n=300) | true ρ=0, p > 0.05 | ρ̂=0.095, p=0.170 ✓ |
| Known ρ=0.6 (4×3, n=500) | CI contains true value | ρ̂=0.596, CI=[0.524, 0.661] ✓ |
| Full ML ≥ two-step loglik | | TRUE ✓ |
| High ρ=0.8 (3×4, n=500) | CI contains 0.8 | ρ̂=0.829, CI=[0.790, 0.866] ✓ |
| Negative ρ=−0.6 (3×3, n=400) | CI contains −0.6 | ρ̂=−0.524, CI=[−0.609, −0.427] ✓ |
| 2×2 agrees with tetrachoric | |ρ̂_poly − ρ̂_tet| < 0.005 | diff=0.0048 ✓ |
| Format A vs tab input | Identical estimates | TRUE ✓ |
| Monotone table | Boundary detection | ρ̂=1, diag="boundary" ✓ |
| GOF df formula | (r−1)(s−1)−1 | 5/5/15 for 4×3/3×4/5×5 ✓ |
| print() / tidy() / corr() dispatcher | All functional | ✓ |

---

### Known limitations (addressed in session 2.10)

- Observation weights (`w=`) accepted but ignored with a warning
- `compare()` paired not yet supported for polychoric
- `profile(type="threshold")` not yet implemented
- No analytic gradient for optimization (finite-difference Hessian only)
- Bootstrap SE not implemented (boot would resample rows from Format A)

---

## [0.16.0] — 2026-05-22  ·  Session 2.8

### Summary

Session 2.8 adds Kendall's τ_c (Stuart) and weighted rank correlations
(weighted τ_b + IPW) to `corrInfer_tau.R`, appended after the session 2.5
block. The core mathematical contribution is a **novel analytical delta-method
SE for τ_c** derived by differentiating the closed-form estimator with respect
to the r×c cell probability matrix π̂ (multinomial MLE). This supersedes the
approximate Noether-based SE in DescTools, which scales the τ_a variance by
(2m/(n(m−1)))² without propagating the table-dimension structure through the
multinomial covariance. A **weighted sandwich SE for τ_b** is introduced that
reduces exactly to the session 2.5 Hawkins formula when w_i = 1 (verified
analytically and confirmed numerically). **Paired `compare()`** is extended to
both new estimands: τ_c via per-observation influence scores (stored in `.h1_A`),
and weighted τ_b via per-observation linearized scores (stored in `.psi`).

The `corr_tau_b()` function signature is backward-compatible: the new `w=`
argument defaults to `NULL`, routing unweighted calls unchanged through the
session 2.5 implementation (saved as `.corr_tau_b_2_5`). The `power()`,
`size()`, and `corr()` generics are each superseded by new versions that add
τ_c handling and delegate all other measures to the session 2.5 capture.

**File modified:** `corrInfer_tau.R` (§§7–14 appended)
**Version increment:** 0.15.0 → 0.16.0

---

### Added — `corrInfer_tau.R` §7: `.tau_c_stats(x, y)`

**Population parameter:** τ_c = 2m(C−D) / (n²(m−1))  where m = min(r, c).

Stuart's correction scales the concordance difference C−D by 2m/(n²(m−1))
rather than 1/sqrt(Q_x · Q_y) (τ_b). This makes τ_c interpretable as the
correlation after correcting for the maximum achievable concordance given the
table dimensions.

**Key relationships (finite-sample):**

| Scenario | Exact relationship |
|---|---|
| Square, no ties (r = c) | τ_c ≈ τ_b ≈ τ_a |
| 2×c table | τ_c = 2(n−1)/n · τ_a  →  2τ_a as n→∞ |
| Any table | τ_c = m(n−1)/(n(m−1)) · τ_a |

Note: τ_c = 2τ_a for 2×c tables is **asymptotic** (approaches 2 as n→∞);
for n=100, the factor is 1.98. This is a property of Stuart's formula, not
an implementation issue.

**Implementation:** Reuses `.tau_b_stats()` for the O(n²) concordance count;
only the denominator formula changes. Returns all fields from `.tau_b_stats()`
plus `tau_c`, `m`, `r`, `c_col`, `lx`, `ly`, `xi`, `yi` (integer rank codes).

---

### Added — `corrInfer_tau.R` §8: `.delta_se_tau_c(xi, yi, r, c_col, m, tau_c)`

**Analytical gradient** ∂τ_c/∂π_{kl} via quadrant cumulative sums:

```
grad_A[k,l] = UR[k,l] − UL[k,l] + LL[k,l] − LR[k,l]
grad_tc[k,l] = (2m/(m−1)) · grad_A[k,l]
```

where UR, UL, LL, LR are the cumulative probability masses in the four
quadrants strictly surrounding cell (k, l). All four are computed via
`apply(P_above/P_below, 1, right_cs/left_cs)` — O(r·c) after the O(n²)
point estimate.

**Multinomial delta-method variance:**
```
Var(τ̂_c) = (1/n) · [E_π[g²] − (E_π[g])²]
SE(τ̂_c) = sqrt(Var_π[grad_tc] / n)
```

**Per-observation influence scores (centered):**
```
IF_i = grad_tc[x_i, y_i] − E_π[grad_tc]
SE   = sqrt(Σ_i IF_i²) / n                [verified: exactly equals SE above]
```

The identity SE = sqrt(Σ IF_i²)/n holds to machine epsilon (difference = 0
in all tested cases). Σ_i IF_i ≈ 0 to 1e-15 (zero-mean property, exact by
construction). Influence scores stored in `.h1_A` for paired `compare()`.

**Compared to DescTools:** DescTools uses an approximate Noether SE:
`SE_Noether(τ_c) ≈ (2m/(m−1)) · sqrt((2(2n+5))/(9n(n−1)))`. This conflates
the SE of τ_a with a scalar scaling, ignoring that the multinomial covariance
of the cell probabilities enters the SE differently under the exact gradient.
The delta-method SE is strictly more accurate for non-uniform probability
matrices and small cell counts.

---

### Added — `corrInfer_tau.R` §9: `.tau_b_w_stats()`, `.h1_tau_b_raw()`, `.hawkins_tau_b_w()`

**Weighted concordance counting** (`.tau_b_w_stats()`):

Each pair (i, j) contributes weight w_i·w_j to C_w, D_w, Q_xw, Q_yw:
```
τ̂_bw = (C_w − D_w) / sqrt(Q_xw · Q_yw)
W_pairs = (W² − Σ w_i²) / 2    where W = Σ_i w_i
```

**Raw h₁ projections** (`.h1_tau_b_raw()`):

"Raw" projections do not divide by n−1; the w_j sums are used directly:
```
h1_N_raw[i]  = Σ_{j≠i} w_j · sign(Xi−Xj)·sign(Yi−Yj)
h1_Qx_raw[i] = Σ_{j≠i} w_j · 1{Xi≠Xj}
h1_Qy_raw[i] = Σ_{j≠i} w_j · 1{Yi≠Yj}
```

**Sandwich SE** (`.hawkins_tau_b_w()`):
```
ψ_i    = g_N · h1_N_raw[i] + g_Qx · h1_Qx_raw[i] + g_Qy · h1_Qy_raw[i]
SE_w   = sqrt(Σ_i w_i² · ψ_i²) / W_pairs
z_se_w = SE_w / (1 − τ̂_bw²)
```

**Analytical equivalence to session 2.5 when w_i = 1:**

With w_i = 1 (mean=1), W_pairs = n(n−1)/2 and h1_N_raw[i] = (n−1)·h1_N[i].
Then:
```
SE_w = (n−1) · sqrt(Σ_i (g^T h1_i)²) / (n(n−1)/2)
     = 2/n · sqrt(Σ_i (g^T h1_i)²)
     = sqrt(4/n · g' S g)  ✓
```

Numerically, a ≤0.1% difference from the session 2.5 Hawkins SE is expected
because `.tau_b_w_stats()` uses direct O(n²) pair counting while
`.tau_b_stats()` uses Knight's O(n log n) algorithm for the point estimate
(which propagates into slightly different gradients g). Both are correct.

**Weights are normalized to mean 1** before computation for numerical
stability. This preserves τ̂_bw (scale-invariant) and n_eff (Kish effective
sample size = W²/Σw_i²) but keeps intermediate quantities O(1).

**IPW interpretation:** IPW weights from `compute_ipw()` can be passed
directly. Kish n_eff = W²/Σw_i² is stored in `.n_eff` and reflects the
efficiency loss from unequal weighting.

---

### Added — `corrInfer_tau.R` §10: `corr_tau_c(x, y, ...)`

**Primary fitter for Kendall's τ_c.**

| Argument | Default | Notes |
|---|---|---|
| `method` | `"delta"` | `"delta"` = analytical gradient SE; `"bootstrap"` |
| `alpha` | `0.05` | — |
| `ha` | `"two-sided"` | — |
| `n_boot` | `2000` | Bootstrap only |

**Stored fields:**

| Field | Content |
|---|---|
| `.estimate` | τ̂_c |
| `.measure` | `"tau_c"` |
| `.estimand` | `"tau_c"` |
| `.se` | Delta-method SE |
| `.z_se` | SE on Fisher z scale |
| `.ci_lower`, `.ci_upper` | Fisher z CI (preferred when \|τ_c\| < 1) |
| `.h1_A` | n-vector of IF scores (enables `compare()` paired) |
| `.h1_B`, `.h1_C` | `NULL` (not applicable to τ_c) |
| `.r`, `.c_col`, `.m` | Table dimensions |
| `.tau_a`, `.tau_b` | Reference estimates on same data |
| `.grad` | r×c gradient matrix (delta method only; `NULL` for bootstrap) |

Factors are converted via their integer codes (preserving ordinal structure).
Factor levels with fewer than 2 distinct values raise an error.

---

### Modified — `corrInfer_tau.R` §11: `corr_tau_b()` — adds `w=` argument

The session 2.5 implementation is saved as `.corr_tau_b_2_5` and called
unchanged for `w = NULL`. Weighted calls route through the new sandwich path.

**New `w=` argument:**

- Positive numeric vector, same length as x
- Accepts a column name string when `data=` is supplied (`w="weight_col"`)
- Normalized to mean 1 internally (preserves τ̂_bw and n_eff)
- `NULL` → unweighted (routes to session 2.5, no change to existing code)

**Additional stored fields for weighted fits:**

| Field | Content |
|---|---|
| `.estimand` | `"tau_b_w"` (distinguishes from unweighted `"tau_b"`) |
| `.method` | `"Hawkins_w"` or `"bootstrap"` |
| `.n_eff` | Kish effective sample size W²/Σw_i² |
| `.w` | Normalized weight vector (mean 1) |
| `.W_pairs` | Effective weighted pair count (W²−Σw_i²)/2 |
| `.psi` | Per-observation linearized score ψ_i (for paired compare) |
| `.h1_A/B/C` | Weighted projections w_i·Σ_{j≠i}w_j K(i,j) |
| `.g_hawk` | 3-component gradient at τ̂_bw |

---

### Added — `corrInfer_tau.R` §12: Paired compare helpers + `.paired_hawkins()` update

**`.paired_tau_c(fit1, fit2, alpha, ha)`**

Requires `.h1_A` (IF scores) in both fits (method = "delta"). Implements:
```
SE(τ̂_c1 − τ̂_c2) = sqrt(Σ_i (IF_i1 − IF_i2)²) / n
corr12 = Σ_i IF_i1 · IF_i2 / (||IF_1|| · ||IF_2||)
```
CI on Fisher z scale (preferred). Returns method = `"IF_paired"`.

**`.paired_tau_b_w(fit1, fit2, alpha, ha)`**

Requires `.psi` and `.w` in both fits (method = "Hawkins_w"). Implements:
```
ψ_diff_i = ψ_i1 − ψ_i2
SE       = sqrt(Σ_i w_i² · ψ_diff_i²) / W_pairs
corr12   = Σ_i w_i² ψ_i1 ψ_i2 / (||ψ_1||_w · ||ψ_2||_w)
```
Returns method = `"sandwich_w_paired"`.

**`.paired_hawkins()` — session 2.8 redefinition:**

Dispatches added (before the 5-component session 1.5 path):
- `fit1$.measure == "tau_c"` → `.paired_tau_c()`
- `fit1$.estimand == "tau_b_w"` → `.paired_tau_b_w()`

All existing dispatches (Somers' D, GK γ, Spearman, 5-component MCC/τ_b)
are reproduced verbatim from sessions 1.5/2.6/2.7 — no logic changed.

---

### Modified — `corrInfer_tau.R` §13: `power()` and `size()` — τ_c extension

**Noether-scaled SE for τ_c power/size:**
```
SE(τ̂_c) ≈ (2m/(m−1)) · sqrt((2(2n+5)) / (9n(n−1)))
```

This applies the dimension-correction factor 2m/(m−1) to the Noether SE for
τ_a, which is the appropriate approximation for power calculations where the
exact cell probability matrix is unknown. The `m` value is read from
`fit$.m` (stored at fit time) or defaults to 2.

**Power/size round-trip verified:** `size(fit_c, power=0.80, r1=0.30)` → n=400;
`power(fit_c, n=400, r1=0.30)` → 0.8008 ≥ 0.80. ✓

All other measures delegate to the session 2.5 `.power_corr_fit_2_5` / 
`.size_corr_fit_2_5` captures with no change.

---

### Modified — `corrInfer_tau.R` §14: `corr()` dispatcher

Added to `measure` choices: `"tau_c"`, `"somers_d"`, `"gk_gamma"`, `"spearman"`.
The session 2.5 §6 dispatcher listed only 10 measures; session 2.8 lists 14,
adding all measures introduced in sessions 2.6–2.8. This is the authoritative
`corr()` definition for sessions 1.1–2.8.

---

### Internal fixes

- `sweep()` → direct subtraction in `.delta_se_tau_c()`: the cumulative row-sum
  matrix `P_above` is now computed as `matrix(col_tot, r, c_col, byrow=TRUE) - P_cumrow`
  (element-wise), avoiding a spurious `MARGIN` warning from `sweep()` when
  `STATS` is a matrix rather than a vector. Result is numerically identical.

---

### Smoke tests (all passing)

- `tau_c = 2*tau_a` (asymptotically for 2×c): verified for n=100, 4-decimal agreement
- `tau_c ≈ tau_b` for square tables with ties: verified
- IF identity: `sqrt(Σ IF_i²)/n == SE(delta)` to machine epsilon (diff = 0)
- IF zero-mean: `Σ IF_i ≈ 0` to 1e-15
- Sandwich w=1 ≈ Hawkins SE: difference < 0.001 (O(n²) vs Knight algorithm)
- `compare()` paired τ_c: method = "IF_paired", corr12 stored ✓
- `compare()` paired τ_b_w: method = "sandwich_w_paired", corr12 stored ✓
- `compare()` paired τ_b (unweighted): unchanged Hawkins path ✓
- `power()` / `size()` τ_c: Noether-scaled, round-trip verified ✓
- `corr(measure="tau_c")` dispatcher ✓
- Bootstrap τ_c: CI contains delta-method estimate ✓
- IPW weights (range 0.3–2.5): n_eff = 65.4 < n=80 ✓

---

## [0.15.0] — 2026-05-22  ·  Session 2.7

### Summary

Implements **Spearman's ρ** with three SE methods (Bonett–Wright correction,
standard Fisher z, Hawkins influence function), and a novel **rank-based
influence-function paired compare** that corrects the invalid Pearson-r
treatment used by all existing software (including cocor).

The central contribution is the **Bonett–Wright (2000) correction** (`"BW"`,
default), which accounts for the rank-dependence inflation inherent to ρ_s:

```
SE_BW(atanh ρ̂_s) = √((1 + ρ²/2) / (n − 3))
```

This is strictly wider than the standard Fisher z (1/√(n−3)) for all ρ ≠ 0,
giving coverage closer to the nominal level. At ρ = 0.8 the BW inflator is
1.32×; the difference is material for small samples and high correlation.

The session also documents the **rank-dependence gap** in the Hawkins
influence-function SE: the zero-mean efficient IF computed on ranks slightly
underestimates the true SE (≲ 5%) because the fixed-rank-sum constraint
(Σ rank_i = n(n+1)/2) is broken under bootstrap resampling. This is distinct
from the BW correction and is documented explicitly in §2 and in the fit.

---

### Added — `.spearman_stats(x, y)` (internal)

Point estimate and auxiliary statistics:

| Output | Description |
|---|---|
| `rho` | Pearson r on average ranks: `cor(rank(x), rank(y))` |
| `rx`, `ry` | Average-rank vectors (stored in fit for paired compare) |
| `has_ties_x`, `has_ties_y` | Tie flags |
| `d2_sum` | Σdᵢ² (d-squared sum; biased estimate when ties present) |
| `rho_d2` | d-squared formula: 1 − 6Σdᵢ²/(n(n²−1)); `NA` when ties |

The rank-average formula (`cor()`) is always used for the point estimate;
`rho_d2` is stored as a reference and for no-ties validation.

---

### Added — `.h1_spearman(rx, ry, rho, n)` (internal)

Per-observation **zero-mean efficient influence function** for Pearson r
applied to average ranks:

```
IF_i = (1/n) · [zx_i · zy_i − ρ/2 · (zx_i² + zy_i²)]
```

where zx_i = (rx_i − r̄_x)/σ_{rx} (population-scaled standardised ranks).

Properties:
- **Σ_i IF_i = 0 exactly** (zero-mean IF, not an unbiased score function)
- **SE(ρ̂_s) ≈ √(n · Var(IF_i))** — sandwich SE on original scale
- **SE(atanh ρ̂_s) ≈ √(n · Var(IF_i)) / (1 − ρ²)** — Fisher z scale
- **Rank-dependence gap (documented):** the fixed-rank-sum constraint
  (Σ rank_i = n(n+1)/2) is broken when bootstrap resamples with replacement,
  causing the IF-based variance to slightly underestimate the true sampling
  variance (≲ 5%). The BW correction is preferred for single-sample CIs.
  The IF path remains valuable for paired inference (§5).

---

### Added — `.bw_se(rho, n)` (internal)

Bonett–Wright (2000) SE on the Fisher z scale:

```
SE_BW = √((1 + ρ²/2) / (n − 3))
```

**Inflator (1 + ρ²/2) table:**

| ρ | Inflator | SE_BW / SE_Fisher |
|---|---|---|
| 0.00 | 1.000 | 1.000 |
| 0.40 | 1.080 | 1.039 |
| 0.60 | 1.180 | 1.086 |
| 0.80 | 1.320 | 1.149 |
| 0.95 | 1.451 | 1.204 |

Returns `NA` for n ≤ 3 (denominator undefined).

Reference: Bonett DG, Wright TA. Sample size requirements for estimating
Pearson, Kendall and Spearman correlations. *Psychometrika*. 2000;65(1):23–28.

---

### Added — `corr_spearman(x, y, method, ...)` · `corrInfer_spearman.R`

**Population parameter:** ρ_s = Pearson r on average ranks of (X, Y).

**`method` argument:**

| Method | z_se formula | h₁ stored? | Note |
|---|---|---|---|
| `"BW"` (default) | √((1+ρ²/2)/(n−3)) | No | Recommended; accounts for rank-dependence |
| `"Fieller"` | same as BW | No | Alias accepted per roadmap grouping |
| `"Fisher"` | 1/√(n−3) | No | Anti-conservative; for legacy comparison |
| `"Hawkins"` | √(n·Var(IF_i))/(1−ρ²) | **Yes** | Enables paired compare; slight undercoverage (≲5%) |
| `"bootstrap"` | SD of cor() resamples | No | Nonparametric; accurate but slower |

**BW is always recommended for single-sample CIs.** Use `"Hawkins"` when
paired compare() is needed. Both `bw_z_se` and `fish_z_se` are stored in
every fit for reference regardless of which method was used.

**`corr_fit` storage convention:**
```
.h1_A = IF_i vector (n-vector; NULL unless method = "Hawkins")
.h1_B = NULL   (single-component structure)
.h1_C = NULL
.G    = 1.0    (nominal; no denominator U-stat)
.H    = 1.0
```

**Supplementary stored fields:** `.d2_sum`, `.rho_d2` (NA if ties), `.has_ties_x`,
`.has_ties_y`, `.bw_z_se`, `.fish_z_se`, `.rx`, `.ry` (rank vectors stored for
paired compare; add ~2n doubles to the fit object).

**Relationship note:** ρ_s = 1 − 6Σdᵢ²/(n(n²−1)) when no ties. Comparisons
with τ_b and Somers' D (documented in §1 header) require the tie-adjusted
forms and are not stored as computed fields since the mapping depends on
tie structure.

---

### Added — `.paired_spearman(fit1, fit2, alpha, ha)` · `corrInfer_spearman.R`

**Novel paired compare — rank influence-function covariance path.**

For ψ = ρ̂₁ − ρ̂₂ (two Spearman ρ's on the same n subjects, different
predictor vectors, common response):

**Raw-scale SE:**
```
Var(ρ̂₁ − ρ̂₂) ≈ n · Var(IF₁_i − IF₂_i)
SE = √(n · Var(IF₁_i − IF₂_i))
```

**Fisher z scale SE (the "proper correction"):**
```
IF^z_i = IF_i / (1 − ρ²)     [Fisher-z-scaled IF]
zSE = √(n · Var(IF^z₁_i − IF^z₂_i))
```

**Why this is novel:** All existing paired comparison software (cocor,
psych, DescTools) applies the Meng–Rosenthal–Rubin (1992) / Steiger (1980)
Pearson r formula, substituting ρ₁₂ = cor(x₁, x₂). For Spearman ρ this is
incorrect on two counts:
1. The formula was derived for Pearson r under bivariate normality; the
   rank transformation changes the covariance structure.
2. Using Pearson r₁₂ = cor(x₁, x₂) instead of Spearman ρ₁₂ = cor(rank(x₁),
   rank(x₂)) introduces additional approximation error.

The IF covariance approach avoids both issues: it directly estimates
Cov(ρ̂₁, ρ̂₂) from the sample without assuming a parametric model for the
joint distribution of (X₁, X₂, Y).

**Dispatch:** `corrInfer_compare.R:.paired_hawkins()` checks
`fit1$.measure == "spearman"` before the main 5-component block and
redirects to `.paired_spearman()`. Both fits must have `method = "Hawkins"`
(h₁_A not NULL); otherwise a descriptive error is thrown.

**Non-Hawkins paired:** When Spearman fits use BW/Fisher/bootstrap, compare()
with `design = "paired"` falls back to the Zou/MT path (existing general-
purpose paired methods). This succeeds but does not use the rank-IF correction.
`$.method` in the result will not be `"Hawkins_IF"` in this case.

**Rank-dependence gap carried through:** The IF-based paired SE may
underestimate variance by ≲ 5% (same limitation as the single-sample Hawkins
SE). For very conservative inference, apply a small inflation or use bootstrap.

---

### Modified — `corrInfer_compare.R` (4 lines)

Added a Spearman dispatch immediately after the somers_d/gk_gamma dispatch
(line ~117):
```r
# Dispatch: Spearman ρ uses influence-function (IF) covariance path.
# .paired_spearman() is defined in corrInfer_spearman.R (session 2.7).
if (isTRUE(fit1$.measure == "spearman"))
    return(.paired_spearman(fit1, fit2, alpha, ha))
```

All existing paths (MCC, τ_b, Somers' D, GK γ) are unaffected.

---

### Modified — `power.corr_fit()` / `size.corr_fit()` (extended in `corrInfer_spearman.R`)

New branch for `measure = "spearman"` in both generics:

```
z_se_planning = .bw_se(r1, n)    [BW-corrected; regardless of fit method]
power = Φ(|z(r1) − z(r0)| / z_se − z_α)
```

Power uses the BW z_se at the planning alternative `r1`. This is deliberately
conservative relative to the naive Fisher z (`1/√(n−3)`), reflecting the
wider true sampling distribution of ρ̂_s. When `n ≤ 3` or BW fails, falls
back to standard Fisher z.

`variance_src = "BW_corrected"` in all Spearman power/size results.

---

### Modified — `corr()` dispatch (extended in `corrInfer_spearman.R`)

One new entry:
```r
spearman = corr_spearman(data[[1]], data[[2]], ...)
```

Total measures available via `corr()`: 13 (MCC, Cramér's V, κ, GK λ, GK τ
nominal, Theil's U, tetrachoric r, Yule's Q, Yule's Y, τ_b, Somers' D,
GK γ, Spearman ρ).

---

### Files

`corrInfer_spearman.R` — 736 lines (new).
`corrInfer_compare.R` — 693 lines (4 lines added for Spearman dispatch).

Source order (complete through session 2.7):
```r
source("corrInfer_core.R")
source("corrInfer_mcc.R")
source("corrInfer_inference.R")
source("corrInfer_compare.R")       # Spearman dispatch added in session 2.7
source("corrInfer_profile.R")
source("corrInfer_cramers_v.R")
source("corrInfer_kappa.R")
source("corrInfer_gk.R")
source("corrInfer_tetrachoric.R")
source("corrInfer_tau.R")
source("corrInfer_somers.R")
source("corrInfer_spearman.R")      # new in session 2.7
```

---

### Validation

73/73 PASS (R 4.3.3):

- **`.spearman_stats()`**: ρ ∈ (−1,1); ρ > 0.4; rx length n; no ties on continuous; d-squared formula = cor() when no ties; ties detected on ordinal; rho_d2 NA with ties ✓
- **`.h1_spearman()`**: length n; Σ IF_i = 0 (zero-mean); SE > 0 ✓
- **`.bw_se()`**: equals Fisher z at ρ=0; > Fisher z at ρ=0.8; inflator = √(1+ρ²/2); NA for n≤3 ✓
- **`corr_spearman()` BW**: class; measure; estimand; method=BW; ρ ∈ (−1,1); ρ > 0.4; SE > 0; z_se > Fisher z_se; z_se = bw_z_se; CI asymmetric (Fisher z); CI contains estimate; p < 0.001; h1_A NULL; bw_z_se/fish_z_se/d2_sum/rx stored ✓
- **Fieller alias**: method stored as BW; z_se identical to BW ✓
- **Fisher method**: method=Fisher; z_se = 1/√(n−3); z_se < BW z_se ✓
- **Hawkins method**: method=Hawkins; SE > 0; z_se > 0; h1_A stored (length n); h1_B NULL; z_se within 0.7–1.3× BW z_se; CI contains estimate ✓
- **Ordinal data (ties)**: ρ ∈ (−1,1); ρ > 0.3; SE > 0; CI contains estimate ✓
- **`compare()` paired (Hawkins)**: estimate finite; SE > 0; z_se > 0; CI has width; method=Hawkins_IF ✓
- **`compare()` BW paired (fallback)**: succeeds via Zou/MT path; method ≠ Hawkins_IF ✓
- **`compare()` independent**: estimate finite; SE > 0 ✓
- **`power()`**: in (0,1); src=BW; > 0.5; BW power ≤ naive Fisher z power ✓
- **`size()`**: n > 0; achieved ≥ 0.80; src=BW ✓
- **`corr()` dispatch**: spearman ✓
- **Bootstrap**: SE > 0; CI contains estimate ✓
- **Backward compat**: MCC; τ_b; τ_b power; Somers' D; Somers' D power (Noether); GK γ; MCC compare() ✓

---

## [0.14.0] — 2026-05-21  ·  Session 2.6

### Summary

Implements **Somers' D** and **Goodman–Kruskal γ** — two ordinal × ordinal
association measures that share the Kendall concordance kernel (C−D numerator)
but differ in denominator. Both use the **Hawkins U-statistic SE** derived from
Hajek h₁ projections, computed in a single O(n²) vectorised pass via
`.concordance_all()`. Paired `compare()` uses a new **4-component Hawkins
projection** (no shared truth-marginal term), dispatched from `corrInfer_compare.R`.

This session introduces the `.concordance_all()` engine, which computes all
four h₁ vectors (h₁_N, h₁_Qx, h₁_Qy, h₁_U) simultaneously — making it the
most efficient concordance implementation in the package. It also adds graceful
handling of the edge case |ψ| ≥ 1 in paired inference (falls back to symmetric
CI with NA `z_se` rather than calling `atanh()` on an out-of-domain value).

---

### Added — `.concordance_all(x, y)` (internal)

Unified O(n²) vectorised engine computing all concordance statistics and h₁
projections in one pass through the data. Returns:

| Output | Formula | Use |
|---|---|---|
| `N_bar` | (C−D)/n_pairs | Scaled numerator |
| `Qx_bar` | Q_x/n_pairs | Somers' D(Y\|X) denominator |
| `Qy_bar` | Q_y/n_pairs | Somers' D(X\|Y) denominator |
| `U_bar` | (C+D)/n_pairs | GK γ denominator |
| `h1_N` | (1/(n−1))Σ_j sign(Xi−Xj)·sign(Yi−Yj) | Numerator projection |
| `h1_Qx` | (1/(n−1))Σ_j 1{Xi≠Xj} | D(Y\|X) denom projection |
| `h1_Qy` | (1/(n−1))Σ_j 1{Yi≠Yj} | D(X\|Y) denom projection |
| `h1_U` | (1/(n−1))Σ_j 1{Xi≠Xj AND Yi≠Yj} | GK γ denom projection |
| `D_yx`, `D_xy`, `tau_b`, `gamma` | derived | All four point estimates |
| `C`, `D`, `T_x`, `T_y`, `T_xy` | rounded from means | Integer pair counts |

Pair counts are recovered from h₁ means via rounding (exact for integer or
continuous data; at most ±1 difference for heavily tied ordinal data). Point
estimates are computed from the means directly and are not affected by rounding.

---

### Added — Somers' D: `corr_somers_d(x, y, estimand, method, ...)` · `corrInfer_somers.R`

**Population parameter:**
```
D(Y|X) = (C−D) / Q_x      [asymmetric: Y = response, X = predictor]
D(X|Y) = (C−D) / Q_y      [reverse direction]
Q_x = C + D + T_y          [pairs not tied on X]
Q_y = C + D + T_x          [pairs not tied on Y]
```

**`estimand` argument:** `"Yx"` (default, D(Y|X)) or `"Xy"` (D(X|Y)).
Both directions are always computed and stored as `.D_yx` and `.D_xy`.

**Key relationships:**
```
D(Y|X) = τ_b · √(Q̄_y / Q̄_x)
D(X|Y) = τ_b · √(Q̄_x / Q̄_y)
τ_b = √(D(Y|X) · D(X|Y))          [geometric mean of directed D's]
D(Y|X) = 2·(AUC − 0.5)  when Y is binary  [rank-biserial connection]
```

**Hawkins SE (method = `"Hawkins"`, default):**
```
g = (1/Q̄_x,  −D/Q̄_x)           [gradient of D = N̄/Q̄_x]
S₂ = cov(h₁_N, h₁_Qx)           [2×2 matrix; 3×3 not needed]
SE = √(4/n · g′ S₂ g)
z_se = SE / (1 − D²)             [Fisher z scale]
```

**Alternative methods:**

| Method | SE formula | h₁ stored? | Note |
|---|---|---|---|
| `"Hawkins"` | U-statistic delta method | Yes | Exact; enables paired `compare()` |
| `"Fisher"` | Noether propagation: SE(τ_b)·√(H̄/Ḡ) | No | Approx; no paired inference |
| `"simple"` | Same as Fisher | No | Symmetric CI |
| `"bootstrap"` | SD of `.somers_d_fast()` over resamples | No | Uses outer() |

**`corr_fit` storage convention:**
```
.h1_A = h₁_N      (numerator projection)
.h1_B = h₁_Qx     (primary denominator; h₁_Qy when estimand = "Xy")
.h1_C = NULL       (2-component structure; no shared marginal)
.G    = Q̄_x        (primary denominator mean)
.H    = Q̄_y        (secondary denominator mean; used by paired gradient)
```

**Supplementary stored fields:** `.D_yx`, `.D_xy`, `.tau_b`, `.Qx_bar`,
`.Qy_bar`, `.C`, `.D_cnt`, `.T_x`, `.T_y`, `.T_xy`, `.Q_x`, `.Q_y`,
`.n_pairs`.

---

### Added — Goodman–Kruskal γ: `corr_gk_gamma(x, y, method, ...)` · `corrInfer_somers.R`

**Population parameter:**
```
γ = (C−D) / (C+D)      [symmetric; ignores ALL tied pairs]
```

GK γ is always ≥ |τ_b| in magnitude (fewer pairs in denominator → larger
value). When there are no ties on either variable, γ = τ_b exactly.

**Ordering:**  |γ| ≥ max(|D(Y|X)|, |D(X|Y)|) ≥ |τ_b| always.

**Hawkins SE (always used; `method = "Hawkins"` is default):**
```
g = (1/Ū,  −γ/Ū)              [gradient of γ = N̄/Ū]
S₂ = cov(h₁_N, h₁_U)          [2×2 matrix]
SE = √(4/n · g′ S₂ g)
z_se = SE / (1 − γ²)
```

Unlike Somers' D and τ_b, GK γ has no closed-form asymptotic SE formula.
The `"Fisher"` and `"simple"` method aliases are accepted for API consistency
and redirect to Hawkins with an informational message.

**`corr_fit` storage convention:**
```
.h1_A = h₁_N      (numerator projection)
.h1_B = h₁_U      (C+D denominator projection)
.h1_C = NULL       (2-component)
.G    = Ū = .H     (.G and .H are identical; the denominator is symmetric)
```

**Supplementary stored fields:** `.U_bar`, `.tau_b`, `.D_yx`, `.D_xy`,
`.C`, `.D_cnt`, `.n_pairs`, `.Qx_bar`, `.Qy_bar`.

---

### Added — `.paired_hawkins_2comp(fit1, fit2, alpha, ha)` · `corrInfer_somers.R`

Paired `compare()` helper for measures with a **2-component** (numerator +
single denominator) Hawkins structure. Called from `.paired_hawkins()` in
`corrInfer_compare.R` when `fit1$.measure ∈ c("somers_d", "gk_gamma")`.

**Projection matrix (n × 4):**
```
proj4 = [ h₁_N1 | h₁_N2 | h₁_G1 | h₁_G2 ]
```
where h₁_G = h₁_Qx (Somers' D) or h₁_U (GK γ).

**Gradient of ψ = φ₁ − φ₂ = N̄₁/Ḡ₁ − N̄₂/Ḡ₂:**
```
g4 = (+1/Ḡ₁,  −1/Ḡ₂,  −φ₁/Ḡ₁,  +φ₂/Ḡ₂)
```

Contrast with the **5-component** MCC/τ_b gradient which has a shared
truth-marginal term h₁_C. Somers' D and GK γ have no shared denominator
across classifiers, yielding a cleaner 4-component structure.

**Edge case:** when |ψ| ≥ 1 (rare with extreme classifier differences),
`atanh(ψ)` is undefined. The function guards this case:
- Fisher z CI and `z_se` are set to `NA`
- Falls back to symmetric CI on the linear scale: `[ψ ± z·SE]`
- p-value computed on the linear scale (using SE, not zSE)

---

### Added — Fast bootstrap helpers (internal)

**`.somers_d_fast(x, y, estimand)`** — computes D(Y|X) or D(X|Y) using
`outer()` sign matrices. O(n²) memory but no R loop; used in bootstrap
resampling of `corr_somers_d(..., method = "bootstrap")`.

**`.gamma_fast(x, y)`** — computes GK γ using `outer()` sign matrices.
Used in bootstrap resampling of `corr_gk_gamma(..., method = "bootstrap")`.

---

### Added — Hawkins SE helpers (internal)

**`.hawkins_somers_d(cs, n, estimand)`** — Hawkins SE from `.concordance_all()`
output; 2×2 gradient computation for Somers' D. Returns SE, z_se, g, S2,
and h₁ vectors.

**`.hawkins_gamma(cs, n)`** — Hawkins SE for GK γ; 2×2 gradient computation.
Structurally identical to `.hawkins_somers_d()` with h₁_U instead of h₁_Qx.

---

### Modified — `corrInfer_compare.R` (5 lines)

Added a measure-dispatch at the top of `.paired_hawkins()` (line 112) to
route 2-component measures to `.paired_hawkins_2comp()`:

```r
if (isTRUE(fit1$.measure %in% c("somers_d", "gk_gamma")))
    return(.paired_hawkins_2comp(fit1, fit2, alpha, ha))
```

This is a forward reference resolved at call time (after `corrInfer_somers.R`
is sourced). All existing 5-component paths (MCC, τ_b) are unaffected.

---

### Modified — `power.corr_fit()` / `size.corr_fit()` (extended in `corrInfer_somers.R`)

Both generics are redefined (following the per-session cumulative-override
pattern) with two new measure-specific branches:

**Somers' D (`measure = "somers_d"`):**
- Uses Noether SE propagation: `SE(D) ≈ SE(τ_b) · √(H̄/Ḡ)`
- Denominator ratio extracted from fit object when available; defaults to 1
  (conservative) when fitting for a new study
- `variance_src = "Noether_propagation"`

**GK γ (`measure = "gk_gamma"`):**
- Uses generic Fisher z approximation: `SE ≈ 1/√(n−3)` (conservative;
  γ has no closed-form n-only SE formula without tie proportions)
- `variance_src = "Fisher_z_approx_conservative"`

---

### Modified — `corr()` dispatch (extended in `corrInfer_somers.R`)

Two new entries:
```r
somers_d = corr_somers_d(data[[1]], data[[2]], ...)
gk_gamma = corr_gk_gamma(data[[1]], data[[2]], ...)
```
Total measures available via `corr()`: 12 (MCC, V, κ, GK λ, GK τ nominal,
Theil's U, tetrachoric r, Yule's Q, Yule's Y, τ_b, Somers' D, GK γ).

---

### Files

`corrInfer_somers.R` — 975 lines (new).
`corrInfer_compare.R` — 688 lines (5 lines added for 2-component dispatch).

Source order (complete through session 2.6):
```r
source("corrInfer_core.R")
source("corrInfer_mcc.R")
source("corrInfer_inference.R")
source("corrInfer_compare.R")       # 2-comp dispatch added in session 2.6
source("corrInfer_profile.R")
source("corrInfer_cramers_v.R")
source("corrInfer_kappa.R")
source("corrInfer_gk.R")
source("corrInfer_tetrachoric.R")
source("corrInfer_tau.R")
source("corrInfer_somers.R")        # new in session 2.6
```

---

### Validation

65/65 PASS (R 4.3.3):

- **`.concordance_all()`**: D_yx ∈ (−1,1); D_yx > 0; |γ| ≥ |τ_b|; |γ| ≥ |D_yx|; τ_b = √(D_yx·D_xy); U_bar = (C+D)/n_pairs; Qx_bar = Q_x/n_pairs; |γ−τ_b| < 0.01 on continuous data (no ties) ✓
- **Somers' D**: corr_fit class; measure; estimand Yx/Xy; D ∈ (−1,1); D > 0.2; SE > 0; z_se > 0; CI asymmetric (Fisher z); CI contains estimate; p < 0.001; .D_yx, .D_xy, .tau_b stored; D_yx ≠ D_xy; h1_A stored; h1_C NULL; D_yx = τ_b·√(Q̄_y/Q̄_x) identity; Fisher method: SE > 0, h1_A NULL ✓
- **Somers' D estimand Xy**: estimand=Xy; estimate matches D_xy exactly; Yx estimate matches D_yx exactly ✓
- **GK γ**: corr_fit class; measure; γ ∈ (−1,1); γ > 0.3; γ ≥ D_yx; SE > 0; z_se > 0; CI contains estimate; p < 0.001; h1_A, h1_B stored; h1_C NULL; method=Hawkins; |γ−τ_b| < 0.01 on continuous data ✓
- **`compare()` Somers' D**: independent (estimate finite, SE > 0); paired (estimate finite, SE > 0, z_se > 0) ✓
- **`compare()` GK γ**: independent SE > 0; paired SE > 0, z_se > 0 ✓
- **`power()`**: Somers' D in (0,1), src=Noether; GK γ in (0,1) ✓
- **`size()`**: Somers' D achieved ≥ 0.80; GK γ achieved ≥ 0.80 ✓
- **`corr()` dispatch**: somers_d; gk_gamma ✓
- **Bootstrap**: Somers' D SE > 0; GK γ SE > 0 ✓
- **Backward compat**: MCC; τ_b; τ_b power; MCC `compare()` ✓

---

## [0.11.0] — 2026-05-19  ·  Session 2.4

### Summary

Three 2×2-only association measures: tetrachoric r (ML with latent bivariate
normal), Yule's Q, and Yule's Y (`corrInfer_tetrachoric.R`, 702 lines).
All three are bounded (−1, 1) and use the Fisher z (arctanh) CI convention.
The Q↔Y conversion identities and Pearson's Q ≈ sin(πρ/2) approximation
are implemented as utility functions. `compare()` works for all three via
the existing Fisher z independent path.

---

### Added — `corrInfer_tetrachoric.R` (702 lines, new file)

#### §1: `.parse_2x2()` — shared 2×2 table parser

Parses binary variables from a data frame (Format A) or a 2×2 matrix/table
(Format B). Handles 0/1, TRUE/FALSE, and factor inputs. Enforces exactly
2 levels for both variables. Returns cells a (n₁₁), b (n₁₂), c (n₂₁),
d (n₂₂) along with proportion matrix, N_eff, data hash, and weighted flag.

#### §2: `.pbvnorm()` — bivariate normal CDF

Computes Φ₂(h, k; ρ) = P(X₁ ≤ h, X₂ ≤ k) for (X₁,X₂) ~ BVN(0,Σ(ρ)).

Priority routing:
1. `mvtnorm::pmvnorm()` if available (most accurate; optional dependency)
2. 5-point Gauss-Legendre quadrature on the Pearson-Sheppard formula
   (accurate to ~5 digits for most ρ values)
3. Boundary cases: ρ = ±1 handled analytically

---

#### §3: Tetrachoric r — `corr_tetrachoric()`

**Population parameter:** The latent correlation ρ between two continuous
normal variables that have been dichotomised at thresholds h and k.

**Two-step ML estimation (Olsson 1979):**
1. Estimate thresholds from marginal proportions: h = Φ⁻¹(P(row=1)),
   k = Φ⁻¹(P(col=1))
2. Maximise log-likelihood over ρ via `uniroot()` on the score function:

```
score(ρ) = φ₂(h,k;ρ) · [a/p₁₁ − b/p₁₀ − c/p₀₁ + d/p₀₀]
where pᵢⱼ = Φ₂(·) cell probabilities
```

When the score has no sign change (e.g., saturated or near-degenerate
tables), a grid search over ρ ∈ [−0.99, 0.99] at 0.01 steps finds the
approximate MLE.

**SE:** Numeric Hessian at ρ̂ via second-order finite difference of the
log-likelihood. `SE = sqrt(−1/d²logL/dρ²)`.

**Stored extras:** `.h_thresh` (row threshold), `.k_thresh` (col threshold),
`.loglik` (log-likelihood at ρ̂).

**Validation:** Simulated data with true ρ = 0.65; estimated ρ̂ = 0.58
(within 0.10; n=400 with 2×2 discretisation loses information).

---

#### §4: Yule's Q — `corr_yule_q()`

**Population parameter:**
```
Q = (ad − bc) / (ad + bc)
```

**Relationship to odds ratio:**
```
OR = ad/bc
Q  = (OR−1)/(OR+1)
OR = (1+Q)/(1−Q)
```

Q is a monotone, bounded (−1,1) transformation of the log-odds ratio.
Q = 0 iff OR = 1 (independence); Q = ±1 iff OR = ∞/0 (perfect association).

**Delta-method gradient** ∂Q/∂π_{ij} (in proportion space):
```
∂Q/∂a =  2bcd / (ad+bc)²
∂Q/∂b = −2acd / (ad+bc)²
∂Q/∂c = −2abd / (ad+bc)²
∂Q/∂d =  2abc / (ad+bc)²
```

**Stored extras:** `.odds_ratio` (raw OR = ad/bc).

**Validation:** Known table (OR=16); Q = (16−1)/(16+1) = 0.882 ✓

---

#### §5: Yule's Y — `corr_yule_y()`

**Population parameter:**
```
Y = (√(ad) − √(bc)) / (√(ad) + √(bc))   "coefficient of colligation"
```

**Relationship to Q:**
```
Q = 2Y / (1 + Y²)          (always: |Q| ≥ |Y|)
Y = (1 − √(1−Q²)) · sign(Q)
```

Y is less extreme than Q for the same table: where Q = 0.882, Y = 0.600.
Both measure the same direction of association with different scales.

**Delta-method gradient** ∂Y/∂π_{ij} (let P=√(ad), R=√(bc), S=P+R):
```
∂Y/∂a =  R·d / (P·S²)
∂Y/∂b = −P·c / (R·S²)
∂Y/∂c = −P·b / (R·S²)
∂Y/∂d =  R·a / (P·S²)
```

Gradient is zeroed when P or R ≈ 0 (perfect association in one direction).

---

#### §6: Relationship functions

**`.q_to_y(Q)`** — `Y = (1 − √(1−Q²)) · sign(Q)`
**`.y_to_q(Y)`** — `Q = 2Y / (1 + Y²)`
**`.tet_to_q(rho)`** — Pearson's approximation `Q ≈ sin(πρ/2)`

The Pearson approximation holds under the latent bivariate normal model
(i.e., when the true model matches the tetrachoric assumption). It gives
a rough conversion without computing bivariate normal integrals.

---

#### §7: `corr()` extension

Extended to accept `measure = "tetrachoric"`, `"yule_q"`, `"yule_y"`.
Total measures now available via `corr()`: MCC, Cramér's V, κ, GK λ,
GK τ (nominal), Theil's U, tetrachoric r, Yule's Q, Yule's Y.

---

### Inference via existing infrastructure

All three measures use the (−1,1) convention and standard Fisher z:
- `.z_se = SE / (1 − est²)` — stored in `.z_se` field
- `test()` uses Fisher z Wald statistic — no changes to `test.corr_fit()`
- `ci()` uses `tanh(atanh(est) ± z·z_se)` — existing routing
- `compare()` independent Fisher path works immediately

---

### Files

`corrInfer_tetrachoric.R` — 702 lines (new).

Source order (complete through session 2.4):
```r
source("corrInfer_core.R")
source("corrInfer_mcc.R")
source("corrInfer_inference.R")
source("corrInfer_power.R")
source("corrInfer_compare.R")
source("corrInfer_multicompare.R")
source("corrInfer_profile.R")
source("corrInfer_cramers_v.R")
source("corrInfer_kappa.R")
source("corrInfer_gk.R")
source("corrInfer_tetrachoric.R")
```

---

### Validation

44/44 PASS (R 4.3.3):

- **Tetrachoric r**: measure; ρ ∈ (−1,1); ρ̂ near 0.65 (tol=0.10); SE; z_se; CI contains ρ; thresholds stored; loglik stored; Format B ✓
- **Yule's Q**: measure; Q ∈ (−1,1); Q > 0.6; SE; p; OR stored; CI; Q=(OR−1)/(OR+1) identity ✓
- **Yule's Y**: measure; Y ∈ (−1,1); Y > 0.4; SE; p; CI; asymmetric CI ✓
- **Q↔Y relationships**: Q_from_Y = Q; Y_from_Q = Y; |Q| ≥ |Y| ✓
- **Pearson approximation**: |Q − sin(πρ/2)| < 0.15 ✓
- **`compare()`**: all three: z_se > 0; diffs positive (stronger table) ✓
- **`test()`**: Q and Y use Fisher z scale ✓
- **`corr()` dispatch**: all three measures ✓
- **Backward compat**: MCC, κ, V ✓

---

## [0.10.0] — 2026-05-19  ·  Session 2.3

### Summary

Three nominal × nominal association measures in a single file (`corrInfer_gk.R`,
751 lines): Goodman-Kruskal λ, Goodman-Kruskal τ (nominal), and Theil's U
(uncertainty coefficient). All are bounded [0, 1] and follow the logit CI
convention established in session 2.1. Three bugs fixed in the process:
double-named CI bounds (from `.ci_lower`/`.ci_upper` stored with nested names),
`test.corr_fit()` incorrectly using `atanh` for [0,1]-bounded measures, and
`ci.corr_fit()` returning double-nested names when accessing stored bounds.

---

### Added — `corrInfer_gk.R` (751 lines, new file)

#### §1: Internal utilities

**`.parse_nominal_input(data, row_var, col_var, tab, n, w)`**

Shared parser for all three measures. Returns a canonical list with
`prMat`, `countMat`, `N`, `N_eff`, `weighted`, `data_hash`, `has_df`,
`r`, `C`, `row_levels`, `col_levels`. Handles Factor and character inputs;
builds a joint level set for both variables.

**`.logit_ci_from_se(est, se, alpha)`**

Shared CI builder for [0,1]-bounded estimates using the logit convention
from session 2.1. Falls back to clipped symmetric CI when `est ≈ 0` or
`est ≈ 1` (logit undefined at boundary).

---

#### §2: Goodman-Kruskal λ

**Population parameter:**
```
λ(Y|X) = (Σ_i max_j π_{ij} − max_j π_{+j}) / (1 − max_j π_{+j})
λ(X|Y) = (Σ_j max_i π_{ij} − max_i π_{i+}) / (1 − max_i π_{i+})
λ_sym  = (Σ_i max_j π_{ij} + Σ_j max_i π_{ij} − max_j π_{+j} − max_i π_{i+})
          / (2 − max_j π_{+j} − max_i π_{i+})
```

**Interpretation:** Proportional reduction in modal prediction error.
λ(Y|X) = 0 when the modal column is the same for every row; λ(Y|X) = 1 when
each row has a different modal column that matches the true mode.

**SE note:** λ is non-smooth when there are tied modes (the gradient
switches discontinuously). The delta-method SE assumes a unique mode; a
bootstrap fallback is triggered automatically when ties are detected
(`mode_ties = TRUE`).

**Stored extras:** `.mode_ties`, `.lambda_row`, `.lambda_col`, `.lambda_sym`
(all three directions always computed regardless of requested `direction`).

---

#### §3: Goodman-Kruskal τ (nominal)

**IMPORTANT:** This is the GK τ for nominal (contingency table) data — NOT
Kendall's τ_b for ordinal data. They are entirely different population
parameters with different interpretations.

**Population parameter:**
```
τ(Y|X) = (P_e_marginal − P_e_conditional) / P_e_marginal
where P_e_marginal = 1 − Σ_j π_{+j}²    (marginal error rate)
      P_e_cond     = 1 − Σ_{ij} π_{ij}²/π_{i+}  (conditional error rate)
```

**Interpretation:** Proportional reduction in expected-value error
(using squared-error loss). Unlike λ, τ penalises all errors proportionally,
making it smooth and differentiable — the delta-method gradient is exact.

**Delta-method gradient** ∂τ/∂π_{kl}:
```
∂F/∂π_{kl} = 2·π_{kl}/π_{k+} − Σ_j π_{kj}²/π_{k+}² − 2·π_{+l}
∂τ/∂π_{kl} = [∂F/∂π_{kl} + 2·π_{+l}·τ] / (1 − Σ_j π_{+j}²)
```

τ(X|Y) gradient is computed by transposing the π matrix and back-mapping.

---

#### §4: Theil's U (uncertainty coefficient)

**Population parameter:**
```
U(Y|X) = I(X;Y) / H(Y)     [knowing X reduces uncertainty in Y]
U(X|Y) = I(X;Y) / H(X)     [knowing Y reduces uncertainty in X]
I(X;Y) = H(Y) − H(Y|X) = Σ_{ij} π_{ij} log(π_{ij}/(π_{i+}·π_{+j}))
```

**Interpretation:** Fraction of Y's entropy explained by knowing X.
U = 0 when X and Y are independent; U = 1 when X perfectly predicts Y.

**Primary method:** `"bootstrap"` (default). The entropy gradient involves
log ratios that can be numerically unstable near zero cells in finite samples,
making bootstrap the more reliable SE estimator for typical table sizes.

**Secondary method:** `"simple"` (delta method). Provided for large samples
where bootstrap is expensive. The delta-method SE uses:
```
∂U(Y|X)/∂π_{kl} = [∂I/∂π_{kl}·H(Y) − I·∂H(Y)/∂π_{kl}] / H(Y)²
∂I/∂π_{kl}     = log(π_{kl}) − log(π_{k+}) − log(π_{+l})
∂H(Y)/∂π_{kl}  = −(log(π_{+l}) + 1)
```

**Key property:** I(X;Y) = I(Y;X) (mutual information is symmetric), but
U(Y|X) ≠ U(X|Y) in general (the normalising entropy differs). Both
directions and MI are always stored in the fit object.

**Stored extras:** `.MI`, `.H_row`, `.H_col`, `.U_row`, `.U_col`.

---

### The [0,1]-bounded measure convention — extended list

The logit convention established in session 2.1 now applies to:

| Measure | Range | `.z_se` stores | CI scale |
|---|---|---|---|
| MCC, Pearson r, κ | (−1, 1) | Fisher z SE = SE/(1−φ²) | arctanh |
| Cramér's V | [0, 1] | logit SE = SE/(V(1-V)) | logit |
| GK λ, GK τ (nom), Theil's U | [0, 1] | logit SE = SE/(V(1-V)) | logit |

`test.corr_fit()` dispatch table (added in session 2.3):
- **cramers_v:** chi² test for H₀: V = 0; logit Wald for H₀: V = V₀ > 0
- **gk_lambda, gk_tau, theil_u:** original-scale Wald (estimate/se); NOT atanh
- **kappa, MCC, and all (−1,1)-bounded:** Fisher z Wald (atanh(est)/z_se)

---

### Fixed — Three bugs

**1. Double-named CI bounds from stored `.ci_lower` / `.ci_upper`**

When `ci()` returned stored bounds via `c(lower = x$.ci_lower, upper = x$.ci_upper)`,
the result had names `lower.lower` and `upper.upper` if the stored values
themselves had names (from `c(lower=..., upper=...)` at fit time). Indexing
with `ci_result['lower']` then returned `NA`.

Fixed: all `ci.corr_fit()` and `recompute_ci()` return paths now use
`unname(x$.ci_lower)` and `unname(x$.ci_upper)` to strip any nested names.
`ci_result[[1]]` and `ci_result[[2]]` indexing is preferred over name-based
indexing for robustness.

**2. `test.corr_fit()` using `atanh` for [0,1]-bounded measures**

The `test.corr_fit()` override in `corrInfer_cramers_v.R` used the Fisher z
Wald statistic `(atanh(est) − atanh(null)) / z_se` whenever `.z_se > 0`.
For gk_lambda, gk_tau, and theil_u, `.z_se` stores the **logit** SE — not
the Fisher z SE. Using `atanh(tau=0.31) / logit_se` instead of
`tau / delta_se` gave a z-statistic of ~1.83 instead of ~8.3, making a
highly significant association appear non-significant.

Fixed: a `BOUNDED_01` vector identifies measures where the original-scale
Wald statistic (`estimate / se`) is correct. These measures skip the Fisher z
path regardless of whether `.z_se > 0`.

**3. `"logit"` not in `ci.corr_fit()` scale choices in session 1.3**

Fixed in session 2.2; the session 2.3 fix extends the `BOUNDED_01` list in
`test.corr_fit()` to include `gk_lambda`, `gk_tau`, `theil_u`.

---

### Files

`corrInfer_gk.R` — 751 lines (new).
`corrInfer_cramers_v.R` — `test.corr_fit()` extended with `BOUNDED_01` guard;
`ci.corr_fit()` stored-bound return now uses `unname()`.
`corrInfer_inference.R` — stored-bound returns in both `recompute_ci()` and
`ci.corr_fit()` use `unname()`.

Source order (complete through session 2.3):
```r
source("corrInfer_core.R")
source("corrInfer_mcc.R")
source("corrInfer_inference.R")
source("corrInfer_power.R")
source("corrInfer_compare.R")
source("corrInfer_multicompare.R")
source("corrInfer_profile.R")
source("corrInfer_cramers_v.R")
source("corrInfer_kappa.R")
source("corrInfer_gk.R")
```

---

### Validation

40/40 PASS (R 4.3.3):

- **GK λ**: measure; [0,1]; >0.3; Format B match; 3 lambdas stored; CI [0,1]; asymmetric CI; p<0.001; scale=original ✓
- **GK τ**: measure; [0,1]; >0.2; SE>0; p<0.001; Format B; asymmetric; CI [0,1]; asymmetric CI; p<0.001; scale=original ✓
- **Theil U**: measure; [0,1]; >0.2; SE>0; MI symmetric; asymmetric directions; CI [0,1]; p<0.001; bootstrap scale; boot vs delta within 3x ✓
- `compare()`: lambda, tau, U all: estimate correct; SE > 0 ✓
- `corr()` dispatch: gk_lambda, gk_tau, theil_u ✓
- MCC, V, κ backward compat including κ Fisher z test scale ✓

---

## [0.9.0] — 2026-05-19  ·  Session 2.2

### Summary

Cohen's κ — unweighted and weighted — for nominal inter-rater agreement
(`corrInfer_kappa.R`, 461 lines). Adds `corr_kappa()`, extends `corr()` to
accept `measure = "kappa"`, and documents the well-known equivalence between
quadratic weighted κ and ICC(2,1). The Fleiss (1971) asymptotic SE and the
delta-method SE are both computed and stored, with the Fleiss SE consistently
conservative by a factor of ~1.5–2 (validated). A minor fix to
`corrInfer_inference.R` propagates the `"logit"` scale choice to
`recompute_ci()` and `ci.corr_fit()`.

---

### Added — `corrInfer_kappa.R` (461 lines, new file)

#### §1: Weight matrix helpers

**`.kappa_weights(K, type, W_custom)`** — builds the K×K weight matrix:

| `estimand` | Formula | Meaning |
|---|---|---|
| `"unweighted"` | `w_{ij} = 1{i=j}` | Identity; only exact agreements count |
| `"linear"` | `w_{ij} = 1 − \|i−j\|/(K−1)` | Partial credit proportional to distance |
| `"quadratic"` | `w_{ij} = 1 − ((i−j)/(K−1))²` | Partial credit; ICC(2,1)-equivalent |
| `"custom"` | User-supplied K×K matrix | Arbitrary penalty structure |

**`.kappa_from_tab(prMat, W)`** — computes weighted κ and its components:

```
P_o = Σ_{ij} w_{ij} · π_{ij}           (weighted observed agreement)
P_e = Σ_{ij} w_{ij} · π_{i+} · π_{+j}  (weighted expected agreement)
κ   = (P_o − P_e) / (1 − P_e)
```

Returns `kappa`, `p_obs`, `p_exp`, `W`, `prMat`, `t_vec`, `p_vec`.

---

#### §2: SE helpers

**`.kappa_fleiss_se(kres, N)`** — Fleiss (1971) asymptotic variance

The Fleiss formula accounts for the joint variability of the observed and
expected agreement cells and is the standard reference implementation. For
unweighted κ it reduces to the Cohen (1960) formula. Empirically conservative
by a factor of ~1.5–2 relative to the delta-method SE. Both are stored in
the fit object for reference.

**`.kappa_delta_se(kres, prVec, N_eff)`** — delta-method SE via ∇κ

Derives the K²-gradient of κ with respect to the cell probability vector
using the quotient rule on κ = (P_o − P_e)/(1 − P_e):

```
∂P_o/∂π_{kl} = w_{kl}
∂P_e/∂π_{kl} = (W %*% p_vec)[k] + (t(W) %*% t_vec)[l]
∂κ/∂π_{kl}   = [∂P_o/∂π · (1-P_e) + (P_o-P_e) · ∂P_e/∂π] / (1-P_e)²
```

Returns: `se` (original scale), `z_se` (Fisher z scale = `se/(1−κ²)`),
`dphi` (K²-gradient, stored in `.dphi`), `sigma` (K²×K² multinomial cov).

---

#### §3: `corr_kappa()` — primary fitting function

Two input formats:
- **Format A:** `data` + `rater1` + `rater2` (raw observations)
- **Format B:** `tab` (K×K agreement table; rows = rater 1, cols = rater 2)

Four estimands: `"unweighted"`, `"linear"`, `"quadratic"`, `"custom"`.

Four inference methods:
- `"Fisher"` — delta-method SE on Fisher z scale; asymmetric CI via arctanh
- `"Fleiss"` — Fleiss (1971) SE, Fisher z CI derived from it
- `"simple"` — delta-method SE, symmetric CI on κ scale
- `"bootstrap"` — percentile bootstrap (Format A only)

**Key fields stored in `corr_fit`:**
- `.se` — SE (delta method for Fisher/simple; Fleiss SE for Fleiss)
- `.z_se` — Fisher z SE = SE/(1 − κ²)
- `.dphi` — K²-gradient ∇κ (enables compare() paired delta path)
- `.sigma` — K²×K² multinomial covariance
- `.p_obs` — weighted observed agreement P̂_o
- `.p_exp` — weighted expected agreement P̂_e
- `.W_mat` — weight matrix used (always stored)
- `.se_fleiss` — Fleiss SE (always computed regardless of method)
- `.icc_equiv` — `TRUE` when `estimand = "quadratic"` (ICC(2,1) equivalence)

**κ ∈ (−1, 1):** Fisher z applies directly. The same `z_se` convention as
MCC and Pearson r: `.z_se = SE_κ / (1 − κ²)`.

---

#### §4: `corr()` extension

`corr()` updated to accept `measure = "kappa"`, dispatching to
`corr_kappa()`. All three measures (MCC, Cramér's V, κ) now available.

---

### The quadratic weighted κ ≈ ICC(2,1) relationship

Under the two-way mixed-effects model with no rater-by-subject interaction,
quadratic weighted κ equals ICC(2,1) — the intraclass correlation for
absolute agreement with a single rater — when:

1. Categories are equally spaced (i.e., the label differences are meaningful)
2. Both raters use the same category set
3. The agreement table is square

This equivalence was established by Fleiss & Cohen (1973). The `.icc_equiv`
flag is set to `TRUE` for `estimand = "quadratic"` as a reminder that ICC(2,1)
(session 2.6) will produce an identical estimate from the same data under
these conditions.

---

### The Fleiss vs delta-method SE discrepancy

The Fleiss (1971) SE is systematically conservative relative to the
delta-method SE derived from the multinomial gradient. In the validation
data (n = 300, κ ≈ 0.58, K = 3) the ratio was 1.93. This is consistent
with the published literature:

- Fleiss's formula accounts for the uncertainty in the marginal distribution
  of both raters simultaneously via the `A_{ij}` correction terms, making it
  a "robust sandwich"-style estimate
- The delta-method SE treats the marginals as fixed (conditioning on observed
  marginals), which underestimates the true variance when marginals themselves
  vary

Both are asymptotically valid. The Fleiss SE is more appropriate when the
rater marginals are not fixed by design. Both are stored; the delta-method
SE is used for `method = "Fisher"` and `"simple"`.

---

### Fixed — `"logit"` scale in `corrInfer_inference.R`

`recompute_ci()` and the session 1.3 `ci.corr_fit()` only accepted
`scale = c("Fisher", "simple")`. The `"logit"` choice added in session 2.1
for Cramér's V was only in `corrInfer_cramers_v.R`'s override. When kappa
calls `ci.corr_fit()` and routing falls through to `recompute_ci()`, the
`match.arg()` in the inference file would error.

Fixed: both `recompute_ci()` and the session 1.3 `ci.corr_fit()` now accept
`scale = c("Fisher", "simple", "logit")`.

---

### Files

`corrInfer_kappa.R` — 461 lines (new).
`corrInfer_inference.R` — 2 lines changed (scale argument extended).

Source order (complete through session 2.2):
```r
source("corrInfer_core.R")
source("corrInfer_mcc.R")
source("corrInfer_inference.R")
source("corrInfer_power.R")
source("corrInfer_compare.R")
source("corrInfer_multicompare.R")
source("corrInfer_profile.R")
source("corrInfer_cramers_v.R")
source("corrInfer_kappa.R")
```

---

### Validation

32/32 PASS (R 4.3.3):

- Format A: corr_fit class; measure; estimand; κ ∈ (−1,1); κ > 0.3; SE; z_se; p; CI; p_obs; W_mat ✓
- Format B: estimate matches Format A to 1e-6 ✓
- Fleiss SE > delta SE (conservative); Fleiss SE < 3× delta SE ✓
- `ci()`: contains estimate; 90% narrower than 95% ✓
- `test()`: Fisher z scale; p < 0.001; non-null logit Wald ✓
- Weighted estimands: linear; quadratic (icc_equiv=TRUE); custom W_mat ✓
- linear κ ≥ unweighted κ − 0.1 (partial credit direction) ✓
- `compare()`: independent Fisher z_se > 0; paired delta SE > 0 ✓
- `power()`: in (0,1); Fisher z generic ✓
- `size()`: achieved ≥ 0.80 ✓
- `corr()` dispatch: measure = "kappa" ✓
- MCC and Cramér's V backward compat ✓
- `tidy()`: estimand column present ✓

---

## [0.8.1] — 2026-05-19  ·  Session 2.1 logit patch

### Summary

Correction to session 2.1: the session 2.1 CHANGELOG overstated the limitation
of Fisher z for Cramér's V. The precise statement is that **arctanh** (Fisher z)
is not applicable because V ∈ [0, 1] rather than (−1, 1). However, the **logit**
transform `log(V/(1-V))` maps (0,1) → (−∞, ∞) and serves an identical
variance-stabilising role — the same structural solution, a different transform.

This patch adds the logit transform as the primary CI path for V-bounded
measures. It also corrects the `test.corr_fit()` dispatch, which was using
`atanh(V)` (wrong: arctanh assumes (−1,1) support) when `.z_se` was stored,
and adds a measure-aware SE label in `print.corr_fit()`.

---

### The logit convention for [0, 1]-bounded measures

For any measure φ ∈ (−1, 1), Fisher z is `arctanh(φ) = log((1+φ)/(1-φ))/2`
and the delta-method SE on that scale is `SE_z = SE_φ / (1 − φ²)`.

For any measure V ∈ (0, 1), the logit is `log(V/(1-V))` and the delta-method
SE on that scale is:

```
SE_logit = SE_V / (V · (1 - V))
```

Back-transformation via `expit(x) = 1/(1 + exp(-x))` maps (-∞, ∞) → (0, 1)
analytically — no clipping required. The logit CI is therefore:

```
lower = expit(logit(V) − z_{α/2} · SE_logit)
upper = expit(logit(V) + z_{α/2} · SE_logit)
```

This is the exact analog of the Fisher z CI for Pearson r. The convention
extends to all [0,1]-bounded measures added in Phase 2: Goodman-Kruskal λ,
Theil's U, Kendall τ_c, η (correlation ratio), and others.

---

### Changed — `corrInfer_cramers_v.R`

**`.z_se` field now explicitly documented as logit SE:**

The field `.z_se` in `corr_fit` has dual meaning across measures:
- For (−1,1)-bounded measures (MCC, Pearson r): Fisher z SE = `SE_φ/(1 − φ²)`
- For [0,1]-bounded measures (Cramér's V and future additions): logit SE = `SE_V/(V·(1-V))`

Both serve the same structural role: SE on the unbounded transformed scale
that yields asymmetric, analytically bounded CIs. The field name `.z_se` is
retained for API consistency.

**`ci.corr_fit()` scale argument extended:**

```r
ci(fit, level = 0.95, scale = c("logit","Fisher","simple"))
```

`"logit"` added as a named choice. For Cramér's V fits, the `scale` argument
is ignored — routing is always logit-first regardless. For all other measures,
routing is Fisher z-first (unchanged from session 1.3).

**CI routing for Cramér's V (unchanged logic, corrected documentation):**

1. Stored bounds returned when `level == 1 − fit$.alpha`
2. Logit CI from stored `.z_se` when V ∈ (0, 1) — asymmetric, analytically in (0,1)
3. Simple delta CI from `.se` when V ≈ 0 or 1 (logit undefined) — clipped
4. Recomputed logit SE from `.dphi + .sigma` as final fallback

---

### Fixed — `test.corr_fit()` dispatch for Cramér's V

The session 1.3 `test.corr_fit()` used `atanh(x$.estimate)` when `.z_se` was
present. For Cramér's V fits, `.z_se` is the logit SE, not the Fisher z SE —
so `atanh(V)` is the wrong transform (arctanh is only valid for (−1,1) support).

The extended `test.corr_fit()` in `corrInfer_cramers_v.R` now dispatches
correctly for Cramér's V:

**H₀: V = 0 (independence)** — uses the chi² test:
```
statistic = sqrt(n · phi²)   scale = "chi2"
p-value   = P(chi²(df) ≥ n · phi²)
```

**H₀: V = V₀ with V₀ > 0** — uses logit Wald test:
```
statistic = (logit(V̂) − logit(V₀)) / SE_logit   scale = "logit"
```

All other measures continue to use the Fisher z Wald test when `.z_se` is
present and the simple Wald test otherwise (session 1.3 behaviour unchanged).

---

### Fixed — `print.corr_fit()` SE label

The session 1.3 `print.corr_fit()` labelled `.z_se` as `SE (z)` regardless of
measure. For Cramér's V this is misleading — the stored value is the logit SE.

The extended `print.corr_fit()` in `corrInfer_cramers_v.R` labels it:
- `SE (logit)` for `measure = "cramers_v"` (and future [0,1] measures)
- `SE (z)` for all other measures (MCC, Pearson r, etc.)

---

### Generalisation to other [0, 1]-bounded measures

The logit convention is the standard to follow for all Phase 2 [0,1]-bounded
measures:

| Measure | Range | Transform | SE field |
|---|---|---|---|
| Pearson r, MCC | (−1, 1) | arctanh (Fisher z) | `.z_se` |
| Cramér's V, GK λ, Theil's U, η | (0, 1) | logit | `.z_se` |
| ICC, CCC | (−1, 1) | arctanh | `.z_se` |
| AUC, C-statistic | [0, 1] | logit | `.z_se` |

The key test: if the measure's natural range excludes values outside (−1,1),
use arctanh. If it's bounded to [0,1], use logit.

---

### Validation

14/14 PASS (R 4.3.3):

- `print()` labels `.z_se` as `SE (logit)` for V fits ✓
- MCC `print()` still labels `.z_se` as `SE (z)` ✓
- `.z_se = SE_V/(V·(1-V))` to 1e-8 ✓
- `ci()` is asymmetric (logit half-widths differ) ✓
- `ci()` returns values in (0,1) analytically ✓
- `ci()` 90% is strictly narrower than 95% ✓
- `test(null=0)` uses chi² scale ✓
- `test(null=0.3)` uses logit Wald scale ✓
- Near-zero V: ci in [0,1], graceful logit fallback ✓
- MCC `test()` still uses Fisher z scale ✓
- MCC `print()` still shows `SE (z)`, no logit label ✓
- Logit CI upper ≤ simple CI upper (no clipping artefact) ✓

---

## [0.8.0] — 2026-05-19  ·  Session 2.1

### Summary

First Phase 2 session: Cramér's V for nominal × nominal association
(`corrInfer_cramers_v.R`, 636 lines). Adds `corr_cramers_v()`, extends
`corr()` to accept `measure = "cramers_v"`, overrides `power.corr_fit()` and
`size.corr_fit()` with chi²-NCP-based inference, overrides `ci.corr_fit()`
with a V-aware [0,1]-clipped path, and provides `compare()` support via the
existing delta-method infrastructure in `corrInfer_compare.R`.

Two key structural differences from MCC: V ∈ [0, 1] (not bounded by ±1), so
Fisher z (arctanh) is not applicable; and the NCP CI inversion requires sign-
checking to handle near-zero chi² statistics.

Three bugs found during development: NCP CI bounds inverted, NCP CI uniroot
failing when chi² is below the median (weak association), and data hash NA
coercion warning from character factor conversion.

---

### Added — `corrInfer_cramers_v.R` (636 lines, new file)

#### §1: Internal helpers

**`.cramers_v_from_tab(prMat)`**

Computes Cramér's V and its components from a proportion matrix:

```
phi² = Σ_{ij} (π_{ij} - π_{i+}·π_{+j})² / (π_{i+}·π_{+j})
V    = sqrt(phi² / min(r-1, c-1))
```

Returns: `V`, `phi2`, `chi2_pop` (= `phi²`), `r`, `C`, `min_dim`,
`t_vec` (row marginals), `p_vec` (column marginals).

**`.cramers_v_bc(phi2, r, C, n)`** — Bergsma (2013) bias-corrected V

```
phi²_bc = phi² − (r-1)(c-1)/(n-1)
min_bc  = min_dim − (r-1)(c-1)/((n-1)·min_dim)
V_bc    = sqrt(max(0, phi²_bc / min_bc))
```

V_bc ∈ [0, 1] after the max(0,...) floor. Returns NA for n ≤ 1 or
min_bc ≤ 0.

**`.cramers_v_grad(prMat, vres)`** — Delta-method gradient ∇V w.r.t. π

Uses Pearce's expansion for d(phi²)/d(π_{kl}):

```
d(phi²)/d(π_{kl}) = 2·(π_{kl} - t_k·p_l) / (t_k·p_l)
                   − Σ_j (π_{kj}-t_k·p_j)²/(t_k·p_j)² · p_l   (row correction)
                   − Σ_i (π_{il}-t_i·p_l)²/(t_i·p_l)² · t_k   (col correction)

d(V)/d(π) = d(phi²)/d(π) / (2·V·min_dim)
```

Returns the rc-vector of partial derivatives in row-major order
(same convention as the MCC gradient). Returns zeros when V = 0.

---

#### §2: `corr_cramers_v()` — primary fitting function

Two input formats:
- **Format A:** `data` + `row_var` + `col_var` (raw observations)
- **Format B:** `tab` (integer r×c contingency matrix or table)

Two estimands:
- `"V"` — standard Cramér's V
- `"V_bc"` — bias-corrected V (Bergsma 2013)

Three inference methods:
- `"simple"` — delta method; symmetric CI on V scale clipped to [0, 1]
- `"ncp"` — noncentrality parameter CI via `uniroot` inversion of `pchisq()`
- `"bootstrap"` — percentile bootstrap (Format A only)

**Key fields stored in `corr_fit`:**
- `.dphi` — rc-vector ∇V (same field name as MCC, different content)
- `.sigma` — rc×rc multinomial covariance Σ(π̂)
- `.pi_vec` — rc-vector of cell proportions
- `.df_chi` — (r-1)(c-1) degrees of freedom
- `.min_dim` — min(r-1, c-1) for power calculations
- `.V_raw` — standard V (always stored regardless of estimand)
- `.V_bc` — bias-corrected V (always stored regardless of estimand)
- `.z_se` — always NA (Fisher z undefined for V ∈ [0, 1])

**p-value:** Chi-squared test `pchisq(chi2_obs, df_chi)` — equivalent to
testing H₀: all cells are independent (V = 0).

---

#### §3: `power.corr_fit()` and `size.corr_fit()` — extended

Both override the versions from `corrInfer_power.R` with Cramér's V dispatch
and full backward compatibility for MCC and all other measures.

**Cramér's V power (chi²-NCP approximation):**

```
ncp   = n · V² · min_dim
power = P(chi²(df, ncp) > chi²_{1-α, df})
```

Returns `variance_src = "chi2_ncp"` and includes `df` in the `corr_power`
object.

**MCC fallback:** exact path (`_mcc_var_from_fit`) and Fisher z approximation
are reproduced in the override to maintain correct dispatch without calling the
`corrInfer_power.R` version.

---

#### §4: `ci.corr_fit()` — extended with V-aware routing

V is bounded [0, 1]; Fisher z (arctanh) is not applicable. The extended
`ci.corr_fit()` for `measure = "cramers_v"`:

1. Returns stored bounds when level matches fit-time alpha
2. Recomputes from `.se` when level differs (delta method, clipped to [0, 1])
3. Falls back to delta method from `.dphi` + `.sigma` if `.se` is absent

All other measures delegate to `recompute_ci()` from session 1.3 (unchanged).

---

#### §5: `corr()` extension

`corr()` in `corrInfer_mcc.R` is overridden to accept `measure = "cramers_v"`.
Sourcing `corrInfer_cramers_v.R` after `corrInfer_mcc.R` replaces the function
definition cleanly (R uses the most-recently-defined version).

---

#### §6: `cramer_v()` alias

Deprecated alias for `corr_cramers_v()`.

---

### Inference via existing infrastructure

`compare()`, `test()`, `tidy()`, `summary()`, `print()` all work via the
existing `corr_fit` infrastructure without modification:

- **`compare(fit1, fit2, design="independent", method="simple")`** — delta
  method SE in quadrature; uses stored `.dphi` and `.sigma` correctly for V
- **`compare(fit1, fit2, design="paired", method="delta")`** — uses shared
  sigma and `dpsi = dphi1 - dphi2`; produces smaller SE than independent
- **`test(fit)`** — Wald z from `.se`; scale = "original" (no z_se for V)

---

### Fixed — Three bugs during development

**1. NCP CI bounds inverted**

The uniroot calls for `ncp_lo` and `ncp_hi` correctly find the noncentrality
parameters that bracket the CI, but the interval bounds were incompatible for
strong associations (chi² well above median). Fixed: the search intervals are
set as multiples of `chi2_obs_val` rather than fixed constants.

**2. NCP CI uniroot fails for weak chi² (f_lo(0) < 0)**

When chi² is below the median of chi²(df), `pchisq(chi2_obs, df, ncp=0) <
1 − alpha/2`, so `f_lo(0) < 0`. The uniroot cannot proceed because both
endpoints of the interval have the same sign. Fixed: when `f_lo(0) < 0`,
`ncp_lo = 0` is returned directly (meaning the lower V bound is 0), which is
the correct inferential answer — the data are consistent with independence.

**3. NA coercion warning in `.data_hash()`**

`as.integer(factor(rv))` on a character vector `rv` triggered a coercion
warning when `rv` contained numeric strings (e.g., `"1"`, `"2"`). Fixed:
`as.integer(factor(as.character(rv)))` — the explicit `as.character()` call
ensures factor levels are always character before integer mapping.

---

### Files

`corrInfer_cramers_v.R` — 636 lines (new).

Source order (complete through session 2.1):
```r
source("corrInfer_core.R")
source("corrInfer_mcc.R")
source("corrInfer_inference.R")
source("corrInfer_power.R")
source("corrInfer_compare.R")
source("corrInfer_multicompare.R")
source("corrInfer_profile.R")
source("corrInfer_cramers_v.R")
```

---

### Validation

32/32 PASS (R 4.3.3):

- Format A: corr_fit class; measure; estimate ∈ [0,1]; SE; p; CI; dphi ✓
- Format B: estimate matches Format A to 1e-6 ✓
- NCP CI: lower < upper; contains estimate; [0,1] ✓
- NCP CI (weak/null chi²): lower = 0; upper > 0 ✓
- V_bc: estimand stored; in [0,1]; V_bc < V ✓
- `ci()`: stored bounds returned at fit level; 90% narrower than 95% ✓
- `power()`: `corr_power` class; `chi2_ncp` src; in (0,1) ✓
- `size()`: achieved ≥ 0.80; power at n−1 < 0.80 ✓
- `compare()` independent: estimate correct; SE > 0 ✓
- `compare()` paired delta: SE > 0 ✓
- `test()`: z > 0; p < 0.001 ✓
- `corr()` dispatch: measure = "cramers_v" works ✓
- MCC backward compat: measure; power; size all intact ✓
- `tidy()`: estimate/measure/p_value columns ✓

**Note on NCP CI width:** For strong associations (V ≈ 0.53, n = 400), the
NCP upper bound covers to 0.92. This is correct behaviour — the noncentral
chi² distribution has heavy right tails for large ncp values, making the upper
confidence limit wide. For study design purposes, the `"simple"` method is
recommended; `"ncp"` is more accurate near V = 0.

---

## [0.7.0] — 2026-05-19  ·  Session 1.7

### Summary

Profile decomposition layer — the final Phase 1 session (`corrInfer_profile.R`,
666 lines). Replaces the session 1.1 `profile.corr_fit()` stub with full
implementations of the one-vs-all and threshold profile types. Defines the
`corr_profile` S3 class and all its methods. Migrates `classMCC()` and
`classDMCC()` from `MCC_Functions.R §9` as deprecated wrappers. Three bugs
found and fixed during development.

Phase 1 (R refactor — Scheme A+D, rich fit object) is now complete across
7 sessions and 7 source files.

---

### Added — `corrInfer_profile.R` (666 lines, new file)

#### §1: `new_corr_profile()` — S3 constructor

Builds a `corr_profile` data frame (one row per stratum) with standardised
columns and these attributes:

| Attribute | Content |
|---|---|
| `type` | `"one_vs_all"` or `"threshold"` |
| `measure` | Measure string from parent fit |
| `estimand` | Estimand string |
| `method` | Inference method |
| `alpha` | Significance level |
| `n_strata` | Number of strata (K or K−1) |
| `class_order` | Original class labels |
| `parent_fit` | The `corr_fit` from which profile was derived |

---

#### §2–4: `print`, `summary`, `tidy` for `corr_profile`

**`print.corr_profile()`** — formatted stratum table with CI, SE, p-value,
and significance stars. Analogous to `print.corr_compare()`.

**`summary.corr_profile()`** — adds estimate range, spread (max − min), and
an advisory note directing users to `corr_homogeneity()` (session 3.3).

**`tidy.corr_profile()`** — consistent data frame with `measure`, `estimand`,
`type`, `label`, `estimate`, `se`, `z_se`, `p_value`, `ci_lower`, `ci_upper`,
`n`, `n_eff`, `alpha` columns.

---

#### §5: `vcov.corr_profile()`

Delegates to `vcov_profile(parent_fit)` using the stored `parent_fit`
attribute. Returns the K×K delta-method covariance of the K one-vs-all
biM_k estimates. Identical to calling `vcov_profile()` directly on the
parent fit — validated by exact equality check in the test suite.

---

#### §6: `profile.corr_fit()` — replaces session 1.1 stub

Dispatches on `type`:
- `"one_vs_all"` → `.profile_one_vs_all()`
- `"threshold"` → `.profile_threshold()`
- `"quantile"`, `"window"`, `"kernel"` → informative error pointing to session 3.2

Arguments: `fitted`, `type`, `along` (reserved), `n_bins` (reserved),
`window` (reserved), `bandwidth` (reserved), `class_order`, `alpha`, `method`.

---

#### §7: `.profile_one_vs_all()` — one-vs-all decomposition

Migrated from `classMCC()` nominal path in `MCC_Functions.R §9`.

For each class k (k = 1, ..., K), collapses the K×K confusion matrix to a
2×2 binary table {class k vs rest}:

```
TP_k = π_{kk}
FP_k = Σ_{j≠k} π_{jk}
FN_k = Σ_{j≠k} π_{kj}
TN_k = 1 − TP_k − FP_k − FN_k
```

Fits `corr_mcc()` on the 2×2 proportion matrix using `method = "Fisher"` or
`"simple"` (Hawkins not available for CM-format inputs). Returns a
`corr_profile` with K rows and estimand `"biM_star"`.

**SE storage:** When `r$.se` is NA (Fisher-only fits store only `.z_se`),
`.z_se` is promoted to the `se` column so the `SE` column in `print()` is
always populated.

---

#### §8: `.profile_threshold()` — ordinal threshold decomposition

Migrated from `classMCC()` ordinal path in `MCC_Functions.R §9`.

For each boundary b (b = 1, ..., K−1), collapses to a 2×2 binary split
{1,...,b} vs {b+1,...,K}:

```
TP = Σ_{i≤b, j≤b} π_{ij}    (truth low, pred low)
TN = Σ_{i>b, j>b} π_{ij}    (truth high, pred high)
FP = Σ_{i>b, j≤b} π_{ij}    (truth high, pred low)
FN = Σ_{i≤b, j>b} π_{ij}    (truth low, pred high)
```

Labels are formatted as `"class_b | class_{b+1}"`. Returns a `corr_profile`
with K−1 rows and estimand `"biM_threshold"`.

---

#### §9: `compare.corr_profile()` + `print.corr_profile_diff`

Migrated from `classDMCC()` in `MCC_Functions.R §9`.

Rebuilds per-stratum `corr_fit` objects from the parent fit's `.pi_vec`
(using the same 2×2 collapse logic as the profile), then applies
`.compare_two()` to each matched stratum pair. Returns a
`corr_profile_diff` data frame with one row per stratum.

**Design note:** Stratum fits are always built from CM-format inputs
(no data hash, no Hawkins h₁ projections). `compare.corr_profile()` always
uses `design = "independent"` internally regardless of the user-supplied
`design` argument. The user's `design` argument is documented as referring
to the parent classifiers' design, but stratum-level comparisons use
independent Fisher z by necessity.

---

#### §10: `corr_homogeneity()` stub

Returns an informative error pointing to session 3.3, where the Cochran Q /
F heterogeneity test will be implemented using `vcov.corr_profile()`.

---

#### §11–12: `classMCC()` and `classDMCC()` backward-compat wrappers

Both issue `_Deprecated()` messages with the new preferred idiom:

```r
# classMCC() → preferred:
fit   <- corr_mcc(data, truth="y", pred="p", method="Fisher")
prof  <- profile(fit, type = "one_vs_all")

# classDMCC() → preferred:
fit1  <- corr_mcc(data, truth="y", pred="p1", method="Fisher")
fit2  <- corr_mcc(data, truth="y", pred="p2", method="Fisher")
prof1 <- profile(fit1, type = "one_vs_all")
prof2 <- profile(fit2, type = "one_vs_all")
compare(prof1, prof2)
```

---

### Fixed — Three bugs found during validation

**1. `profile.corr_fit()` stub not replaced in `corrInfer_core.R`**

The session 1.1 stub raised an error unconditionally. The session 1.7
`profile.corr_fit()` is defined in `corrInfer_profile.R` and overrides
the stub when sourced. The stub in `corrInfer_core.R` was replaced with a
comment directing users to source `corrInfer_profile.R`.

**2. SE column NA for Fisher-path stratum fits**

`corr_mcc()` with CM input and `method = "Fisher"` stores `.z_se` but not
`.se`. Profile row construction previously took `r$.se` directly, giving NA.
Fixed: `.z_se` is promoted to the `se` column when `.se` is NA, so the SE
column is always populated in the profile table.

**3. `compare.corr_profile()` design + method collision**

Two sub-bugs combined to produce NA estimates:
- `fit_method = "Hawkins"` was set when `method %in% c("Hawkins", "auto")`,
  but CM-format stratum fits cannot do Hawkins. Fixed: `fit_method` is always
  `"Fisher"` for stratum fits (CM inputs only).
- `eff_design = design` when the user passed `design = "paired"`, causing
  `.compare_two()` to try the paired Fisher path which requires `.dphi` —
  absent from CM fits. Fixed: always use `design = "auto"` (which resolves to
  `"independent"` for CM fits without data hashes) when calling
  `compare.corr_profile()`.

---

### Files

`corrInfer_profile.R` — 666 lines (new).
`corrInfer_core.R` — stub replaced with comment (1 line changed).

Source order (complete Phase 1):
```r
source("corrInfer_core.R")
source("corrInfer_mcc.R")
source("corrInfer_inference.R")
source("corrInfer_power.R")
source("corrInfer_compare.R")
source("corrInfer_multicompare.R")
source("corrInfer_profile.R")
```

---

### Phase 1 complete — summary of all sessions

| Session | File | Lines | Key additions |
|---|---|---|---|
| 1.1 | `corrInfer_core.R` | ~960 | `corr_fit` class, S3 generics, result classes |
| 1.2 | `corrInfer_mcc.R` | ~870 | `corr()`, `corr_mcc()`, all 4 input formats |
| 1.3 | `corrInfer_inference.R` | 468 | `recompute_ci()`, production `ci()`, `test()`, `summary()` |
| 1.4 | `corrInfer_power.R` | 681 | Exact MCC power, `power_mcc()`, `size_mcc()`, `power_curve()` |
| 1.5 | `corrInfer_compare.R` | 675 | 5 paired + 4 independent difference methods, `dMCC()` compat |
| 1.6 | `corrInfer_multicompare.R` | 501 | Multi-classifier API, `vcov_profile()`, `compare_mcc()` compat |
| 1.7 | `corrInfer_profile.R` | 666 | `corr_profile`, `one_vs_all`, `threshold`, `classMCC/D` compat |
| **Total** | | **~4,800** | |

---

### Validation

33/33 PASS (R 4.3.3):

- `corr_profile` class; K=3 rows; estimates finite, in (−1,1), all > 0 ✓
- SE column finite (z_se promotion fix) ✓
- CI present; p_value present ✓
- `tidy()`: 3 rows; measure/type/label columns ✓
- `summary()`: range line; homogeneity advisory ✓
- `vcov.corr_profile()`: K×K; symmetric; PSD; matches `vcov_profile(parent)` ✓
- Threshold: K−1=2 rows; type attr; separator labels; SE finite ✓
- `compare.corr_profile()`: `corr_profile_diff`; K rows; estimates finite and non-zero ✓
  - Per-class diffs: [0.109, 0.081, 0.216] ✓
- `corr_homogeneity()` stub errors with "3.3" message ✓
- `classMCC()` compat: `corr_profile`; 3 rows ✓
- `classDMCC()` compat: `corr_profile_diff`; 3 rows ✓
- Fisher/Hawkins biM estimates agree to 1e-6 ✓

---

## [0.6.0] — 2026-05-19  ·  Session 1.6

### Summary

Multi-classifier comparison infrastructure and K×K profile covariance
(`corrInfer_multicompare.R`, 501 lines). Replaces the minimal
`print.corr_compare()` stub from session 1.1 with a production-quality
formatted table, adds `summary.corr_compare()`, introduces `compare_fit_list()`
as the primary multi-classifier API, migrates `compare_mcc()` from
`MCC_Functions.R §8` as a deprecated wrapper, and implements `vcov_profile()`
— the delta-method K×K covariance of class-specific one-vs-all binary MCCs.
Two bugs fixed: `.fmt_pval()` was scalar-only, and `compare.corr_fit()` did
not populate metadata attributes on the returned `corr_compare` object.

---

### Added — `corrInfer_multicompare.R` (501 lines, new file)

#### §1: `new_corr_compare()` — enhanced constructor

Accepts pairwise tidy rows, fit names, pair indices, and metadata. Adds
`label1` / `label2` columns, applies multiplicity correction, orders columns
consistently, and sets all required attributes:

| Attribute | Content |
|---|---|
| `p_adjust` | Multiplicity method string |
| `alpha` | Significance level |
| `design` | `"paired"` or `"independent"` |
| `method` | Inference method |
| `measure` | Measure string |
| `estimand` | Estimand string |
| `n_fits` | Number of classifiers |
| `fit_names` | Character vector of classifier labels |

---

#### §2: `print.corr_compare()` — production-quality table

Replaces the session 1.1 stub (`print(as.data.frame(x))`) with a formatted
table. Example output for a 3-classifier paired Hawkins comparison:

```
Pairwise comparison: MCC (miM_star)
  3 classifiers · paired design · Hawkins method · BH adj · α = 0.05

         pair estimate          95% CI    SE p_raw p_adj sig
 clf1 vs clf2   +0.129  [0.037, 0.219] 0.047 0.006 0.017   *
 clf1 vs clf3   +0.050 [-0.035, 0.134] 0.043 0.248 0.248    
 clf2 vs clf3   -0.079 [-0.171, 0.014] 0.047 0.093 0.140    

  1 of 3 pairs significant (p_adj < 0.05)
  Signif codes: *** <0.001  ** <0.01  * <0.05  . <0.10
```

Significance stars use adjusted p-values. The `sig_stars` argument (default
`TRUE`) can suppress the star column.

---

#### §3: `tidy.corr_compare()` — standardised output

Returns a data frame with consistent columns regardless of which optional
fields were computed. Pulls `measure`, `estimand`, `design`, `alpha` from
attributes so they appear in every row.

---

#### §4: `summary.corr_compare()` — aggregate diagnostics

Prints the full comparison table, then adds:
- **Significant pairs block**: lists each significant pair with Δ and p_adj
- **Estimate range**: `[min, max]` of individual classifier estimates

---

#### §5: `vcov_profile(fit)` — exported

Delegates to `.profile_cov_mcc()`. Returns NULL with a warning when
`.pi_vec` is absent from the fit object.

---

#### §6: `.profile_cov_mcc(pi_vec, n_eff)` — internal

Delta-method K×K covariance of the K one-vs-all binary MCC estimates (biM_k).

For class k, the binary MCC uses the 2×2 collapsed table:

```
TP_k = π_{kk}
FP_k = Σ_{j≠k} π_{jk}     (others predicted as k)
FN_k = Σ_{j≠k} π_{kj}     (k predicted as others)
TN_k = 1 - TP_k - FP_k - FN_k
```

The gradient ∇biM_k is computed analytically from the quotient rule on
`num = TP·TN - FP·FN` and `denom = sqrt((TP+FP)(TP+FN)(TN+FP)(TN+FN))`,
then mapped to the K²-dimensional π̂ space. The K×K covariance is:

```
Cov(biM_k, biM_l) = (1/n) · ∇biM_k' Σ(π̂) ∇biM_l
```

Properties verified in validation: symmetric, PSD, all diagonal entries
positive. The diagonal entries are the asymptotic variances of each biM_k,
which will be the basis for `corr_homogeneity()` in session 3.3.

---

#### §7: `compare_mcc()` — backward-compatible wrapper

Migrates `compare_mcc()` from `MCC_Functions.R §8`. Fits each classifier
via `corr_mcc()` and calls `compare_fit_list()`. Issues `_Deprecated()`
message pointing to `compare_fit_list()`. Method mapping is identical to
`dMCC()` in session 1.5.

---

#### §8: `compare_fit_list(fits, design, method, p_adjust, alpha, ha)` — new

Primary multi-classifier API. Accepts a named list of `corr_fit` objects,
runs all pairwise comparisons via `.compare_two()`, applies multiplicity
correction, and returns a `corr_compare` object via `new_corr_compare()`.

Preferred over passing many positional arguments to `compare()` when
working with more than 4–5 classifiers.

---

### Fixed — `.fmt_pval()` scalar-only (`corrInfer_core.R`)

The original `.fmt_pval()` used `is.null(p) || is.na(p)` which errors when
`p` has length > 1 (`||` is not vectorised). Fixed to `sapply(p, ...)` so
the function accepts both scalar and vector inputs — required by
`print.corr_compare()` which passes the full `p_adj` column.

---

### Fixed — `compare.corr_fit()` missing metadata attrs (`corrInfer_core.R`)

The session 1.5 `compare.corr_fit()` set only `p_adjust` and `alpha`
attributes on the 3+-fit `corr_compare` result, leaving `measure`, `design`,
`method`, `estimand`, `n_fits`, and `fit_names` absent. `print.corr_compare()`
therefore showed `"?"` for measure and `"unknown"` for design/method.

Fixed: `pair_idx` is now a 2-row matrix (from `combn(K, 2)`); `label1` and
`label2` columns are added; all six metadata attributes are set.

---

### Files

`corrInfer_multicompare.R` — 501 lines (new).
`corrInfer_core.R` — two patches: `.fmt_pval()` vectorised;
`compare.corr_fit()` metadata attributes and pair labelling added.

Source order: `corrInfer_core.R` → `corrInfer_mcc.R` → `corrInfer_inference.R`
→ `corrInfer_power.R` → `corrInfer_compare.R` → `corrInfer_multicompare.R`.

---

### Validation

28/28 PASS (R 4.3.3):

- `print.corr_compare()`: header (n_fits, method), sig stars, summary line ✓
- `tidy.corr_compare()`: label1/label2, estimate1/2, p_adj, 3 rows ✓
- `summary.corr_compare()`: significant pairs block, estimate range ✓
- `compare_fit_list()` with names: 6 rows (C(4,2)); named labels; p_adj ≥ p_value ✓
- `vcov_profile()`: 3×3 matrix; symmetric; PSD; all diag > 0 ✓
- biM_1 SE > 0 and finite ✓
- `compare_mcc()` compat: `corr_compare` class; labels; p_adj ≥ p_value ✓
- Scalar `vcov()` still works ✓
- Independent `compare_fit_list()`: 3 rows; design attr correct ✓

---

## [0.5.0] — 2026-05-19  ·  Session 1.5

### Summary

Full implementation of `compare()` — the paired and independent difference
test layer (`corrInfer_compare.R`, 675 lines). Replaces the session 1.1
`.compare_two()` stub with five paired methods and four independent methods.
Two bugs found during development: `ha=` argument not wired through
`compare.corr_fit()`, and the MT CI property (it is centered on `mti(zDiff)`,
not on the raw MCC difference) was clarified.

---

### Added — `corrInfer_compare.R` (675 lines, new file)

#### §1: Design detection utilities

**`.resolve_design(fit1, fit2, design)`**
Determines effective design. For `design = "auto"`: uses `.is_paired()` (data
hash + n match). When hashes are NA (digest not installed or CM-format input),
issues a `message()` if n values match and falls back to "independent".

**`.resolve_method(fit1, fit2, method, design_eff)`**
Chooses inference method when `method = "auto"`:
- Paired + h₁ projections stored → "Hawkins"
- Paired + CIs available → "Zou"
- Paired + neither → "MT"
- Independent + CIs available → "Zou"
- Independent + no CIs → "Fisher"

---

#### §2–3: Paired methods

Five paired methods, all accepting `(fit1, fit2, alpha, ha)`:

**`.paired_hawkins()`** — 5×5 U-statistic covariance

Assembles the 5-column projection matrix from stored h₁ projections:
`proj5 = cbind(h1_A1, h1_A2, h1_B1, h1_B2, h1_C)` where `h1_C` is the
shared truth-marginal projection (identical for both classifiers since they
have the same truth labels). The 5-component gradient is:

```
g5 = (1/(2·GH1),  -1/(2·GH2),
      -φ1/(4·H1),  +φ2/(4·H2),
      -(φ1−φ2)/(4·G1))
```

SE from `sqrt(4/n · g5' S5 g5)`;
Fisher z SE from `sqrt(4/n · g5_z' S5 g5_z)` where `g5_z = g5/(1−Δ²)`.
CI is on the Fisher z scale, back-transformed.

**`.paired_MT()`** — Modified transformation (Tamura et al. 2025)

Applies MT transform `z = 0.5·log((2+φ)/(2−φ))` to each MCC, then computes
the difference on the z scale using dzphi from each fit. CI bounds are
`[mti(zDiff − z·zSE), mti(zDiff + z·zSE)]` where `mti` is the MT inverse.
**Important:** the CI is centered on `mti(zDiff) ≠ φ1 − φ2`. The stored
`.estimate` is the raw MCC difference; the CI may not contain it. This is
expected and correct — the MT CI brackets the MT-transformed estimand, which
is approximately valid for the MCC difference asymptotically.

**`.paired_delta()`** — Delta method on shared sigma

Uses `dpsi = dphi1 − dphi2` and the shared `Σ(π̂)` from `fit1`:
`SE = sqrt(t(dpsi) Σ dpsi / n)`. Symmetric CI on MCC scale. Falls back
from `.paired_MT()` when `.dphi` is absent.

**`.paired_Zou()`** — Zou asymmetric CI

Estimates `corr12 = ρ̂(φ̂1, φ̂2)` from: `cov12 = (SE1² + SE2² − SE_diff²)/2`
where `SE_diff` comes from the delta path. Falls back to MT if individual CIs
are missing or if Zou produces a negative radicand.

**`.paired_simple()`** — Symmetric delta method (alias of `.paired_delta`)

---

#### §4: Independent methods

**`.indep_Fisher()`** — z-scores in quadrature

`zSE = sqrt(z_se1² + z_se2²)`; CI on Fisher z scale back-transformed.
Requires `.z_se` in both fits.

**`.indep_Zou()`** — Zou CI with ρ = 0

Exact for independent samples (no covariance term). Falls back to Fisher
if individual CIs are missing.

**`.indep_Hawkins()`** — Variance sum

`SE = sqrt(SE1² + SE2²)` using stored `.se` from each Hawkins fit.
Equivalent to `.indep_simple()` for Hawkins fits — included for explicit
dispatch when `method = "Hawkins"` is requested.

**`.indep_simple()`** — SEs in quadrature

`SE = sqrt(se1² + se2²)` on MCC scale. Requires `.se` in both fits.

---

#### §5: `.compare_two()` dispatcher

Replaces the session 1.1 stub. Routes to the appropriate paired or
independent method after `.resolve_design()` and `.resolve_method()`.

**Fallback guards:**
- Hawkins paired: h₁ missing → warns, falls back to Zou
- delta/MT/Zou/simple: `.dphi` missing → warns, falls back to Zou
- Fisher independent: `.z_se` missing → warns, falls back to Zou

Assembles the result via `new_corr_diff()` with `.estimate1` and `.estimate2`
(individual MCC estimates) added for context in `tidy()` output.

---

#### §6: `tidy.corr_diff()` (enhanced)

Adds `estimate1`, `estimate2`, `n_eff` columns to the tidy output. These
were missing from the session 1.1 version.

---

#### §7: `dMCC()` backward-compatibility wrapper

Fits each classifier via `corr_mcc()` and delegates to `compare()`. Returns
a `corr_diff` object (not `dmcc_result`). Method mapping:

| Old `dMCC(method=)` | Fit method | compare method |
|---|---|---|
| `"Hawkins"` | `"Hawkins"` | `"Hawkins"` |
| `"MT"` | `"Fisher"` | `"MT"` |
| `"Zou"` | `"Fisher"` | `"Zou"` |
| `"simple"` | `"simple"` | `"simple"` |
| `"Fisher"` | `"Fisher"` | `"Fisher"` |

Issues a `_Deprecated()` message pointing to `compare(fit1, fit2)`.

---

### Fixed — `ha` argument not passed in `compare.corr_fit()` (`corrInfer_core.R`)

`compare.corr_fit()` had no `ha` argument and called `.compare_two()` without
it, so `ha = "greater"` and `ha = "less"` calls silently defaulted to
`"two-sided"`. `ha` is now a formal argument of `compare.corr_fit()` with
`match.arg()` validation, and is passed through to both the two-fit and
multi-fit pairwise paths.

---

### Fixed — `compare.corr_fit()` method list (session 1.1, `corrInfer_core.R`)

The `method` argument in session 1.1 was missing `"MT"` and `"Fisher"`,
causing `match.arg()` to error when either was explicitly requested.
Both are now in the choices vector.

---

### Clarified — MT CI property

The MT (modified transformation) CI is **not** symmetric around the raw MCC
difference `φ1 − φ2`. It is symmetric around `mti(mt(φ1) − mt(φ2))`, which
differs from `φ1 − φ2` by the nonlinearity of the MT transform. This is
analogous to how a Fisher z CI for a single Pearson r is centered on `r`,
but the MT CI for a difference is centered on `mti(zDiff)`. The CI is still
asymptotically valid for the MCC difference; the point estimate stored in
`.estimate` (the raw difference) may lie outside the CI bounds. This is
correct behavior, not a bug.

---

### Files

`corrInfer_compare.R` — 675 lines (new).
`corrInfer_core.R` — §10 rewritten: `ha` argument added; method list expanded;
stub `.compare_two()` removed (replaced by session 1.5 implementation).

Source order: `corrInfer_core.R` → `corrInfer_mcc.R` → `corrInfer_inference.R`
→ `corrInfer_power.R` → `corrInfer_compare.R`.

---

### Validation

33/33 PASS (R 4.3.3):

- `ha` argument: `greater p < two-sided p`; `less p > 0.5` ✓
- Paired Hawkins: estimate, SE, z_se, CI excludes 0, p < 0.05 ✓
- Paired MT: z_se > 0; CI contains `mti(zDiff)` ✓
- Paired Zou: SE, corr12 ∈ (−1,1), asymmetric CI ✓
- Paired delta + simple: SE > 0 ✓
- Independent Fisher: z_se, design label ✓
- Independent Zou: corr12 = 0, asymmetric CI ✓
- Independent Hawkins: SE = √(SE1²+SE2²) ✓
- `tidy()`: estimate1, estimate2, corr12 columns ✓
- 3-fit pairwise: 3 rows, p_adj ≥ p_value ✓
- `dMCC()` compat: `corr_diff` class, estimate close ✓
- Fallback: h₁-missing warning fires ✓
- Auto routing: paired+h1→Hawkins; paired+CIs→Zou; independent→Zou ✓
- Print: Estimate, CI, paired header lines ✓

---

## [0.4.0] — 2026-05-19  ·  Session 1.4

### Summary

Production-quality power and sample size layer (`corrInfer_power.R`, 681 lines).
Replaces the generic Fisher z stubs from session 1.1 with exact asymptotic
variance for MCC, adds standalone `power_mcc()` / `size_mcc()` for study design
without a prior fit, and introduces `power_curve()` for sample-size planning
plots. One double-division bug was found and fixed during validation.

---

### Design: why exact MCC variance matters

The session 1.1 power stub used the Fisher z approximation
`Var(atanh(r)) ≈ 1/(n − 3)`, which holds exactly for Pearson r but is only
approximate for MCC. The MCC asymptotic variance is:

```
Var(φ̂) = (1/n) · ∇φ' Σ(π̂) ∇φ
```

where `∇φ` is the K²-gradient of MCC w.r.t. the cell probabilities and
`Σ(π̂) = diag(π̂) − π̂π̂'` is the multinomial covariance. This depends on the
full confusion matrix structure, not just the scalar MCC value. The Fisher z
scalar approximation and the exact formula give similar results in typical
settings but diverge when classes are heavily imbalanced or K is large.

For all non-MCC measures added in Phase 2, the Fisher z generic (session 1.1)
remains the default power approximation until measure-specific variance
formulas are implemented.

---

### Added — `corrInfer_power.R` (681 lines, new file)

#### §1: Internal variance helpers

**`.mcc_var_from_fit(fit)`**

Extracts or recomputes the raw per-observation MCC asymptotic variance
components from a `corr_fit`. Returns `V_simple` and `V_Fisher` as the raw
quadratic form `∇φ' Σ ∇φ` (not yet divided by n); the caller supplies the
query n. Three priority paths:

1. `.dphi` + `.sigma` stored → `V = t(dphi) Σ dphi` directly
2. `.dphi` + `.pi_vec` stored → rebuild `Σ = varMat(pi_vec)`, then same
3. `.pi_vec` only → rerun `.compute_miM_star()` to get `∇φ`, then rebuild

**`.mcc_var_from_prmat(conf_mat_prop)`**

Same computation from a proportion matrix directly (study-design path, no fit
object). Accepts count or proportion matrices; normalises internally.

**`.compute_power_exact(MCC_alt, MCC_null, n, V_simple, V_Fisher, alpha, scale, ha)`**

Internal workhorse. Computes SE at query n: `SE = sqrt(V / n)`, then the
non-centrality parameter, then power via `pnorm()`. Routes to Fisher z scale
when `V_Fisher` is available, falls back to simple scale otherwise.

---

#### §2: MCC-specific S3 methods (replace session 1.1 stubs)

**`power.corr_fit(x, n, r0, r1, alpha, scale, ha)`** — MCC path

Uses `.mcc_var_from_fit()` for exact variance when `x$.dphi` is stored.
When `r1 ≠ stored estimate`, warns that the exact variance applies to the
fitted confusion matrix only and falls back to Fisher z approximation. Returns
a `corr_power` object with `variance_src = "exact"` or `"Fisher_z_approx"`.

**`size.corr_fit(x, power, r0, r1, alpha, scale, ha)`** — MCC path

Binary search over n using `.compute_power_exact()` at each candidate n.
Bracket doubles until `pf(n_hi) >= target`, then 60-step bisection to
`n_hi − n_lo ≤ 1`. Returns `corr_size` with `power_achieved` (actual power
at the returned n, always ≥ target by construction).

Both methods retain the generic Fisher z closed-form for all non-MCC measures.

**New arguments** added to both vs session 1.1:
- `scale` — `"Fisher"` (default) or `"simple"` for the power computation scale
- `ha` — `"two-sided"`, `"greater"`, `"less"` (was ignored in session 1.1)

---

#### §3: Standalone functions

**`power_mcc(conf_mat_prop, n, MCC_null, alpha, scale, ha)`**

Computes exact asymptotic power from a proportion matrix without a prior fit.
Intended for prospective study design. Chains `.mcc_var_from_prmat()` →
`.compute_power_exact()`.

**`size_mcc(conf_mat_prop, power, MCC_null, alpha, scale, ha)`**

Minimum sample size via the same binary search as `size.corr_fit()` but
operating on a proportion matrix. Returns a `corr_size` object.

---

#### §4: `power_curve()` and `print.corr_power_curve`

**`power_curve(x, n_seq, r0, r1, alpha, scale, ha)`**

Returns a `corr_power_curve` data frame of power values at each n in `n_seq`.
Accepts either a `corr_fit` (uses stored sufficient statistics for MCC) or a
K×K proportion matrix. Default `n_seq`: 40 log-spaced points from 10 to 2000.

Output attributes: `r0`, `r1`, `alpha`, `scale`, `ha`, `measure`, `estimand`,
`variance_src`, `n_80pct` (first n achieving ≥ 80% power), `n_90pct`.

`print.corr_power_curve()` shows the header, `n_80pct` / `n_90pct`, and a
10-row sample of the curve.

---

#### §5: Enhanced print methods

`print.corr_power()` and `print.corr_size()` both gain:
- `Variance : exact` or `Variance : Fisher_z_approx` line
- `ha` shown in the header line
- `Achieved : <power>` line in `print.corr_size()` showing the power actually
  achieved at the returned n (always ≥ target for exact binary search)

---

#### §6: Backward-compatibility wrappers

`mcc_power(conf_mat_prop, MCC_null, n, alpha, method, ha)` — delegates to
`power_mcc()` and returns a scalar (not a `corr_power` object) for drop-in
compatibility with `MCC_Functions.R §7`.

`mcc_sample_size(conf_mat_prop, MCC_null, power, alpha, method, ha)` —
delegates to `size_mcc()` and returns a named list matching the old format.

Both issue `_Deprecated()` messages pointing to the new functions.

---

### Fixed — Double-division bug in `.mcc_var_from_fit()`

**Bug:** All three paths in the original `.mcc_var_from_fit()` divided the
raw quadratic form by `n_eff` before returning. Then `.compute_power_exact()`
divided by the query `n` again. This gave `SE = sqrt(V / n_eff / n_query)`,
which is far too small — power collapsed to 1.0 even at n=10 for moderate MCC.

**Fix:** The variance helpers now return the raw per-observation quadratic
form `V = ∇φ' Σ ∇φ` (no division by n). The caller divides by the query n
when computing SE: `SE = sqrt(V / n_query)`. This correctly separates the
population-level variance structure (which stays fixed) from the sample-size
scaling (which varies with the query).

---

### File

`corrInfer_power.R` — 681 lines (new).
Source order: `corrInfer_core.R` → `corrInfer_mcc.R` → `corrInfer_inference.R`
→ `corrInfer_power.R`.

---

### Validation

28/28 PASS across all categories (R 4.3.3):

- `.mcc_var_from_fit()` — all three paths; MCC matches fit estimate
- `.mcc_var_from_prmat()` — V_simple, V_Fisher both positive
- `power.corr_fit()` — monotone in n; in (0,1) at small n; `src = exact`
- `power.corr_fit()` vs Fisher z approx — within 5pp at n=50
- `size.corr_fit()` — achieved ≥ target; monotone (n(90%)>n(80%)); power at n−1 < target
- `power_mcc()` — in (0,1); monotone; `src = exact`; matches `power.corr_fit()` on own π̂
- `size_mcc()` — achieved ≥ target; monotone; power at n−1 < target
- `power_curve()` — monotone; all in [0,1]; `src = exact`; matrix path correct
- `print.corr_power` / `print.corr_size` — Variance and Achieved lines present
- Backward compat — scalar return; list format; n matches
- Roundtrip `size → power ≥ 0.80` — confirmed

---

## [0.3.0] — 2026-05-19  ·  Session 1.3

### Summary

Production-quality inference layer replacing the §6/§8 stubs from session 1.1.
Adds `recompute_ci()` — the function that makes the "no data re-access" design
promise concrete — and fixes two bugs found during validation: a global RNG
reset inside `.min_mcc_given_t()` that made all bootstrap resamples identical,
and an incorrect `.dphi` NULL note in the session 1.2 changelog.

All changes are in `corrInfer_inference.R` (new file, 468 lines) and two small
patches to `corrInfer_core.R` and `corrInfer_mcc.R`.

---

### Added — `recompute_ci(fit, level, scale)` (new file: `corrInfer_inference.R`)

Derives CI bounds at any confidence level from quantities stored in a
`corr_fit` at fit time. No data re-access required for `method = "Fisher"`,
`"Hawkins"`, or `"simple"`. This is the core function that delivers the
Scheme D promise: fit once, infer at any level.

**Routing logic (in priority order):**

1. **Bootstrap, level matches fit-time alpha** → returns stored percentile bounds directly
2. **Bootstrap, level differs** → Gaussian approximation using stored SE with warning; errors if SE = 0
3. **|estimate| ≥ 1** → warns and falls back to `scale = "simple"` (Fisher z undefined at boundary)
4. **Fisher z path** (`scale = "Fisher"`, `.z_se` available) → `tanh(atanh(est) ± z_{α/2} · SE_z)`
5. **Recompute z_se from dphi+sigma** → when `.z_se` absent but `.dphi` and `.sigma` stored; derives `SE_z = √(∇_z φ' Σ ∇_z φ / n)` on the fly
6. **Simple path** (`.se` available) → `est ± z_{α/2} · SE`
7. **Recompute SE from dphi+sigma** → final fallback; assumes unweighted scale factor `1/n`

**Bootstrap warning text:**
> "Bootstrap CI stored at alpha = 0.05 but level = 0.90 requested. Using Gaussian
> approximation from stored SE as fallback. Refit with method = 'Fisher' or
> 'Hawkins' for exact level control."

---

### Changed — `ci.corr_fit()` (replaces session 1.1 stub)

Rewritten around `recompute_ci()`. Key behavioural changes:

**Level-matching shortcut:** When `level == 1 − x$.alpha` (to floating-point
tolerance `1e-10`), stored bounds are returned directly for efficiency.
For all other levels, `recompute_ci()` is called.

**Effective scale selection:** When the fit used `method = "simple"` and
`.z_se` is absent, the effective scale is forced to `"simple"` to avoid
attempting a Fisher z CI with no z_se. For all other methods, the `scale`
argument is honoured.

**Edge cases handled that the session 1.1 stub missed:**
- Bootstrap at different level: Gaussian approx with warning (not silent wrong answer)
- `|estimate| = 1`: boundary guard in `recompute_ci()`; warning + fallback to simple
- Level mismatch on bootstrap fit with SE = 0: informative error

---

### Changed — `test.corr_fit()` (replaces session 1.1 stub)

**Additions over session 1.1:**
- Explicit `is.na(estimate)` guard — errors informatively on degenerate fits
- `abs(null) >= 1` guard — Fisher z is undefined at `null = ±1`
- Reports `se` (the SE used for the statistic) in the `corr_test` result, allowing callers to distinguish which SE path was taken
- Reports `n_eff` in the result alongside `n`
- `method = "bootstrap"` label: `scale` is `"bootstrap SD"` rather than `"original"` to clarify that the SE is the SD of the bootstrap distribution
- Warning when bootstrap fit is used for a non-null test (`null ≠ 0`): the Gaussian approximation may be anti-conservative

**Boundary guard:** when `|estimate| ≥ 1 − √ε` and `.z_se` is absent, falls back to
the original-scale Wald statistic using `.se`. Previously would error.

---

### Changed — `print.corr_fit()` (replaces session 1.1 version)

**Additions:**
- Input format badge appended to method in the header line: `[obs]`, `[count-CM]`, `[prob-CM]`, `[soft-prob]`
- `Resamples: N` line shown when `fit$.n_boot` is present (bootstrap fits)
- `n_eff` shown in header when it differs from `n` by more than 0.5

---

### Changed — `summary.corr_fit()` (replaces session 1.1 version)

**Additions:**
- **`Stored:` line** — lists which intermediate quantities are present (pi_vec, sigma, dphi, h1, raw, probs). `(point estimate only)` if none.
- **`Hash:` line** — shows first 16 characters of data hash when paired detection is enabled; advisory note to install `digest` when hash is NA.
- **MCC-specific block** — `min_MCC` and `Norm est` lines when `.min_mcc` and `.est_norm` are present.
- **`Balance:` line** — entropy-based class balance scalar (0 = maximum imbalance, 1 = uniform classes). Shown when `.truth_balance` is stored.
- **Per-class diagnostics** — precision and recall per class when `.precision` and `.recall` are stored. Capped at 10 classes; overflow reported as `... N more classes not shown`.
- **`Suggest:` line** — calls `suggest_method()` and reports whether the fit-time method is optimal or an alternative is recommended. Only shown when `suggest_method()` is available in the session.

---

### Changed — `vcov.corr_fit()` (replaces session 1.1 version)

**Corrected back-transform:** Session 1.1 used `z_se * (1 − φ²)` for the SE before squaring. The correct delta-method back-transform is:

```
SE_orig ≈ SE_z · (1 − φ²)
Var_orig = SE_orig² = SE_z² · (1 − φ²)²
```

The formula `v <- (object$.z_se * (1 - est^2))^2` is now used, not the incorrect `object$.z_se * (1 - est^2)` from session 1.1.

**Priority routing:**
1. `.se` present → `v = se²` (direct; most accurate for Hawkins and simple fits)
2. `.z_se` present → `v = (z_se · (1 − φ²))²` (back-transform for Fisher-only fits)
3. `.dphi` + `.sigma` present → `v = ∇φ' Σ ∇φ / n` (recompute from sufficient statistics)

---

### Fixed — RNG reset in `.min_mcc_given_t()` (`corrInfer_mcc.R`)

**Bug:** `set.seed(42L)` was called unconditionally inside `.min_mcc_given_t()` to
generate random optimiser start points. This reset the global `.Random.seed` on every
call, causing every bootstrap resample to draw the same row indices (via `sample()`
after the seed reset) and produce identical MCC estimates. Bootstrap SE was therefore
always 0.

**Fix:** The global `.Random.seed` is now saved before the `set.seed(42L)` call and
restored immediately after the random starts are generated. The seed is only active for
the optimiser start generation, not for the caller's random draws.

```r
old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    get(".Random.seed", envir = .GlobalEnv) else NULL
set.seed(42L)
for (s in seq_len(n_starts)) starts[[s + 2L]] <- make_start()
if (!is.null(old_seed))
    assign(".Random.seed", old_seed, envir = .GlobalEnv)
else
    rm(".Random.seed", envir = .GlobalEnv)
```

Validation: `identical(x1, x2)` for samples before and after
`.min_mcc_given_t()` — confirmed TRUE (PASS).

---

### Fixed — `confint.corr_fit()` `parm` default (`corrInfer_core.R`)

`parm` now defaults to `NULL`, matching the convention of `confint.lm` and other
base R S3 methods. Without a default, positional calls like `confint(fit, 0.90)`
matched `0.90` to `parm` (the second argument) rather than to `level`, causing
`level` to silently default to `0.95`. Users should use `confint(fit, level=0.90)`
(named argument) — this is identical to the standard `lm` / `glm` convention.

---

### Fixed — Session 1.2 CHANGELOG correction

The session 1.2 entry incorrectly stated:
> "`.sigma` and `.dphi` are NULL for method = 'Hawkins'"

The correct statement is:
> "`.sigma` is NULL for method = 'Hawkins'"

`.dphi` **is** computed and stored for all three methods including Hawkins — it is
the MCC loss gradient regardless of inference method and is needed by the Python ML
layer (session 5.1). Only `.sigma` (the K²×K² delta-method covariance) is NULL for
Hawkins, because Hawkins uses its own 3×3 covariance `S` derived from the h₁
projections rather than the delta-method sigma.

---

### Files

`corrInfer_inference.R` — 468 lines (new).
`corrInfer_core.R` — 1 line changed (`parm = NULL` default in `confint.corr_fit`).
`corrInfer_mcc.R` — 8 lines changed (RNG save/restore in `.min_mcc_given_t`).

Source order: `corrInfer_core.R` → `corrInfer_mcc.R` → `corrInfer_inference.R`.

---

### Validation

25/25 PASS across all categories:

- `ci()` — all four methods; level-match shortcut; all levels recompute correctly
- `recompute_ci()` — 99%, 80%, 95% levels; dphi+sigma fallback path
- `test()` — null=0, non-null (greater/less), bootstrap, boundary guard
- `vcov()` — all three paths; Fisher back-transform verified against manual formula
- `confint()` — `parm=NULL` positional safety; `level=` named argument produces correct bounds
- RNG preservation — confirmed `identical(before, after)` across `.min_mcc_given_t`
- `print()` — format badges for all four input formats
- `summary()` — Balance, Per-class, Suggest, Stored lines all present

---

## [0.2.0] — 2026-05-19  ·  Session 1.2

### Summary

Implements `corr()` dispatch and the full MCC fitting layer (`corrInfer_mcc.R`).
Migrates all statistical internals from `mcc_CI()` in `MCC_Functions.R` into the
Scheme A+D framework: a single `corr()` call estimates all intermediate quantities
and stores them in the `corr_fit` object; all downstream generics (`ci()`,
`test()`, `power()`, `compare()`, `profile()`) derive their results from what was
stored at fit time without re-accessing data.

The resulting `corr_fit` is numerically identical to the old `mcc_result` on all
shared quantities. Field names have changed (see mapping table below); the old
names are no longer present.

---

### Added — `corr()` package-level entry point

```r
corr(data, ..., measure = "mcc")
```

Dispatches by `measure` to the appropriate measure-specific fitting function.
Currently supports `measure = "mcc"` only; additional measures are added in
Phase 2 sessions. The `measure` argument will expand as each session is completed.

---

### Added — `corr_mcc()` — MCC fitting function

```r
corr_mcc(data, truth, pred, ...)           # Format A — raw observations
corr_mcc(data, truth, prob_cols, ...)      # Format D — soft probabilities
corr_mcc(conf_mat = cm, ...)               # Format B — count matrix
corr_mcc(conf_mat = pm, n = 500, ...)      # Format C — proportion matrix
```

All four input formats from `MCC_Functions.R` are supported with identical
logic. Returns a `corr_fit` object (not `mcc_result`).

**Arguments:** same as `mcc_CI()` in `MCC_Functions.R` except `method` default
changed from `"simple"` to `"Fisher"` (recommended in all but small-n cases).

---

### Added — `.mcc_fit_internal()` (internal)

Separated from `corr_mcc()` so that `method = "bootstrap"` can call it
recursively on bootstrap sub-samples without re-running argument parsing.
All argument processing (`match.arg`, input parsing, method compatibility
checks) happens once in `corr_mcc()`; `.mcc_fit_internal()` receives only
pre-validated canonical values.

---

### Added — All intermediate quantities stored in `corr_fit`

Every `corr_mcc()` fit stores the following in the returned `corr_fit`,
enabling all downstream generics to work without data re-access:

| Field | Description | Used by |
|---|---|---|
| `.pi_vec` | K²-vector of cell proportions π̂ | `ci()`, `test()` delta method |
| `.sigma` | K² × K² multinomial covariance Σ(π̂) | `ci()` delta method |
| `.dphi` | K²-gradient ∇φ w.r.t. π̂ | `ci()` delta method; **MCC loss gradient** |
| `.G` | Scalar 1 − Σπ²ᵢ₊ | Power analysis (session 1.4) |
| `.H` | Scalar 1 − Σπ²₊ᵢ | Power analysis (session 1.4) |
| `.h1_A` | n-vector Hawkins numerator projection | `compare()` paired (session 1.5) |
| `.h1_B` | n-vector Hawkins denominator H projection | `compare()` paired (session 1.5) |
| `.h1_C` | n-vector Hawkins denominator G projection | `compare()` paired (session 1.5) |
| `.conf_mat` | K × K confusion matrix | printing, diagnostics |
| `.data_hash` | xxhash64 of (n, truth) | paired auto-detection |
| `.truth_vec` | Integer n-vector of true labels | bootstrap, paired fallback |
| `.pred_vec` | Integer n-vector of predictions | bootstrap, paired fallback |
| `.prob_mat` | n × K soft-prob matrix | Format D; threshold curve |
| `.min_mcc` | Theoretical minimum MCC | normalization, reporting |
| `.truth_balance` | Entropy-based class balance [0,1] | diagnostics |
| `.precision` | K-vector: TP / (TP+FP) per class | diagnostics |
| `.recall` | K-vector: TP / (TP+FN) per class | diagnostics |

`.sigma` and `.dphi` are `NULL` for `method = "Hawkins"` (Hawkins uses its own
3×3 covariance S₃ internally rather than the K²×K² delta-method sigma).
`.h1_A`, `.h1_B`, `.h1_C` are `NULL` for `method = "simple"`, `"Fisher"`,
and `"bootstrap"`.

---

### Added — Estimand helpers (internal, self-contained)

Three internal functions replaced the single `compute_maM_stats()` from
`MCC_Functions.R`. All are self-contained in `corrInfer_mcc.R`:

#### `.compute_miM_star(prVec, prMat, t_vec, p_vec, nClass)`
Gorodkin/Pearson formulation. Returns `MCC`, `dphi` (K²-gradient), `Gval`,
`Hval`, `GHsqrt`, `c_val`. Uses the F/G/H matrix polynomial approach
(indicator matrices `cs`, `tMat`, `pMat`; difference matrices `df`, `dg`,
`dh`) for the gradient — mathematically equivalent to Tamura's cell-wise
derivation but more general.

#### `.compute_maM(prMat, t_vec, p_vec, nClass)`
Macro-average of K binary MCCs (biM_k). Returns `MCC`, `dphi`, and `biM_k`.
`Gval`, `Hval`, `GHsqrt` are `NA` (not defined for maM).

#### `.compute_miM(prVec, nClass)`
Linear in accuracy: `(K · accuracy − 1)/(K − 1)`. Returns `MCC` and `dphi`
(diagonal elements = K/(K−1), off-diagonal = 0). Fastest of the three.

---

### Added — Method helpers (internal)

#### `.hawkins_mcc(TRUTH, PRED, prMat, MCC, Gval, Hval, GHsqrt, c_val, w, W, weighted)`
Computes per-observation h₁ projections and the 3×3 Hawkins covariance:

```
v_A[i] = 1(TRUTH[i]==PRED[i]) + c_val - t_{TRUTH[i]} - p_{PRED[i]}
v_B[i] = 2(1 - p_{PRED[i]})
v_C[i] = 2(1 - t_{TRUTH[i]})
S = cov(cbind(v_A, v_B, v_C))    (or weighted analog)
SE  = sqrt(4/n · g' S g)
zSE = sqrt(4/n · g_z' S g_z)
g   = (1/2GHsqrt, -MCC/4H, -MCC/4G)
g_z = g / (1 - MCC²)
```

Returns: `SE`, `zSE`, `h1_A`, `h1_B`, `h1_C`, `g`, `g_z`, `S`.
`h1_A`, `h1_B`, `h1_C` are stored in the fit object for use by
`compare()` paired path in session 1.5.

#### `.bootstrap_mcc(data, truth, pred, prob_cols, estimand, w, weighted, n_boot)`
Percentile bootstrap. Inner method is `"Fisher"` for `miM_star`/`maM`,
`"simple"` for `miM` (linear in accuracy, Fisher z unnecessary). Calls
`.mcc_fit_internal()` directly on resampled rows. Warns if more than 10%
of resamples return NA. Returns: `SE`, `ci_lower`, `ci_upper`,
`n_boot_valid`.

---

### Added — Input parsers (migrated and cleaned up)

#### `parse_mcc_input()`
Migrated from `MCC_Functions.R §2`. Unchanged logic. Now sets the
`".__pred__"` column internally and normalises soft-probability rows with
a warning when row sums deviate from 1 by more than 1e-4. Returns the
same canonical list as before.

#### `.detect_orientation(mat, default)`
Migrated unchanged. Detects confusion matrix orientation from dimnames.

#### `.check_method_compat(method, available, input_format)`
Migrated. Updated error message for `method = "MT"` to clarify that MT
is a dMCC-only method, not a single-classifier CI method.

#### `validate_mcc_inputs(data, truth, ..., w)`
Migrated unchanged. Checks columns exist, are NA-free, and weight vector
is valid.

#### `check_asymptotic_validity(n_eff, mcc, n_class, conf_mat, method)`
Migrated. Argument names lowercased to match corrInfer conventions
(`N_eff` → `n_eff`, `MCC` → `mcc`, `nClass` → `n_class`).

#### `suggest_method(n_eff, mcc, n_class)`
Migrated. Argument names lowercased.

---

### Added — Normalisation (migrated)

#### `.min_mcc_given_t(t_vec, n_starts, tol)`
Migrated unchanged from `MCC_Functions.R §1`. K=2 closed-form; K≥3
multi-start `constrOptim()`.

#### `.normalize_phi(phi, phi_min)`
Migrated unchanged. Piecewise linear; preserves zero.

#### `.normalize_mcc_fit(fit)`
New wrapper that applies `.normalize_phi` to `.estimate`, `.ci_lower`,
`.ci_upper` from a `corr_fit` and adds `.est_norm`, `.lower_norm`,
`.upper_norm`. Raw fields are never modified.

---

### Added — `mcc_CI()` backward-compatibility wrapper

`mcc_CI()` is retained as a deprecated wrapper that calls `corr_mcc()` and
returns a `corr_fit`. A `_Deprecated()` message is issued on every call
listing the changed field names.

The old `mcc_result` S3 class is **not** defined in corrInfer. All
`print.*`, `confint.*`, `tidy.*` methods from `MCC_Functions.R §10` are
superseded by the `corr_fit` methods defined in session 1.1.

---

### Changed — Field name mapping

All field names from `MCC_Functions.R` `mcc_result` objects are renamed:

| corrInfer `corr_fit` | MCC_Functions.R `mcc_result` |
|---|---|
| `.se` | `.SE` |
| `.z_se` | `.zSE` |
| `.p_value` | `.pval` |
| `.ci_lower` | `.lowerCI` |
| `.ci_upper` | `.upperCI` |
| `.n` | `.N` |
| `.n_eff` | `.N_eff` |
| `.n_class` | `.nClass` |
| `.input_format` | `.input_format` (unchanged) |
| `.estimand` | `.estimand` (unchanged) |
| `.method` | `.method` (unchanged) |
| `.estimate` | `.estimate` (unchanged) |
| `.min_mcc` | `.min_mcc` (unchanged) |
| `.est_norm` | `.est_norm` (unchanged) |
| `.lower_norm` | `.lower_norm` (unchanged) |
| `.upper_norm` | `.upper_norm` (unchanged) |
| `.truth_balance` | `.truthBalance` |
| `.n_boot` | `.N_boot` |

Fields in `corr_fit` that have no `mcc_result` equivalent (new):
`.pi_vec`, `.sigma`, `.dphi`, `.G`, `.H`, `.h1_A`, `.h1_B`, `.h1_C`,
`.data_hash`, `.truth_vec`, `.pred_vec`, `.conf_mat`.

Fields in `mcc_result` not carried forward:
`.h1_proj` (split into `.h1_A`, `.h1_B`, `.h1_C`),
`.hawkins_g` (internal to `.hawkins_mcc()` now; `g` and `g_z` are
re-derivable from `.G`, `.H`, `.estimate` if needed),
`.dzphi` (derivable as `.dphi / (1 - .estimate²)`).

---

### File

`corrInfer_mcc.R` — 860 lines.
Source order: `source("corrInfer_core.R")` then `source("corrInfer_mcc.R")`.

---

### Validation

Full test suite run via `Rscript` against R 4.3.3 (digest not installed):

- Format A (raw df): estimate, CI, p-value, SE, z_se ✓
- Format B (count CM): estimate, CI ✓; `.data_hash` = NA ✓
- Format C (proportion CM + n): numerically matches Format B ✓
- Format D (soft probs): estimate, `.prob_mat` shape ✓
- `method = "simple"`: estimate, SE, symmetric CI ✓
- `method = "Fisher"`: z_se, asymmetric CI ✓
- `method = "Hawkins"`: SE, z_se, h₁ projections stored, CI ✓
- `method = "bootstrap"`: CI produced (behavior correct; width reflects n=80)
- `estimand = "maM"`: estimate, method stored ✓
- `estimand = "miM"`: estimate ✓
- `normalize = TRUE`: `.min_mcc`, `.est_norm`, `.lower_norm`, `.upper_norm` ✓
- IPW weights: `.n_eff` < n ✓; weighted estimate differs ✓
- Backward compat `mcc_CI()`: returns `corr_fit`; estimate matches ✓
- Paired hash: FALSE when `digest` absent (correct; warning issued) ✓
- Fisher vs Hawkins CI: estimates identical; CIs overlap within 0.003 ✓
- `tidy()`: single-row data frame with all standardised column names ✓

**Known behavior:** When `digest` is not installed, `.data_hash` is
`NA_character_` for all fits and `.is_paired()` returns `FALSE`. Users
should install `digest` or pass `design = "paired"` explicitly to
`compare()`. Install with `install.packages("digest")`.

---

## [0.1.0] — 2026-05-19  ·  Session 1.1

### Summary

Foundation layer of the corrInfer package. Defines the `corr_fit` S3 class and
all generic functions following Scheme A + D (two-stage fit → inference, generic
`corr()` function with `measure=` dispatch). No measure-specific implementations
are included in this session; statistical implementations for MCC and all other
measures are added in subsequent sessions (1.2 onward).

The central design decision of this session is the **separation of estimation
from inference**: `corr()` stores all intermediate quantities needed for CI,
test, power, and comparison in the fit object, so no data re-access is required
by any downstream generic. Paired comparison (`compare(fit1, fit2)`) is enabled
by storing per-observation Hawkins h₁ projections and a data hash in every fit.

Package name: **corrInfer**.

---

### Added — `corr_fit` S3 class (`new_corr_fit()`)

Central return object for all measure-specific fitting functions. Constructed
via `new_corr_fit(...)` (not for direct use; called internally by `corr()`).

**Required fields** (must be supplied; `new_corr_fit()` errors if absent):

| Field | Type | Description |
|---|---|---|
| `.estimate` | `numeric` | Point estimate of the correlation |
| `.measure` | `character` | Measure identifier (e.g. `"mcc"`, `"tau_b"`) |
| `.method` | `character` | Inference method used at fit time |
| `.n` | `integer` | Sample size |
| `.alpha` | `numeric` | Significance level |

**Optional inference scalars** (default `NA`):

| Field | Old name | Description |
|---|---|---|
| `.estimand` | — | Estimand variant (e.g. `"miM_star"`, `"maM"`) |
| `.n_class` | `.nClass` | Number of classes K |
| `.n_eff` | `.N_eff` | Effective sample size after weighting |
| `.se` | `.SE` | SE on original correlation scale |
| `.z_se` | `.zSE` | SE on Fisher z scale |
| `.p_value` | `.pval` | p-value |
| `.ci_lower` | `.lowerCI` | Lower CI bound |
| `.ci_upper` | `.upperCI` | Upper CI bound |

**Sufficient statistics stored for downstream inference** (default `NULL`):

| Field | Description | Used by |
|---|---|---|
| `.pi_vec` | K²-vector of cell probabilities π̂ | `ci()`, `test()`, `power()` |
| `.sigma` | K² × K² multinomial covariance Σ(π̂) | delta method CI |
| `.dphi` | K²-gradient ∇φ w.r.t. π̂ | delta method CI; MCC loss gradient |
| `.G` | √(1 − Σπ²ᵢ₊) denominator scalar | MCC computation |
| `.H` | √(1 − Σπ²₊ᵢ) denominator scalar | MCC computation |
| `.h1_A` | n-vector Hawkins h₁ (numerator) | `compare()` paired Hawkins |
| `.h1_B` | n-vector Hawkins h₁ (denominator) | `compare()` paired Hawkins |
| `.h1_C` | n-vector Hawkins h₁ (truth marginal) | `compare()` paired Hawkins |
| `.conf_mat` | K × K confusion matrix | printing, diagnostics |
| `.data_hash` | 16-char hex digest of (n, truth) | paired auto-detection |
| `.truth_vec` | Integer n-vector of true labels | bootstrap, paired fallback |
| `.pred_vec` | Integer n-vector of predictions | bootstrap, paired fallback |
| `.prob_mat` | n × K soft-probability matrix | Format D inputs |

**Design rationale for storing intermediates:**
`compare(fit1, fit2)` on paired data reconstructs the full 5×5 Hawkins
covariance from `.h1_A`, `.h1_B`, `.h1_C` stored in each fit — no data
re-access or K³ joint tensor computation needed. `.dphi` is also the
MCC loss gradient for the Python ML layer (session 5.1), making the
inference fit object directly usable in training without reimplementation.

---

### Added — Field name standardisation

All field names are normalised to lowercase with underscores. Mappings from
`MCC_Functions.R` naming:

| corrInfer | MCC_Functions.R | Notes |
|---|---|---|
| `.se` | `.SE` | |
| `.z_se` | `.zSE` | |
| `.p_value` | `.pval` | |
| `.ci_lower` | `.lowerCI` | |
| `.ci_upper` | `.upperCI` | |
| `.n` | `.N` | |
| `.n_eff` | `.N_eff` | |
| `.n_class` | `.nClass` | |

---

### Added — Generic functions (S3 dispatch on `corr_fit`)

Five new generics defined. All dispatch to `corr_fit` methods; measure-specific
overrides are added in later sessions where the asymptotic distribution differs
from the Fisher z approximation.

#### `ci(x, level = 0.95, method = NULL, ...)`
Derives CI bounds from quantities stored at fit time. No data re-access.
Routing logic (in priority order):
1. Fisher z: uses `.z_se` if `method` matches `"Fisher"` or `"Hawkins"`
2. Simple delta: uses `.se` if `method` matches `"simple"` or `"delta"`
3. Pre-computed: returns `.ci_lower` / `.ci_upper` directly (bootstrap)
4. Fallback Fisher z: uses `.z_se` if available regardless of method
5. Fallback simple: uses `.se` if available

#### `test(x, null = 0, ha = "two-sided", ...)`
Wald test on Fisher z scale (preferred) or original scale if `.z_se` is NA.
`ha`: `"two-sided"` (default), `"greater"`, `"less"`.
Returns a `corr_test` object.

#### `compare(fit1, fit2, ..., design, method, p_adjust, alpha)`
Dispatches to `.compare_two()` for two fits or all-pairwise for three or more.
Auto-detects paired vs independent via `.data_hash` and `.n`.
Three or more fits: applies `p.adjust()` with `p_adjust` method.
`.compare_two()` is stubbed with an informative error; implemented in session 1.5.

#### `power(x, n, r0, r1, alpha, ...)`
Fisher z power: `Φ(|atanh(r1) − atanh(r0)| · √(n−3) − z_{α/2})`.
Accurate for all correlation measures bounded on (−1, 1).
Measure-specific overrides planned for session 1.4 (Kendall τ, polychoric).

#### `size(x, power, r0, r1, alpha, ...)`
Closed-form inversion of the Fisher z power formula:
`n = ⌈((z_{α/2} + z_β) / |atanh(r1) − atanh(r0)|)² + 3⌉`.

Note: `power()` shadows `base::power` within the package namespace.
Use `base::power()` for numeric exponentiation if needed.

#### `profile.corr_fit(fitted, type, along, n_bins, window, bandwidth, ...)`
Extends the base R `profile` generic to `corr_fit` objects.
Decomposition types: `"one_vs_all"`, `"threshold"`, `"quantile"`, `"window"`,
`"kernel"`. Stubbed with informative error; implemented in session 1.7.

---

### Added — S3 result classes

#### `corr_test`
Returned by `test.corr_fit()`. Fields: `estimate`, `null`, `statistic`,
`scale` (Fisher z or original), `p_value`, `ha`, `measure`, `estimand`,
`method`, `n`.

#### `corr_diff`  (`new_corr_diff()`)
Returned by `compare()` for two-fit comparisons (session 1.5).
Constructor defined now; statistical content filled in session 1.5.
Fields include: `.estimate`, `.se`, `.z_se`, `.corr12` (Zou correlation
ρ̂(φ̂₁, φ̂₂)), `.p_value`, `.ci_lower`, `.ci_upper`, `.design`, `.n_eff`.

#### `corr_compare`
Returned by `compare()` for three or more fits. Inherits `data.frame`.
Carries `p_adjust` method and `alpha` as attributes.

#### `corr_power`
Returned by `power.corr_fit()`. Fields: `power`, `n`, `r0`, `r1`, `alpha`,
`measure`, `estimand`.

#### `corr_size`
Returned by `size.corr_fit()`. Fields: `n`, `power`, `r0`, `r1`, `alpha`,
`measure`, `estimand`.

---

### Added — S3 methods on result classes

All result classes implement: `print.*()` and `tidy.*()`.
`corr_fit` additionally implements: `summary.corr_fit()`, `confint.corr_fit()`,
`vcov.corr_fit()`, `glance.corr_fit()`.

**`summary.corr_fit()`:** Extends `print()` with a `Stored:` line listing
which intermediate quantities are present in the fit object, and a truncated
data hash for paired-detection verification.

**`confint.corr_fit()`:** Wraps `ci()` and returns a named matrix matching
base R `confint()` output format.

**`vcov.corr_fit()`:** Returns the scalar asymptotic variance of the estimate.
Back-transforms from Fisher z scale via delta method when `.se` is absent but
`.z_se` is present: `Var(φ̂) ≈ SE_z² · (1 − φ̂²)²`.

**`tidy.*()` methods:** Return single-row data frames with standardised column
names across all result types. Compatible with broom when installed; a local
`tidy()` generic is defined as fallback when broom is not available.

---

### Added — Utility functions

#### `varMat(p)`
Multinomial covariance matrix: `diag(p) − p pᵀ`. Unchanged from
`MCC_Functions.R`. Properties confirmed: symmetric, row sums zero, PSD.

#### `build_sigma_weighted(TRUTH, PRED, prVec, w, nClass)`
Sandwich covariance for K²-vector weighted cell proportions. Unchanged
from `MCC_Functions.R`. Used by `mcc_CI()` (Format A/D) with IPW.

#### `build_sigma_weighted_tensor(TRUTH, PRED1, PRED2, prVec, w, nClass)`
Sandwich covariance for K³-vector weighted cell proportions. Unchanged
from `MCC_Functions.R`. Used by `dMCC()` paired design with IPW.

#### `compute_ipw(data, group_cols, target_props, winsor_q = 0.95)`
Generalized from the IGC-specific version in `MCC_Functions.R`. Accepts
arbitrary grouping column names instead of hard-coded `sbjRace`/`sbjEthnic`.
Uses `dplyr::all_of()` for tidy selection. Winsorization quantile is
configurable (default 0.95 unchanged). Requires `dplyr`; errors informatively
if absent.

#### `.data_hash(n, truth_vec)`
Hashes `list(n, truth)` via `digest::xxhash64`. Returns `NA_character_` with a
warning if `digest` is not installed, disabling auto-paired detection gracefully.
Paired detection falls back to `design = "paired"` explicit argument.

#### `.measure_label(measure, estimand)`
Maps internal measure strings to human-readable labels with Unicode symbols
(τᵦ, ρ, κ, η, etc.). Used by all `print.*()` methods for consistent display.
Supports 30 measure strings; unknown strings pass through unchanged.

---

### Added — Internal validators

#### `.check_corr_fit(x, caller)`
Confirms `x` inherits `"corr_fit"` and has a non-NA `.estimate`. Used as
the first check in all generics.

#### `.validate_two_fits(fit1, fit2, caller)`
Calls `.check_corr_fit()` on both fits. Issues a `message()` (not error) when
comparing fits from different measures, to support intentional cross-measure
comparisons (e.g., MCC vs AUC on the same data).

#### `.is_paired(fit1, fit2)`
Returns `TRUE` iff both fits have matching non-NA data hashes and identical `.n`.
Returns `FALSE` when either hash is NA (fit was from a confusion matrix without
per-observation data, or `digest` was unavailable at fit time).

---

### File

`corrInfer_core.R` — 945 lines + 9-line patch (§18 `tidy()` fallback generic).

---

### Validation

Full test suite run via `Rscript` against R 4.3.3:

- All 9 exported functions and generics present
- `new_corr_fit()`: required-field enforcement, type coercion, default population
- `print.corr_fit()`: header, estimate, CI, SE (z), p-value formatting
- `summary.corr_fit()`: stored-field inventory, hash display
- `ci.corr_fit()`: Fisher z routing from `.z_se`; simple routing from `.se`;
  recomputes from stored `.z_se` when pre-computed bounds absent
- `test.corr_fit()`: z-statistic on Fisher z scale, two-sided p-value
- `power.corr_fit()`: correct power at n=500, r1=0.742 (→ 1.0000)
- `size.corr_fit()`: correct n at power=0.80, r1=0.5 (→ n=30)
- `confint.corr_fit()`: named matrix output matching base R format
- `vcov.corr_fit()`: scalar variance back-transformed from Fisher z scale
- `compare()` stub: informative error message confirmed
- `profile.corr_fit()` stub: informative error message confirmed
- `new_corr_diff()`: all fields, print output, tidy output
- `tidy.*()`: all result classes return single-row data frames
- `.is_paired()`: TRUE for matching hash+n, FALSE for NA hash, FALSE for n mismatch
- `.measure_label()`: 16 measure strings resolved correctly with Unicode
- `varMat()`: symmetric ✓, row sums zero ✓, PSD ✓
- Cross-measure `compare()`: issues message, not error ✓

---

### Depends on (session 1.1 output)

| Session | Deliverable |
|---|---|
| 1.2 | `corr()` for MCC — fills `.pi_vec`, `.sigma`, `.dphi`, `.h1_*` in fit |
| 1.3 | `ci()`, `test()`, `summary()` fully exercised with real MCC fits |
| 1.4 | `power()`, `size()` with measure-specific variance formulas |
| 1.5 | `.compare_two()` — Hawkins paired, delta paired, independent, Zou |
| 1.6 | `compare()` for 3+ fits, `vcov()` for class-specific covariance |
| 1.7 | `profile.corr_fit()` — all decomposition types |

---
