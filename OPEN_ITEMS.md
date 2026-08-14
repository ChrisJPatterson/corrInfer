# corrInfer — Open Items

**Updated:** 2026-08-13 · **Package:** 0.31.41 (deployed, Stage 0 at 100 assertions / 98 pass / 2 xfail on LONI R 4.5.0) · **Campaign:** Phase P (40,025 cells) — superseded by tiered Stage P.1/P.2/P.3
**Repo:** ChrisJPatterson/corrInfer @ v0.31.41

Status values: `OPEN` · `BLOCKED` · `IN PROGRESS` · `CLOSED`
Items are closed only with a verified fix, a documented property, or an explicit
exclusion with a stated reason. "Probably fine" is not a closure.

---

## Recently closed

### OPEN-1 · Deploy the `yule_q`/`yule_y` fix and rebuild
**Status:** RESOLVED at 0.31.14 · re-verified at 0.31.15

Deployed and confirmed on LONI. Both measures compute correctly
(`yule_q` = 0.7142857143, `yule_y` = 0.4202041029 on the 2x2 reference
table, matching the closed forms exactly), and both are now covered by Stage 0
assertions rather than only by inspection.

---

### OPEN-16 · `mcc` influence scores are not centred
**Status:** OPEN · registered xfail `H1-CENTERED-MCC` · **blocks Stage P.1.D**

`compare()`'s PAIRED path estimates its covariance term
`SE_diff = sqrt(Var1 + Var2 - 2*Cov)` from the stored `.h1_A` influence
scores. Hoeffding-Hajek scores are centred, and every other measure's are:

| measure | mean(h1_A) |
|---|---|
| pearson | 5.9e-17 |
| spearman | 3.0e-19 |
| rank_biserial | 7.1e-17 |
| **mcc** | **0.745** (scaled 1.63) |

It is neither 0 nor the estimate (0.562; difference 0.183), and it is
per-observation (length 226 = n), so it is not a different indexing
convention.

**Why this was invisible.** `ci()` never reads `.h1_A`, so Stage P.1.A does
not exercise it. It would first be tested at **P.1.D** (paired `compare()`),
where a failure would be attributed to the covariance estimator rather than to
the scores feeding it. Found only because P.1.D's preconditions were being
written.

**Related and unfixed:** `.paired_harrell()` and `.paired_uno()` still consume
the ONE-SIDED `h1_A`/`h1_B` projections that the 0.31.22 variance fix replaced
for the single-measure path.

**Also recorded:** `.h1_A` is populated ONLY under `method = "Hawkins"`; the
default fit leaves it NULL. `compare()` selects its Hawkins paired path only
when BOTH fits carry it, so a paired comparison of two default-method fits
silently degrades to Zou or delta. Stage P.1.D's paired cells must fit with
`method = "Hawkins"` or the Hawkins compare stratum is a fiction.

- [ ] Derive the correct centring convention for the MCC influence function
- [ ] Fix `.paired_harrell()` / `.paired_uno()` one-sided projections
- [ ] Ensure P.1.D paired cells fit with `method = "Hawkins"`

---

### OPEN-2 · `dcor`: estimand AND variance estimation both unresolved
**Status:** OPEN · **`dcor` is RUNNABLE but NOT CERTIFIABLE.** BCa attempted
2026-08-05 and does not help; reason below.

**Half of this item CLOSED at 0.31.28.** `SE-ID-DCOR`'s identity failure was a
transform mislabel: `.z_se` was atanh arithmetic under a `"logit"` label. The
ratio was never a clean factor (0.3423 at estimate 0.5204, 0.3805 at 0.614)
and **that was the diagnosis, not the obstacle** -- the ratio is `e/(1+e)`, so
it VARIES with the estimate, and a varying ratio means a wrong transform
FAMILY rather than a wrong constant. Relabelled to `"atanh"`; identity
1.0000000, intervals byte-identical. Register entry removed.

**What remains is worse than the estimand question alone.**

**(a) Coverage at independence is 0.79, not 0.95.** Measured against the
stored interval, truth = 0 (the bias-corrected estimand's population value):

| n | reps | coverage | miss high | miss low | Wilson 95% |
|---|---|---|---|---|---|
| 50 | 700 | 0.7900 | 0.0143 | **0.1957** | [0.7583, 0.8185] |
| 120 | 500 | 0.7680 | 0.0200 | **0.2120** | [0.7290, 0.8003] |

**(b) BOTH variance estimators are wrong at independence, in opposite
directions.** n = 100, 150 replicates, empirical SD 0.096098:

| method | mean `.se` | ratio |
|---|---|---|
| `jackknife` (the default) | 0.159060 | **1.6552** |
| `bootstrap` (shipped) | 0.070599 | **0.7347** |

And the jackknife SE **covaries with the estimate**: in the most-negative
tercile `|est|/se = 2.06` against 0.27 in the middle. The interval is
narrowest exactly where it must reach back to zero, which is why ~20% of
intervals fall entirely BELOW it. An aggregate ratio hides this completely.

**(c) The naive bootstrap is INCONSISTENT for distance covariance.**
Resampling with replacement creates duplicate points; duplicates have zero
distance; the spurious structure biases dCor upward. Measured at n = 120 under
independence, the bootstrap distribution had mean **+0.094** (range -0.100 to
+0.311) against an original estimate of **-0.105** -- it does not contain the
statistic it should be centred near.

**That is why BCa fails.** BCa's `z0 = qnorm(P(theta* < theta_hat))` needs the
bootstrap distribution to straddle the estimate; here `P = 0.0000`, so
`z0 = -Inf`. **The interval construction was not the problem -- the resampling
scheme is.** `"bca"` was therefore removed from `dcor`'s vocabulary rather
than left in place returning degenerate intervals (observed widths of 0.002).

*BCa itself is sound and stays in `.bootstrap_generic()` for every other
measure -- validated on pearson.*

**(d) The estimand question is still open and is now the smaller problem.**
Classical (V-statistic) dCor is in [0,1] and positively biased under
independence; the bias-corrected (U-statistic) version implemented here is
signed and centred at 0. Every `dcor` manifest cell sits at independence,
where they diverge most.

**Decision 2026-08-05: leave `dcor` on the not-certifiable list and proceed
with the manifest consolidation.** Fixing it needs a variance estimator valid
for distance covariance at the null -- the literature route is a permutation
or wild-bootstrap scheme rather than resampling observations -- and that is a
research task, not a code fix.

- [ ] Variance estimation valid at independence (permutation / wild bootstrap)
- [ ] Choose the estimand: signed bias-corrected, or classical
- [ ] `dcor` cells: generate and run, record as blocked on OPEN-2, do not
      issue a pass/fail verdict

---

### OPEN-3 · Extend Stage 0 to the remaining 13 measures
**Status:** OPEN · 19 of 32 covered

| measure | route |
|---|---|
| `hoeffding_d`, `tau_c`, `biserial`, `rank_biserial`, `gk_tau`, `eta`, `semi_partial_r` | T3 independent implementation — straightforward |
| `auc_delong` | **T2 identity**: AUC = U / (n1 x n2), exact Mann–Whitney relation |
| `harrell_c`, `uno_c` | T3 on uncensored data (reduces to a concordance count) |
| `tetrachoric`, `polychoric`, `polyserial` | T1 published example, or T4 bivariate-normal recovery pilot |

### OPEN-4 · Standard-error assertions in Stage 0
**Status:** PARTIALLY RESOLVED at 0.31.15 · **Priority: medium** (was high)

**Done.** `tests/stage0/stage0_se_assertions.R` adds 23 SE assertions across
three classes; suite is now 49 assertions over 23 measures, 42 pass / 7 xfail,
verified on LONI at R 4.5.0.

- **Delta-method identity (T2).** `.z_se == .se * |dg/dtheta|` at
  `theta = .estimate`. An identity, so no external reference and nothing to
  mis-cite. Catches what coverage simulation structurally cannot: where `ci()`
  is built from a different stored quantity than `.se`, the interval can cover
  at exactly the nominal rate while `.se` is wrong by a constant factor.
- **Default-method contract.** `SE-AUTO-*` asserts that `method = "auto"`
  yields usable inference, per `corr()`'s documentation.
- Found two package defects on first run — **OPEN-12** and **OPEN-13**.

**Still outstanding — the closed-form SE references originally scoped here.**
The identity class proves `.se` and `.z_se` are mutually consistent; it does
NOT prove either is correct. A measure whose SE is wrong by a constant on
BOTH scales satisfies the identity perfectly. Only an independent
implementation of the defining formula (T3) settles the value:

- [ ] **Fisher z** — `.z_se == 1/sqrt(n-3)` for pearson (spot-checked
      informally during scoping; not yet an assertion)
- [ ] **Fleiss / Cohen kappa** — Fleiss, Cohen & Everitt (1969) general-case
      (non-null) variance
- [ ] **DeLong AUC** — structural components `S10/n1 + S01/n0`.
      Note `auc_delong` here is a SURVIVAL measure taking
      `list(time, status, risk)`, not two-sample ROC scores-and-labels
- [ ] **Bonett–Wright** for spearman — `se(z) = sqrt((1 + r^2/2)/(n-3))`
- [ ] **Blomqvist** — `sqrt((1-beta^2)/n)`; matched the package to 10 digits
      during scoping, so this is a cheap win
- [ ] Materialise `.z_se` for `hoeffding_d`, `biserial`, `eta`, `eta_sq`,
      `icc`, `auc_delong` — the identity currently has nothing to compare for
      these six (tracked under OPEN-13)
- [x] ~~Resolve the quarantined `SE-CI-PEARSON-NONE`~~ — **RESOLVED
      2026-08-03, and it was a test specification error, not a package
      defect.** `transform=` applies at FIT time; the axis for re-deriving on
      another scale is `ci(fit, scale=)`, which is what the harness uses. The
      original assertion called bare `ci(f)` and got the stored atanh-scale
      interval, correctly. Rewritten as `SE-CI-PEARSON-RAW` using
      `ci(scale="none")`: measured ratio **1.000000000000000**. A companion
      `SE-CI-HARRELL-RAW` covers a logit measure so the check is not confined
      to the atanh family

*Note `.se = NA` does not by itself mean inference is broken: `cramers_v`,
`kappa`, `gk_lambda`, `gk_tau` leave `.se` unset yet `ci()` works from
`(.dphi + .sigma)`. Any SE assertion must target the quantity that actually
carries the inference for that measure.*

### OPEN-5 · `tetrachoric` rejects the manifest method vocabulary
**Status:** OPEN

Accepts only `"ML"` / `"bootstrap"`; the campaign uses
`auto`/`delta`/`Hawkins`/`bootstrap`. Either widen the accepted set or record
the measure as method-restricted so the manifest generator stops assuming a
uniform vocabulary.

---

## Manifest and campaign

### OPEN-6 · Three measures have zero simulation coverage
**Status:** OPEN

`yule_q`, `yule_y`, `tetrachoric` appear nowhere in the 40,025-cell manifest.

**Decide explicitly, do not leave implicit:**
- [ ] If they are shipped measures → they need manifest cells
- [ ] If they are not → mark `structurally excluded` with a stated reason

Either outcome is acceptable. Silence is not: an untested shipped measure is how
a two-line defect survived six versions.

### OPEN-7 · `h_norm` generator wrong at K >= 3
**Status:** RESOLVED at 0.31.15 · verified 2026-08-01

`.gen_class_dist_mixture()` now inverts normalised entropy by `uniroot` for
all K, generalising the K=2 fix from 0.31.13. Normalised entropy is strictly
decreasing in the dominant share on [1/K, 1) within the
one-dominant/K-1-equal family, so the root is unique and the inversion is
exact rather than approximate.

**Verified independently, not taken from the comment.** Across
K in {2,3,5,10} x h_norm in {0.05,0.2,0.5,0.8,1.0}, worst
|achieved - target| = **6.9e-13** over all 20 cells; none exceed 1e-12. The
superseded closed form reproduces its documented failures exactly at the same
inputs (K=3 target 0.2 -> 0.880, K=5 -> 0.604, K=10 -> 0.341), confirming
both that the old defect was as described and that the new code is not
silently doing the same thing.

Consequence: the 7,680 invalidated Phase P cells are moot, since Phase P is
superseded. Under the tiered design this is simply a correctness fix landing
before Stage P.1 generates anything.

---

### OPEN-8 · `dcor`/`hoeffding_D` have no dependence-strength axis
**Status:** BLOCKED on OPEN-2

Both are tested only at `dependency=independence` — one condition, truth = 0, no
strength axis at all, 3–4 cells each. Cannot support any regional claim.

Planned: Gaussian rho ladder {0.1,...,0.9} plus non-monotone families
(quadratic, sinusoidal, circular) x 3 noise levels. ~14 -> ~300 cells, +1% of
manifest. Cell count is not the constraint; truth functions and O(n²) compute
are. Cap asymptotic at n = 1000, permutation at n = 500.

### OPEN-9 · `mcc_maM` degeneracy convention undecided
**Status:** OPEN

`maM` returns `NA` when any one-vs-rest binarization degenerates. Governing
quantity is **n · p_min**; failure rate *rises* with K, opposite to global MCC.

`na.rm = TRUE` is **not** the fix — it is asymptotically harmless (so does
nothing where the problem is) and where it does bite it drops precisely the rare
classes with systematically lower MCC_k, inducing upward selection bias. It also
invalidates the delta/Hawkins variance, derived for a fixed-K smooth functional.

- [ ] Local A/B at one high-degeneracy condition with known truth, comparing
      mean estimate against truth under: `na.rm`; MCC_k := 0 on degeneracy;
      Haldane–Anscombe +0.5; drop-whole-replicate
- [ ] **Whichever is adopted, change the truth function in lockstep** or this
      reproduces the `gk_gamma` / `eta_sq` / `V_bc` bug class

### OPEN-10 · Coverage is reported conditional on survival
**Status:** OPEN

Where structural failures occur (`mcc_maM` at 47% `A_estimate_na`), the reported
coverage is coverage *among survivors* — a different estimand from what the
column header implies. A cell can look calibrated because the replicates that
would have failed were dropped.

- [ ] Add an unconditional coverage column (failures counted as non-coverage)
      alongside the conditional figure

---

### OPEN-11 · Manifest enumerates alias strata as independent evidence
**Partial mechanism FIXED at 0.31.24 for the survival trio.**

`corr()` declares `method` as a NAMED FORMAL, so it never enters `...`. A
dispatch line that does not forward it explicitly therefore ignores whatever
the caller asked for, silently. `hoeffding_d` and `dcor` forwarded it; the
survival trio did not, and the section comment read "(NO method= parameter)".

**That is the mechanism behind the survival half of this item** — six nominal
strata collapsing to two for each of `harrell_c`, `uno_c`, `auc_delong`. With
`method=` forwarded and `delta`/`bootstrap` implemented (0.31.24), those
measures now have a real two-method axis.

`polychoric` remains: it is handed `.neg1_1_single_specs`
(`delta`/`Hawkins`/`bootstrap`), none of which it implements — its actual
vocabulary is `two-step`/`ML`, which no simulation has ever exercised. That is
a manifest fix, not a package one.

**`detect_alias_strata.R` must be re-run** — the survival collisions should now
be gone, taking 74 -> 55 distinct up by six more.

**COVERAGE GAP in the detector itself, and it gates the manifest change.** The
detector covers 14 measures: `mcc`, `cramers_v`, `kappa`, `gk_lambda`,
`gk_tau`, `gk_gamma`, `theil_u`, `spearman`, `tau_b`, `somers_d`,
`polychoric`, `harrell_c`, `uno_c`, `auc_delong`. Missing: `pearson`, `ccc`,
`dcor`, `hoeffding_d`, `blomqvist`, the three biserials, `eta`, `eta_sq`,
`partial_r`, `semi_partial_r`, `icc`, `polyserial`, `tetrachoric`, `yule_q`,
`yule_y`, `tau_c`, `cramers_V_bc`. Since the detector is the acceptance test
for the manifest fix, verifying against half coverage proves half of what is
needed. `dcor` matters particularly — OPEN-2(b) records `asymptotic` and
`permutation` as aliases of `bootstrap`, and the detector cannot currently see
them.

**DETECTOR EXTENDED 2026-08-04 to all 29 single-measure strata. The picture is
substantially worse than the half-coverage run showed.**

| | 14 measures | **29 measures** |
|---|---|---|
| nominal strata | 74 | **156** |
| distinct | 55 | **91** |
| redundant | 19 (26%) | **57 (37%)** |
| erroring | 0 | **8** |

**Twelve measures have a COMPLETELY INERT method axis.** They have no `method`
parameter at all, so every method stratum the manifest enumerates for them is
one computation: `pearson`, `ccc`, `blomqvist`, `partial_r`,
`semi_partial_r`, `point_biserial`, `biserial`, `rank_biserial`, `polyserial`,
`eta_sq`, `polychoric`, and `theil_u` (partially). Six nominal strata collapse
to two for each. This is the same defect the survival trio had until 0.31.24,
and the same root cause: `corr()` declares `method` as a named formal, so a
measure that does not forward it silently ignores it.

**`biserial` has BOTH axes inert** — all six strata byte-identical, method AND
transform. Six nominal strata, one computation.

**`dcor`: `permutation` == `asymptotic`**, confirming OPEN-2(b) empirically for
the first time. The detector could not see this before because `dcor` was not
covered.

**Eight strata ERROR outright** — `harrell_c`, `uno_c`, `auc_delong` and
`tau_c` crossed with `Hawkins`, which none of them implements. These cells
would crash. Before 0.31.24 the survival ones collapsed silently instead;
forwarding `method=` converted a silent alias into an honest error, which is
an improvement but means the manifest must stop enumerating them.

The survival collisions are gone, as predicted after 0.31.24.

- [x] ~~Extend `detect_alias_strata.R` to every single-measure stratum~~ — done,
      14 -> 29 measures
**WHY each axis is inert — four different causes, established 2026-08-04 by
calling every measure through `corr()` AND directly:**

**A. No `method` parameter at all — never implemented (10 measures).**
`pearson`, `ccc`, `blomqvist`, `partial_r`, `semi_partial_r`,
`point_biserial`, `biserial`, `rank_biserial`, `polyserial`, `eta_sq`. The
manifest enumerates delta/Hawkins/bootstrap for measures whose functions have
no such argument. `biserial` additionally ignores `transform`, so all six of
its strata are one computation.

**B. Dispatcher does not forward — FIXED at 0.31.25 (1 measure).**
`polychoric` has a REAL, WORKING two-method axis that `corr()` was discarding.
Called directly: `two-step` SE 0.0503812746, `ML` SE 0.0501372517. Through
`corr()`: both returned the two-step value. Its dispatch is a four-branch
block and none of the branches passed `method`. Now forwarded; the axis is
live (est 0.6116 vs 0.6167). **Note its vocabulary is `two-step`/`ML` — the
manifest hands it `delta`/`Hawkins`/`bootstrap`, which is a separate defect on
the manifest side.**

**C. Declared but not differentiated — and the three cases differ.**

*Read from the source, not inferred from behaviour:*

- **`yule_q` / `yule_y`: NO implementation at all.**
  `03_corrInfer_tetrachoric.R` contains exactly one method branch for each
  (`method == "delta"` at lines 508 and 637). There is no `Hawkins` branch and
  no `bootstrap` branch anywhere. Both are declared in `match.arg()` and have
  zero code behind them. `se` is computed unconditionally, so every method
  returns the same number. (Contrast `corr_tetrachoric` in the same file,
  which does have real `ML` and `bootstrap` branches at 333/338.)

- **`cramers_v`: `ncp` IS separately implemented and IS genuinely different.**
  Three real branches: `delta` (390), `ncp` (413), `bootstrap` (457). `ncp`
  inverts the noncentral chi-square for the interval and deliberately stores
  the delta SE (`se <- se_simple   # delta method SE stored regardless`).
  Stored intervals differ substantially — on a weak-association 3x3:
  delta [0.0146, 0.2342] vs ncp [0.0000, 0.1092].
  **It is the HARNESS that erases it, not the package** — see below.

- **`theil_u`: both `delta` and `bootstrap` are real** (`03_corrInfer_gk.R`
  lines 836 and 811), but bootstrap requires raw data and the harness passes
  `tab = cm` (`sim_functions.R:315`), so the documented fallback fires on
  every campaign cell. The collision is real for the manifest, not a fixture
  artefact.

**NEW DEFECT — the harness discards interval shape on `transform = "none"`.**
`.ci_with_transform()` calls `ci(fit, scale = "none")`, which **re-derives a
Wald interval from `.se` and discards the stored endpoints**. Measured on
`cramers_v`:

| method | stored CI | via `ci(scale="none")` |
|---|---|---|
| delta | [0.0146, 0.2342] | **[0.0000, 0.1525]** |
| ncp | [0.0000, 0.1092] | **[0.0000, 0.1525]** |

So every `transform = "none"` cell measures a truncated Wald interval rather
than what `corr()` returns — for **both** methods. **A method whose entire
contribution is the interval SHAPE cannot be distinguished by a harness that
rebuilds the interval from `.se`.** That is why `ncp` looked inert: the
package is fine, the measurement path is not.

Not universal: where `scale` matches `.z_transform` the stored endpoints are
returned, so the survival bootstrap percentile intervals survive
(`transform = "logit"`, verified preserved to 7 decimals). It is specifically
`"none"` that forces re-derivation.

- [ ] Decide whether `transform = "none"` should mean "raw-scale Wald" (current
      behaviour, defensible) or "the interval the measure actually produced".
      If the former, `ncp` needs a different axis or it can never be evaluated
- [ ] `yule_q`/`yule_y`: remove `Hawkins`/`bootstrap` from `match.arg()` or
      implement them. A declared method with no branch is the same class of
      defect as `mcc`'s `Tamura` stub

**C-superseded (kept): earlier summary of the three cases.**
`yule_q` and `yule_y` declare `auto/delta/Hawkins/bootstrap` and return an
identical SE for all of them even called directly — the argument is accepted
and ignored. `cramers_v`: `delta` = `ncp`. `theil_u`: `bootstrap` falls back
to `delta` for tab input, which at least says so in a warning.

**D. Not inert at all — earlier grouping corrected.**
`tau_c` works: `delta` SE 0.0514609703 vs `bootstrap` 0.0519136226, differing
by both call paths. Only its `Hawkins` stratum errors, correctly, because it
does not implement Hawkins.

*The discriminator was calling each measure through `corr()` and directly and
comparing. A collision seen only through `corr()` is a dispatcher fault (B); a
collision that survives a direct call is internal (A or C). Without that
split, B would have been "fixed" by deleting a real axis.*

- [ ] Re-run `detect_alias_strata.R` after 0.31.25 — polychoric's two
      collisions should be gone, and its manifest grid needs changing to
      `two-step`/`ML`
**DECISION 2026-08-04: implement, do not strip.** A second independent SE is
worth more than a tidier manifest — it is what caught the survival variance
defect, and no measure in group A has ever had one.

**`.bootstrap_generic()` added to `01_corrInfer_core.R`.** Supports
`type = "bootstrap"` (resample with replacement; yields a percentile interval)
and `type = "jackknife"` (delete-one; deterministic, O(n) refits, no
interval). Jackknife matters for measures whose estimator is itself O(n^2).

**Validated against the TRUE sampling SD**, averaged over 60 independent
samples at n = 300, rho = 0.6 (true SD 0.03714591):

| | mean SE | ratio to truth |
|---|---|---|
| analytic | 0.03726698 | 1.0033 |
| bootstrap | 0.03727772 | 1.0035 |
| jackknife | 0.03710163 | 0.9988 |

*A single-sample comparison had suggested the resampling SEs were ~10% low.
They are not: that sample had r = 0.517 against a true 0.599, and
`(1-r^2)/sqrt(n-1)` is LARGER when r is smaller, so the analytic SE tracked
that sample's own r while the resampling SEs tracked its actual variability.
Comparing SEs on one sample conflates estimator bias with sample-specific
behaviour — the same trap as a single-sample truth reference.*

**`pearson` wired as the worked template (0.31.25):** `method =
c("auto","Fisher_z","bootstrap","jackknife")`, `auto` resolved explicitly,
`.z_se` stored on the Fisher z scale so the delta identity holds, percentile
interval for bootstrap, dispatcher forwarding added. Verified: three distinct
SEs (0.04248813 / 0.03903110 / 0.03940257), identity **1.000000** on all
three.

**A recurring slip to watch for in the remaining measures.** Twice now the fit
assembly read the stats object (`.se = st$se`) rather than a local variable,
so a resampling fit reported the ANALYTIC SE beside a resampled `.z_se` —
`corr_auc` at 0.31.24 (ratio 0.973) and `corr_pearson` here (ratio 0.919).
Both were caught only by the delta identity. **Every measure wired from here
must have its `.se` read a local variable**, and the identity assertion is the
check.

**NOT EVERY MEASURE CAN TAKE EVERY RESAMPLING METHOD — check before offering.**
The delete-one jackknife is inconsistent for statistics that are not smooth
functions of the data. `blomqvist`'s beta is defined by the sample MEDIANS, so
deleting one point can shift a median across a data value and jump the
statistic. Measured at n = 250 against a true sampling SD of 0.05798952
(2000 samples):

| method | ratio to truth |
|---|---|
| analytic | 1.0020 |
| bootstrap | 1.0793 |
| **jackknife** | **1.4749** |

`jackknife` was therefore REMOVED from `blomqvist`'s vocabulary rather than
shipped 47% wrong — offering it would be the same defect class this exercise
exists to remove. `ccc` is smooth and all three are sound (0.9892 / 0.9809 /
0.9805).

**Rule for the remaining measures: validate each resampling method against the
true sampling SD before adding it to `match.arg()`.** Rank- and
quantile-based statistics are the ones to watch.

**ALL GROUP-A AND YULE MEASURES NOW WIRED (0.31.25-0.31.27). Detector re-run:**

| | before wiring | after |
|---|---|---|
| nominal strata | 156 | 156 |
| distinct | 91 | **97** |
| **redundant** | **57** | **5** |
| erroring | 8 | **54** |

**Silent aliases became loud errors.** The manifest asks for `delta`/`Hawkins`
on measures whose real vocabulary is now `Fisher_z`/`bootstrap`/`jackknife`,
`two-step`/`ML`, and so on, so those cells fail instead of quietly collapsing.
That is the honest state: 54 strata the manifest must stop enumerating,
visible rather than hidden.

**The five remaining collisions are all understood:**

| collision | cause |
|---|---|
| `cramers_v` `delta` = `ncp` | NOT a package defect — the harness re-derives the interval from `.se` on `transform="none"` and discards `ncp`'s noncentral-chi-square shape |
| `theil_u` `delta` = `bootstrap` (x2) | bootstrap needs raw data; the harness passes `tab = cm` and the documented fallback fires |
| `biserial` `delta/none` = `delta/atanh` | residual transform-axis question |
| `dcor` `permutation` = `asymptotic` | OPEN-2(b), documented stopgap aliases |

**Two further pre-existing defects found while wiring, neither previously
known:**

- **`biserial` had `.z_se` HARDCODED to `NA_real_`** while declaring
  `.z_transform = "atanh"`. That is why it was the sole measure with BOTH axes
  inert. Now computed; `SE-ID-BISERIAL` asserts the ANALYTIC fit, which had
  been failing the identity for as long as it existed with nothing watching.
- **`yule_q`/`yule_y` never resolved `"auto"`** — `.method` came back as the
  literal string. Fixed; they no longer add to OPEN-12's list.

**`yule_q` gained a REAL `Hawkins`**, delegated to `corr_gk_gamma` through the
exact Q == gamma equivalence on a 2x2. Until now `Hawkins` was accepted and
silently returned the DELTA SE. **`yule_y` did not**: the coefficient of
colligation is not a concordance ratio, so `Hawkins` was REMOVED from its
`match.arg()` rather than left hollow.

`eta_sq`'s analytic fit keeps `.z_se = NA` deliberately — its interval is
noncentral-F inverted and asymmetric, so no single transformed SE describes
it. Only its resampled fits are asserted for the identity.

Stage 0: **78 assertions, 73 pass, 5 xfail, 27 measures.**

**Superseded progress note:** `pearson` (0.31.25); `ccc`, `blomqvist`, `partial_r`,
`semi_partial_r`, `point_biserial`, `biserial`, `rank_biserial` (0.31.26).

**Jackknife validity, checked per measure against the true sampling SD:**

| measure | analytic | bootstrap | jackknife | jackknife offered |
|---|---|---|---|---|
| `pearson` | 1.0033 | 1.0035 | 0.9988 | yes |
| `ccc` | 0.9892 | 0.9809 | 0.9805 | yes |
| **`blomqvist`** | 1.0020 | 1.0793 | **1.4749** | **NO — median-based** |
| `partial_r` | 1.0325 | 1.0218 | 1.0231 | yes |
| `rank_biserial` | 0.9999 | 0.9888 | 1.0020 | yes |

`rank_biserial` was the one expected to fail — it is rank-based — and it does
not: it is a U-statistic and smooth enough. The genuine failure was
`blomqvist`, whose beta is a function of the sample MEDIANS. Checking each
rather than reasoning by category was the right call in both directions.

**`biserial` carried a second, pre-existing defect: `.z_se` was HARDCODED to
`NA_real_`** in its assembly while `.z_transform` declared `"atanh"`. That is
the OPEN-15 class, and it explains the one anomaly the alias detector found
and nothing had accounted for: `biserial` was the sole measure with BOTH axes
inert, all six strata byte-identical. With no `.z_se`, `ci(scale="atanh")` had
nothing to re-derive from, so the transform strata collapsed alongside the
method strata. Now computed; identity 1.000000 on all three methods.

`SE-ID-BISERIAL` asserts the ANALYTIC fit as well as the resampled ones —
the default fit failed this identity until 0.31.26 and nothing was watching.

Remaining to wire (2 group-A + 2 yule):

| measure | file |
|---|---|
| `polyserial` | `06_corrInfer_polyserial.R` |
| `eta_sq` | `05_corrInfer_eta.R` |
| `yule_q`, `yule_y` | `03_corrInfer_tetrachoric.R` |

**`yule_q` additionally has a REAL unimplemented `Hawkins`.** For a 2x2 table
Yule's Q **is** Goodman-Kruskal gamma — verified exactly (0.00e+00 to 1.1e-16
over five random tables) — and `corr_gk_gamma` already implements a Hawkins
U-statistic SE. So `Hawkins` for `yule_q` is meaningful and absent, not
merely undeclared. **`yule_y` is different**: the coefficient of colligation
is not a concordance ratio, Hawkins has no natural basis, and its declaration
should be REMOVED rather than implemented.

*That equivalence is also a free Tier 2 cross-measure identity for Stage 0:
`yule_q` on a 2x2 must equal `gk_gamma` on the same data.*
- [ ] Category C: `yule_q`/`yule_y` accept a method argument they ignore —
      either implement or remove from the signature
**VOCABULARY MODULE BUILT 2026-08-05 (`corrInferMC/manifest_vocabulary.R`).**
Rather than hardcode a corrected spec table -- which would drift again the
next time the package gains a method, exactly as the original six grids did
-- each measure's strata are **queried from the installed package**. There is
nothing to keep in sync.

Excluded by construction: `"auto"` (a resolver, not a method, and the broken
one for four measures under OPEN-12) and any stratum that throws on a
representative fixture. Known equivalences are dropped explicitly with their
evidence: `mcc` `delta_quad` (algebraically identical to `delta`, retained in
the PACKAGE as the Stage 0 cross-check but not a campaign stratum),
`dcor`/`hoeffding_d` `permutation`+`asymptotic` (0.31.12 stopgap aliases),
`spearman` `Fieller` (measured byte-identical to `BW`).

**Acceptance test `verify_vocabulary.R`:**

| | old hardcoded grids | derived vocabulary |
|---|---|---|
| strata emitted | 156 | **148** |
| redundant | 57 | **8** |
| erroring | 8 | **0** |

Every crashing stratum is gone and redundancy is down 86%. All 148 run.

**The 8 survivors, all diagnosed. Five are known package items:**

| collision | cause |
|---|---|
| `cramers_v` `delta`=`ncp` | harness discards `ncp`'s noncentral-chi-square interval on `transform="none"` |
| `theil_u` `delta`=`bootstrap` (x2) | bootstrap needs raw data; harness passes `tab = cm` |
| `gk_gamma` `delta`=`Hawkins` (x2) | `delta` computes the Hawkins U-statistic SE internally |

**Three need a DECISION, because fixing them changes numbers:**
`biserial` (x2) and `hoeffding_D` both build a **Wald** interval while
declaring `.z_transform = "atanh"`. Verified: `biserial` stored CI
[0.28987, 0.64020] is exactly `est +/- 1.96*se`, where the atanh interval
would be [0.27267, 0.62161]; `hoeffding_D` likewise. Both now have a correct
`.z_se` (hoeffding_D's was hardcoded NA until 0.31.29 -- the OPEN-15 class,
third instance), so the inconsistency is between the interval CONSTRUCTION
and the declared transform.

Two ways to resolve, and they are not equivalent:
  (a) build the interval on the atanh scale, matching the declaration and
      every other atanh measure. Changes published intervals.
  (b) declare `.z_transform = "none"`, matching the construction. Leaves the
      measures with no transform axis, so those strata drop from 6 to 3.

*(a) is consistent with how the survival mislabels were resolved, but those
were relabels with byte-identical intervals; this one is not. Recorded rather
than chosen.*

- [ ] Decide (a) or (b) for `biserial` / `hoeffding_D`
- [ ] Integrate `.specs_for()` into `generate_manifest.R`, replacing the six
      hardcoded grids
- [ ] `generate_manifest.R`: emit only the distinct, runnable strata
- [ ] Decide per measure whether an inert method axis should be FIXED
      (implement the methods) or REMOVED from the manifest. For 12 measures
      the manifest is currently claiming a method comparison that does not
      exist.


**Status:** OPEN · **Priority: high — affects certification accounting**
**Root cause identified 2026-07-31; fix not yet applied**

The certification framework treats each `(measure, method, transform)` stratum
as independent evidence. Some strata are the same computation recorded more
than once, so they would yield multiple "independent" certifications from a
single piece of evidence, and any method comparison among them is vacuous.

**The collapse is in the harness, not the package, and it is deliberate.** Both
mechanisms are documented in comments and both are statistically correct in
themselves: Zou's interval genuinely is not defined for [0,1] measures, and
Hawkins is not implemented for ordinal ones. The defect is that
`generate_manifest.R` enumerates the redirected methods as separate strata
anyway.

**Layer 1 — `.fit_method_guard()` (`sim_functions.R:839-848`).** Redirects
`Hawkins -> delta` and `Zou -> delta` for `tau_b`, `spearman`, `somers_d`,
`cramers_V_raw`, `cramers_V_bc`. Pure logic, verifiable from source without the
package. Affects both the single fit and the `compare()` call.

**Layer 2 — `.fit_measure()` (`sim_functions.R:850`) drops `method=` entirely**
for `pearson`, `ccc`, `rank_biserial`, `blomqvist_beta`. `.fit_measure_xy()`,
used by P.7, declares no `method` parameter at all. For these the **fit** is
provably method-independent; whether `compare()` then produces distinct output
is a separate empirical question that has NOT been measured here.

**Accounting, computed from source against the real guard** (see
`count_distinct_strata.R`; counted at `(session, measure, method, transform)`
granularity across P.5, P.6, P.7):

| | count |
|---|---|
| nominal strata | 97 |
| distinct after Layer 1 | 65 |
| redundant by Layer 1 alone | **32 (33.0%)** |
| additionally fit-identical under Layer 2 | 35 (compare() unverified) |

Per measure, in both P.5 and P.6: `tau_b`, `spearman`, `somers_d` each collapse
6 -> 2; `cramers_V_raw` collapses 7 -> 3. `mcc_miM_star` does not collapse.

*The handoff brief records "50 nominal strata -> 26 distinct, 24 redundant
(48%)". That figure does not reconstruct from source under any counting rule
tried (with/without transform, P.5 only vs P.5+P.6+P.7, with/without Layer 2).
The mechanism in the brief is confirmed exactly; the arithmetic is not. Treat 97
-> 65 as the source-verified number and the brief's as superseded.*

**Layer 2 is now SETTLED — those strata are NOT distinct.** `audit_all_methods.R`
part [C], run on LONI 2026-08-01, is decisive:

- `pearson`: `delta` and `Zou` return byte-identical estimate, SE and CI
  (0.2654 / 0.09362 / [0.08192, 0.4482]), with the mechanism printed —
  *"delta: .dphi missing; falling back to Zou."*
- `mcc_miM_star`: `delta` and `Hawkins` identical (0.1579 / 0.08513) —
  *"Hawkins paired: h1 projections missing; falling back to delta."*

So the dedupe key must collapse Layer 2 as well. The 35 strata previously
counted as distinct pending evidence are not.

**Layer 3 — aliasing INSIDE the measure functions**, invisible to both
`.fit_method_guard()` and `.fit_measure()`, found in `audit_all_methods.R` [A]:

| measure | aliased pair | evidence |
|---|---|---|
| `gk_gamma` | `delta` = `Hawkins` | identical SE 0.09383; *"no closed-form SE for gamma; using Hawkins U-statistic SE"* |
| `cramers_v` | `ncp` = `delta` | identical SE 0.0576 |
| `theil_u` | `bootstrap` = `delta` | identical SE 0.02647; *"bootstrap not available for tab input"* |
| `spearman` | `BW` = `Fieller` | identical SE 0.07543 |

Three independent aliasing layers, each with its own vocabulary, none aware of
the others. A dedupe that consults only the guard will still overcount.

**Two further defects found by the same audit, neither previously known:**

1. **`pearson` + `Hawkins` in `compare()` crashes** — `non-conformable
   arguments`. Not a fallback, an error. Any P.5/P.6 cell requesting it dies.
2. **`mcc_miM_star` + `Zou` returns `se = 0.008125` against `delta`'s
   `0.08513`** — a 10.5x narrower interval ([0.1403, 0.1746] vs
   [-0.0096, 0.3233]). Zou differing from delta is expected; differing by an
   order of magnitude in the narrow direction is not. One of the two is wrong
   and it should be settled before either is certified.

**Two mechanisms not previously recorded:**

1. **The guard never fires for P.7.** It matches on exact measure names, so
   `tau_b_vs_cramers_v` — a stratum whose components are an ordinal measure and
   a Cramer's V — passes `Hawkins` and `Zou` through unredirected, even though
   both are guarded for those measures individually. Combined with
   `.fit_measure_xy()` taking no `method` argument, P.7's three methods differ
   only in what `compare()` does with them, if anything.
2. **`.fit_measure()` guards a second time, independently.** Its local
   `meth_ord` / `meth_cv` re-derive a permitted method after
   `.fit_method_guard()` has already run, and `meth_cv` admits `"ncp"`, which
   `.fit_method_guard()` knows nothing about. Two guard layers with different
   vocabularies is how a redirect stays invisible.

**Single-measure strata measured empirically, 2026-08-01.**
`detect_alias_strata.R` runs every P.1–P.4 `(measure, method, transform)`
stratum on identical data through the harness's own `.ci_with_transform()`
and fingerprints the actual output. Two strata with bit-identical estimate,
SE and interval ARE one computation, whatever layer caused it — so this finds
aliases nobody has characterised, which a hardcoded table cannot.

**74 nominal strata -> 54 distinct. 20 redundant (27%).** Result at 0.31.14
in a sandbox install; must be re-confirmed on LONI at 0.31.15.

| measure | collision | layer |
|---|---|---|
| `cramers_v` | `delta/none` = `ncp/none` | L3, known from audit [A] |
| `cramers_v` | `bootstrap/none` = `bootstrap/logit` | transform inert for bootstrap |
| `theil_u` | `delta` = `bootstrap` at both transforms | L3, known ("bootstrap not available for tab input") |
| **`polychoric`** | `delta` = `Hawkins` = `bootstrap`, both transforms | **new** — method axis wholly inert |
| **`harrell_c`** | `delta` = `Hawkins` = `bootstrap`, both transforms | **new** |
| **`uno_c`** | `delta` = `Hawkins` = `bootstrap`, both transforms | **new** |
| **`auc_delong`** | `delta` = `Hawkins` = `bootstrap`, both transforms | **new** |

The four new ones are the same shape: the manifest assigns a method grid the
measure does not implement. `polychoric` declares only `two-step`/`ML`, yet is
given `.neg1_1_single_specs` (`delta`/`Hawkins`/`bootstrap`); the three
survival measures are given `.zero_1_single_specs`. In each case the method
is silently ignored and six nominal strata collapse to two.

**This directly affects the P.1.A cell list.** `harrell_c`, `uno_c` and
`auc_delong` are the three measures the Stage P.1 design proposes re-entering
after their absence from Phase P — and their method axis is inert. They should
enter with a single method stratum, not three, or the design overstates its
own evidence threefold.

Two known L3 aliases do NOT bite: `gk_gamma`'s `delta`=`Hawkins` and
`spearman`'s `BW`=`Fieller`, because the manifest never requests the second
member of either pair. Worth recording so they are not "fixed" twice.

*Note `gk_gamma`'s `delta` is nonetheless computing Hawkins internally
("no closed-form SE for gamma; using Hawkins U-statistic SE"). Not a
duplicate, but a mislabel: a stratum certified as `delta` is Hawkins.*

**Method equivalence classified empirically, 2026-08-03**
(`survey_method_equivalence.R`, corrInfer 0.31.18, LONI R 4.5.0).

The question "which methods are redundant" was previously answered only as
"these produce identical output". That conflates two causes needing opposite
responses, and they separate empirically: **identical code produces
BIT-IDENTICAL output** (difference exactly 0), while different arithmetic
converging on one quantity lands ~1e-16 apart. Each pair was run across four
conditions (benign n=400, small n=40, near-boundary |r|->1, sparse/weak-dep),
because two methods can agree on well-conditioned data and diverge exactly
where Stage P.2/P.3 look.

| class | pairs | meaning | manifest |
|---|---|---|---|
| DISTINCT | 27 | differ throughout | real axis — simulate |
| CONDITIONAL | 3 | agree on some conditions only | **real axis — simulate** |
| REROUTE | 4 | bit-identical everywhere; one code path | drop one |
| EQUIVALENT | 1 | ~1e-16 apart; distinct arithmetic | drop one, assert at Stage 0 |

**30 of 35 pairs carry real information.** The method axis cannot be dropped
wholesale. The five droppable pairs are:

| measure | pair | class |
|---|---|---|
| `spearman` | `BW` = `Fieller` | REROUTE |
| `gk_gamma` | `delta` = `Hawkins` | REROUTE |
| `cramers_v` | `delta` = `ncp` | REROUTE |
| `theil_u` | `delta` = `bootstrap` | REROUTE |
| `mcc` | `delta` = `delta_quad` | EQUIVALENT |

**Confirmed not to be Monte Carlo noise.** All three CONDITIONAL pairs involve
bootstrap, so the obvious worry was resampling error. Re-run at `n_boot = 400`
reproduces the `n_boot = 100` classification exactly — same classes, same
pairs. Timing corroborates separately: all four REROUTE pairs run at 0.83-1.05x
each other, consistent with one code path.

**Five relabellings, three previously unknown** (asked one method, `.method`
reports another):

```
spearman    asked Fieller    -> reports BW
gk_gamma    asked delta      -> reports Hawkins                (known)
gk_lambda   asked delta      -> reports delta_boot_fallback    NEW
theil_u     asked bootstrap  -> reports delta                  (known)
polychoric  asked ML         -> reports full-ML                (cosmetic)
```

`gk_lambda`'s is self-documenting and explains its CONDITIONAL status: `delta`
falls back to bootstrap under some conditions, so it agrees with `bootstrap`
on exactly those. The `.method` field had been recording this all along and
nothing had read it.

**Definitional note.** A method is a real axis if it *can* change the answer,
not if it always does. Surveying only benign data would have classified the
three CONDITIONAL pairs as equivalent and dropped an axis that is real
precisely in the corner the campaign cares about.

**Scope note (2026-08-01).** With `compare()` moved to its own **Stage P.1.B**
gated on P.1.A, this item is no longer a blocker on everything. All three
aliasing layers bite almost entirely in the `compare()` strata —
`.fit_method_guard()` exists precisely to police those method-by-measure
combinations — so single-measure enumeration for P.1.A can be fixed and
verified independently, and the full three-layer dedupe becomes a P.1.B
precondition. See `docs/STAGE_P1_DESIGN.md` §1.1 and §2.

**The fix:**

- [ ] `generate_manifest.R` should call `.fit_method_guard()` when building the
      grid and emit only distinct `(measure, effective_method, transform)`
      combinations. Real change to the generator; needs its own verification.
- [ ] Verify the emitted stratum count equals the distinct-computation count
      (`count_distinct_strata.R` is the check).
- [ ] Settle Layer 2 empirically before deciding whether those strata are
      distinct: run `audit_all_methods.R` part **[B]** (guard decision map) and
      **[C]** (same data, different method, compare outputs) against the
      installed package. **[C] is the only part that can answer it** — Layer 2
      cannot be resolved by reading source.
- [ ] Decide the P.7 question: either extend the guard to composite measure
      names or record the cross-measure strata as method-independent.
- [ ] Reconcile the two guard layers into one.

**Instruments.** `audit_all_methods.R` (Chris's own, predates this
investigation) is the right tool and stays at top level; its part [B] prints the
guard's decision for every P.5/P.6/P.7 measure crossed with every compare
method. `audit_method_aliases.R` — written in a prior session — should be
**discarded**: it probes `corr()` rather than `.fit_measure()`, and its negative
control gave contradictory answers between runs, so the clean-looking "23 of 31
measures affected" result it produced was never reportable and should not be
cited.

*Cheap and mechanical, and it must run before any certification claim. Note the
consequence for two currently-open failures: for `blomqvist_beta` and `ccc`,
"delta fails but Zou passes" is impossible by construction, so no such
comparison in the existing results means anything.*

---

### OPEN-12 · `method = "auto"` had no fit-level resolver
**Status:** CLOSED at 0.31.31 · all 28 measures verified

Eleven measures were affected, not the four the register named:

- **Nine declared `"auto"` and never resolved it** — `.method` came back as the
  literal string and `.se` as `NA`: `spearman`, `tau_b`, `somers_d`,
  `gk_gamma` (fixed 0.31.30), `cramers_v`, `kappa`, `gk_lambda`, `gk_tau`,
  `theil_u` (fixed 0.31.31).
- **Two did not declare `"auto"` at all**, so `corr()`'s default ERRORED:
  `tau_c` and `tetrachoric` (fixed 0.31.31).

Resolutions: `spearman` -> `BW` (Bonett-Wright corrects rank dependence),
`gk_gamma` -> `Hawkins` (gamma has no closed form; delta was already being
overridden internally), `tetrachoric` -> `ML`, the rest -> `delta`.

**Why it took three passes.** The register held four `SE-AUTO-*` entries, so
0.31.30 fixed four and the register emptied — which read as done. An assertion
covering four of eleven instances is how the other seven survive a fix.
`DEFAULT-PATH-ALL-MEASURES` now sweeps every measure rather than naming them.

**Phase P could not have found this.** `.fit_method_guard()` forced these
measures to explicit methods, so the harness never called them by their
documented default.

---

### OPEN-13 · Delta-method identity violated on every logit-transform measure
**Status:** RESOLVED at 0.31.23 for all three survival measures.
`dcor` remains, under OPEN-2 — a different mechanism, not a clean factor.

**Labelling defect closed 0.31.23.** All three measures transformed on
`atanh(2*theta-1)` while declaring `.z_transform = "logit"`, giving a ratio of
exactly 0.5. Since `atanh(2t-1) == 0.5*logit(t)` and `plogis(2x) ==
(tanh(x)+1)/2`, the two scales give identical intervals, so the fix was to say
"logit" and mean it: `z_se` doubled, interval built with `qlogis`/`plogis`.
Identity now **1.000000** on all three; endpoints unchanged to **5.6e-17**;
p-values unchanged.

**`auc_delong` had the same defect and no assertion covering it** — OPEN-13
had recorded it as "uncheckable", so the fix for the other two would have
shipped while the third stayed broken. `SE-ID-AUC-DELONG` added. An assertion
covering two of three instances of a defect is how the third survives a fix.

`SE-ID-HARRELL-C` and `SE-ID-UNO-C` **deleted** from the register rather than
left as permanently-satisfied suppressions. Register: 7 entries -> 5.

- [ ] `auc_delong` returns `NA` on fully-uncensored input rather than an
      informative error (no controls exist when every subject has an event)
- [ ] `.paired_harrell()` / `.paired_uno()` still use the one-sided
      `h1_A`/`h1_B` projections and are covered by no assertion

**n-SCALING VALIDATION — the prediction held and the falsifier did not fire.**
Round 12, 2000 reps/cell, corrected censoring DGP, references of 100,000
observations:

| n | harrell 0% | harrell 25% | uno 25% |
|---|---|---|---|
| 120 | 0.9923 | 0.9685 | 0.9718 |
| 250 | 1.0003 | 0.9951 | 1.0061 |
| 500 | 1.0114 | 1.0211 | 1.0287 |
| 1000 | 1.0179 | 0.9940 | 0.9853 |

`.se` / empirical SD rises from ~0.97 at n = 120 to ~1.00 by n = 250 and
**stays there — no plateau below 1**. Coverage tracks it: ~0.94 at n = 120,
~0.95 at n >= 250. The stated falsifier was "if the ratio plateaus below 1.00
a residual defect remains"; it did not.

**Conclusion: the n = 120 shortfall was finite-sample influence-function bias,
not a defect.** An influence-function SE is first-order and known to run small
at small n; the prototype for this fix measured exactly that (0.917 at n = 80
rising to 0.970 at n = 150). Both survival measures are sound from n ~ 250.

**Applying the TOST rule to round 12 (R = 2000, margins [0.940, 0.980]):
5 CERTIFY, 7 INCONCLUSIVE, ZERO FAIL-UNDER.** Every inconclusive cell had a
sample coverage below ~0.948, where a 2000-replicate Wilson interval straddles
the lower margin. That is a replicate-count limit, not a failure.

**Consequence for the campaign: P.1.A is unblocked on this item.** At its n
levels (1000, 5000) the SEs are correct and coverage is nominal, so cells
certify at ~2,500 replicates rather than the ~55,000 the n = 120 numbers
implied. The budget crisis that round 11 appeared to create was an artefact of
measuring at an n far below the campaign's own.

**Reference-sizing rule validated across all twelve cells:**

| n | predicted sqrt(n/100000) | observed |
|---|---|---|
| 120 | 0.035 | 0.036, 0.029, 0.029 |
| 250 | 0.050 | 0.053, 0.044, 0.044 |
| 500 | 0.071 | 0.076, 0.064, 0.064 |
| 1000 | 0.100 | **0.109**, 0.089, 0.087 |

The n = 1000 harrell cell tripped the gate at 0.109 because 40 x 2500 =
100,000 is *exactly* 100n, leaving no headroom. **Rule revised to
`k*n_ref >= 150n`**, which puts the ratio at sqrt(1/150) = 0.082.

---


**Status:** OPEN · **Priority: high — SEs are wrong by an exact constant factor**
**Found 2026-07-31 (OPEN-4)**

The delta method fixes the relation between `.se` and `.z_se` exactly:
`.z_se == .se * |dg/dtheta|` at `theta = .estimate`. It is an identity, not an
approximation, and needs no external reference.

**All 14 atanh-transform measures satisfy it at ratio exactly 1.0000.** No
logit-transform measure does:

| measure | transform | ratio | note |
|---|---|---|---|
| `harrell_c` | logit | **0.2500** | exact factor of 4 |
| `uno_c` | logit | **0.2500** | exact factor of 4 |
| `dcor` | logit | 0.4070 | not a clean factor; see OPEN-2 |
| `eta`, `eta_sq`, `auc_delong` | logit | — | `.z_se` not materialised, cannot be checked |

Observed `.z_se == .se / (4 * p * (1-p))` where the identity requires
`.se / (p * (1-p))`. Exact and deterministic, not numerical — which points at
a shared logit derivative in one code path rather than three separate bugs.
Every atanh measure passing makes an error in the checker itself implausible.

**SEVERITY UPGRADE 2026-08-03: `harrell_c` under-covers at 76.8% against a
nominal 95%.** Measured directly — n = 100, 250 replicates, uncensored, truth
taken from an n = 5000 reference sample (true C = 0.284906). Mean CI width
0.074023 against 0.113405 implied by the empirical SD of C-hat: the interval
needs to be **1.53x wider**. This is a coverage defect, not a labelling one.

*Recorded because the diagnosis moved three times.* First reading: a factor-4
arithmetic bug in a logit derivative. Second: "no, correct arithmetic
mislabelled as logit" — **that was wrong and is retracted**. Third and current,
below. The lesson is that an exact-looking constant (0.2500) invites a
one-line explanation, and this one had two independent causes that happened to
compose.

**Root cause: TWO errors, partly offsetting.**

1. **Wrong transform family, factor 2.** `corr_harrell()` applies atanh to
   `2C-1`. But `atanh(2C-1) == 0.5 * logit(C)` **exactly** (verified at
   C = 0.2, 0.35, 0.5, 0.562682, 0.83; difference 0.00e+00). So the scale is
   logit-up-to-a-half, and `d/dC[0.5*logit(C)] = 1/(2C(1-C))`.
2. **Dropped chain rule, factor 2.** The code computes
   `z_se <- se / (1 - (2*C-1)^2)` = `se/(4C(1-C))`, applying the atanh
   derivative to `u = 2C-1` without the factor `du/dC = 2`. The correct value
   is `se/(2C(1-C))`.

Together: stored `.z_se` is 1/4 of the logit-implied value — matching the
observed 0.2500 exactly, since `1-(2C-1)^2 == 4C(1-C)` identically.

**And `.se` is separately too large.** Verified on the C scale, not the D
scale: harrell's `.se` against `somers_d`'s on identical uncensored data gives
0.576 / 0.549 / 0.532 at n = 150 / 400 / 1000, converging on 0.5 as required
by `2C-1 == D`. But it exceeds the empirical SD of C-hat by ~1.35x. So the
under-coverage is `.z_se` too small by 2 against `.se` too large by ~1.35,
netting 1.53.

**PARTIALLY FIXED at 0.31.20. The two defects were partially CANCELLING,
which is why no single factor ever reconciled the evidence.**

| state | coverage (n=100, 250 reps, uncensored) | mean CI width | `.se`/empSD |
|---|---|---|---|
| before any fix | **0.768** | 0.0735 | 1.31 |
| chain-rule fix only (0.31.20) | **0.996** | 0.1475 | 1.31 |
| both fixed (predicted) | ~0.95 | ~0.113 | ~1.0 |

**Defect B — FIXED.** `z_se` omitted the chain-rule factor `du/dC = 2`.
Derivable, not guessed: `atanh(2C-1) == 0.5*logit(C)` exactly, so
`d/dC = 1/(2C(1-C))`, and since `1-(2C-1)^2 == 4C(1-C)` identically the old
expression was half the correct value — and exactly 1/4 of what the declared
`.z_transform = "logit"` implies, which is the 0.2500 Stage 0 has been
reporting all along.

**Defect A — NOT FIXED, deliberately.** `.harrell_stats()` uses DeLong's
two-sample variance `S10/n1 + S01/n0`, correct for a two-sample AUC with
disjoint cases and controls. Harrell's C is a ONE-sample U-statistic: every
subject plays both roles, so the projections overlap and adding their
variances double-counts. Inflated 1.31-1.35x against the empirical SD.

**An attempted fix overcorrected and was reverted.** Rebuilding the projection
from the existing `h1_A`/`h1_B` components (combine roles, then `var(h1)/n`)
landed at **0.649x** the truth — overshooting downward by as much as the
original overshot upward. The correct one-sample variance for a *ratio* of
U-statistics under censoring needs deriving, not reconstructing by analogy
from whichever components happen to be lying around. **Do not patch this by
pattern-matching.**

**Why shipping B alone is nonetheless correct.** It converts 77%
under-coverage into 99.6% over-coverage. Under the certification design's
asymmetric margins (delta_under = 0.01, delta_over = 0.03) those are not
equivalent failures: an interval that is too wide is conservative, one that is
too narrow lies about its level. The measure is now honest-but-inefficient
rather than anticonservative.

- [x] ~~Fix the chain-rule factor in `corr_harrell()`~~ — done at 0.31.20
**`uno_c` measured and PARTIALLY FIXED at 0.31.21.** Same omitted chain-rule
factor, but *without* harrell_c's second offsetting defect — its IPCW sandwich
SE is essentially correct (`.se`/empirical SD = 0.9565; bootstrap independently
gave 0.977). So the narrow interval was uncompensated and coverage was worse.

Measured at n = 120, 250 reps, 25% censoring, **tau fixed at 1.0** — necessary
because `corr_uno()` defaults tau to the sample 75th percentile, which makes
the estimand itself move between replicates.

| measure | state | coverage | Wilson 95% | verdict |
|---|---|---|---|---|
| `harrell_c` | before | 0.768 | [0.712, 0.816] | excludes 0.95 |
| `harrell_c` | after B (sandbox) | 0.996 | [0.978, 0.999] | over-covers |
| `harrell_c` | after B (LONI) | **1.000** | [0.985, 1.000] | over-covers; `.se`/empSD 1.45 |
| `uno_c` | before | 0.648 | [0.587, 0.705] | excludes 0.95 |
| `uno_c` | after B (sandbox) | 0.920 | [0.880, 0.9476] | excludes 0.95 |
| `uno_c` | after B (LONI) | 0.960 | [0.928, 0.978] | consistent |
| `uno_c` | after B (**pooled, 500**) | **0.940** | [0.916, 0.958] | **consistent with nominal** |

Wilson intervals per Brown/Cai/DasGupta, not Wald.

**MEASUREMENT INVALIDATED 2026-08-04 — the reference truth was too imprecise.**
Read this before any coverage number below.

All coverage figures for the survival measures were computed against a truth
taken from a **single** large sample (n = 4000–6000). That reference carries
its own sampling error:

| | value |
|---|---|
| SD of a single n = 2500 reference (uno_c, 25% cens) | **0.006644** |
| SE of a 20-sample reference mean | 0.001486 |
| "estimator bias" attributed from a single reference | −0.0107 |
| ratio of that effect to one reference SD | **1.61** |

A single-sample reference cannot resolve an effect 1.6 of its own SDs. The
tell was that moving the reference from n = 4000 to n = 6000 shifted the
"truth" by 0.0096 — the same magnitude as the bias being claimed.

**Consequently retracted:**
- "harrell_c is biased −0.31 SE at 30% censoring, explaining its shortfall"
- "uno_c carries a uniform −0.33 SE bias across censoring levels"
- the certify/fail verdicts in rounds 9 and 10 — a 0.2 SE reference offset is
  worth roughly a point of coverage, which is material against
  delta_under = 0.01

**NOT affected — the Defect A validation stands.** `.se` / empirical SD
compares an analytic SE against the observed spread of the estimator and never
touches the truth. Those ratios (1.31 -> 1.00 for harrell_c; the influence
function at 0.917/0.970/0.957/0.973 against empirical SD and 0.981/0.990/
0.978/0.988 against a jackknife) are truth-free and remain valid. The variance
fix is real; only the coverage verdicts are unreliable.

**Requirement going forward, and it belongs in the campaign design:** a truth
used for coverage must be established with a **stated precision**, and that
precision must be small relative to delta_under. Estimate it as a mean over
many independent large samples and report its SE, or derive it analytically.
A single large sample is not a truth, it is one more draw.

**Instrument built: `certify_coverage.R`.** Establishes truth as a mean over k
independent large samples, reports its SE, and gates on
`sigma_ref <= 0.10 * sigma_est` — a criterion derived, not chosen. A reference
offset shifts the interval symmetrically so coverage loss is SECOND order in
`t = delta/sigma_est`: `coverage(t) ~ 0.95 - 0.1145 t^2`. Hence expected loss
`~0.1145 f^2` for a reference SE that is a fraction f of the estimator SE:
f = 0.10 costs 0.0011 (tolerable), f = 0.20 costs 0.0046 — **which is what
rounds 9/10 actually had**, and nearly half the delta_under margin.

Adds a third verdict, REFERENCE-IMPRECISE, alongside pass and fail. Without it
an underpowered reference silently yields a confident-looking verdict.

**First run, with proper references (25 samples of n = 2000, all cells passing
the precision gate at f = 0.039-0.056, implied loss <= 0.0004):**

| cell | coverage | Wilson | `.se`/empSD | verdict |
|---|---|---|---|---|
| harrell_c 0% | 0.9320 | [0.9065, 0.9509] | 0.9604 | INCONCLUSIVE |
| harrell_c 30% | 0.9380 | [0.9133, 0.9560] | 0.9619 | INCONCLUSIVE |
| uno_c 10% | 0.9460 | [0.9226, 0.9626] | 0.9986 | INCONCLUSIVE |
| uno_c 25% | 0.9320 | [0.9065, 0.9509] | 0.9894 | INCONCLUSIVE |
| uno_c 45% | 0.9460 | [0.9226, 0.9626] | 0.9709 | INCONCLUSIVE |

All INCONCLUSIVE at 500 replicates — the binding constraint has moved from the
reference to the replicate count. **Certification needs >= 2,200 reps per
cell** (derived; see `STAGE_P1_DESIGN.md` §7.2). The script now runs that power
check up front and says so before spending an hour computing.

`.se`/empSD at 0.96-1.00 across all five cells re-confirms the Defect A fix
against proper references, and that comparison never touches the truth.

**Round 11 (2500 reps, 30-sample references, all gates passed): 1 of 5 cells
certified.**

| cell | coverage | Wilson | `.se`/empSD | verdict |
|---|---|---|---|---|
| harrell_c 0% | 0.9420 | [0.9321, 0.9505] | 0.9923 | INCONCLUSIVE |
| harrell_c 30% | 0.9424 | [0.9326, 0.9509] | 0.9662 | INCONCLUSIVE |
| **uno_c 10%** | **0.9512** | [0.9420, 0.9590] | 0.9841 | **CERTIFY** |
| uno_c 25% | 0.9428 | [0.9330, 0.9512] | 0.9699 | INCONCLUSIVE |
| uno_c 45% | 0.9384 | [0.9283, 0.9472] | 0.9664 | INCONCLUSIVE |

Four cells sit at ~0.942 — inside the delta_under = 0.01 margin in point terms
but not resolvable as CERTIFY, because certifying at a true 0.942 needs
**~55,000 replicates per cell**. Recorded in `STAGE_P1_DESIGN.md` §7.2, which
now specifies adaptive rather than fixed B.

**DGP DEFECT FOUND 2026-08-04 — every censoring-indexed survival result before
this date is suspect.** The generator was

```r
tt <- rexp(n);  st <- rbinom(n, 1, 1 - cens)      # WRONG
```

which flags subjects censored at random **without shortening the observed
time**. Real right-censoring observes `T_obs = min(T_event, T_censor)`.
Measured: under the old generator mean observed time stayed **0.997 at every
censoring level** and censored subjects' times matched everyone else's; under
`min(T, C)` with `C ~ Exp(p/(1-p))` it falls to **0.748** at 25% and **0.548**
at 45%, hitting the target fraction exactly.

Uno's IPCW weights are built on a Kaplan-Meier estimate of the *censoring*
distribution, so they were being exercised against a process that violates
their assumption. This is the DGP-integrity failure mode this project has hit
before. Corrected in `n_scaling_survival.R`; the fix must propagate to
`certify_coverage.R` and to the campaign generators.

**n-scaling test: inconclusive, and the instrument said so.** Every n = 500
cell tripped the reference gate. That produced a derivable rule now in the
design: `sigma_ref/sigma_est = sqrt(n / (k*n_ref))`, so **total reference
observations must be >= 100 * cell n**. With 22,500 the predicted ratios
sqrt(n/22500) = 0.073/0.105/0.149 at n = 120/250/500 tracked the observed
0.056/0.086/0.129. A reference adequate at n = 120 is not adequate at n = 500.

- [ ] Re-run the n-scaling test with references sized 100*n per cell
**Propagated 2026-08-04. The corrected DGP changes the truth materially,
confirming the broken one measured something else:**

| cell | truth, broken DGP | truth, corrected DGP |
|---|---|---|
| `harrell_c` 30% | 0.278817 | **0.248453** |
| `uno_c` 10% | 0.262558 | **0.256508** |
| `uno_c` 25% | 0.268544 | **0.256116** |

Harrell's C falling from 0.279 to 0.248 at 30% censoring is the documented
downward bias appearing for the first time — the old generator destroyed no
usable pairs, so it never induced the bias the measure is known to have. The
uncensored cell is unchanged, as it must be.

**Round 11's verdicts are therefore void for every censored cell.** The single
CERTIFY (uno_c at 10%) was measured against a truth of 0.2626 where the
corrected value is 0.2565 — a shift of 0.0061, roughly 0.2 estimator SEs,
which is on its own worth ~0.005 of coverage.

`certify_coverage.R` now also checks the reference-sizing rule
(`k*n_ref >= 100n`) up front, so an undersized reference is reported before
the compute is spent rather than as a row of REFERENCE-IMPRECISE afterwards.

- [x] ~~Propagate the corrected censoring DGP to `certify_coverage.R`~~ — done
- [ ] Re-run `certify_coverage.R` at >= 2,500 reps with references >= 100*n;
      round 11's numbers do not carry over
- [ ] Re-run `certify_coverage.R` at >= 2,500 reps to get real verdicts
- [ ] Re-measure both survival measures against a multi-sample reference with
      reported SE before any certify/fail claim
- [ ] Add the truth-precision requirement to `STAGE_P1_DESIGN.md` §2

**Superseded — read the retraction above first:**

**DEFECT A FIXED 2026-08-04 (0.31.22). `harrell_c` now certifies; `uno_c` does
not, and the reason was predicted before the run.**

C is a ratio of two U-statistics of degree 2 — concordant usable pairs over
usable pairs — so the delta method gives the per-subject influence

```
    psi_i = (abar_i - C * bbar_i) / B ,      SE = sqrt(sum(psi_i^2))
```

with `abar_i` / `bbar_i` counting pairs containing subject i **in either
role**. Both measures previously accumulated only the earlier/event-member
role.

*Derived and then validated against two independent references before
adoption*, at n = 80/150 and 0%/30% censoring:

| check | ratios |
|---|---|
| influence fn vs empirical SD of C-hat | 0.917, 0.970, 0.957, 0.973 (converging to 1 with n) |
| influence fn vs delete-one jackknife | 0.981, 0.990, 0.978, 0.988 |
| old package SE vs empirical SD | 1.274, 1.338, 1.223, 1.231 (not converging) |

The jackknife uses no U-statistic algebra, so agreeing with it checks the
derivation rather than re-checking one assumption twice. That is the step
missing when the 0.31.20 attempt overcorrected to 0.649x.

**Coverage after both defects fixed:**

| measure | pooled | Wilson 95% | shortfall vs delta_under = 0.01 | |
|---|---|---|---|---|
| `harrell_c` | **0.9450** (1200 reps) | [0.9306, 0.9565] | 0.0050 — within | **certifies** |
| `uno_c` | 0.9387 (2400 reps) | [0.9284, 0.9477] | 0.0112 — exceeds | fails |

`harrell_c`: 0.768 -> 1.000 (B only) -> **0.9450**, with `.se`/empSD moving
1.31 -> 1.00. Both cells consistent with nominal individually (0.9517 at 0%,
0.9383 at 30%).

`uno_c`: 0.9357 -> 0.9387. Improved, still short.

**The `uno_c` residual was predicted in advance, in the code comment written
before the run:** the IPCW weights `w_i = 1/G(t_i)^2` depend on a KM estimate
of the censoring distribution computed from the same data, and a fully correct
influence function carries an additional term for that estimation. It is not
included. That term is the obvious next candidate, and unlike everything else
in this item it is a known, citable feature of IPCW estimators rather than a
coding slip.

- [ ] `uno_c`: add the censoring-estimation term to the influence function
- [ ] `.paired_harrell()` and `.paired_uno()` still consume the ORIGINAL
      one-sided `h1_A`/`h1_B` projections, which the SE no longer uses. They
      plausibly carry the identical defect. Not changed — needs its own paired
      coverage simulation, and guessing is what produced the 0.649x
      overcorrection

**Superseded (kept for the record):**

**RESOLVED 2026-08-04 at 3000 replicates: `uno_c` DOES under-cover, by ~1.4
points.** Both the original claim and its retraction were drawn from
underpowered runs. The full progression, all estimating one quantity:

| replicates | coverage | Wilson 95% | half-width | verdict |
|---|---|---|---|---|
| 250 (sandbox) | 0.9200 | [0.8797, 0.9476] | 0.034 | excludes |
| 250 (LONI) | 0.9600 | [0.9279, 0.9781] | 0.025 | consistent |
| 500 pooled | 0.9400 | [0.9156, 0.9577] | 0.021 | consistent |
| **3000 (3 censoring levels)** | **0.9357** | **[0.9263, 0.9439]** | **0.009** | **EXCLUDES** |

By censoring level, n = 120, 1000 reps each, tau = 1.0:

| censoring | coverage | Wilson 95% | `.se`/empSD | verdict |
|---|---|---|---|---|
| 10% | 0.9320 | [0.9147, 0.9460] | 0.9643 | under-covers |
| 25% | 0.9330 | [0.9158, 0.9469] | 0.9822 | under-covers |
| 45% | 0.9420 | [0.9258, 0.9549] | 0.9794 | consistent |

All three point estimates lie below 0.95, and the shortfall does not worsen
with censoring — if anything the opposite — which argues against the IPCW
weights being the cause.

**The epistemic lesson, recorded because it cost three rounds.** "Consistent
with nominal" at 500 replicates was a *power* failure, not evidence of no
effect. The half-width was 0.021 against an effect of 0.014; the test could
not have detected it. The retraction was right that the evidence was weak and
wrong to imply the question was settled. Absence of evidence at low power is
not evidence of absence, and a Wilson interval that contains 0.95 says so only
as loudly as its width allows.

**Certification consequence.** The design's asymmetric TOST uses
delta_under = 0.01. A coverage of 0.9357 is a 1.43-point shortfall and would
**fail** certification. This is not a rounding concern.

**Mechanism — hypothesis, not yet confirmed.** `.se` runs 2-4% small, which
accounts for most of the gap (a 3% narrow interval implies 0.9427 coverage
against 0.9357 observed; the remainder is plausibly skewness of C_uno). In
`.uno_stats()` the influence scores are filled inside
`for (ii in seq_along(ev_idx))`, so subject i accumulates influence only from
its role as the *earlier, event* member of a pair; its contribution as the
later member of other pairs never enters `psi_vec`. A one-sided influence
function underestimates variance. **Structurally the same defect as
`harrell_c`'s two-sample variance — one of two roles missing.**

*Explicitly NOT patched.* The previous attempt to repair `harrell_c`'s
variance by reconstructing the projection from available components
overcorrected to 0.649x truth. `.uno_stats()` cites Uno (2011) eq. 3.3; the
fix should be derived from that, not inferred from the code's shape.

**Superseded note (kept):** The claim here
that it still excludes nominal came from a single 250-replicate run. A second
independent run on LONI gave 240/250 = 0.9600, Wilson [0.9279, 0.9781].
Pooled: **470/500 = 0.9400, Wilson [0.9156, 0.9577] — consistent with
nominal**; two-proportion test between runs p = 0.09. The 0.920 and 0.960 runs
are two draws from one quantity.

Worth recording how this went wrong: the retracted text itself said 250
replicates was too few to characterise a 4-point shortfall, and then asserted
one. A stated caveat is not a substitute for honouring it.

- [x] ~~Check `corr_uno()` for the same chain-rule pattern~~ — present, fixed
      at 0.31.21
- [ ] `uno_c` residual under-coverage: more replicates, several censoring
      levels and tau values, before deciding whether the sandwich SE needs
      work or the transform does
- [ ] Derive (do not reconstruct) the one-sample U-statistic variance for a
      ratio estimator under censoring; validate across censoring levels, not
      just at 0%
- [ ] Determine why `.se` exceeds the empirical SD by ~1.35x — separate defect
- [ ] Re-run the coverage check; it must reach ~0.95 before either is closed
- [ ] Caveat on the evidence above: one DGP, uncensored, n = 100, 250 reps.
      The direction and magnitude are unambiguous but the exact factor is not
      a certified number

**Superseded reading (kept for the record):** `corr_harrell()` (`07_corrInfer_survival.R:316`) computes

```r
z_se <- se / (1 - (2*C-1)^2)        # atanh derivative on the 2C-1 scale
...
.z_transform = "logit"              # but declares logit
```

and builds its interval consistently with the code it wrote, not the label:
`atanh(2C-1) +/- z*z_se`, mapped back by `(tanh(.)+1)/2`.

The identity checker reads `"logit"` and applies `se/(C(1-C))`. But

```
    1 - (2C-1)^2  ==  1 - (4C^2 - 4C + 1)  ==  4C(1-C)          exactly
```

so the stored value is `se/(4C(1-C))` against an implied `se/(C(1-C))`, giving
a ratio of **exactly 1/4 = 0.2500** — the observed value, at every C.
Verified numerically at C = 0.35, 0.4931, 0.562682, 0.71: difference 0.00e+00.

**Consequence: the SE arithmetic is very likely correct and only the
`.z_transform` label is wrong.** The measure uses a Fisher z transform on the
rank-biserial scale `2C-1`, which is a legitimate and arguably better choice
for a concordance index than logit — it is simply not what the field says. The
fix is to label the transform honestly (and teach `.se_to_z_se()` /
`.ci_with_transform()` that scale), NOT to change the variance computation.

*This is why the item was held open rather than "fixed" on the strength of the
0.2500 pattern. A factor of 4 in a delta derivative looks like an arithmetic
bug and would have been patched as one, silently changing intervals that were
already correct.*

**Corroborated independently for `harrell_c`.** An independent U-statistic
implementation reproduces `.estimate` to full precision at n = 60/120/300/600,
so the estimator is sound. But `.se` divided by the SE implied by `ci()`'s
width is **2.0045, 2.0008, 2.0001** across n = 60/300/1200 — converging on
exactly 2. So `.se`, `.z_se` and `ci()` are mutually inconsistent by exact
powers of two, and at most one of the three is right.

**This class is invisible to coverage simulation.** Where `ci()` is built from
a different stored quantity than `.se`, the interval can cover at the nominal
rate while `.se` is wrong by a constant. Phase P would score such a cell as
passing. Only a direct SE assertion finds it.

- [x] ~~Locate the shared logit-scale delta derivative and fix the factor of 4~~
      — **root-caused: there is no arithmetic error.** `harrell_c`/`uno_c` use
      atanh on the `2C-1` scale and mislabel it `logit`; `1-(2C-1)^2 == 4C(1-C)`
      accounts for the ratio exactly
- [ ] Introduce an honest transform label for the `2C-1` atanh scale and teach
      `.se_to_z_se()` and `.ci_with_transform()` about it
- [ ] Re-check `dcor`'s 0.3804827 separately — it is NOT this mechanism, since
      it is not a clean factor
- [ ] Determine which of `.se` / `.z_se` / `ci()` is authoritative for
      `harrell_c` and `uno_c`
- [ ] Materialise `.z_se` for `eta`, `eta_sq`, `auc_delong` so they can be checked
- [ ] `dcor`'s 0.4070 is a different fault; fold into OPEN-2
- [ ] Covered by `SE-ID-*` (3 expected FAILs at 0.31.14)

---

### OPEN-14 · `.h_norm()` normalises by nonzero class count, not K
**Status:** OPEN · **Priority: high — must land before Stage P.1 generates DGPs**
**Found 2026-08-01 while verifying OPEN-7**

```r
.h_norm <- function(p) {
  p <- p[p > 0]                                  # <-- drops empty classes
  -sum(p * log(p)) / log(length(p) + (length(p) == 1L))
}
```

The filter runs before `length(p)` is used as the normalising base, so K is
taken to be the number of *occupied* classes. For `p = (0.5, 0.5, 0)` at
K = 3 it returns **1.0000** — maximum balance — where the correct value is
**0.6309**. A maximally degenerate distribution is recorded as perfectly
balanced, which is exactly backwards.

This matters because `h_norm_achieved = .h_norm(tv)` is the field the redesign
says to prefer over the target for all analysis, and empty classes are not
hypothetical here: degenerate tables were the entire subject of the 0.31.11
Tier 2 investigation. `.gen_class_dist_mixture()` itself floors minorities at
1e-6 so it never emits an exact zero, but `.h_norm()` is applied to achieved
distributions, which can.

- [x] Take K as an explicit argument rather than inferring it from `length(p)`
      — fixed 2026-08-01; `K` now defaults to the length of the UNFILTERED
      vector, and `.greedy_prob_conf_mat()` passes `K` explicitly
- [ ] Re-derive `h_norm_achieved` for any retained cell that had an empty class
- [x] ~~Add a Stage 0 T2 assertion~~ — **correction:** `.h_norm()` lives in
      `corrInferMC/generate_dgps.R`, not in the package, so Stage 0 (which
      asserts the INSTALLED package) cannot cover it. This exposed a real
      structural gap: **nothing asserts the harness**, even though several
      Phase P failures were traced to DGP-level bugs rather than to inference
      code. Addressed instead by `verify_dgp_invariants.R`, the harness-side
      analogue of Stage 0 — identities only, no Monte Carlo, negative-control
      tested (fails on the pre-fix generator, passes after)

### OPEN-15 · `cramers_v` and `mcc` bootstrap stored no transformed-scale SE
**Status:** RESOLVED at 0.31.19 · verified 2026-08-03

**Root cause, two different shapes of the same omission.**

`cramers_v` (`03_corrInfer_cramers_v.R:266`): the tab-input bootstrap takes an
early branch that assembles its own `corr_fit` and `return()`s before the main
assembly at the end of the function — which was the only place `.z_se` and
`.z_transform` were ever set. So a tab-input bootstrap fit carried **both** as
`NA`.

`mcc` (`03_corrInfer_mcc.R:779`): the delta and Hawkins branches both populate
`z_se` via the shared `.se_to_z_se()`; the bootstrap branch did not. It
declared `.z_transform = "atanh"` with `.z_se = NA`.

**Why only one of them was visible.** `.ci_with_transform()` falls back to the
stored endpoints when `.z_se` is missing for `none` and `atanh`, and
deliberately declines to for `logit`. `mcc` is an atanh measure, so the
fallback rescued it and nothing failed. `cramers_v` is a logit measure, so it
collapsed. The difference was which transform the measure happens to use —
luck, doing load-bearing work.

**Fix.** Both bootstrap branches now call `.se_to_z_se()`, the same helper the
delta and Hawkins branches already used. `cramers_v` hardcodes `"logit"` to
match its own main assembly, so `ci(scale=)` behaves identically for delta and
bootstrap.

**Verified against a prediction stated in advance.** `detect_alias_strata.R`
was predicted to go 74 -> 55; it did, with `cramers_v`'s
`bootstrap/none == bootstrap/logit` gone and the unrelated
`delta/none == ncp/none` REROUTE correctly still present. All 12 bootstrap
fits surveyed now carry a finite `.z_se`.

**Pinned.** `SE-BOOT-ZSE-CRAMERS-V` and `SE-BOOT-ZSE-MCC` assert that a
bootstrap fit materialises a finite `.z_se`. Structural rather than numerical,
because the failure mode is silence: a missing `.z_se` throws nothing, the
transform axis quietly collapses, and the manifest counts one computation as
two certifications. This was found by an alias detector, not by anything
failing.

**Not fixed, recorded instead.** Both `cramers_v` assemblies hardcode
`.z_transform = "logit"` regardless of the requested `transform`. That is the
same defect class `03_corrInfer_gk.R` fixed at 0.31.11 ("`transform` was
accepted and validated above but never actually used"). It does not currently
break the transform axis, because `ci(scale=)` re-derives from `.z_se` and the
requested scale rather than from `.z_transform`. Widening the fix mid-change
would have altered the delta path too, so it is left as a separate item.

---

## Infrastructure notes

### INFRA-1 · Git directory relocated off the SMB mount
**Recorded:** 2026-07-31

The working tree lives on GPFS at
`/ifs/loni/faculty/thompson/four_d/cpatterson/corrInfer`, reachable two ways:
directly on LONI, and via an SMB mount at
`/Volumes/faculty/...` from the iMac. Git's `pack-objects` and `fsck` use
`mmap`, which SIGBUSes (`Bus error: 10`) over macOS `smbfs`.

**Resolution:** the git directory was moved to local disk on the iMac:

- working tree: `/ifs/.../corrInfer` (unchanged — single source of truth)
- git directory: `~/git-repos/corrInfer.git` on the iMac
- `.git` in the working tree is a **file** containing
  `gitdir: /Users/cpatterson/git-repos/corrInfer.git`

**Consequences to remember:**
- Git works only from the iMac. From LONI the `gitdir:` path does not exist, so
  git commands fail there — loudly, by design. LONI has no GitHub egress anyway.
- Builds and Stage 0 do not touch git, so nothing in the pipeline is affected.
- If the iMac is rebuilt or `~/git-repos` is lost, the working tree survives but
  history does not. GitHub is the backup; keep pushing.

---

## Deliberately NOT doing

**No measure is being removed.** All three flagged in Stage 0 should stay:

- **`yule_q` / `yule_y`** — were broken, now fixed and verified. A two-line
  signature defect is not grounds for removing a working measure. They need
  manifest cells (OPEN-6), not deletion.
- **`dcor`** — not broken. Two things need labelling, not deleting: the
  estimand (bias-corrected U-statistic — legitimate, arguably preferable, simply
  undocumented) and the method set (two of four `method=` values are aliases).
  Both are documentation/API problems, not correctness ones. See OPEN-2.
- **`ccc`** — not broken at all. The n-1 vs 1/n divergence from Lin (1989) is a
  convention difference of O(1/n), now pinned in the truth registry so it cannot
  drift silently.

Removing any of them would discard working functionality and, worse, would hide
the finding rather than record it.

---

## OPEN-17 — paired-Hawkins handlers reported their own name where a method name was expected

**Opened** 2026-08-08 · **Closed** 0.31.38 · corrInfer 0.31.37 / corrInferMC 1741a44

`compare(design="paired", method="Hawkins")` dispatches through
`.PAIRED_HAWKINS_REG`, and the result's `.method` carried the HANDLER's name:
`pearson_h1_paired`, `ccc_h1_paired`, `rank_biserial_DeLong_paired`,
`blomqvist_h1_paired`. Every consumer testing `reported == requested`
concluded Hawkins had not run.

Hawkins DID run. On a shared-truth paired pearson fixture (n=200, seed
20260807) it returns se = 0.05970771004 where Zou returns 0.06187614423,
while `delta` returns Zou's value EXACTLY — a real fallback. The
discriminator between honoured and substituted is the value; the label is
what the consumers used.

THREE independent mechanisms stripped the same stratum, on exactly the four
measures the 0.31.37 registry made reachable:

1. `.compare_stratum_valid()` — `identical(got, m)` fails, stratum never
   enters the manifest. **Fixed by 0.31.38.**
2. `collate_results.R` provenance gate — `startsWith(ran, "Hawkins_")` admits
   `Hawkins_jackknife` but not `pearson_h1_paired`, so survivors are flagged
   `method_mismatch` → `unjudgeable`. **Fixed by 0.31.38.**
3. `generate_manifest.R`'s hardcoded
   `.compare_hawkins_confirmed_broken <- c("pearson","rank_biserial","blomqvist_beta","ccc")`
   — correct when written, false since 0.31.37. **STILL OPEN, see OPEN-18.**

Stage 0 could not see any of it: `PAIRED-HAWKINS-DISPATCH` returns 1 for any
non-NULL result and never inspects `.method`. Reachability was tested by
absence of an error.

**Resolution (0.31.38)**: `.paired_hawkins()` normalises the handler result —
`.method` names the method, `.method_impl` keeps the handler. One dispatch
site covers all twenty handlers. Two assertions added, negative-controlled at
0 before / 1 after.

---

## OPEN-18 — the compare and power manifest axes are hardcoded grids that have drifted from what compare() honours

**Opened** 2026-08-08 · **Blocks** Stage P.1.C–F

The fit axes were rebuilt from a derived vocabulary at 0.31.29 because a
hardcoded method grid drifts from what the package implements. The compare
axes (P.5–P.7) were not, and have drifted in BOTH directions at once.

Measured against `.compare_methods_for()` at 0.31.38:

| label | grid enumerates | compare() honours | phantom |
|---|---|---|---|
| `tau_b`, `spearman`, `somers_d` | delta, Hawkins, Zou | Zou | delta, Hawkins |
| `pearson`, `ccc`, `rank_biserial`, `blomqvist_beta` | delta, Hawkins, Zou | Hawkins, Zou | delta |
| `mcc_miM_star`, `cramers_V_raw` | delta, Hawkins, Zou | delta, Zou | Hawkins |

**Twelve phantom (method, label) pairs**, one or more in every measure on the
axis. Each enumerates a stratum where compare() silently substitutes another
method — cells that consume cluster time and produce a coverage number for a
method that never ran.

Simultaneously `.compare_hawkins_confirmed_broken` EXCLUDES Hawkins for the
four measures where it now works, so the grid is wrong in both directions.

P.8 (power) has not yet been examined and is presumed to share the shape.

**Fix**: rebuild the compare axis from `.compare_methods_for()` /
`.compare_stratum_valid()`, as the fit axis was rebuilt from `.specs()`, and
delete the hardcoded grids and the exclusion list. Then re-smoke: COERCED
should go to zero.

---

## OPEN-19 — `logit` is an estimand (log odds ratio), not a transform of a difference

**Opened** 2026-08-09 · **Blocks** P.1.C/P.1.D transform axis · corrInfer 0.31.38

`compare(..., transform = "logit")` returns `.estimate` on the **difference**
scale and an interval on a **different scale entirely**. Measured on a paired
`cramers_v` fixture (n = 200, seed 20260807):

```
V1 = 0.431003   V2 = 0.310884
difference        V1 - V2             = +0.120120
log odds ratio    logit(V1)-logit(V2) = +0.518233
compare() .estimate = +0.120120       <- difference scale
compare() CI        = [+0.405110, +0.805446]
  difference in CI? FALSE
```

The interval does not contain its own point estimate. Undoing the reporting
map (`08_corrInfer_compare.R:134-137` applies `expit` to the bounds):

```
logit(ci_lower) = -0.384218
logit(ci_upper) = +1.420684
midpoint        = +0.518233   == log OR exactly (1e-9)
```

So the interval is **symmetric on the log-OR scale and correct there**, then
expit-mapped for reporting. The estimator and SE are sound. What is wrong is
that three quantities share one object with no field distinguishing them:
`.estimate` on the difference scale, the interval on the expit-log-OR scale,
`.estimand` reporting the FIT's estimand.

**This is forced, not stylistic.** A difference of two [0,1] measures lies in
[-1,1] and can be negative; `logit` is undefined there. So `logit` CANNOT be a
transform of a difference -- only difference-of-logits, which is log OR. The
package already knows this in another context: it rejects `logit` for `dcor`
because the bias-corrected estimator is signed. And
`08_corrInfer_compare.R:542-544` states it outright: *"the CI is for
logit(V1)-logit(V2) = log OR, NOT for V1-V2."* The distinction was documented
in the source and never reached the schema or the manifest.

`atanh` and `MT` were checked and are NOT affected -- both are genuine
transforms OF the difference, and the difference falls inside their intervals
while the z-difference does not. Only `logit` is difference-of-transforms.

**Scope**: `log_or` applies to measures that are genuinely PROBABILITIES --
`auc_delong`, `harrell_c`, `uno_c`, whose null sits at logit(0.5) = 0 exactly.
It does NOT apply to `cramers_v` and the null-at-0 family: V is not a
probability, so "odds" names nothing, and logit(V) diverges precisely at the
null the campaign must certify (measured: V = 0.033 at n = 4000 under exact
independence; logit(0.001) = -6.91). Those strata should be **deleted, not
renamed**.

**Paired is out of scope**: the concordance measures fall back to Zou under
`design = "paired"`, so the logit path is never reached. `log_or` is an
**independent-only** estimand unless the paired path is built.

**For future development, not now**: the [-1,1] analogue exists and is the
Fisher z-difference, `atanh(phi1) - atanh(phi2)` -- a standard estimand for
comparing correlations, and the same construction (difference of
variance-stabilised values). It is currently UNREACHABLE: `transform="atanh"`
yields a difference-scale CI, so there is no way to ask compare() for it.
Recorded rather than built -- adding an axis for symmetry is how grids acquire
strata nobody needs, and P.1.B is still empty.

---

## OPEN-20 — analytic methods ignore the `transform` axis and report success

**Opened** 2026-08-09 · **Blocks** P.1.A, P.1.C, P.1.D cell counts · 0.31.38

A transform that produces a BIT-IDENTICAL interval to `none` did not run. The
vocabulary's name test cannot see this: the transform did not happen and the
reported name matches perfectly. This is OPEN-17 inverted -- there a real
computation carried the wrong name; here no computation carries the right one.

**P.1.A -- 28 of 41 (measure, method) pairs** return an interval under `none`
bit-identical to the interval under their own z-transform:

| honours `transform` | ignores it |
|---|---|
| `bootstrap` (every measure), `jackknife` (some) | `Fisher_z`, `Fisher_z_Lin`, `delta`, `Hawkins`, `DeLong`, `Fleiss`, `ncp`, `F_dist`, `NCP_inversion`, `Bernoulli_SE`, `two-step`, `ML` |

The pattern is structural: **analytic methods derive the SE on the stabilised
scale and always build there**, so `none` has nothing to attach to; resampling
methods genuinely respect the axis. Demonstrated on `pearson` + `Fisher_z`
(n = 500, seed 99, r = 0.63277570):

```
transform=none  and  transform=atanh  ->  CI = [0.57710795, 0.68259039]  (identical)
  r +/- z*(1-r^2)/sqrt(n-3)      = [0.58006147, 0.68548992]   match? FALSE
  tanh(atanh(r) +/- z/sqrt(n-3)) = [0.57710795, 0.68259039]   match? TRUE
  midpoint 0.62984917 vs r 0.63277570 -> asymmetric about r
```

`Fisher_z`'s primary quantity is the z-scale SE `1/sqrt(n-3)` (verified:
`.z_se == 1/sqrt(n-3)` TRUE, `== 1/sqrt(n)` FALSE -- the `n-3` distinguishes
it from a delta-method SE on the z scale). The raw `.se` is BACK-derived as
`(1-r^2)/sqrt(n-3)`. So it is Fisher-on-z-then-back, not delta-then-transform.

**Compare axes -- 54 of 126** (method, transform, design) strata bit-identical
to their `none` baseline: every Zou stratum, every measure, both designs. Zou
is MOVER and combines stored component CIs, so it has no z-scale SE and
nothing for a transform to act on. `08_corrInfer_compare.R:527` flags this
deliberately (`Zou CI should not be overridden by transform`). The behaviour
is statistically CORRECT -- transforming a MOVER interval would double-count
the component scaling -- but reporting the requested transform is not.

**Consequence**: `transform` is a manifest column, so each duplicate is a
separate job, coverage estimate and certification verdict for an interval that
already exists under another label.

**Not obviously a manifest fix.** Which side is wrong is a statistical call:
if `Fisher_z` has no untransformed variant, `none` should be REJECTED by
`match.arg` rather than silently ignored; if it does -- and
`r +/- z*(1-r^2)/sqrt(n-3)` is an ordinary interval -- the package should
compute it and the stratum is real but unimplemented. Resolve OPEN-21 first;
the answer determines what the manifest should contain.

---

## OPEN-21 — the (measure, method, transform) space is unmapped, and invalid combinations are silently redirected rather than refused

**Opened** 2026-08-09 · **Blocks** every manifest axis · 0.31.38

Across this session, four distinct silent-substitution classes were measured.
In every one, corrInfer accepted a request it did not honour and returned a
result that looked correct:

| class | example | reported |
|---|---|---|
| handler name for method name | paired Hawkins on `pearson` | `pearson_h1_paired` (OPEN-17) |
| method falls back | paired `delta` on `tau_b` | `Zou` |
| transform is a no-op | `Fisher_z` + `none` | `none` (OPEN-20) |
| fit method silently decides reachability | `mcc` default fit | paired Hawkins unavailable |

None raised an error. Two raised nothing at all.

### The three questions

**1. Which (measure, method, transform, estimand) combinations does the
package actually support?** No artefact answers this. `match.arg()` lists are
declarations, and the session's recurring finding is that declaration and
delivery diverge: `.dphi =` appears in `04_corrInfer_spearman.R` and
`04_corrInfer_somers.R`, but the fitted objects do not carry it -- the
gradient is computed for the fit's own SE and never attached. A file-level
grep says those measures support paired delta; the OBJECT says they do not.
**The map must be built by probe against fitted objects, not by reading
signatures.**

**2. Where a combination is absent, is it a mathematical exclusion or an
unimplemented one?** These require opposite responses and are currently
indistinguishable. Known examples of each:

- **Mathematical**: `logit` on a signed difference (undefined on negatives);
  `logit` on a null-at-0 measure (diverges at the null); `Hawkins` as a
  distinct method under `design="independent"` (with no covariance term the
  difference variance IS `Var1 + Var2`, so every correct method coincides --
  `delta` and `Hawkins` measured bit-identical for all 8 measures tested).
- **Unimplemented**: Zou on the atanh scale (MOVER on a transformed scale is
  well-defined -- transform the component bounds, combine, back-transform --
  the package simply declines); the Fisher z-difference estimand (OPEN-19);
  `pearson` lacks Student's t and the exact distribution; `adjusted` exists
  for `tau` and `partial_r` but not `pearson`; circular and reflective
  correlation are absent entirely.
- **Unknown**: `Fisher` and `Fisher_z` both appear in method vocabularies --
  whether these are two names for one method has not been established.

**3. Should invalid combinations error?** Currently they are accepted and
silently redirected. The campaign's entire purpose is certifying that a
nominal 95% interval covers at 95%; a silent redirect certifies a DIFFERENT
method under the requested name. The provenance gate in `collate_results.R`
catches SOME of these post hoc by comparing `method_actual` -- but only where
the reported name differs, which by construction excludes the no-op class.

**Proposed**: a refusal, not a redirect. Where a combination is
mathematically excluded, `match.arg` should not list it. Where it is
unimplemented, the call should raise a classed condition naming the
substitution (`corrInfer_method_substituted`), so a caller can catch it and
the harness can record it. A warning is insufficient: warnings are suppressed
throughout the harness (`suppressWarnings` in every replicate loop), which is
precisely how these four classes survived.

### Deliverable

A `(measure, method, transform, estimand)` support matrix, derived by probe
and stored as a package artefact rather than prose, with each absent cell
labelled `excluded` (with reason) or `unimplemented` (with a pointer). It
supersedes the manifest's hardcoded grids, gives the vocabulary a single
source, and turns "does the package support this?" from a reading exercise
into a lookup.

**Note on scope**: `pearson` currently has ONE estimand (`"r"`), three real
methods (`Fisher_z`, `bootstrap`, `jackknife`; `auto` resolves to `Fisher_z`),
and per OPEN-20 the transform axis is inert for `Fisher_z`. So its true
support is 3 methods x 1 live transform, against 6 strata the manifest
currently enumerates.

### OPEN-22 · `test()` divides an atanh numerator by a logit SE

`auc_delong`, `harrell_c` and `uno_c` declare `.z_transform = "logit"` and
store genuine logit arithmetic in `.z_se`. Verified by the delta identity
Stage 0 already uses: for `harrell_c`, `.se / (p(1-p))` reproduces `.z_se`
to twelve digits (ratio `1.000000000000`), while `.se / (1-p^2)` is off by a
factor of 2.58. So the stored SE is unambiguously on the logit scale.

`test.corr_fit` nevertheless forms `(atanh(estimate) - atanh(null)) / .z_se`
for them, because the original-scale branch is gated on a hardcoded literal:

```r
BOUNDED_01 <- c("gk_lambda", "gk_tau", "theil_u")
```

Measured at `null = 0.5`, the natural null for a concordance measure and the
one at which `logit(0.5) = 0` exactly, so the transform is well behaved:

| measure | live (atanh over logit SE) | scale-consistent logit |
|---|---|---|
| `harrell_c` | 7.06e-02 | 5.83e-07 |
| `uno_c` | 6.27e-02 | 2.87e-07 |
| `auc_delong` | 7.38e-01 | 2.97e-01 |

Five orders of magnitude on two of three, **in the anti-conservative
direction**: a real effect is reported as null. `harrell_c` crosses 0.05.

Not fixed at 0.31.40 because that version is a pure refactor (three
definitions of `test.corr_fit` became one, proven bit-identical over 153
cells); merging and correcting in one commit would leave any numeric
difference with two candidate causes.

**The fix is not "add three names to the list."** `BOUNDED_01` is the same
drift-prone hardcoded grid the manifest already eliminated. `eta` and
`eta_sq` are [0,1], declare `logit`, and are absent from it too -- they
escape only because their `.z_se` is `NA`. That is luck. The branch should
dispatch on `.z_transform` and the estimand's bounds, derived, with the
`null = 0` divergence handled explicitly rather than avoided by omission
(see the register entry for what happens when it is not).

Registered as `TEST-NULL05-SCALE-LOGIT-HARRELL` in `stage0_xfail.R`, failing
at 0.31.40. Fixing it must also decide the `null = 0` case for measures whose
`logit` diverges there -- the reason the naive dispatch is wrong.

### OPEN-23 · Pearson's null test uses a Wald z on Fisher z, not Student's t

`test()` on a `pearson` fit computes `atanh(r) * sqrt(n-3)` and refers it to
`pnorm`. The standard test of `H0: rho = 0` is `t = r * sqrt((n-2)/(1-r^2))`
on `n-2` degrees of freedom. Measured against `cor.test`:

| n | r | `test()` | `cor.test` | ratio |
|---|---|---|---|---|
| 10 | 0.541 | 1.088e-01 | 1.061e-01 | 1.0 |
| 30 | 0.862 | 1.458e-11 | 9.765e-10 | 67 |
| 200 | 0.777 | 5.113e-48 | 1.240e-41 | 2.4e6 |
| 500 | 0.804 | 3.057e-135 | 1.426e-114 | 4.7e20 |

`test()` is bit-identical to the hand-computed Wald-z construction
(`|log10(p/p_wald)|` ~ 1e-14, floating point only). The defect **grows with
n**, which matters because Stage P's anchor screen is the large-n tier.

Approved direction: change it outright rather than adding an option. Wald is
a defect here, not a alternative convention.

Consolidation groundwork is in place -- there is now one `test.corr_fit` and
a `Collate:` field -- but the null distribution is still `pnorm` everywhere
except Cramer's V. The general form needs a `.null_dist` field and a `.df`
slot: `pnorm` (Wald), `pt` (Pearson, `df = n-2`), `pchisq` (Cramer's V,
`.df_chi` exists already), `pf` (`eta_sq`).

Note this changes p-values already produced by Stage P. It does not change
any confidence interval: `ci()` does not route through `test()`.

### OPEN-24 · Load order silently substitutes one measure's power formula for another's

**Status: DISPATCH FIXED at 0.31.42 · ARITHMETIC STILL OPEN.**
`R/04c_corrInfer_power_dispatch.R` restores `spearman` and `somers_d` as
decorators collated after `04_corrInfer_tau.R`. The four-way collision is gone
and `power()` now uses the same `.bw_se()` that `ci()` and `test()` use. What
remains open is that `.bw_se()` is measurably wrong (§ high-rho extension), and
that `method = "Fieller"` is still aliased to `"BW"`. **P.1.F is unblocked for
`spearman` and `somers_d`.**

`power.corr_fit` has ten definitions across `R/`. The package uses a decorator
pattern for method extensions -- a top-level block captures the previous
definition (`.power_corr_fit_pre_icc <- power.corr_fit`), handles its own
measure, delegates the rest -- and `print.corr_fit` uses it correctly across
eleven files. `power.corr_fit` does not: six of its ten definitions are plain
top-level assignments that destroy everything before them.

Dead, in `Collate` order: `01_corrInfer_core.R:944`, `02b_corrInfer_power.R:189`
(the file NAMED for power), `03_corrInfer_cramers_v.R:549`,
`04_corrInfer_somers.R:819`, `04_corrInfer_spearman.R:532` (5669 characters,
the largest power implementation in the package), and `04_corrInfer_tau.R:444`
-- clobbered by `04_corrInfer_tau.R:1457`, in the same file. Surviving chain:
tau base, then eta -> pearson -> icc decorators.

Measured at `n = 200, r0 = 0, r1 = 0.3`:

| measure | power | reported `variance_src` |
|---|---|---|
| `pearson` | 0.99144536 | `Fisher_z` |
| **`spearman`** | **0.99144536** | `Fisher_z_approx` |
| **`somers_d`** | **0.99144536** | `Fisher_z_approx` |
| **`mcc`** | **0.99144536** | **`exact`** |
| `tau_b` | 0.99996302 | `Fisher_z_tau_b` |
| `cramers_v` | 0.99945491 | `chi2_ncp` |
| unadjusted Fisher z, by hand | **0.99144536** | — |

Four measures, not three, return the identical naive Fisher z under four
different provenance strings. `somers_d` was recorded as unmeasured; it is
measured now (0.31.41, R 4.3.3 sandbox and LONI R 4.5.0 both) and is affected.
The Bonett-Wright rank inflation is dropped for `spearman`. `mcc` returns the
same number while reporting `variance_src = "exact"` -- the label names
arithmetic that did not run, the same defect class as OPEN-17; see OPEN-25 for
why, which is not the reason assumed here.

**The `0.9880772` recorded in this entry is CORRECT ARITHMETIC under the wrong
name.** An earlier revision of this entry diagnosed it as an SE inflation
mistakenly applied as a variance inflation. **That diagnosis was wrong and is
retracted.** Bonett & Wright (2000) p.24 and their Table 2 key both state that
Fieller, Hartley & Pearson (1957) give `sigma^2_zeta ~= 1.06/(n-3)` -- that is a
**variance**, not an SE. So `sqrt(1.06/(n-3))` is Fieller's estimate computed
exactly right. The only error was the label: it was called Bonett-Wright, and
BW is a different formula, `(1 + theta_hat^2/2)/(n-3)`.

| formula | source | z_se at n=200 | power |
|---|---|---|---|
| `sqrt(1.06/(n-3))` | **Fieller et al. 1957** | 0.073353328 | **0.98807719** |
| `sqrt((1+r^2/2)/(n-3))` | **Bonett-Wright 2000** | 0.072832469 | **0.98898307** |
| `1/sqrt(n-3)` | Fisher 1925 (Pearson) | 0.071247050 | 0.99144536 |

Consequence for `check_spearman_zse_calibration.R`: its `/Fieller` column
(coded as `1.03/sqrt(n-3)`) and its `/sq1.06` column are **the same formula**,
differing only by rounding -- `sqrt(1.06) = 1.029563` against the 1.03 used.
They agree to 0.042%, which is why the two columns track each other throughout
the output. The script header's claim that `sqrt(1.06/(n-3))` is "NOT a
candidate" is wrong; it is Fieller, and it is a candidate. Correct on the next
revision.

(`Fieller` is offered as a `method` for `corr_spearman()` but is an **alias for
`BW`** -- `04_corrInfer_spearman.R:212, 309` -- so it is not a distinct
candidate in the implementation despite being a distinct formula in the
literature. This is OPEN-21/method-aliasing territory: `generate_manifest.R`
will enumerate it as a separate stratum.)

`size.corr_fit` has the identical structure: 6 of 10 destroyed.

---

#### Bonett & Wright (2000) read against the measurement -- hypothesis REFUTED

Bibliography entry 21 verified against the primary source; the `[U]` marker can
be dropped. Psychometrika 2000;65(1):23-28, received 20 Oct 1997, final 23 Feb
1999.

**Hypothesis, stated before reading and now REFUTED:** that BW is a sample-size
*planning* paper, where a conservative variance is free, and that using it as an
inference SE was a repurposing that would explain the over-coverage without
anyone having erred.

**The paper is explicitly an inference-SE paper.** Its abstract proposes "an
improved standard error for the Spearman correlation"; Sec.2 is titled
Confidence Intervals; the Appendix is a 20,000-replicate coverage simulation
whose sole purpose is to justify the SE. BW claim `(1+theta_hat^2/2)/(n-3)` is
"a more accurate estimate" than Fieller's `1.06/(n-3)` and support it with
Table 2. Sample-size determination (Sec.3) is downstream of the SE, not the
other way round. The repurposing hypothesis is dead.

**What the source shows instead: BW measured the over-coverage themselves and
accepted it.** Their Table 2 column B (their formula) sits consistently ABOVE
95% and does not converge downward with n -- 95.6/95.6/95.4/95.5 at theta = .5
across n = 20/50/100/200, and 95.7/95.5/95.8/95.8 at theta = .7. They describe
this as "close to 95%". Their column A (Fieller) is *liberal* at the same
points -- 94.8/95.0/94.7/94.8 at theta = .5, falling to 93.0 at theta = .8 and
92.1 at theta = .9. **Facing a choice between a liberal SE and a conservative
one, BW chose conservative, deliberately and with data.** That is sound for
interval estimation, where under-coverage is the costly error. It is exactly
what `delta_under = 0.01` vs `delta_over = 0.03` also encodes. Nobody erred;
the asymmetry is inherited from the source and is now traceable.

**Our measurement independently reproduces BW's Table 2**, 26 years apart, in a
different language, from a different RNG:

| n | theta | ours (B=100,000) | BW col B | diff | BW col A (Fieller) |
|---|---|---|---|---|---|
| 50 | 0.3 | 95.42 | 95.3 | +0.12 | 95.2 |
| 200 | 0.3 | 95.23 | 95.2 | +0.03 | 95.3 |
| 50 | 0.5 | 95.52 | 95.6 | -0.08 | 95.0 |
| 200 | 0.5 | 95.40 | 95.5 | -0.10 | 94.8 |

All four within BW's own MC error (their B = 20,000, SE ~0.15pp). Our `/Fieller`
ratios likewise predict their column A: we measure Fieller's SE as ~0.3% too
SMALL at rho_S = 0.5, and BW's column A under-covers there (94.7-95.0). **This
is the strongest external validation the harness has had, and it was free.**

**The `c_hat = 0.273` finding survives and is sharpened.** BW's `c = 0.5`
over-corrects; our measurement puts the true coefficient near 0.27-0.29; BW's
own Table 2 shows the resulting over-coverage without naming it as such. Note
that BW validate only for `|theta| < .95` and their Table 2 degrades at
theta = .95. Our grid stops at rho_S = 0.5, so nothing here speaks to the
high-|rho| regime, where Table 2 suggests the formula is at its best relative to
the alternatives.

**Q5 is BW's own prescription, not a corrInfer deviation.** The paper writes the
variance with `theta_hat`, the estimate, so the plug-in is specified by the
source. The convexity bias measured at ~`1/(4n)` is inherent to BW as published.

**Practical consequence for the campaign:** none of this changes what to do, but
it changes what to claim. Spearman's over-coverage is a documented property of a
published SE chosen deliberately for its conservatism, not a defect in
corrInfer. It should be recorded in the P.1.A write-up as an inherited and
intentional asymmetry with a citation, not as a finding against the package.
What remains a corrInfer defect is only that `power()` uses a *different*
variance from `ci()` and `test()` (OPEN-24 proper), and that `method="Fieller"`
is aliased to BW when the source treats them as competing estimators.

---

#### Arbitration by simulation — CONFIRMED on LONI R 4.5.0 (c2001)

Run in the R 4.3.3 sandbox, then re-run on LONI R 4.5.0. The two are
**bit-identical across all seven cells**, including every `z_se` to five
decimals, so this section is no longer provisional and the sandbox figures may
be cited directly.

`corrInferMC/scratch/check_open24_power_arbitration.R`. DGP is bivariate normal
with rho_P = 2*sin(pi*rho_S/6), so the population Spearman is EXACTLY rho_S and
the truth is analytic -- STAGE_P1_DESIGN.md Sec.2's reference-precision rule
does not apply. Wilson intervals throughout.

**`02b_corrInfer_power.R:189` is struck from the candidate list. It is not a
formula.** Its spearman path back-calculates `V` from the *fitted sample's*
stored SE, so its answer is a function of the pilot data, not of the design.
Same design (n=200, rho_S=0.3), five pilot samples: 0.99449412 / 0.99731294 /
0.99532572 / 0.99748019 / 0.99680218. The `0.99948921` recorded for it is one
draw from that spread. It is additionally scale-mismatched -- it forms `V` from
`.se` (original scale) then divides an `atanh` numerator by `sqrt(V/n)`, which
is **OPEN-22's defect shape appearing in `power()` rather than `test()`**.

**Size is not nominal, which blocks arbitration via power.** Rejection rate of
`test(fit, null = 0)` at alpha = 0.05 under rho_S = 0, B = 40,000:

| n | size | Wilson 95% |
|---|---|---|
| 30 | 0.042675 | [0.040738, 0.044700] |
| 80 | 0.046500 | [0.044480, 0.048607] |
| 200 | 0.047800 | [0.045752, 0.049934] |

Conservative at every n. With the null test off-nominal, all three power
candidates fell outside the Wilson interval at all four power cells and their
ranking was incoherent across n. This was pre-registered as the falsifier that
would invalidate rather than resolve the power comparison, and it fired.

**Measuring the variance directly does resolve it.** SD of `atanh(r_s)`,
B = 200,000, against the two candidate `z_se`:

| rho_S | obs / naive `1/sqrt(n-3)` | obs / BW `sqrt((1+r^2/2)/(n-3))` |
|---|---|---|
| 0.0 | 0.998 – 1.001 | 0.998 – 1.001 |
| 0.3 | **1.010 – 1.013** | **0.988 – 0.991** |
| 0.5 | **1.033 – 1.038** | **0.973 – 0.979** |

Ratios are stable from n = 30 to n = 500 -- they do not converge to 1, so the
error is asymptotic, not finite-sample. At the null both formulas are exact.
Away from it **they bracket the truth and neither is within 1%**: naive
undercorrects, BW overcorrects by roughly a factor of two.

**So the question "which of the four is correct" has the answer: none of
them.** `02b` is not a formula; `0.9880772` is withdrawn; naive (live) and BW
(dead) are both wrong away from the null.

**Blocks P.1.F.** Certifying power today would certify Pearson's formula
wearing four different labels, and the provenance field would record the
labels.

The fix is to convert the measure-specific implementations to decorators, in
the pattern `print.corr_fit` already uses, and to delete the superseded ones
rather than leave them looking live. `Collate:` (0.31.40) froze the current
winners, so nothing will shift underneath the fix -- but note that a decorator
placed *before* the last plain assignment is still destroyed by it. For
`spearman` specifically, `04_corrInfer_spearman.R` collates BEFORE
`04_corrInfer_tau.R`, so the conversion requires **both** capture-and-delegate
form and a `Collate:` move after `04_corrInfer_tau.R`.

Adopting the BW branch is still the right move, for a reason not previously
stated: `test()` and `ci()` already use `.bw_se()` for spearman's `.z_se` (a
fit at n=200 reports `.z_se = 0.07289136` against `.bw_se(0.30558, 200) =
0.07289136`, bit-identical), so today `power()` and `test()` disagree about the
variance of the same fit. Converting removes that inconsistency and is closer
to truth at every rho_S != 0. **Record it as the better of two wrong formulas,
not as the fix**, or a later session will read "OPEN-24 resolved" and believe
the arithmetic is correct.

**Prediction registered, then tested — LONI R 4.5.0, c2001, B = 100,000 x 18
cells, `check_spearman_zse_calibration.R`.** Registered: `.bw_se` overstating
the sampling SD implies mild OVER-coverage, ~95.2% at rho_S = 0.3 and ~95.5% at
rho_S = 0.5, inside `delta_over` so spearman certifies *for a reason we already
know is wrong*. Falsifier named: coverage flat at 95.0% across rho_S.

**Confirmed.** Coverage at n = 500: 0.95138 / 0.95366 / 0.95601 for
rho_S = 0 / 0.3 / 0.5. Monotone in rho_S at every n. Not flat.

Measured Fisher-scale inflation, pooled across n = 30 to 500 (sd across n is
0.0016-0.0042, i.e. MC noise -- the ratios do not trend with n):

| rho_S | measured | BW `sqrt(1+r^2/2)` | Fieller 1.03 |
|---|---|---|---|
| 0.0 | **1.00013** | 1.00000 | 1.03000 |
| 0.3 | **1.01316** | 1.02225 | 1.03000 |
| 0.5 | **1.03317** | 1.06066 | 1.03000 |

**BW's rank-dependence coefficient is roughly 1.8x too large.** Fitting
`sqrt(1 + c*r^2)` to the measurement gives `c_hat = 0.273` against BW's
`c = 0.5`. (`c` is not quite constant -- 0.294 at rho_S = 0.3, 0.270 at
rho_S = 0.5 -- so `sqrt(1+c*r^2)` is not the exact functional form either. Do
not adopt `c = 0.273` as a replacement formula on this evidence; the correct
asymptotic variance of Spearman's rho under bivariate normality should be taken
from the literature, not curve-fitted from six points.)

**Fieller is nearly exact where BW is worst.** Measured 1.03317 at rho_S = 0.5
against Fieller's flat 1.03000. Fieller is badly wrong at the null (3% too
large) where BW is exact. So the two are complementary, and aliasing
`method = "Fieller"` to `"BW"` (see above) discards the better formula in
precisely the region where the retained one fails.

**Coverage is quantitatively explained by the SE inflation.** Predicting
coverage as `2*Phi(1.96 * zse_used / SD_observed) - 1` puts the prediction
inside the Wilson interval for 13 of 18 cells, mean residual **+0.00089**. The
five misses are all at n = 30-50, where the residual grows to +0.0036 -- a
second, smaller finite-sample effect not worth chasing now, but it is real and
one-signed.

**Q5 confirmed, magnitude wrong by 2x.** `ci()` uses `.bw_se(r_hat, n)`, a
plug-in at the estimate; convexity of `sqrt(1+r^2/2)` makes
`E[.bw_se(r_hat,n)]` exceed the value at rho even when rho = 0. Predicted
relative excess ~`1/(2n)`; **measured ~`1/(4n)`** (n = 500, rho_S = 0:
`zse/SD = 1.00049` against `1/(4*497) = 0.00050`). The correction is
`E[sqrt(1+r^2/2)] ~ 1 + E[r_hat^2]/4 ~ 1 + 1/(4(n-1))`, not `1/(2n)`.

**All 18 cells CERTIFY**, including every cell whose SE is 2.6% too large. This
is OPEN-26 realised: the rho_S = 0.5 cells carry the largest SE error AND the
highest coverage (0.954-0.957), landing in the easiest-to-certify zone of the
`(0.940, 0.980)` region. **P.1.A will stamp spearman CERTIFIED across the
board, and the certification will be most comfortable exactly where the
variance formula is worst.**

#### High-rho extension: rho_S in {0.7, 0.8, 0.9}

`check_spearman_zse_highrho.R`, LONI R 4.5.0 c2001, B = 100,000 x 18 cells.
Joined to the low grid, measured Fisher-scale inflation pooled over n = 30-500:

| rho_S | measured | BW | SD/BW | SD/CC | implied c |
|---|---|---|---|---|---|
| 0.00 | 1.00013 | 1.00000 | 1.00013 | 1.00734 | — |
| 0.30 | 1.01316 | 1.02225 | 0.99111 | 0.99734 | 0.294 |
| 0.50 | 1.03317 | 1.06066 | 0.97408 | 0.99982 | 0.270 |
| 0.70 | 1.07426 | 1.11580 | 0.96277 | **1.01394** | 0.314 |
| 0.80 | 1.10083 | 1.14891 | 0.95815 | **1.02656** | 0.331 |
| 0.90 | 1.13341 | 1.18533 | 0.95620 | **1.03216** | 0.351 |

CC = Caruso & Cliff 1997, `sqrt(1/(n-2) + |atanh(r)|/(6n+4*sqrt(n)))`. Not
implemented in corrInfer; simulated here as a candidate.

**All 18 high-rho cells CERTIFY** (coverage 0.9544-0.9584). Together with the low
grid, **spearman certifies at all 36 cells from rho_S = 0 to 0.9.**

Four findings:

1. **CC turns liberal above rho_S ~ 0.6.** `SD/CC` crosses 1.00 between 0.5 and 0.7
   and reaches 1.032 at 0.9. Its profile across the full range -- 0.7% off at the
   null, accurate at 0.3-0.5, 3.2% off at 0.9 -- is best in the middle of the grid
   it was fitted to and degrades at both edges. That is an in-sample fit signature,
   and it is what the provenance predicts: CC's `f(n) = 6n + 4*sqrt(n)` was
   searched, not derived. See `docs/REPORT_spearman_variance_literature_20260813.md`
   Sec.6.

2. **BW's error grows then plateaus** at ~4.4% too large from rho_S = 0.7 onward.

3. **Two errors of opposite sign partially cancel, and the certification depends on
   it.** An SE 4.4% too large would alone give coverage ~96.0%; observed at
   rho_S = 0.9 is 95.64%. The residual `observed - 2*Phi(1.96*zse/SD) + 1` runs
   **+0.0018 at rho_S = 0, through zero near 0.5, to -0.0032 at 0.9** -- monotone,
   and attributable to `atanh(r_S)` departing from normality as rho grows. BW's
   conservatism is being partly consumed by a non-normality penalty. **Nothing
   guarantees that balance holds off bivariate normal.**

4. **The functional form is wrong, not just the constant.** Implied `c` in
   `sqrt(1+c*rho^2)` runs 0.294 / 0.270 / 0.314 / 0.331 / 0.351 -- non-monotone, so
   no constant fits. Obtaining David & Mallows (1961), the exact non-null variance
   under normality, is the way out; fitting another curve is not.

**Decision recorded: BW stays.** Not because it is accurate -- CC is more accurate
over rho_S <= 0.5 -- but on three grounds: certifiability under the asymmetric
margins (CC's minimum margin to the 0.940 floor is +0.2pp against BW's +1.0pp),
CC's provenance as a three-parameter fit to 15 cells at B = 2,000, and the measured
crossover above rho_S ~ 0.6. Full argument in the report.

*Found while verifying an unrelated claim -- that `ci()` does not route through
`test()`. The grep that confirmed it also showed three `ci.corr_fit`
definitions, which led to a full scan: 35 definitions are destroyed by load
order across 15 generics. Most are harmless superseded generations
(`tidy.corr_fit` loses ten of eleven, but the survivor is general and emits
measure-specific columns for every measure; `ci.corr_fit` loses two of three
and the survivor is correct). OPEN-24 is the one confirmed live defect.*

---

### OPEN-25 · `.compute_power_exact()` is a stub, and lazy evaluation hides a broken call contract

**Status: FIXED at 0.31.42.** Contract fixed before arithmetic, in that order —
fixing the stub alone would have made `power()` error on every `mcc` fit. Both
`power.corr_fit` and `size.corr_fit` now pass the scalar `V` to
`.mcc_power_from_V()` and report `variance_src = "mcc_delta"`. The two `mcc`
methods whose variances differ by 74% now give 0.99994132 and 0.99271250,
matching hand computation to eight decimals. `.compute_power_exact()` is left in
place, unused by live code, as the documented defect. **Residual, not fixed:**
`.prMat` is still never assigned, so Path A of `.mcc_var_from_fit()` remains
unreachable; and `.compute_power_from_V()` still carries the OPEN-22 scale
mismatch, which is why `.mcc_power_from_V()` does not reuse it. **P.1.F is
unblocked for `mcc`.**

**Status:** OPEN · **Found:** 0.31.41 · **Blocks P.1.F for `mcc`**

`power()` on an `mcc` fit reports `variance_src = "exact"`. This is not the
`exact` of the Pearson hypergeometric CI (0.31.41) -- it is an unrelated reuse
of the word, intended to mean "asymptotic variance from the analytic MCC
gradient `.dphi`" as against a Fisher-z approximation. **The label is false.
The arithmetic that runs is the naive Fisher z.**

Three defects, each of which would have exposed the others:

**1. The callee is empty.** `.compute_power_exact()` declares `V_simple` and
`V_Fisher` and never mentions them again. Its entire body:

```r
za2    <- qnorm(1 - alpha/if (ha == "two-sided") 2 else 1)
zb_num <- abs(atanh(r1) - atanh(r0)) * sqrt(n - 3)
pnorm(zb_num - za2)
```

The variance is not approximated. It is not consulted.

**2. The call contract is broken, and R's lazy evaluation conceals it.**
`04_corrInfer_tau.R:444` does:

```r
vv  <- .mcc_var_from_fit(x)
pwr <- .compute_power_exact(r1_u, r0_u, n_use, vv$V_simple, vv$V_Fisher, ...)
```

`.mcc_var_from_fit()` returns a **numeric scalar**, not a list (0.4697927 on the
3x3 reference table). `vv$V_simple` is therefore `$` applied to an atomic
vector, which is an error in R. It never raises, because arguments are promises
and the stub never forces them. **Fix the stub without fixing the contract and
`power()` starts erroring on every `mcc` fit.** Fix them in that order.

**3. The provenance label reports the guard, not the arithmetic.**
`variance_src = if (!is.null(x$.dphi)) "exact" else "Fisher_z_approx"` sits
*inside* a branch already guarded on `!is.null(x$.dphi)`. The `else` is
unreachable. It is a tautology -- OPEN-17's shape again.

**Magnitude.** At n = 200, r0 = 0, r1 = 0.3 on the 3x3 reference table:

| | value |
|---|---|
| `power()` reports | 0.99144536 |
| using the variance the fit actually carries (V = 0.4697927) | **0.99994132** |

**Direction is OPPOSITE to `spearman`.** OPEN-24 states power is overstated so
studies are under-sized; that holds for `spearman` and `somers_d`. MCC's SE here
(0.04847) is *smaller* than the Fisher-z implied SE (0.07125), so MCC's power is
**understated** and studies would be over-sized. The register must not
generalise the direction.

**Second defect in the same stub: it drops the lower tail.** It returns
`pnorm(zb_num - za2)` only, so `ha = "two-sided"` yields one-sided power. At
n = 200, r1 = 0.3 the lower tail is ~1e-16 and invisible -- which is precisely
why the OPEN-24 table shows `mcc` bit-identical to `pearson`. The discriminator
only appears at low power. At n = 30, r1 = 0.05, `ha = "two-sided"`:

```
mcc      0.04457115
pearson  0.05778093
```

That is a cheap, hand-verifiable Stage 0 assertion the moment this is fixed, and
it should be added as an xfail beforehand so the fix is demonstrated rather than
asserted.

**4. `.mcc_var_from_fit()`'s advertised primary path is unreachable.** It is
documented (`02b_corrInfer_power.R:40-41`) as Path A = stored `.dphi` gradient +
stored `.prMat`, Path B = stored `.h1_A` influence scores, with an unadvertised
Path C = `.se^2 * n`. **`.prMat` is never assigned anywhere in `R/` -- only
read, at two sites.** (`03_corrInfer_cramers_v.R:278` defines `.prMat_bt`, a
different local.) So Path A has never executed for any `mcc` fit and cannot.
`.h1_A` is populated only under `method = "Hawkins"`
(`03_corrInfer_mcc.R:826`). Measured on the 3x3 reference table:

| `method` | `.h1_A` | `.prMat` | path taken | V |
|---|---|---|---|---|
| `delta` (default) | — | — | **C** `.se^2 * n` | 0.469793 |
| `Hawkins` | set | — | **B** `4*var(h1)*(n-1)/n` | 0.818548 |

(`auto`, `delta`, `delta_quad`, `Hawkins`, `bootstrap` are the accepted values;
`Fisher_z` is not one, despite being the transform name used elsewhere.)

**This gives the cleanest possible demonstration of the defect.** The two fits
carry variances differing by 74%, and should give:

| `method` | correct power at n=200, r1=0.3 | `power()` returns |
|---|---|---|
| `delta` | 0.99994132 | 0.99144536 |
| `Hawkins` | 0.99271250 | 0.99144536 |

Bit-identical output from a 74% difference in variance. Worth an xfail
assertion in exactly this form -- it fails for one reason only.

---

### OPEN-26 · The asymmetric TOST acceptance region is centred at 0.96, not 0.95

**Status:** OPEN · **Found:** 0.31.41 · **Affects STAGE_P1_DESIGN.md Sec.7 (tiered B) and the meaning of "certified"**

Found by mis-predicting the smoke test for
`check_spearman_zse_calibration.R`: cells were expected to read INCONCLUSIVE at
B = 1,000 and several read CERTIFIES instead. The verdict code is correct. The
prediction was wrong, and working out why exposed the operating characteristic.

With `delta_under = 0.01` and `delta_over = 0.03`, the equivalence region is
`(0.940, 0.980)` -- width 0.04, **midpoint 0.960**. Nominal coverage 0.950 is
not at the centre of the region it is being tested against; it sits a quarter
of the way up from the floor.

Exact binomial certification probability (Wilson interval contained in the
region), by TRUE coverage and B:

| true | B=1,000 | B=2,500 | B=5,000 | B=10,000 | B=25,000 |
|---|---|---|---|---|---|
| 0.940 | 0.0232 | 0.0218 | 0.0250 | 0.0241 | 0.0245 |
| 0.945 | 0.0909 | 0.1674 | 0.3235 | 0.5635 | 0.9229 |
| **0.950** | **0.2606** | **0.5601** | **0.8714** | **0.9923** | **1.0000** |
| 0.955 | 0.5357 | 0.9098 | 0.9977 | 1.0000 | 1.0000 |
| 0.960 | 0.7872 | 0.9955 | 1.0000 | 1.0000 | 1.0000 |
| 0.970 | 0.5956 | 0.9139 | 0.9954 | 1.0000 | 1.0000 |
| 0.980 | 0.0329 | 0.0305 | 0.0270 | 0.0259 | 0.0259 |

**The test itself is sound.** At both boundaries certification probability is
0.022-0.033, i.e. bounded by alpha/2 as an intersection-union test requires
(Berger 1982). Nothing here is a defect in the framework.

Two consequences that are NOT currently written down:

**1. Over-covering cells certify more easily than correct ones.** At B = 2,500 a
cell whose true coverage is 0.970 certifies with probability 0.914; a
perfectly calibrated cell at 0.950 certifies with probability 0.560. The
ordering is not monotone in |coverage - 0.95| -- it is monotone in
|coverage - 0.96|. **"Certified" therefore means "inside an interval centred at
0.96", not "well calibrated", and the campaign write-up must not elide the
difference.**

This bears directly on OPEN-24, and is no longer hypothetical. The P.1.A
calibration run (LONI R 4.5.0, B = 100,000 x 18 cells) returned **CERTIFIES for
all 18 spearman cells**, with coverage 0.951-0.957. The cells carrying the
largest SE error -- rho_S = 0.5, where `.bw_se` overstates the sampling SD by
2.6% -- returned the HIGHEST coverage (0.954-0.957) and therefore the most
comfortable certifications. **Spearman certifies most easily precisely where
its variance formula is worst.** A defect that buys certification speed is the
worst kind to leave undocumented.

**2. The screening tier is budgeted for defective cells, not correct ones.**
Sec.7 screens every cell at B = 2,500 and escalates those that neither certify
nor fail to B = 10,000. At B = 2,500 a *perfectly calibrated* cell escalates
44% of the time. The escalation rate is therefore driven by the width of the
region relative to Wilson width, not by how many cells are defective. Minimum B
for a cell to certify with the stated probability:

| true coverage | 80% certify | 95% certify |
|---|---|---|
| 0.945 | 20,000 | 40,000 |
| **0.950** | **5,000** | **8,000** |
| 0.952 | 3,000 | 5,000 |
| 0.955 | 2,000 | 3,000 |
| 0.960 | 1,500 | 2,000 |

A correct cell needs B = 8,000 to certify with 95% probability, and the Sec.7
cap of B = 25,000 cannot certify a cell at 0.945 with better than 92%
probability. Both are legitimate outcomes for an equivalence test, but the B
tiers should be chosen against this table rather than against intuition, and
Sec.7's expected escalation volume should be recomputed.

**Proposed action:** no change to the margins -- they encode a real asymmetric
tolerance and were chosen deliberately. Add the operating-characteristic table
to STAGE_P1_DESIGN.md Sec.7, restate the B tiers against it, and add an
explicit sentence that CERTIFIED does not imply calibrated. Reproduce with the
`pc()` helper in `corrInferMC/scratch/check_spearman_zse_calibration.R`.
