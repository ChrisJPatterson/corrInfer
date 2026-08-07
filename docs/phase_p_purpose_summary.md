# corrInfer Phase P Coverage-Probability Campaign — Purpose & Open Methodological Questions

## Background: what this campaign actually is

`corrInfer` provides inference (SE, CI, p-values) across ~35 correlation/
association measures spanning nominal, ordinal, continuous, and survival
data types, several methods per measure (delta, bootstrap, Hawkins, ncp,
Zou, etc.), several CI-scale transforms (none, atanh, logit), and paired-
comparison variants. Phase P is a ~40,000-cell Monte Carlo campaign
verifying that each `(measure, method, transform, n, DGP condition)`
combination actually achieves its nominal 95% coverage — i.e., that the
CIs the package produces mean what they claim to mean.

## What we've actually been trying to get out of this

Two distinct goals kept surfacing across the version history (`0.31.11`
through `0.31.13`), and it's worth naming them separately because they
call for different kinds of evidence:

1. **Bug-finding**: is a given miscalibration a genuine implementation
   error (wrong formula, wrong DGP truth value, a real code defect), and
   is it fixable? Several were: a percentile-CI bug in `hoeffding_D`, a
   double-division bug in `cramers_V_bc`'s bootstrap bias correction, a
   pair-counting denominator bug in `somers_d`'s DGP truth function, a
   `K=2` class-imbalance mechanism that silently never worked. All of
   these were confirmed root causes via direct empirical A/B testing
   (comparing the "exact" method against the "approximate" one at the
   same condition; hand-verifying a formula against a tiny hand-countable
   example) rather than inferred from the coverage numbers alone.

2. **Characterization, not correction**: is a given miscalibration a
   genuine, irreducible statistical property (small-sample bias near a
   boundary, a transform's known behavior near truth=0/1) that should be
   *documented as a known limitation* rather than "fixed" -- because
   there's nothing to fix, or because fixing it would mean inventing an
   unverified new formula, which carries its own risk of introducing a
   worse, silent error. Several findings landed here: `cramers_V_raw`'s
   `delta`+`logit` vs `delta`+`none` near truth=0 (a real, hand-verified
   property of the logit transform's nonlinear back-transformation, not
   a bug), the `kappa` family's persistent, n-independent overcoverage
   (doesn't shrink with data, unlike ordinary bias -- a different
   *kind* of finding worth its own category).

The recurring tension: **every "is this a bug or a property" question
was answered by direct comparison against a second, independent method
or a hand-computable example** -- never by staring at the coverage
number alone. That pattern seems worth preserving explicitly as a
principle, not just a habit.

## The specific methodological questions still open

**1. Where should the pass/fail line actually be?**
We tried three different operationalizations and none is fully
satisfying on its own:
- A fixed `|coverage - 0.95| > 0.05` threshold -- simple, but treats a
  `B=500` cell and a `B=5000` cell identically, even though the same
  observed deviation means something very different at each scale.
- `collate_results.R`'s own `coverage < 0.5` bar -- even looser, and
  silently excludes ~4,700 cells with real, moderate (`AE` `0.05-0.45`)
  problems from ever being evaluated for documentation at all.
- A binomial/normal-approximation significance test on the observed
  coverage rate against `B` -- correctly distinguishes signal from
  noise, but at `B=5000` becomes powerful enough to flag practically
  trivial deviations (`coverage=0.935`) as "significant," so it needs a
  paired effect-size floor to be usable at all.
None of these is wrong exactly; they're answering different questions
("is this distinguishable from noise" vs. "is this big enough to
matter"), and we never fully settled which one the *documentation*
threshold should actually be built on.

**2. Boundary behavior -- do we have the resolution to characterize it?**
Confirmed directly (not just theoretically) that the `none` vs.
`atanh`/`logit` transform gap grows monotonically as the true value
approaches a boundary (holding n fixed), and shrinks as n grows (holding
target fixed) -- a clean, textbook confirmation using data we already
had. But the grid tops out at `target=0.8` for every boundary-sensitive
measure; we don't know whether `n=100` is genuinely safe near the *true*
boundary (`0.9`+) or only safe up to `0.8` specifically, because we've
never tested closer than that. This is a concrete, answerable gap, not
a vague one.

**3. Error/classification codes -- do they actually predict anything?**
The project has a real taxonomy already (`H_unknown`, `H_error`,
`D1_atanh_boundary`, `D2_logit_boundary`, `F_convergence`,
`B1_boundary_estimate`, `A_estimate_na`), and it's not just cosmetic --
`D`-class codes concentrate exactly where boundary theory predicts
(small n, large target) for some measures, but a subset (`gk_lambda`)
turned out to reflect a different mechanism (rare per-replicate
degenerate draws under one specific transform) masquerading under the
same code. The taxonomy is useful but not yet fully validated
measure-by-measure.

**4. Do `test_assumptions` failures predict coverage/AE better than raw
DGP parameters do?**
Checked directly for the one family with real, non-placeholder tests
(`mcc_*`): assumption failure does correlate with worse `AE` (roughly
3-4x), but a simple linear model shows DGP parameters (`K`, `n`) and
assumption flags explain almost exactly the same, modest amount of
variance (`R²≈0.08` each, `R²≈0.10` combined) -- largely redundant with
each other, and neither explains most of what's actually driving `AE`.
Also found and fixed a real bug in the assumption-testing machinery
itself (data-dependent tests silently returning `N/A` due to a missing
argument) and a design ambiguity in how significance-test and
effect-size verdicts get combined into one verdict -- both now
resolved, but the underlying "does this framework tell us anything new"
question is still open for the majority of measures, which have no
tests defined for them at all.

**5. How much class imbalance does each measure tolerate, and does that
matter for real applications (e.g. rare-disease epidemiology)?**
Found a genuine, differentiated result without even extending the grid:
at the same (mild, by rare-disease standards) imbalance level, one MCC
variant fails structurally (`A_estimate_na`) on 47% of replicates while
a different variant of the *same underlying statistic* never fails at
all -- a real, actionable finding about macro- vs. micro-averaged
estimand robustness. But also found that `K=2` (binary outcomes -- the
single most epidemiologically relevant case) could never represent any
imbalance at all due to a formula bug, now fixed but not yet
re-run at scale, and that even our most extreme existing setting is
orders of magnitude milder than true rare-disease prevalence. This
raises the real question of what N and K range would be needed to say
anything about that regime at all, and whether that's actually in scope.

## The open question we want the next conversation to help answer

Given all of the above, the campaign clearly *works* -- it has found and
fixed real bugs, and produced real, useful characterizations. But there's
an unresolved tension between:
- Treating this as a **finite, closeable QA process** (verify each cell,
  document each finding, converge to a "done" state), vs.
- Treating it as an **open-ended research question** (statistical
  power, multiple testing, clustering DGP conditions, modeling AE as a
  function of everything) that could expand indefinitely without a
  clear stopping point.

We deliberately did *not* start building PCA/clustering/general linear
models of the whole simulation this session, on the judgment that we
kept answering specific questions faster by just asking them directly
than any general-purpose tool would have found them. Whether that
judgment holds as the project matures, and how other groups doing
similar large-scale coverage-probability verification (in statistics
software validation, or clinical trial simulation, or elsewhere) have
drawn this line, seems like the right place to start.
