# Stage 0 — First Run Findings

**Date:** 2026-07-30 · **Package:** sourced from `/mnt/project`, 27/27 files clean
**Assertions:** 26 · **Pass:** 24 · **Error:** 2 · **Runtime:** seconds, no cluster

---

## Result

| Tier | Pass | Error |
|---|---|---|
| T2 identity (exact relations) | 10 / 10 | 0 |
| T3 independent implementation | 14 / 16 | 2 |

All ten identity assertions pass exactly (≤1e-10): MCC-on-2×2 = φ, Cramér's V = |φ|,
Spearman = Pearson-on-ranks, point-biserial = Pearson-with-0/1, η² = r_pb²,
MCC(diagonal) = 1, V(independent) = 0, κ(independent) = 0, dCor(x,x) = 1,
partial r with an orthogonal control ≈ marginal r.

That is a strong result: the core estimators are computing what they claim.

---

## Finding 1 — `yule_q` and `yule_y` are unconditionally broken

**Severity: high. Reproducible on every call.**

`03_corrInfer_tetrachoric.R` lines 539 and 666 call

```r
.post_process_fit(fit, test_assumptions_arg = test_assumptions, ...)
```

but `corr_yule_q()` (line 470) and `corr_yule_y()` do **not** declare
`test_assumptions` in their signatures — unlike `corr_tetrachoric()` (line 317),
which does. Both functions therefore raise `object 'test_assumptions' not found`
on every invocation, for every input.

Verified across three different 2×2 tables: 6/6 calls error.

**Fix:** add `test_assumptions = FALSE, alpha_assumptions = 0.05` to both
signatures, matching `corr_tetrachoric()`.

**Why 40,025 Monte Carlo cells never caught this:** `yule_q`, `yule_y`, and
`tetrachoric` appear **nowhere in the manifest**. Three dispatcher-exposed measures
have zero simulation coverage. `tetrachoric` additionally rejects the manifest's
standard `method=` vocabulary (it accepts only `"ML"` / `"bootstrap"`).

This is the Stage 0 argument in miniature: a defect that no amount of coverage
simulation could find, located in seconds, because reference checking tests *the
measure list* rather than *the manifest*.

---

## Finding 2 — `ccc` uses unbiased moments; Lin (1989) defines it with biased

**Severity: low, but must be documented — it is an estimand definition, not a bug.**

| | value |
|---|---|
| Lin 1989 (biased, 1/n) | 0.8334721180 |
| Unbiased (n−1) | 0.8350123441 |
| **Package** | **0.8350123441** (exact match) |

Divergence is O(1/n): 1.5×10⁻³ at n = 40. Both converge to the same population
CCC, so this is not an asymptotic problem. But it means the package's finite-sample
estimand differs slightly from the textbook definition and from implementations that
follow Lin directly.

**Action:** record the convention in the truth registry and confirm
`generate_dgps.R`'s CCC truth function targets the same quantity. Worth checking
against the open `ccc` coverage cells (54, mid-investigation) — the magnitude is
small relative to a typical SE, so this is a lead to rule in or out, not an
explanation.

---

## Finding 3 — `dcor` implements the bias-corrected U-statistic, and it is *signed*

**Severity: high. Strong root-cause lead for the open `dcor` coverage collapse.**

The package matches the **bias-corrected (U-statistic) distance correlation**
exactly (Δ = 0.0e+00), not the classical V-statistic of Székely, Rizzo & Bakirov
(2007):

| | value |
|---|---|
| Classical V-statistic dCor | 0.5584875330 |
| **Package** | **0.5088518261** |
| Signed √(U-statistic) | **0.5088518261** (exact match) |

These are materially different estimators:

- Classical dCor is a V-statistic, lies in **[0, 1]**, and is **positively biased**
  under independence.
- Bias-corrected dCor² is a U-statistic with **E = 0 exactly** under independence,
  so it is **signed** and negative roughly half the time.

Measured at exact independence, n = 50, 300 replicates:

- bias-corrected dCor² is **negative in 62%** of samples
- package estimates range **[−0.2120, 0.4306]**, median **−0.0802**

**The package returns negative "correlations."** Any downstream logic assuming a
[0,1] support — a logit transform, a boundary clamp, or a truth function computing
the classical population dCor — will be wrong at exactly the condition every
`dcor` cell in the manifest uses.

**Direct coverage measurement** (asymptotic CI, truth = 0, n = 50, 400 reps):

- empirical coverage **90.5%** vs nominal 95%
- **9.5%** of intervals lie entirely *above* zero
- **0.0%** lie entirely below

The miss is completely one-sided. That is the signature of a right-skewed sampling
distribution paired with a symmetric Wald interval — consistent with the null limit
being a centred weighted sum of chi-squares rather than a normal.

**Honest scope:** this reproduces clear, mechanistically-explained *undercoverage*.
It does not by itself reproduce a total collapse, so it is a strong lead rather than
a closed case. Next checks, in order: (1) what truth value `generate_dgps.R` supplies
for `dependency=independence`; (2) whether the `permutation` path inverts a test into
an interval at all; (3) whether any transform or clamp assumes non-negative support.

---

## Coverage gap in the assertion suite

19 of 32 dispatcher measures currently have an assertion. Not yet covered:
`gk_tau`, `tetrachoric`, `polychoric`, `polyserial`, `biserial`, `rank_biserial`,
`eta`, `semi_partial_r`, `tau_c`, `hoeffding_d`, `auc_delong`, `harrell_c`, `uno_c`.

All are addressable — `hoeffding_d`, `tau_c`, `biserial`, and `rank_biserial` have
straightforward independent implementations; `auc_delong` has an exact
Mann–Whitney identity (AUC = U/(n₁n₂)) that belongs in T2; the latent-correlation
measures need either a published worked example (T1) or a bivariate-normal
recovery check (T4 pilot).

**No standard errors are asserted yet.** Every current assertion targets the point
estimate. SE assertions are the higher-value half of Stage 0 — they are what
separates an SE bug from an interval bug — and should come next, starting with the
measures that have closed-form SEs (Fisher z, Fleiss κ, DeLong AUC).

---

## Recommended order from here

1. Fix `yule_q` / `yule_y` signatures; re-run — 26/26.
2. Decide whether `yule_*` and `tetrachoric` belong in the manifest at all. If they
   are shipped measures, they need cells; if not, they should be marked
   `structurally excluded` with a reason rather than silently untested.
3. Resolve the `dcor` estimand question before adding any `dcor` DGP conditions —
   the ρ-ladder and non-monotone families are meaningless until it is settled which
   estimator is being targeted.
4. Extend assertions to the remaining 13 measures.
5. Add SE assertions.
6. Only then deploy the h_norm K≥3 fix and start Stage 1.
