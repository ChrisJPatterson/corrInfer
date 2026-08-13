# ═══════════════════════════════════════════════════════════════════════════
# SHIP-STAMP: 20260812-r6
# stage0_test_assertions.R — assertions on test(), the hypothesis-test layer
#
# WHY THIS FILE EXISTS
#   Until 0.31.40 there were THREE definitions of test.corr_fit in R/, at
#   01_corrInfer_core.R:919, 02_corrInfer_inference.R:325 and
#   03_corrInfer_cramers_v.R:712. With no Collate: field R sourced R/
#   alphabetically, so the 03 copy won. Nothing in the suite could have
#   detected this: an installed package has ONE binding for an S3 method
#   whether the source defined it once or ten times, so the collision is
#   invisible to any check that runs against the installed library -- which
#   is every Stage 0 check, by design.
#
#   The collision is therefore guarded two ways, in two places:
#
#     (a) source hygiene -- one definition per S3 method in R/, enforced by
#         the build gate BEFORE install, where the duplicates are still
#         visible. That check belongs to the gate, not to Stage 0.
#
#     (b) BEHAVIOURAL FINGERPRINT -- this file. The three definitions were
#         not a nested chain; they disagreed on specific, identified cells.
#         Pinning those cells means that if a future edit reinstates any of
#         the other two, or "improves" the survivor by adopting the design
#         that looks more principled in the source, Stage 0 fails loudly.
#
# WHAT THE THREE DEFINITIONS DISAGREED ON (measured, 0.31.40, identical fits)
#
#   Ten of fourteen measures agreed exactly across all three. The four that
#   did not are the [0,1] family, and the disagreement splits by NULL:
#
#     null = 0     cramers_v, gk_lambda, gk_tau, theil_u
#         02 computes (logit(V) - logit(0)) / .z_se. logit(0) is -Inf, so
#         the statistic is +Inf and the p-value is EXACTLY 0.0 -- at the one
#         null the Stage P campaign has to certify. Not "small": zero.
#         01 divides an atanh numerator by a logit .z_se, giving a finite
#         but meaningless 5.04e-02 for cramers_v.
#         03 is correct: chi-squared at the null, original-scale Wald away
#         from it.
#
#     null = 0.5   auc_delong, harrell_c, uno_c
#         These declare .z_transform = "logit" with a non-NA .z_se and are
#         absent from 03's BOUNDED_01 literal, so 03 takes the atanh branch.
#         harrell_c: p = 7.06e-02 where the scale-consistent logit statistic
#         gives 5.83e-07. Five orders of magnitude, anti-conservative.
#         02 is correct here. Owned by OPEN-22, registered as xfail.
#
#   So neither surviving definition is uniformly right. The merge preserved
#   03 verbatim (behaviour-neutral, proven bit-identical over 153 cells) and
#   left the correctness fix to OPEN-22, so that a numeric difference in the
#   merge commit would have exactly one candidate cause.
#
# ASSERTION STYLE
#   These are INDICATORS (reference 1, tolerance 1e-12), not pinned p-values.
#   The tolerance is nominal, not a margin: the observed value is 0 or 1
#   exactly, so 1e-12 and 0 accept and reject identically. It is positive
#   because the truth registry rejects a non-positive tolerance -- a rule
#   worth keeping, since a zero tolerance on a MEASURED quantity is a check
#   that can only pass by accident. A
#   pinned p-value to eight digits is brittle across R versions and BLAS
#   builds, and would fail for reasons unrelated to the defect it guards.
#   An indicator states the property that must hold -- "the p-value at the
#   null is not identically zero", "the scale label is chi2" -- and fails
#   only when that property is violated.
# ═══════════════════════════════════════════════════════════════════════════


# ── helpers: extract one field from a test() result, robustly ──────────────
# Deliberately NOT reusing a package internal.
s0_test_field <- function(fit, null, field) {
  r <- tryCatch(test(fit, null = null), error = function(e) NULL)
  if (is.null(r)) return(NA_real_)
  v <- r[[field]]
  if (is.null(v) || length(v) != 1L) return(NA_real_)
  v
}

# Indicator: is the p-value at this null strictly positive and finite?
# Returns 1 for "yes", 0 for "no", NA if the test could not be run.
s0_p_nonzero <- function(fit, null = 0) {
  p <- suppressWarnings(as.numeric(s0_test_field(fit, null, "p_value")))
  if (!isTRUE(is.finite(p))) return(NA_real_)
  as.numeric(p > 0)
}

# Indicator: does test() report the expected scale label?
s0_scale_is <- function(fit, null, expected) {
  s <- tryCatch(test(fit, null = null)$scale, error = function(e) NULL)
  if (is.null(s) || length(s) != 1L) return(NA_real_)
  as.numeric(identical(as.character(s), expected))
}


# ═══════════════════════════════════════════════════════════════════════════
# CLASS 1 — the p-value at the null must not be identically zero
#
# This is the assertion that would have caught the 02 definition. It is not
# a tolerance question: the failing value is exactly 0.0, because pnorm(-Inf)
# is exactly 0. Any measure whose null sits at a boundary of its transform
# is exposed, so all four are asserted, not one representative.
# ═══════════════════════════════════════════════════════════════════════════

s0_assert("TEST-NULL0-NONZERO-CRAMERS-V", "cramers_v", "p_value", "tab_3x3_a",
  reference = 1, tolerance = 1e-12, provenance = "identity",
  source_ref = "p-value at null=0 must be > 0; logit(0)=-Inf gives exactly 0",
  expr = quote(s0_p_nonzero(
    corr(tab = fxs("tab_3x3_a"), measure = "cramers_v"), null = 0)))

s0_assert("TEST-NULL0-NONZERO-GK-LAMBDA", "gk_lambda", "p_value", "tab_3x3_a",
  reference = 1, tolerance = 1e-12, provenance = "identity",
  source_ref = "p-value at null=0 must be > 0; logit(0)=-Inf gives exactly 0",
  expr = quote(s0_p_nonzero(
    corr(tab = fxs("tab_3x3_a"), measure = "gk_lambda"), null = 0)))

s0_assert("TEST-NULL0-NONZERO-GK-TAU", "gk_tau", "p_value", "tab_3x3_a",
  reference = 1, tolerance = 1e-12, provenance = "identity",
  source_ref = "p-value at null=0 must be > 0; logit(0)=-Inf gives exactly 0",
  expr = quote(s0_p_nonzero(
    corr(tab = fxs("tab_3x3_a"), measure = "gk_tau"), null = 0)))

s0_assert("TEST-NULL0-NONZERO-THEIL-U", "theil_u", "p_value", "tab_3x3_a",
  reference = 1, tolerance = 1e-12, provenance = "identity",
  source_ref = "p-value at null=0 must be > 0; logit(0)=-Inf gives exactly 0",
  expr = quote(s0_p_nonzero(
    corr(tab = fxs("tab_3x3_a"), measure = "theil_u"), null = 0)))


# ═══════════════════════════════════════════════════════════════════════════
# CLASS 2 — Cramer's V at the null uses the chi-squared test, not a Wald z
#
# The 03 definition routes null == 0 to pchisq on .chi2_pop * .n_eff with
# .df_chi. This is the only place in the package where the null distribution
# is not Gaussian, so it is also the only assertion that would notice a
# consolidation that flattened every branch onto pnorm.
# ═══════════════════════════════════════════════════════════════════════════

s0_assert("TEST-NULL0-SCALE-CHI2-CRAMERS-V", "cramers_v", "scale", "tab_3x3_a",
  reference = 1, tolerance = 1e-12, provenance = "identity",
  source_ref = "test(cramers_v, null=0) reports scale 'chi2' (pchisq branch)",
  expr = quote(s0_scale_is(
    corr(tab = fxs("tab_3x3_a"), measure = "cramers_v"), 0, "chi2")))


# ═══════════════════════════════════════════════════════════════════════════
# CLASS 3 — the statistic's scale must match the scale of the SE it divides
#
# OPEN-22. .z_se for the concordance measures is logit arithmetic: for
# harrell_c, .se / (p(1-p)) reproduces .z_se to twelve digits while the
# atanh derivative is off by a factor of 2.58. test() nevertheless forms an
# atanh numerator over it, because BOUNDED_01 is a hardcoded three-name
# literal that does not include these measures.
#
# This assertion FAILS at 0.31.40 and is registered in stage0_xfail.R. It is
# written now, failing, rather than deferred until the fix -- an assertion
# written after the fix can only confirm what its author already believes.
# ═══════════════════════════════════════════════════════════════════════════

s0_assert("TEST-NULL05-SCALE-LOGIT-HARRELL", "harrell_c", "scale", "surv_se",
  reference = 1, tolerance = 1e-12, provenance = "identity",
  source_ref = "statistic scale must match .z_transform; .z_se is logit (OPEN-22)",
  expr = quote(s0_scale_is(
    corr(list(fxs("surv_se")$time, fxs("surv_se")$status,
              fxs("surv_se")$risk), measure = "harrell_c"), 0.5, "logit")))

# ═══════════════════════════════════════════════════════════════════════════
# CLASS 4 — the exact Pearson interval  [0.31.41]
#
# `exact` inverts Fisher's (1915) density, whose kernel is
# 2F1(1/2, 1/2; n-1/2; (1+rho*r)/2). The package computes that term by a
# power series specialised to a = b = 1/2, rather than depending on hypergeo
# (which needs elliptic + deSolve + MASS, and LONI's R 4.5.0 hardcodes
# /usr/bin/gcc, which does not exist on the compute nodes).
#
# A hand-rolled special function needs an INDEPENDENT reference, or the suite
# only confirms that the series agrees with itself. The four reference values
# below come from scipy.special.hyp2f1 -- a different implementation, a
# different language -- and were also reproduced by hypergeo 1.2.14 during
# development. That places them in the `independent` provenance tier.
# ═══════════════════════════════════════════════════════════════════════════

# The (c, z) pairs ARE this assertion's inputs, so they are a registered
# fixture like any other. Naming a fixture that does not exist made the
# registry refuse to write and gated the build -- correctly.
tr_fixture("f21_grid", list(cc = c(3.5, 9.5, 29.5, 199.5),
                            z  = c(0.4, 0.8, 0.95, 0.6)))

s0_assert("F21-SERIES-C3.5-Z0.4", "pearson", "hyp2f1", "f21_grid",
  reference = 1.031966319714866, tolerance = 1e-12, provenance = "independent",
  source_ref = "scipy.special.hyp2f1(0.5, 0.5, 3.5, 0.4)",
  expr = quote(corrInfer:::.f21_half(fxs("f21_grid")$cc[1], fxs("f21_grid")$z[1])))

s0_assert("F21-SERIES-C9.5-Z0.8", "pearson", "hyp2f1", "f21_grid",
  reference = 1.023187302115037, tolerance = 1e-12, provenance = "independent",
  source_ref = "scipy.special.hyp2f1(0.5, 0.5, 9.5, 0.8)",
  expr = quote(corrInfer:::.f21_half(fxs("f21_grid")$cc[2], fxs("f21_grid")$z[2])))

s0_assert("F21-SERIES-C29.5-Z0.95", "pearson", "hyp2f1", "f21_grid",
  reference = 1.008352481523058, tolerance = 1e-12, provenance = "independent",
  source_ref = "scipy.special.hyp2f1(0.5, 0.5, 29.5, 0.95)",
  expr = quote(corrInfer:::.f21_half(fxs("f21_grid")$cc[3], fxs("f21_grid")$z[3])))

s0_assert("F21-SERIES-C199.5-Z0.6", "pearson", "hyp2f1", "f21_grid",
  reference = 1.000754426811924, tolerance = 1e-12, provenance = "independent",
  source_ref = "scipy.special.hyp2f1(0.5, 0.5, 199.5, 0.6)",
  expr = quote(corrInfer:::.f21_half(fxs("f21_grid")$cc[4], fxs("f21_grid")$z[4])))

# The exact CDF at rho = 0 IS the Student t CDF on n-2 df. This is an
# analytic identity, so it holds to machine precision or the density is
# wrong -- it checks the whole chain (series, density, quadrature), not just
# the special function.
s0_assert("EXACT-CDF-NULL-EQ-STUDENT-T", "pearson", "p_value", "xy_se",
  reference = 1, tolerance = 1e-12, provenance = "identity",
  source_ref = "exact CDF at rho=0 equals pt(r*sqrt((n-2)/(1-r^2)), n-2)",
  expr = quote({
    n <- 25L; rr <- 0.42
    a <- corrInfer:::.ppearson_exact(rr, 0, n)
    b <- pt(rr * sqrt((n - 2)/(1 - rr^2)), df = n - 2)
    as.numeric(abs(a - b) < 1e-10)
  }))

# The exact interval must NOT be reproducible by a Wald rebuild from .z_se.
# If it ever is, either the branch stopped running or someone "simplified"
# it into the Fisher-z path -- and .ci_method would still say "exact",
# which is precisely the silent-substitution signature.
s0_assert("EXACT-CI-NOT-WALD", "pearson", "ci", "xy_se",
  reference = 1, tolerance = 1e-12, provenance = "identity",
  source_ref = "exact interval is asymmetric; Wald rebuild must differ",
  expr = quote({
    fx <- fxs("xy_se")
    f  <- corr(list(fx$x, fx$y), measure = "pearson", method = "exact")
    w  <- tanh(atanh(f$.estimate) + c(-1, 1) * qnorm(0.975) * f$.z_se)
    as.numeric(identical(f$.method, "exact") &&
               identical(f$.ci_method, "exact") &&
               max(abs(c(f$.ci_lower, f$.ci_upper) - w)) > 1e-6)
  }))
