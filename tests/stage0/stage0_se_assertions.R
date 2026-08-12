# ═══════════════════════════════════════════════════════════════════════════
# stage0_se_assertions.R — OPEN-4: assertions on STANDARD ERRORS
#
# WHY THIS FILE EXISTS
#   Every assertion in stage0_assertions.R tests a point ESTIMATE. That
#   leaves the whole inference layer untested at Stage 0: an SE bug and an
#   estimator bug both surface downstream as one undifferentiated coverage
#   failure, and neither can be told from a DGP/truth error. This file
#   separates them.
#
# WHY THE FIRST CLASS NEEDS NO REFERENCE VALUE
#   The delta method fixes the relation between .se (raw scale) and .z_se
#   (transformed scale) EXACTLY. It is an identity, not an approximation:
#
#       .z_se  ==  .se * |dg/dtheta|   evaluated at theta = .estimate
#
#           g = atanh :  dg/dr = 1 / (1 - r^2)
#           g = logit :  dg/dp = 1 / (p (1 - p))
#           g = none  :  dg/dt = 1
#
#   Nothing external is needed and nothing can be misremembered, which makes
#   this Tier 2 (identity) — the strongest tier available without a published
#   worked example. A violation is unambiguously a package bug.
#
#   Critically, this class catches bugs that coverage simulation CANNOT. If
#   ci() is built from a different stored quantity than .se, the interval can
#   cover correctly at the nominal rate while .se is wrong by a constant
#   factor. Phase P would report such a cell as passing.
#
# APPEND TO stage0_assertions.R, or source it immediately after.
# Requires ind_delta_deriv() (below) and the s0_assert() harness.
# ═══════════════════════════════════════════════════════════════════════════


# ── independent helper: the transform derivative ───────────────────────────
# Deliberately NOT reusing any package internal. Three lines of calculus.
ind_delta_deriv <- function(transform, theta) {
  switch(as.character(transform),
    atanh = 1 / (1 - theta^2),
    logit = 1 / (theta * (1 - theta)),
    none  = 1,
    NA_real_)
}

# Observed quantity for the identity class: the ratio of stored .z_se to the
# value the delta method requires. Reference is exactly 1. Returns NA (which
# s0_assert records as "error", not a silent pass) when either SE field is
# absent, so an unmaterialised SE is reported rather than skipped.
s0_se_ratio <- function(fit) {
  se  <- suppressWarnings(as.numeric(fit$.se)[1])
  zse <- suppressWarnings(as.numeric(fit$.z_se)[1])
  d   <- ind_delta_deriv(fit$.z_transform, fit$.estimate)
  if (!isTRUE(is.finite(se)) || !isTRUE(is.finite(zse)) || !isTRUE(is.finite(d)))
    return(NA_real_)
  if (!isTRUE(is.finite(se * d)) || isTRUE(se * d == 0)) return(NA_real_)
  zse / (se * d)
}

# ── fixtures specific to SE assertions ─────────────────────────────────────
set.seed(20260731)
.se_x <- rnorm(80); .se_y <- 0.7 * .se_x + sqrt(1 - 0.49) * rnorm(80)
tr_fixture("xy_se",   list(x = .se_x, y = .se_y))
tr_fixture("xy_se_ord", list(x = as.integer(cut(.se_x, 4)),
                             y = as.integer(cut(.se_y, 5))))
tr_fixture("xy_se_bin", list(x = as.integer(.se_x > 0), y = .se_y))
.se_t <- rexp(80)
local({
  set.seed(20260805)
  .g <- as.integer(cut(rnorm(120), 3))
  tr_fixture("y_grp", list(y = rnorm(120) + 0.8*.g, g = .g))
})
tr_fixture("surv_se", list(time = .se_t, status = rep(1L, 80),
                           risk = rnorm(80) + 0.8 * log(.se_t)))

fxs <- function(n) tr_get(n)


# ═══════════════════════════════════════════════════════════════════════════
# TIER 2 — DELTA-METHOD IDENTITY BETWEEN .se AND .z_se
# reference is exactly 1 for every measure; tolerance is machine-level
# ═══════════════════════════════════════════════════════════════════════════

.SE_ID_TOL <- 1e-8

.se_identity <- function(id, measure, fixture, expr) {
  s0_assert(id, measure, "se", fixture,
    reference  = 1,
    tolerance  = .SE_ID_TOL,
    provenance = "identity",
    source_ref = "delta method: .z_se == .se * |dg/dtheta| at theta = .estimate",
    expr       = expr)
}

.se_identity("SE-ID-PEARSON", "pearson", "xy_se",
  quote(s0_se_ratio(corr(list(fxs("xy_se")$x, fxs("xy_se")$y), measure = "pearson"))))

.se_identity("SE-ID-SPEARMAN", "spearman", "xy_se",
  quote(s0_se_ratio(corr(list(fxs("xy_se")$x, fxs("xy_se")$y),
                         measure = "spearman", method = "Hawkins"))))

.se_identity("SE-ID-TAU-B", "tau_b", "xy_se_ord",
  quote(s0_se_ratio(corr(list(fxs("xy_se_ord")$x, fxs("xy_se_ord")$y),
                         measure = "tau_b", method = "delta"))))

.se_identity("SE-ID-SOMERS-D", "somers_d", "xy_se_ord",
  quote(s0_se_ratio(corr(list(fxs("xy_se_ord")$x, fxs("xy_se_ord")$y),
                         measure = "somers_d", method = "delta"))))

.se_identity("SE-ID-BLOMQVIST", "blomqvist", "xy_se",
  quote(s0_se_ratio(corr(list(fxs("xy_se")$x, fxs("xy_se")$y), measure = "blomqvist"))))

.se_identity("SE-ID-CCC", "ccc", "xy_se",
  quote(s0_se_ratio(corr(list(fxs("xy_se")$x, fxs("xy_se")$y), measure = "ccc"))))

.se_identity("SE-ID-POINT-BISERIAL", "point_biserial", "xy_se_bin",
  quote(s0_se_ratio(corr(list(fxs("xy_se_bin")$x, fxs("xy_se_bin")$y),
                         measure = "point_biserial"))))

.se_identity("SE-ID-RANK-BISERIAL", "rank_biserial", "xy_se_bin",
  quote(s0_se_ratio(corr(list(fxs("xy_se_bin")$x, fxs("xy_se_bin")$y),
                         measure = "rank_biserial"))))

.se_identity("SE-ID-MCC", "mcc", "tab_3x3_a",
  quote(s0_se_ratio(corr(conf_mat = fx("tab_3x3_a"), measure = "mcc"))))

.se_identity("SE-ID-KAPPA", "kappa", "tab_3x3_a",
  quote(s0_se_ratio(corr(tab = fx("tab_3x3_a"), measure = "kappa", method = "delta"))))

.se_identity("SE-ID-YULE-Q", "yule_q", "tab_2x2_a",
  quote(s0_se_ratio(corr(tab = fx("tab_2x2_a"), measure = "yule_q"))))

.se_identity("SE-ID-YULE-Y", "yule_y", "tab_2x2_a",
  quote(s0_se_ratio(corr(tab = fx("tab_2x2_a"), measure = "yule_y"))))

.se_identity("SE-ID-POLYCHORIC", "polychoric", "xy_se_ord",
  quote(s0_se_ratio(corr(list(fxs("xy_se_ord")$x, fxs("xy_se_ord")$y),
                         measure = "polychoric"))))

.se_identity("SE-ID-PARTIAL-R", "partial_r", "xyz_cont",
  quote(s0_se_ratio(corr(list(fx("xyz_cont")$x, fx("xyz_cont")$y, fx("xyz_cont")$z),
                         measure = "partial_r"))))

# ── logit-transform measures ───────────────────────────────────────────────
# These are the ones that currently fail. Registered deliberately: an
# assertion that is expected to FAIL is how the fix gets verified, and
# suppressing it would be the "documented" mislabelling OPEN_ITEMS warns of.
# Observed ratios at 0.31.14 (n = 80): harrell_c 0.2500, uno_c 0.2500,
# dcor 0.4070. The first two are an exact factor of 4 -- deterministic, not
# numerical. dcor is not a clean factor and is tracked separately as OPEN-2.

.se_identity("SE-ID-DCOR", "dcor", "xy_se",
  quote(s0_se_ratio(corr(list(fxs("xy_se")$x, fxs("xy_se")$y), measure = "dcor"))))

.se_identity("SE-ID-HARRELL-C", "harrell_c", "surv_se",
  quote(s0_se_ratio(corr(list(fxs("surv_se")$time, fxs("surv_se")$status,
                              fxs("surv_se")$risk), measure = "harrell_c"))))

.se_identity("SE-ID-UNO-C", "uno_c", "surv_se",
  quote(s0_se_ratio(corr(list(fxs("surv_se")$time, fxs("surv_se")$status,
                              fxs("surv_se")$risk), measure = "uno_c"))))


# ═══════════════════════════════════════════════════════════════════════════
# TIER 2 — .se AND ci() MUST AGREE
# Independent of the identity above: ci() may be built from a different
# stored quantity than .se, in which case the interval can be correct while
# .se is wrong. Compares the CI half-width against z * .se on the raw scale.
# Only applied where transform == "none", since a transformed CI is not a
# symmetric z * se interval and the comparison would not be an identity.
# ═══════════════════════════════════════════════════════════════════════════

s0_ci_se_ratio <- function(fit, alpha = 0.05) {
  se <- suppressWarnings(as.numeric(fit$.se)[1])
  v  <- suppressWarnings(as.numeric(ci(fit)))
  v  <- v[is.finite(v)]
  if (!isTRUE(is.finite(se)) || se <= 0 || length(v) < 2L) return(NA_real_)
  ((max(v) - min(v)) / (2 * qnorm(1 - alpha/2))) / se
}

# ═══════════════════════════════════════════════════════════════════════════
# TIER 2 — .se AND ci() MUST AGREE ON THE RAW SCALE
#
# Independent of the delta-method identity above: ci() may be built from a
# different stored quantity than .se, in which case the interval can be
# correct while .se is wrong. On the raw scale the relation is exact —
# the half-width must equal z_{1-alpha/2} * .se.
#
# HISTORY, because the first version of this was wrong and the error is
# instructive. It called corr(..., transform = "none") and then bare ci(f),
# and got an interval whose midpoint sat ~0.3 SE below .estimate. That looked
# like a live transform bug and was quarantined pending a decision on whether
# transform= applies at fit time or at CI time.
#
# It applies at FIT time. `transform=` fixes the scale the fit stores its
# interval on; the axis for re-deriving on another scale is ci(fit, scale=),
# which is exactly what the simulation harness uses (.ci_with_transform).
# Bare ci(f) returned the stored atanh-scale interval, correctly. The
# assertion was a test specification error, not a package defect — measured
# ratio via ci(scale="none") is 1.000000000000000.
#
# Worth keeping the note: an assertion that fails for a plausible-looking
# reason is the most expensive kind of wrong, because it manufactures a bug
# report against working code.
# ═══════════════════════════════════════════════════════════════════════════

s0_ci_se_ratio <- function(fit, alpha = 0.05) {
  se <- suppressWarnings(as.numeric(fit$.se)[1])
  v  <- tryCatch(suppressWarnings(as.numeric(ci(fit, scale = "none"))),
                 error = function(e) NA_real_)
  v  <- v[is.finite(v)]
  if (!isTRUE(is.finite(se)) || se <= 0 || length(v) < 2L) return(NA_real_)
  ((max(v) - min(v)) / (2 * qnorm(1 - alpha/2))) / se
}

s0_assert("SE-CI-PEARSON-RAW", "pearson", "se", "xy_se",
  reference = 1, tolerance = 1e-10, provenance = "identity",
  source_ref = "raw-scale CI half-width == z_{1-alpha/2} * .se",
  expr = quote(s0_ci_se_ratio(
    corr(list(fxs("xy_se")$x, fxs("xy_se")$y), measure = "pearson"))))

# Companion on a [0,1] measure with a logit transform, so the check is not
# confined to the atanh family. cramers_v is deliberately NOT used here: its
# bootstrap fit stores no .z_se (see OPEN-15).
s0_assert("SE-CI-HARRELL-RAW", "harrell_c", "se", "surv_se",
  reference = 1, tolerance = 1e-10, provenance = "identity",
  source_ref = "raw-scale CI half-width == z_{1-alpha/2} * .se",
  expr = quote(s0_ci_se_ratio(
    corr(list(fxs("surv_se")$time, fxs("surv_se")$status,
              fxs("surv_se")$risk), measure = "harrell_c"))))


# ═══════════════════════════════════════════════════════════════════════════
# TIER 2 — THE DOCUMENTED DEFAULT MUST PRODUCE USABLE INFERENCE  (OPEN-12)
# corr()'s help states method = "auto" (default) selects the recommended
# method. Asserts the contract rather than the current behaviour: these fail
# at 0.31.14 for spearman / tau_b / somers_d / gk_gamma, where "auto" is
# offered in match.arg() but never resolved.
# Observed = 1 if ci() yields a finite interval from a default-constructed
# fit, 0 otherwise.
# ═══════════════════════════════════════════════════════════════════════════

# Returns 1 if a default-constructed fit yields a finite interval, 0 if it
# fails for THE SPECIFIC REASON this assertion is about, and NA otherwise.
#
# The distinction is the whole point. An earlier version returned 0 on any
# error, which made a broken environment look exactly like the OPEN-12
# defect -- it reported 0 for pearson and ccc under a NAMESPACE that had not
# registered ci.corr_fit as an S3 method, i.e. it "detected" a bug that was
# not there. An assertion that cannot tell its target failure from its own
# breakage is worse than no assertion. NA is recorded by s0_assert() as
# "error", which gates the build, so an unrecognised failure is escalated
# rather than quietly counted as the expected one.
.S0_AUTO_SIGNATURE <- "insufficient stored quantities"

s0_auto_resolves <- function(expr) {
  f <- tryCatch(eval(expr, envir = globalenv()),
                error = function(e) structure(NA, msg = conditionMessage(e)))
  if (!inherits(f, "corr_fit")) return(NA_real_)   # construction itself failed
  v <- tryCatch(suppressWarnings(as.numeric(ci(f))),
                error = function(e) structure(NA_real_, msg = conditionMessage(e)))
  if (sum(is.finite(v)) >= 2L) return(1)
  msg <- attr(v, "msg")
  if (!is.null(msg) && grepl(.S0_AUTO_SIGNATURE, msg, fixed = TRUE)) return(0)
  NA_real_                                          # some other failure
}

.se_auto <- function(id, measure, fixture, call_expr) {
  s0_assert(id, measure, "se", fixture,
    reference = 1, tolerance = 1e-9, provenance = "identity",
    source_ref = "corr() docs: method='auto' (default) selects the recommended method",
    expr = bquote(s0_auto_resolves(quote(.(call_expr)))))
}

.se_auto("SE-AUTO-PEARSON", "pearson", "xy_se",
  quote(corr(list(fxs("xy_se")$x, fxs("xy_se")$y), measure = "pearson")))
.se_auto("SE-AUTO-SPEARMAN", "spearman", "xy_se",
  quote(corr(list(fxs("xy_se")$x, fxs("xy_se")$y), measure = "spearman")))
.se_auto("SE-AUTO-TAU-B", "tau_b", "xy_se_ord",
  quote(corr(list(fxs("xy_se_ord")$x, fxs("xy_se_ord")$y), measure = "tau_b")))
.se_auto("SE-AUTO-SOMERS-D", "somers_d", "xy_se_ord",
  quote(corr(list(fxs("xy_se_ord")$x, fxs("xy_se_ord")$y), measure = "somers_d")))
.se_auto("SE-AUTO-GK-GAMMA", "gk_gamma", "xy_se_ord",
  quote(corr(list(fxs("xy_se_ord")$x, fxs("xy_se_ord")$y), measure = "gk_gamma")))
.se_auto("SE-AUTO-CCC", "ccc", "xy_se",
  quote(corr(list(fxs("xy_se")$x, fxs("xy_se")$y), measure = "ccc")))


# ═══════════════════════════════════════════════════════════════════════════
# TIER 2 — delta vs delta_quad: two implementations, one estimand
#
# "delta" (Tamura et al. 2025) and "delta_quad" (Itaya et al. 2025) compute
# the SAME asymptotic variance by different routes:
#
#     Var = grad^T phi(pi) grad / n,     phi(pi) = diag(pi) - pi pi^T
#
#   delta_quad : materialises phi as a K^2 x K^2 matrix, two matrix products
#   delta      : uses the identity  d^T phi d = sum(pi d^2) - (sum(pi d))^2
#
# So they are one number computed two ways. That makes this the strongest
# check available: an error in either breaks the identity, and neither can be
# silently wrong unless the other is wrong in exactly the same way.
#
# This is ALSO the reason delta_quad is retained rather than deleted once
# delta exists. It is no longer meant for campaign use -- the two are aliases
# by construction and must never both appear as manifest strata -- but an
# independent second implementation is only useful while it stays
# independent. Deleting it would make this assertion vacuous.
#
# Tolerance is 1e-12, not machine epsilon: the routes accumulate floating
# point differently (one matrix product vs two reductions), so demanding bit
# equality would fail spuriously on a different BLAS. Measured worst relative
# difference was 5.107e-16 over 54 tables, identical on R 4.3.3 and R 4.5.0.
# ═══════════════════════════════════════════════════════════════════════════

s0_delta_ratio <- function(tab, estimand) {
  a <- corr_mcc(conf_mat = tab, estimand = estimand, method = "delta_quad", warn = FALSE)
  b <- corr_mcc(conf_mat = tab, estimand = estimand, method = "delta",      warn = FALSE)
  sa <- suppressWarnings(as.numeric(a$.se)[1])
  sb <- suppressWarnings(as.numeric(b$.se)[1])
  if (!isTRUE(is.finite(sa)) || !isTRUE(is.finite(sb)) || sa <= 0) return(NA_real_)
  sb / sa
}

# Weighted: "delta" uses the explicit quadratic form because the sandwich
# covariance is not multinomial. Asserting equality here confirms that the
# weighted path really is shared and has not silently diverged -- the case
# where the O(K^2) shortcut would be WRONG if it were applied.
s0_delta_ratio_w <- function(df, wts) {
  a <- corr_mcc(data = df, truth = "truth", pred = "pred", w = wts,
                method = "delta_quad", warn = FALSE)
  b <- corr_mcc(data = df, truth = "truth", pred = "pred", w = wts,
                method = "delta",      warn = FALSE)
  sa <- suppressWarnings(as.numeric(a$.se)[1])
  sb <- suppressWarnings(as.numeric(b$.se)[1])
  if (!isTRUE(is.finite(sa)) || !isTRUE(is.finite(sb)) || sa <= 0) return(NA_real_)
  sb / sa
}

tr_fixture("tab_5x5_delta",
           matrix(c(52, 6, 4, 3, 2,   5,48, 7, 4, 3,   4, 6,50, 5, 4,
                    3, 5, 6,46, 7,    2, 4, 5, 6,44), 5, 5, byrow = TRUE))

local({
  set.seed(20260803)
  tr <- sample(1:3, 300, TRUE)
  pr <- ifelse(runif(300) < 0.72, tr, sample(1:3, 300, TRUE))
  tr_fixture("mcc_weighted", list(df = data.frame(truth = tr, pred = pr),
                                  w  = runif(300, 0.5, 2)))
})

for (.est in c("miM_star", "maM", "miM")) {
  local({
    e <- .est
    s0_assert(paste0("MCC-DELTA-EQUIV-", toupper(sub("_", "-", e))),
      "mcc", "se", "tab_5x5_delta",
      reference  = 1,
      tolerance  = 1e-12,
      provenance = "identity",
      source_ref = "Tamura et al. (2025) Sec 3.1: d^T(diag(pi)-pi pi^T)d == sum(pi d^2) - (sum(pi d))^2",
      expr       = bquote(s0_delta_ratio(fx("tab_5x5_delta"), .(e))))
  })
}

s0_assert("MCC-DELTA-EQUIV-WEIGHTED", "mcc", "se", "mcc_weighted",
  reference  = 1,
  tolerance  = 1e-12,
  provenance = "identity",
  source_ref = "weighted sandwich covariance: delta and delta_quad must share the explicit quadratic form",
  expr       = quote(s0_delta_ratio_w(fx("mcc_weighted")$df, fx("mcc_weighted")$w)))


# ═══════════════════════════════════════════════════════════════════════════
# TIER 2 — BOOTSTRAP FITS MUST MATERIALISE A TRANSFORMED-SCALE SE (OPEN-15)
#
# Structural, not numerical: asserts that a bootstrap fit carries a finite
# .z_se, so ci(scale=) has something to re-derive from.
#
# Why this is worth an assertion rather than trusting the fix. When .z_se is
# missing, nothing throws. `.ci_with_transform()` quietly falls back to the
# stored endpoints, so ci(scale="logit") and ci(scale="none") return the same
# interval and the transform axis silently collapses. The manifest then
# enumerates one computation as two strata, and under intersection-union that
# is one result counted as two independent certifications.
#
# It was found by an alias detector, not by anything failing — which is the
# argument for pinning it here. mcc had the same gap and survived only because
# .ci_with_transform()'s fallback covers "atanh" and not "logit"; that is luck
# about which transform the measure uses, and luck should not be load-bearing.
#
# Observed = 1 if .z_se is finite, 0 otherwise. Reference 1.
# ═══════════════════════════════════════════════════════════════════════════

s0_has_z_se <- function(fit) {
  z <- suppressWarnings(as.numeric(fit$.z_se)[1])
  if (isTRUE(is.finite(z)) && z > 0) 1 else 0
}

s0_assert("SE-BOOT-ZSE-CRAMERS-V", "cramers_v", "se", "tab_3x3_a",
  reference = 1, tolerance = 1e-9, provenance = "identity",
  source_ref = "bootstrap fit must carry a finite .z_se so ci(scale=) can re-derive",
  expr = quote(s0_has_z_se(
    corr(tab = fx("tab_3x3_a"), measure = "cramers_v",
         method = "bootstrap", n_boot = 200))))

s0_assert("SE-BOOT-ZSE-MCC", "mcc", "se", "tab_3x3_a",
  reference = 1, tolerance = 1e-9, provenance = "identity",
  source_ref = "bootstrap fit must carry a finite .z_se so ci(scale=) can re-derive",
  expr = quote(s0_has_z_se(
    corr(conf_mat = fx("tab_3x3_a"), measure = "mcc",
         method = "bootstrap", n_boot = 200))))


# ── auc_delong: added 0.31.23 ──────────────────────────────────────────────
# This measure was listed in OPEN-13 as "z_se not materialised, uncheckable"
# and so escaped the identity class entirely. It was not uncheckable -- it
# carried the identical 0.5000 labelling defect as harrell_c and uno_c, and
# nothing would have caught it. An assertion that covers two of three
# instances of a defect is how the third survives a fix.
# auc_delong needs CENSORING present: it contrasts subjects who have had the
# event against those still at risk, so on fully-uncensored data there are no
# controls and it returns NA -- silently, which is a separate small defect.
# The surv_se fixture is uncensored, so this one gets its own, built as a real
# competing-time process (T_obs = min(T, C)) rather than by flagging status at
# random, which is not censoring and which broke an earlier round of coverage
# work.
local({
  set.seed(20260804)
  tt <- rexp(120); cc <- rexp(120, rate = 0.30/0.70)
  tr_fixture("surv_se_cens",
             list(time   = pmin(tt, cc),
                  status = as.integer(tt <= cc),
                  risk   = rnorm(120) + 0.8*log(tt)))
})

.se_identity("SE-ID-AUC-DELONG", "auc_delong", "surv_se_cens",
  quote(s0_se_ratio(corr(list(fxs("surv_se_cens")$time, fxs("surv_se_cens")$status,
                             fxs("surv_se_cens")$risk), measure = "auc_delong"))))


# ═══════════════════════════════════════════════════════════════════════════
# TIER 2 — BOOTSTRAP FITS OF THE SURVIVAL MEASURES (0.31.24)
#
# The delta identity applies to a bootstrap fit exactly as to an analytic one:
# .z_se must equal .se times the transform derivative, whatever produced .se.
# Its verdict is deterministic even though the resampling is not, since both
# fields come from the same fit.
#
# Worth asserting because a bootstrap branch is precisely where .z_se gets
# forgotten -- that was OPEN-15, where cramers_v and mcc bootstrap fits carried
# .z_se = NA and silently collapsed the transform axis. It also caught a real
# slip while this branch was being written: corr_auc's assembly read st$se
# rather than the local variable, so a bootstrap fit reported the ANALYTIC SE
# alongside a bootstrap .z_se, and the ratio came out 0.973 instead of 1.
#
# n_boot is small here on purpose: this checks plumbing, not precision, and
# Stage 0 runs on every build.
# ═══════════════════════════════════════════════════════════════════════════

.se_identity("SE-ID-HARRELL-BOOT", "harrell_c", "surv_se_cens",
  quote(s0_se_ratio(corr(list(fxs("surv_se_cens")$time, fxs("surv_se_cens")$status,
                              fxs("surv_se_cens")$risk),
                         measure = "harrell_c", method = "bootstrap", n_boot = 150L))))

.se_identity("SE-ID-UNO-BOOT", "uno_c", "surv_se_cens",
  quote(s0_se_ratio(corr(list(fxs("surv_se_cens")$time, fxs("surv_se_cens")$status,
                              fxs("surv_se_cens")$risk),
                         measure = "uno_c", method = "bootstrap", n_boot = 150L))))

.se_identity("SE-ID-AUC-BOOT", "auc_delong", "surv_se_cens",
  quote(s0_se_ratio(corr(list(fxs("surv_se_cens")$time, fxs("surv_se_cens")$status,
                              fxs("surv_se_cens")$risk),
                         measure = "auc_delong", method = "bootstrap", n_boot = 150L))))


# ═══════════════════════════════════════════════════════════════════════════
# TIER 2 — RESAMPLING FITS OF pearson (0.31.25)
#
# Guards the exact slip that has now occurred twice while wiring resampling
# methods: the fit assembly reading the stats object (`.se = st$se`) while the
# resampling branch updated a local variable, so the fit reported an ANALYTIC
# SE beside a RESAMPLED .z_se. corr_auc at 0.31.24 came out at ratio 0.973,
# corr_pearson here at 0.919. Nothing else caught either -- no error, no
# warning, and the CI looked plausible.
#
# Every measure wired for resampling from here gets one of these.
# ═══════════════════════════════════════════════════════════════════════════

.se_identity("SE-ID-PEARSON-BOOT", "pearson", "xy_se",
  quote(s0_se_ratio(corr(list(fxs("xy_se")$x, fxs("xy_se")$y),
                         measure = "pearson", method = "bootstrap", n_boot = 150L))))

.se_identity("SE-ID-PEARSON-JACK", "pearson", "xy_se",
  quote(s0_se_ratio(corr(list(fxs("xy_se")$x, fxs("xy_se")$y),
                         measure = "pearson", method = "jackknife"))))


# ═══════════════════════════════════════════════════════════════════════════
# TIER 2 — CROSS-MEASURE: Yule's Q == Goodman-Kruskal gamma on a 2x2
#
# A textbook identity, and free: for a 2x2 table Q = (ad-bc)/(ad+bc) IS
# Goodman-Kruskal gamma. Verified exactly (0.00e+00 to 1.1e-16 over five
# random tables).
#
# Worth asserting for two reasons. It is a genuine cross-measure check of the
# kind that caught orientation and scaling errors elsewhere in this package.
# And it is the basis on which `Hawkins` is a MEANINGFUL unimplemented method
# for yule_q -- corr_gk_gamma already has a Hawkins U-statistic SE, and if
# this identity ever stopped holding, that justification would evaporate
# silently.
# ═══════════════════════════════════════════════════════════════════════════

local({
  tb <- matrix(c(40, 10, 12, 38), 2, 2, byrow = TRUE)
  tr_fixture("tab_2x2_yule", tb)
  # expand the table to paired vectors so gk_gamma can be called on the same data
  tr_fixture("xy_2x2_yule", list(
    x = rep(c(1L,1L,2L,2L), times = c(tb[1,1], tb[1,2], tb[2,1], tb[2,2])),
    y = rep(c(1L,2L,1L,2L), times = c(tb[1,1], tb[1,2], tb[2,1], tb[2,2]))))
})

s0_assert("XM-YULEQ-EQ-GKGAMMA", "yule_q", "estimate", "tab_2x2_yule",
  reference  = 1,
  tolerance  = 1e-10,
  provenance = "identity",
  source_ref = "Yule's Q == Goodman-Kruskal gamma for a 2x2 table",
  expr = quote({
    q <- corr(tab = fx("tab_2x2_yule"), measure = "yule_q")$.estimate
    g <- corr(list(fxs("xy_2x2_yule")$x, fxs("xy_2x2_yule")$y),
              measure = "gk_gamma")$.estimate
    if (!isTRUE(is.finite(q)) || !isTRUE(is.finite(g)) || g == 0) NA_real_ else q/g
  }))


# ── ccc / blomqvist resampling (0.31.26) ───────────────────────────────────
# blomqvist gets bootstrap only. Its beta is defined by the sample MEDIANS,
# and the delete-one jackknife is inconsistent for statistics that are not
# smooth functions of the data. Measured at n = 250 against a true sampling
# SD of 0.05798952: analytic 1.0020, bootstrap 1.0793, jackknife 1.4749.
# ccc is smooth and all three are sound (0.9892 / 0.9809 / 0.9805).

.se_identity("SE-ID-CCC-BOOT", "ccc", "xy_se",
  quote(s0_se_ratio(corr(list(fxs("xy_se")$x, fxs("xy_se")$y),
                         measure = "ccc", method = "bootstrap", n_boot = 150L))))

.se_identity("SE-ID-CCC-JACK", "ccc", "xy_se",
  quote(s0_se_ratio(corr(list(fxs("xy_se")$x, fxs("xy_se")$y),
                         measure = "ccc", method = "jackknife"))))

.se_identity("SE-ID-BLOMQVIST-BOOT", "blomqvist", "xy_se",
  quote(s0_se_ratio(corr(list(fxs("xy_se")$x, fxs("xy_se")$y),
                         measure = "blomqvist", method = "bootstrap", n_boot = 150L))))


# ── partial / biserial family resampling (0.31.26) ─────────────────────────
# biserial additionally had .z_se HARDCODED to NA_real_ while declaring
# .z_transform = "atanh". That is why detect_alias_strata.R found it to be the
# one measure with BOTH axes inert -- all six strata byte-identical. With no
# .z_se, ci(scale="atanh") had nothing to re-derive from.
#
# Jackknife validity checked against the true sampling SD for each:
#   partial_r      analytic 1.0325  bootstrap 1.0218  jackknife 1.0231
#   rank_biserial  analytic 0.9999  bootstrap 0.9888  jackknife 1.0020
# Both fine. (blomqvist's was 1.4749 and was removed -- median-based.)

.se_identity("SE-ID-PARTIAL-BOOT", "partial_r", "xyz_cont",
  quote(s0_se_ratio(corr(list(fx("xyz_cont")$x, fx("xyz_cont")$y, fx("xyz_cont")$z),
                         measure = "partial_r", method = "bootstrap", n_boot = 150L))))

.se_identity("SE-ID-SEMIPARTIAL-BOOT", "semi_partial_r", "xyz_cont",
  quote(s0_se_ratio(corr(list(fx("xyz_cont")$x, fx("xyz_cont")$y, fx("xyz_cont")$z),
                         measure = "semi_partial_r", method = "bootstrap", n_boot = 150L))))

.se_identity("SE-ID-POINTBIS-BOOT", "point_biserial", "xy_se_bin",
  quote(s0_se_ratio(corr(list(fxs("xy_se_bin")$x, fxs("xy_se_bin")$y),
                         measure = "point_biserial", method = "bootstrap", n_boot = 150L))))

.se_identity("SE-ID-BISERIAL-BOOT", "biserial", "xy_se_bin",
  quote(s0_se_ratio(corr(list(fxs("xy_se_bin")$x, fxs("xy_se_bin")$y),
                         measure = "biserial", method = "bootstrap", n_boot = 150L))))

# Analytic biserial too: .z_se was hardcoded NA, so even the DEFAULT fit
# failed this identity until 0.31.26. Nothing was watching.
.se_identity("SE-ID-BISERIAL", "biserial", "xy_se_bin",
  quote(s0_se_ratio(corr(list(fxs("xy_se_bin")$x, fxs("xy_se_bin")$y),
                         measure = "biserial"))))

.se_identity("SE-ID-RANKBIS-JACK", "rank_biserial", "xy_se_bin",
  quote(s0_se_ratio(corr(list(fxs("xy_se_bin")$x, fxs("xy_se_bin")$y),
                         measure = "rank_biserial", method = "jackknife"))))


# ── polyserial / eta_sq / yule resampling (0.31.27) ────────────────────────
# eta_sq's ANALYTIC fit deliberately carries .z_se = NA: its interval comes
# from noncentral-F inversion and is asymmetric, so no single transformed SE
# describes it. Only the RESAMPLED fits are asserted for the identity.
#
# yule_q gained a REAL Hawkins, delegated to corr_gk_gamma via the exact
# Q == gamma equivalence on a 2x2 (asserted as XM-YULEQ-EQ-GKGAMMA above).
# yule_y did NOT: the coefficient of colligation is not a concordance ratio,
# so Hawkins was removed from its match.arg() rather than left hollow.

.se_identity("SE-ID-POLYSERIAL-BOOT", "polyserial", "xy_se_ord",
  quote(s0_se_ratio(corr(list(fxs("xy_se_ord")$x, fxs("xy_se_ord")$y),
                         measure = "polyserial", method = "bootstrap", n_boot = 150L))))

.se_identity("SE-ID-ETASQ-BOOT", "eta_sq", "y_grp",
  quote(s0_se_ratio(corr(list(fxs("y_grp")$y, fxs("y_grp")$g),
                         measure = "eta_sq", method = "bootstrap", n_boot = 150L))))

.se_identity("SE-ID-YULEQ-BOOT", "yule_q", "tab_2x2_yule",
  quote(s0_se_ratio(corr(tab = fx("tab_2x2_yule"), measure = "yule_q",
                         method = "bootstrap", n_boot = 200L))))

.se_identity("SE-ID-YULEQ-HAWKINS", "yule_q", "tab_2x2_yule",
  quote(s0_se_ratio(corr(tab = fx("tab_2x2_yule"), measure = "yule_q",
                         method = "Hawkins"))))

.se_identity("SE-ID-YULEY-BOOT", "yule_y", "tab_2x2_yule",
  quote(s0_se_ratio(corr(tab = fx("tab_2x2_yule"), measure = "yule_y",
                         method = "bootstrap", n_boot = 200L))))


# ═══════════════════════════════════════════════════════════════════════════
# TIER 2 — INFLUENCE SCORES .h1_A  (Stage P.1.D precondition)
#
# `compare()`'s PAIRED path estimates the covariance term
#   SE_diff = sqrt(Var1 + Var2 - 2*Cov(phi1,phi2))
# from the stored .h1_A influence scores. Nothing has ever asserted them:
# ci() never reads .h1_A, so Stage P.1.A will not exercise it either, and it
# would first be tested at P.1.D -- where a failure would be attributed to the
# covariance estimator rather than to the scores feeding it.
#
# That matters because the field is already under suspicion:
# .paired_harrell() and .paired_uno() still consume the ONE-SIDED h1_A/h1_B
# projections that the 0.31.22 variance fix replaced for the single-measure
# path. Same defect shape, unfixed, in exactly this field.
#
# TWO identities, both verified before being asserted:
#
#   CENTERING  mean(h1_A) == 0. Exact, not asymptotic: for pearson,
#              h1 = z_x*z_y - r*(z_x^2 + z_y^2)/2, and the sample moments give
#              mean(z_x*z_y) = r, mean(z_x^2) = mean(z_y^2) = 1, so the mean is
#              r - r = 0 identically. Measured 5.9e-17 (pearson),
#              7.1e-17 (rank_biserial).
#
#   LENGTH     length(h1_A) == n, one score per observation. Catches indexing
#              errors. NOT asserted for rank_biserial, whose scores are
#              indexed by one GROUP (97 of 250) -- a different convention, not
#              a defect.
#
# NOT asserted: sd(h1)/sqrt(n) == .se. It is NOT an identity -- measured 0.9587
# (pearson) and 0.7557 (rank_biserial). The scaling convention differs by
# measure, so a generic assertion would be wrong.
#
# NOTE .h1_A is populated ONLY under method = "Hawkins"; the default fit
# leaves it NULL. So compare()'s paired path silently falls back to Zou or
# delta unless BOTH fits were built with Hawkins. Recorded for Stage P.1.D.
# ═══════════════════════════════════════════════════════════════════════════

s0_h1_mean <- function(fit) {
  h <- fit$.h1_A
  if (is.null(h)) return(NA_real_)
  h <- as.numeric(h)
  if (!length(h) || !all(is.finite(h))) return(NA_real_)
  # scale-free so the tolerance means the same thing for every measure
  mean(h) / max(stats::sd(h), .Machine$double.eps)
}

s0_h1_len <- function(fit, n) {
  h <- fit$.h1_A
  if (is.null(h)) return(NA_real_)
  length(as.numeric(h)) / n
}

s0_assert("H1-CENTERED-PEARSON", "pearson", "h1", "xy_se",
  reference = 0, tolerance = 1e-9, provenance = "identity",
  source_ref = "Hoeffding-Hajek influence scores are centred: mean(h1_A) == 0",
  expr = quote(s0_h1_mean(corr(list(fxs("xy_se")$x, fxs("xy_se")$y),
                               measure = "pearson"))))

s0_assert("H1-LENGTH-PEARSON", "pearson", "h1", "xy_se",
  reference = 1, tolerance = 1e-12, provenance = "identity",
  source_ref = "one influence score per observation",
  expr = quote(s0_h1_len(corr(list(fxs("xy_se")$x, fxs("xy_se")$y),
                              measure = "pearson"), length(fxs("xy_se")$x))))

s0_assert("H1-CENTERED-SPEARMAN", "spearman", "h1", "xy_se",
  reference = 0, tolerance = 1e-9, provenance = "identity",
  source_ref = "influence scores centred; .h1_A requires method = 'Hawkins'",
  expr = quote(s0_h1_mean(corr(list(fxs("xy_se")$x, fxs("xy_se")$y),
                               measure = "spearman", method = "Hawkins"))))

s0_assert("H1-CENTERED-MCC", "mcc", "h1", "tab_3x3_a",
  reference = 0, tolerance = 1e-9, provenance = "identity",
  source_ref = "influence scores centred; .h1_A requires method = 'Hawkins'",
  expr = quote(s0_h1_mean(corr(conf_mat = fx("tab_3x3_a"), measure = "mcc",
                               method = "Hawkins"))))

# Structural: the paired compare() path selects "Hawkins" only when BOTH fits
# carry .h1_A. If a measure stops populating it, paired comparisons quietly
# degrade to a different estimator instead of failing.
s0_assert("H1-PRESENT-MCC-HAWKINS", "mcc", "h1", "tab_3x3_a",
  reference = 1, tolerance = 1e-12, provenance = "identity",
  source_ref = "method='Hawkins' must populate .h1_A or compare() paired silently falls back",
  expr = quote({
    f <- corr(conf_mat = fx("tab_3x3_a"), measure = "mcc", method = "Hawkins")
    if (is.null(f$.h1_A)) 0 else 1
  }))


# ═══════════════════════════════════════════════════════════════════════════
# TIER 2 — EVERY MEASURE'S DEFAULT CALL PATH WORKS (OPEN-12, generalised)
#
# `corr()` documents method = "auto" as selecting the recommended method. Nine
# measures declared it in match.arg() and never resolved it, so .method came
# back as the literal string "auto" and .se as NA; TWO more (tau_c,
# tetrachoric) did not declare "auto" at all, so the default call ERRORED.
#
# WHY IT TOOK THREE PASSES TO FIND ALL OF THEM. The register held four
# SE-AUTO-* entries, so 0.31.30 fixed four measures and the register went
# empty -- which read as "done". It was not: cramers_v, kappa, gk_lambda,
# gk_tau and theil_u had the identical defect with no assertion covering
# them, and tau_c/tetrachoric had a worse one. An assertion that covers four
# of eleven instances of a defect is how the other seven survive a fix --
# the same lesson as SE-ID-AUC-DELONG at 0.31.23.
#
# This assertion therefore sweeps EVERY measure rather than naming them, so a
# measure added later is covered without anyone remembering to add a case.
#
# Phase P could not have found any of this: .fit_method_guard() forced these
# measures to explicit methods, so the harness never called them by default.
#
# Observed = number of measures whose default fit returns .method == "auto",
# a non-finite .se, or an error. Reference 0.
# ═══════════════════════════════════════════════════════════════════════════

s0_default_path_defects <- function() {
  set.seed(20260806)
  n  <- 120L
  x  <- rnorm(n);  y <- 0.6*x + sqrt(1-0.36)*rnorm(n)
  xo <- as.integer(cut(x, 4));  yo <- as.integer(cut(y, 5))
  xb <- rbinom(n, 1, 0.45);     yb <- 0.8*xb + rnorm(n)
  tt <- rexp(n);  cc <- rexp(n, rate = 0.25/0.75)
  t3 <- matrix(c(60,12,6, 14,52,10, 8,16,48), 3, 3, byrow = TRUE)
  t2 <- matrix(c(40,10, 12,38), 2, 2, byrow = TRUE)
  sv <- list(pmin(tt, cc), as.integer(tt <= cc), rnorm(n) + 0.7*log(tt))

  cases <- list(
    pearson=list(list(x,y)),        spearman=list(list(x,y)),
    ccc=list(list(x,y)),            blomqvist=list(list(x,y)),
    dcor=list(list(x,y)),           hoeffding_d=list(list(x,y)),
    tau_b=list(list(xo,yo)),        tau_c=list(list(xo,yo)),
    somers_d=list(list(xo,yo)),     gk_gamma=list(list(xo,yo)),
    polychoric=list(list(xo,yo)),   polyserial=list(list(xo,y)),
    cramers_v=list(tab=t3),         kappa=list(tab=t3),
    gk_lambda=list(tab=t3),         gk_tau=list(tab=t3),
    theil_u=list(tab=t3),           yule_q=list(tab=t2),
    yule_y=list(tab=t2),            tetrachoric=list(tab=t2),
    point_biserial=list(list(xb,yb)), biserial=list(list(xb,yb)),
    rank_biserial=list(list(xb,yb)),  eta_sq=list(list(y, as.integer(cut(x,3)))),
    mcc=list(conf_mat=t3),
    harrell_c=list(sv), uno_c=list(sv), auc_delong=list(sv))

  bad <- 0L
  for (m in names(cases)) {
    f <- tryCatch(suppressWarnings(suppressMessages(
             do.call(corr, c(cases[[m]], list(measure = m))))),
             error = function(e) NULL)
    if (is.null(f)) { bad <- bad + 1L; next }
    meth <- as.character(f$.method)[1]
    se   <- suppressWarnings(as.numeric(f$.se)[1])
    if (identical(meth, "auto") || !isTRUE(is.finite(se))) bad <- bad + 1L
  }
  bad
}

# The sweep builds its own data rather than drawing on a shared fixture, so
# the inputs are registered explicitly. Without this the registry carries a
# provenance pointer to a fixture that does not exist -- which tr_validate()
# correctly refused, leaving the registry UNWRITTEN and silently stale at 78
# entries while Stage 0 reported 84 assertions.
tr_fixture("registry", list(note = "paired-Hawkins dispatch registry; no data"))
tr_fixture("default_path_sweep",
           list(seed = 20260806L, n = 120L,
                note = "28 measures fitted by their documented default; see s0_default_path_defects()"))

s0_assert("DEFAULT-PATH-ALL-MEASURES", "<all>", "method", "default_path_sweep",
  reference  = 0,
  tolerance  = 0.5,
  provenance = "identity",
  source_ref = "corr()'s documented default must resolve to a real method with a finite SE, for every measure",
  expr = quote(s0_default_path_defects()))


# ═══════════════════════════════════════════════════════════════════════════
# TIER 2 — PAIRED-HAWKINS HANDLERS ARE REACHABLE
#
# `.paired_hawkins()` was REDEFINED by eleven measure files, each copy
# carrying the accumulated branches plus its own, on the assumption that the
# last definition would win. There is no Collate: field, so R sources
# alphabetically and 08_corrInfer_compare.R loads AFTER every measure file --
# clobbering all of them.
#
# The active function carried 4 branches. Handlers for pearson, ccc,
# biserial, rank_biserial, blomqvist, polychoric, polyserial, eta_sq,
# partial_r, icc, dcor, auc_delong, harrell_c and uno_c were present in the
# sources and NONE was reachable. `compare(design = "paired", method =
# "Hawkins")` raised "non-conformable arguments" for those measures.
#
# A whole file of code silently not running, with nothing failing at build
# time. Stage 0 asserts nothing about compare(), so nothing looked.
#
# This asserts the REGISTRY is populated. It is structural and cheap, and it
# is the check that would have caught the original defect the moment the
# eleventh override was added.
#
# Observed = number of registered handlers. Reference 20.
# ═══════════════════════════════════════════════════════════════════════════

s0_assert("PAIRED-HAWKINS-REGISTRY", "<compare>", "dispatch", "registry",
  reference  = 20,
  tolerance  = 0.5,
  provenance = "identity",
  source_ref = "every measure shipping a paired-Hawkins handler must have it reachable",
  # ::: because these are internal helpers and Stage 0 runs against the
  # INSTALLED package, where only exported names are visible.
  expr = quote(length(corrInfer:::.paired_hawkins_registered())))

# And that dispatch actually reaches them: a measure whose handler was
# unreachable returned an error, not a wrong number, so a smoke of one
# representative measure is enough to distinguish "registered" from "wired".
s0_assert("PAIRED-HAWKINS-DISPATCH", "pearson", "dispatch", "xy_se",
  reference  = 1,
  tolerance  = 1e-12,
  provenance = "identity",
  source_ref = "compare(design='paired', method='Hawkins') must reach the registered handler",
  expr = quote({
    x <- fxs("xy_se")$x;  y <- fxs("xy_se")$y
    z <- 0.5*x + sqrt(1 - 0.25)*rnorm(length(x))
    f1 <- corr(list(x, y), measure = "pearson")
    f2 <- corr(list(z, y), measure = "pearson")
    r  <- tryCatch(compare(f1, f2, design = "paired", method = "Hawkins"),
                   error = function(e) NULL)
    if (is.null(r)) 0 else 1
  }))

# [0.31.38] OPEN-17. PAIRED-HAWKINS-DISPATCH above returns 1 whenever compare()
# yields a non-NULL result and never inspects `.method`. It therefore passed
# throughout the period when every registered handler reported its OWN name --
# "pearson_h1_paired" -- where callers expected "Hawkins". Two consumers tested
# `reported == requested`, concluded Hawkins had not run, and discarded the
# stratum: the manifest vocabulary dropped it, and collate's provenance gate
# marked survivors unjudgeable. The 0.31.37 registry fix was reversed one layer
# up, and Stage 0 could not see it, because the assertion tested reachability by
# ABSENCE OF AN ERROR.
#
# This asserts the reported NAME. It fails against 0.31.37 and passes after the
# dispatch normalises `.method` to the method and keeps the handler in
# `.method_impl`. Verified in both directions before being committed.
s0_assert("PAIRED-HAWKINS-REPORTS-METHOD", "pearson", "dispatch", "xy_se",
  reference  = 1,
  tolerance  = 1e-12,
  provenance = "identity",
  source_ref = "compare(paired, Hawkins) must REPORT 'Hawkins', not the handler's own name",
  expr = quote({
    x <- fxs("xy_se")$x;  y <- fxs("xy_se")$y
    z <- 0.5*x + sqrt(1 - 0.25)*rnorm(length(x))
    f1 <- corr(list(x, y), measure = "pearson")
    f2 <- corr(list(z, y), measure = "pearson")
    r  <- tryCatch(compare(f1, f2, design = "paired", method = "Hawkins"),
                   error = function(e) NULL)
    if (is.null(r)) 0 else as.integer(identical(as.character(r$.method)[1], "Hawkins"))
  }))

# And that the handler that served it is still recoverable: `.method` naming the
# method must not cost the provenance that made OPEN-17 diagnosable.
s0_assert("PAIRED-HAWKINS-KEEPS-IMPL", "pearson", "dispatch", "xy_se",
  reference  = 1,
  tolerance  = 1e-12,
  provenance = "identity",
  source_ref = "compare(paired, Hawkins) must record the serving handler in .method_impl",
  expr = quote({
    x <- fxs("xy_se")$x;  y <- fxs("xy_se")$y
    z <- 0.5*x + sqrt(1 - 0.25)*rnorm(length(x))
    f1 <- corr(list(x, y), measure = "pearson")
    f2 <- corr(list(z, y), measure = "pearson")
    r  <- tryCatch(compare(f1, f2, design = "paired", method = "Hawkins"),
                   error = function(e) NULL)
    if (is.null(r)) 0 else as.integer(identical(as.character(r$.method_impl)[1],
                                                "pearson_h1_paired"))
  }))
