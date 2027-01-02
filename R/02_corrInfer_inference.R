# Title:  corrInfer \u2014 Inference Layer (ci, test, summary improvements)
# SHIP-STAMP: 20260812-r4
# Session: 1.3
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-19
# -----------------------------------------------------------------------------
# Replaces the #6/#8 stubs from corrInfer_core.R with production-quality
# implementations. Source AFTER corrInfer_core.R and corrInfer_mcc.R.
#
# Key additions over session 1.1:
#   \u2022 recompute_ci()     \u2014 derives CI at any level from stored sufficient stats
#   \u2022 ci.corr_fit()      \u2014 rewritten; handles bootstrap level mismatch,
#                          boundary guards (|est|=1), recompute path
#   \u2022 print.corr_fit()   \u2014 adds input format badge, n_boot line
#   \u2022 summary.corr_fit() \u2014 adds diagnostics, class balance, suggest_method
#   \u2022 test.corr_fit()    \u2014 adds SE-available guard for bootstrap fits,
#                          reports both SE and z_se for Hawkins
#   \u2022 vcov.corr_fit()    \u2014 corrects back-transform: SE_orig \u2248 z_se\u00b7(1\u2212\u03c6\u00b2)
#
# -- Sections -----------------------------------------------------------------
#   #1  recompute_ci()         \u2014 level-safe CI from stored quantities
#   #2  ci.corr_fit()          \u2014 production routing with all edge cases
#   #3  test.corr_fit()        \u2014 Wald test, handles all method types
#   #4  print.corr_fit()       \u2014 enhanced with format badge and n_boot
#   #5  summary.corr_fit()     \u2014 full diagnostic output
#   #6  vcov.corr_fit()        \u2014 corrected back-transform
# -----------------------------------------------------------------------------


## == #1  recompute_ci() =======================================================

#' Recompute a CI at any confidence level from stored sufficient statistics
#'
#' Derives CI bounds from the quantities stored in a \code{corr_fit} object,
#' allowing the confidence level to differ from the level used at fit time.
#' No data re-access required for \code{method = "Fisher"}, \code{"Hawkins"},
#' or \code{"simple"}.
#'
#' For \code{method = "bootstrap"}, bounds were stored at fit-time alpha only.
#' A Gaussian approximation using the stored SE is used when the requested
#' level differs; a warning is issued.
#'
#' @param fit     A \code{corr_fit} object
#' @param level   Confidence level (default 0.95)
#' @param scale   \code{NULL} (default) uses the transform stored in
#'                \code{.z_transform}: \code{"atanh"} for (-1,1)-bounded
#'                measures, \code{"logit"} for (0,1)-bounded measures.
#'                Override with \code{"atanh"}, \code{"logit"}, \code{"MT"},
#'                or \code{"none"} (symmetric on original scale).
#'                \code{"Fisher"} and \code{"simple"} are accepted as
#'                deprecated aliases for \code{"atanh"} and \code{"none"}.
#' @return Named numeric vector with elements \code{lower} and \code{upper}
#' @keywords internal
#' @export
recompute_ci <- function(fit, level = 0.95,
                         scale = NULL) {
    .check_corr_fit(fit, "recompute_ci()")
    # scale: NULL/NA = use stored .z_transform; "Fisher"/"atanh"/"logit"/"simple"/"none" = override
    alpha <- 1 - level
    za2   <- qt(1 - alpha / 2, fit$.t_df %||% Inf)   # Inf is the normal
    est   <- fit$.estimate

    if (is.na(est)) {
        warning("recompute_ci: estimate is NA; returning NA bounds.", call. = FALSE)
        return(c(lower = NA_real_, upper = NA_real_))
    }

    # [0.31.11] FIX: these gate CI construction (not the p-value test in
    # test.corr_fit(), which correctly keeps a strict >0 requirement --
    # dividing a z-statistic by 0 is genuinely undefined). Using strict >0
    # here meant that whenever se/z_se was exactly 0 (the genuine zero-
    # variance case fixed elsewhere this version) AND a scale/alpha mismatch
    # forced a fall-through past the bootstrap fast-path, has_se was FALSE,
    # so the bootstrap branch's `if (has_se) {...} else stop(...)` threw a
    # real R error on every replicate -- caught live via cluster testing as
    # a sudden H_unknown spike for gk_tau bootstrap fits requesting
    # transform="none" at truth=0 (100% invalid_rate, all n).
    has_z   <- !is.na(fit$.z_se) && fit$.z_se >= 0
    has_se  <- !is.na(fit$.se)   && fit$.se   >= 0
    is_boot <- isTRUE(fit$.method == "bootstrap")

    # Effective transform: read from fit, allow scale override
    zt <- fit$.z_transform %||% "none"
    if (!is.null(scale) && !is.na(scale) && length(scale) > 0) {
        if (scale == "Fisher" || scale == "atanh") zt <- "atanh"
        if (scale == "logit")                      zt <- "logit"
        if (scale == "simple" || scale == "none")  zt <- "none"
    }

    # [0.32.17] Brier: log(1 - skill) and log(score)
    if (zt %in% c("log1m", "log")) {
        if (!has_z) return(c(lower = NA_real_, upper = NA_real_))
        e <- exp(c(-1, 1) * za2 * fit$.z_se)
        if (zt == "log1m") return(c(lower = 1 - (1 - est) * e[2L],
                                    upper = 1 - (1 - est) * e[1L]))
        return(c(lower = est * e[1L], upper = min(est * e[2L], fit$.brier$max %||% Inf)))
    }

    # -- Bootstrap: stored bounds at fit-time alpha ----------------------------
    if (is_boot) {
        stored_alpha <- fit$.alpha %||% 0.05
        alpha_matches <- isTRUE(all.equal(alpha, stored_alpha))
        # [0.31.11] FIX: previously this shortcut fired whenever alpha_matches
        # alone was true, ignoring any scale override entirely -- since
        # alpha_matches is true in virtually every simulation call (both
        # fit-time and request-time default to 0.05), a requested scale
        # different from the fit's own stored z_transform was silently
        # dropped whenever the fit succeeded, for every bootstrap-method fit
        # across every measure. zt above already reflects the resolved
        # scale (fit's own z_transform, or the override if one was given),
        # so comparing it against what's actually stored tells us whether
        # the shortcut is actually valid.
        scale_matches <- identical(zt, fit$.z_transform %||% "none")
        if (alpha_matches && scale_matches)
            return(c(lower = unname(fit$.ci_lower), upper = unname(fit$.ci_upper)))
        if (has_se) {
            if (!alpha_matches) {
                warning(
                    "recompute_ci: bootstrap CI stored at alpha = ", stored_alpha,
                    " but level = ", level, " requested.\n",
                    "  Using stored SE with transform = '", zt, "' as fallback.\n",
                    "  Refit with method = 'delta' or 'Hawkins' for exact level control.",
                    call. = FALSE
                )
            }
            ci <- .apply_transform_ci(est, fit$.se, fit$.z_se, zt, alpha,
                                       fit$.ha %||% "two-sided",
                                       df = fit$.t_df %||% Inf)
            return(c(lower = ci$lower, upper = ci$upper))
        }
        # [0.31.11] FIX: previously this was `stop()` -- a hard, uncaught
        # error thrown on every replicate. But a bootstrap fit with NO se
        # stored at all (as opposed to se==0, the genuine-zero-variance case
        # fixed elsewhere) usually reflects a pre-existing, unrelated
        # limitation: gk_tau/gk_lambda/theil_u's bootstrap methods require
        # raw row/column data and refuse to run against a pre-tabulated
        # table (the simulation harness always calls with one), leaving
        # .se genuinely NA rather than 0. Recomputation under any scale is
        # then simply impossible -- but that was already true before this
        # version's fix, and used to resolve as a silent NA (the fast-path
        # returned the already-NA stored bounds whenever alpha matched,
        # which was virtually always). Preserve that same graceful-NA
        # behavior here instead of newly turning it into a thrown error --
        # only warn once so it's visible without crashing every replicate.
        if (alpha_matches)
            return(c(lower = unname(fit$.ci_lower), upper = unname(fit$.ci_upper)))
        warning(
            "recompute_ci: bootstrap fit has no SE stored and level differs ",
            "from fit-time alpha (", stored_alpha, "); returning NA.\n",
            "  Refit with method = 'delta' or 'Hawkins' to change the CI level.",
            call. = FALSE
        )
        return(c(lower = NA_real_, upper = NA_real_))
    }

    # -- Boundary guard --------------------------------------------------------
    at_boundary <- !is.na(est) && abs(est) >= 1 - .Machine$double.eps^0.5
    if (at_boundary && zt %in% c("atanh", "logit")) {
        code <- if (zt == "atanh") "D1_atanh_boundary" else "D2_logit_boundary"
        warning(
            "estimate is at boundary; transform '", zt,
            "' is undefined (", code, ").\n  Falling back to transform = 'none'.",
            call. = FALSE
        )
        scale <- "simple"
    }

    # -- Apply transform-aware CI ---------------------------------------------
    # Use zt (derived from .z_transform + optional scale override)
    if (zt == "atanh" && has_z && !at_boundary) {
        z_est <- atanh(est)
        return(c(lower = tanh(z_est - za2 * fit$.z_se),
                 upper = tanh(z_est + za2 * fit$.z_se)))
    }
    if (zt == "logit" && has_z && !at_boundary &&
        !is.na(est) && est > .Machine$double.eps && est < 1-.Machine$double.eps) {
        lgt  <- log(est / (1 - est))
        expit <- function(x) 1 / (1 + exp(-x))
        return(c(lower = expit(lgt - za2 * fit$.z_se),
                 upper = expit(lgt + za2 * fit$.z_se)))
    }

    # -- Derive z_se from dphi + sigma (delta method, no .z_se stored) ---------
    # Useful when fit has sufficient statistics but method = "simple" was used
    # and the user now wants a Fisher z CI at a different level.
    if (zt == "atanh" && !has_z && !is.null(fit$.dphi) &&
        !is.null(fit$.sigma) && !at_boundary) {
        dzphi <- fit$.dphi / (1 - est^2)
        n_use <- fit$.n_eff %||% fit$.n
        # Scale factor: 1/N for unweighted multinomial; already embedded in
        # sigma for weighted (build_sigma_weighted returns the sandwich \u03a3/W\u00b2)
        scale_f <- if (!is.null(fit$.sigma) &&
                       isTRUE(all.equal(diag(fit$.sigma),
                                        (fit$.pi_vec %||% rep(0, length(fit$.dphi))) *
                                        (1 - (fit$.pi_vec %||% 0))))) {
            1 / n_use   # unweighted: sigma = varMat(pi); scale by 1/n
        } else {
            1           # weighted: sigma already scaled
        }
        z_se_recomp <- sqrt(as.vector(t(dzphi) %*% fit$.sigma %*% dzphi) *
                            scale_f)
        if (!is.na(z_se_recomp) && z_se_recomp > 0) {
            z_est <- atanh(est)
            return(c(lower = tanh(z_est - za2 * z_se_recomp),
                     upper = tanh(z_est + za2 * z_se_recomp)))
        }
    }

    # -- Simple (symmetric) CI -------------------------------------------------
    if (has_se) {
        return(c(lower = est - za2 * fit$.se,
                 upper = est + za2 * fit$.se))
    }

    # -- Derive SE from dphi + sigma (delta method) ----------------------------
    if (!is.null(fit$.dphi) && !is.null(fit$.sigma)) {
        n_use   <- fit$.n_eff %||% fit$.n
        scale_f <- 1 / n_use   # conservative: assume unweighted
        se_recomp <- sqrt(as.vector(t(fit$.dphi) %*% fit$.sigma %*%
                                    fit$.dphi) * scale_f)
        if (!is.na(se_recomp) && se_recomp > 0)
            return(c(lower = est - za2 * se_recomp,
                     upper = est + za2 * se_recomp))
    }

    stop(
        "recompute_ci: insufficient stored quantities to compute CI.\n",
        "  Need one of: .z_se, .se, or (.dphi + .sigma).\n",
        "  Refit with method = 'delta'/'delta_quad', 'Hawkins', or 'bootstrap'.",
        call. = FALSE
    )
}


## == #2  ci.corr_fit() ========================================================

#' Confidence interval for a fitted correlation object
#'
#' Derives CI bounds from stored sufficient statistics \u2014 no data re-access
#' required. The transform scale is controlled by the \code{scale} argument.
#'
#' When the requested \code{level} matches the fit-time level (i.e.,
#' \code{level == 1 - x$.alpha}), stored bounds are returned directly for
#' efficiency. When \code{level} differs, bounds are recomputed from stored
#' SE or sufficient statistics via \code{recompute_ci()}.
#'
#' For bootstrap fits: stored bounds are at fit-time alpha.
#' Requesting a different level triggers a Gaussian approximation with a
#' warning; see \code{recompute_ci()} for details.
#'
#' @param x      A \code{corr_fit} object returned by \code{corr()}
#' @param level  Confidence level; default 0.95
#' @param scale  Transform scale for CI recomputation: \code{"auto"} uses the
#'               stored \code{.z_transform}: \code{"atanh"} for
#'               (-1,1) measures, \code{"logit"} for (0,1) measures.
#'               Override with \code{"atanh"}, \code{"logit"}, \code{"MT"},
#'               or \code{"none"} (symmetric). Deprecated: \code{"Fisher"}
#'               (= \code{"atanh"}), \code{"simple"} (= \code{"none"}).
#'               Ignored when stored bounds match the requested level exactly.
#' @param ...    Further arguments passed to \code{recompute_ci()}
#' @return Named numeric vector with elements \code{lower} and \code{upper}
#' @export
ci.corr_fit <- function(x, level = 0.95,
                        scale = c("auto", "atanh", "MT", "logit", "none"), ...) {
    .check_corr_fit(x, "ci()")
    # Accept deprecated aliases before match.arg
    if (identical(scale, "Fisher")) scale <- "atanh"
    if (identical(scale, "simple")) scale <- "none"
    scale <- match.arg(scale, c("auto","atanh","MT","logit","none"))
    if (scale == "auto") scale <- NA  # resolved in recompute_ci from .z_transform

    if (is.na(x$.estimate)) {
        warning("ci(): estimate is NA; returning NA bounds.", call. = FALSE)
        return(c(lower = NA_real_, upper = NA_real_))
    }

    stored_alpha <- x$.alpha %||% 0.05
    req_alpha    <- 1 - level
    level_matches <- isTRUE(all.equal(req_alpha, stored_alpha, tolerance = 1e-10))

    # [0.31.11] FIX: this fast-path previously fired whenever level_matches
    # alone was true, regardless of what `scale` was actually requested --
    # since level_matches is true in virtually every call (both fit-time and
    # request-time default to alpha=0.05), any scale/transform request that
    # differed from the fit's own internal default (x$.z_transform) was
    # silently ignored whenever the fit-time CI happened to succeed
    # (non-NA), which is nearly always. Confirmed empirically across all 28
    # measures in the Phase P validation campaign: median relative width
    # difference between transform="logit"/"atanh" and transform="none" was
    # 0.02%-0.29% everywhere -- pure Monte Carlo noise, not a real
    # methodological difference, for every measure using this code path,
    # not only the three (gk_lambda/gk_tau/theil_u) originally investigated.
    #
    # scale == NA here means the caller asked for "auto" (i.e. "whatever the
    # fit already used is fine") -- the shortcut remains valid in that case.
    # Any other explicit scale must match what's actually stored
    # (x$.z_transform) for the shortcut to be valid; otherwise fall through
    # to recompute_ci(), which honors the request correctly.
    scale_matches <- is.na(scale) || identical(scale, x$.z_transform %||% NA_character_)

    # -- Return stored bounds when level AND scale match, and available ---------
    has_stored <- !is.na(x$.ci_lower) && !is.na(x$.ci_upper)
    if (level_matches && has_stored && scale_matches)
        return(c(lower = unname(x$.ci_lower), upper = unname(x$.ci_upper)))

    # -- Recompute from stored sufficient statistics ---------------------------
    # Determine preferred scale: if the fit used simple, default to simple;
    # otherwise honour the scale argument.
    eff_scale <- if (FALSE &&  # retired path
                     is.na(x$.z_se)) "simple" else scale

    recompute_ci(x, level = level, scale = eff_scale)
}


## == #3  test.corr_fit() ======================================================

#' Hypothesis test for a fitted correlation object
#'
#' By default a test against 0 gives the p-value printed with the fit (0.5 for AUC,
#' Harrell's C and Uno's C).
#'
#' Against any other value, tau_b, tau_c, Somers' d, Spearman's rho, MCC and kappa are
#' tested twice, and the larger p-value is reported, so the test rejects only if both
#' do. One test uses the standard error at the estimate. The other uses the standard
#' error the measure would have if the tested value were true, with a t cutoff on
#' n - 2 degrees of freedom. The first rejects too often in small samples with a strong
#' association, the second when the tested value is near the lowest or highest value
#' the category shares allow. \code{scale} says which one is reported.
#' \code{null_test = "Wald"} or \code{"score"} gives one alone; \code{"Wald"} is what
#' every version up to 0.32.21 did, and is still the default for gamma. Fits with
#' weights, bootstrap fits, and estimands of MCC other than \code{"miM_star"} always
#' use it.
#'
#' The other measures use the standard error at the estimate, on the Fisher z or logit
#' scale.
#'
#' For \code{method = "bootstrap"} fits: \code{.se} (SD of bootstrap
#' distribution) is stored and used as the SE for the Wald statistic. This is
#' a Gaussian approximation; p-values may be anti-conservative for small n.
#'
#' @param x    A \code{corr_fit} object
#' @param null Null hypothesis value (default 0)
#' @param ha   Alternative hypothesis: \code{"two-sided"}, \code{"greater"},
#'             \code{"less"}
#' @param null_test Against a non-zero value: \code{"both"} (default),
#'             \code{"score"} or \code{"Wald"}. Against tau_b = 0: \code{"zero"}, \code{"Hawkins"} or
#'             \code{"independence"}.
#' @param ...  Further arguments (unused; for S3 dispatch compatibility)
#' @return A \code{corr_test} object
#' @export
# ═══════════════════════════════════════════════════════════════════════════
# test.corr_fit — THE single definition. [0.31.40]
#
# Before 0.31.40 there were THREE, at 01_corrInfer_core.R:919,
# 02_corrInfer_inference.R:325 and 03_corrInfer_cramers_v.R:712. There is no
# Collate: field, so R sourced R/ alphabetically and the 03 copy silently won.
# Adding a file that sorts after 03 with an older copy would have reverted
# every measure with no error anywhere.
#
# THEY WERE NOT A NESTED CHAIN. Measured on identical fitted objects, ten of
# fourteen measures agreed exactly across all three; four did not, and the
# two live-capable definitions are each wrong where the other is right:
#
#   [0,1] measures whose null is 0   (cramers_v, gk_lambda, gk_tau, theil_u)
#       02 computes (logit(V) - logit(0))/z_se. logit(0) = -Inf, so the
#       statistic is +Inf and the p-value is EXACTLY 0.0 -- at precisely the
#       null Stage P must certify. 03 is correct (chi2 / original-scale).
#
#   [0,1] measures whose null is 0.5 (auc_delong, harrell_c, uno_c)
#       these declare .z_transform = "logit" with a non-NA .z_se and are NOT
#       in 03's BOUNDED_01 literal, so 03 takes the atanh branch: an atanh
#       numerator over a LOGIT denominator. harrell_c at null=0.5 gives
#       p = 7.06e-02 where the scale-consistent logit statistic gives
#       5.83e-07. Five orders of magnitude, in the anti-conservative
#       direction. 02 is correct here. See OPEN-22, fixed in 0.32.7.
#
# THIS COMMIT IS A PURE REFACTOR. The 03 body is preserved verbatim so that
# every p-value the package produced before it produces after -- the merge
# and the correctness fix are deliberately not in the same commit, or a
# numeric difference would have two candidate causes. OPEN-22 (the logit
# scale mismatch) and OPEN-23 (Pearson's null distribution) carry the fixes.
#
# BOUNDED_01 below is a hardcoded three-name literal, the same drift-prone
# pattern already removed from the manifest. eta and eta_sq are [0,1] and
# declare logit but are absent from it; they escape only because their .z_se
# is NA. That is luck, not design. OPEN-22 covers deriving the set.
# ═══════════════════════════════════════════════════════════════════════════

test.corr_fit <- function(x, null = 0,
                           ha = c("two-sided","greater","less"),
                           null_test = NULL, ...) {
    ha <- match.arg(ha)
    # [0.32.7] OPEN-22. AUC, Harrell's C and Uno's C have no discrimination at
    # 0.5, not 0, and carry a logit SE.
    concordance <- isTRUE(x$.measure %in% c("auc_delong", "harrell_c", "uno_c"))
    default_null <- missing(null)
    if (identical(x$.measure, "brier")) {
        if (is.na(x$.z_se)) stop("test(): this fit has no SE.", call. = FALSE)
        return(.test_brier(x, if (!default_null) null, ha))
    }
    if (concordance && default_null) null <- x$.null %||% 0.5   # HUM: 1/K!
    if (default_null && identical(x$.estimand, "miM"))
        null <- x$.null %||% 0                                 # B-161, 0.32.20
    # [0.32.16] micro-OVR's chance value is estimated, so its SE enters the test.
    if (default_null && !is.null(x$.null_se)) {
        z <- (x$.estimate - null) / x$.null_se;  df <- x$.t_df %||% Inf
        return(structure(list(
            estimate = x$.estimate, null = null, statistic = z, se = x$.null_se,
            scale = "original, null estimated",
            p_value = switch(ha, "two-sided" = 2 * pt(-abs(z), df),
                             "greater" = pt(-z, df), "less" = pt(z, df)),
            ha = ha, measure = x$.measure, estimand = x$.estimand, method = x$.method,
            n = x$.n, n_eff = x$.n_eff, df = if (is.finite(df)) df else NULL
        ), class = "corr_test"))
    }
    # [0.32.22] B-98. Against a non-zero value: "both" (default), "score" or "Wald".
    nonzero <- isTRUE(x$.measure %in% .NULL_SE_MEASURES) && isTRUE(abs(null) < 1) &&
        !isTRUE(all.equal(null, 0))
    if (nonzero) {
        usual <- if (identical(x$.measure, "gk_gamma")) "Wald" else "both"
        ask <- match.arg(null_test %||% usual,
                         c("both", "score", "Wald", "zero", "Hawkins", "independence"))
        if (ask %in% c("zero", "Hawkins", "independence")) {
            warning("null_test = \"", ask, "\" tests tau_b = 0; ignored here.",
                    call. = FALSE)
            ask <- usual
        }
    } else if (!is.null(null_test) && !identical(x$.measure, "tau_b")) {
        warning("null_test = has no effect on this test; ignored.", call. = FALSE)
    }
    if (is.na(x$.estimate %||% NA_real_))
        stop("test(): estimate is NA.", call. = FALSE)

    # -- Cram\u00e9r's V: logit Wald or chi\u00b2 ---------------------------------------
    if (identical(x$.measure, "cramers_v")) {
        V    <- x$.estimate
        null <- max(0, min(1, null))

        if (null == 0) {
            # Standard chi\u00b2 test for independence
            chi2_obs <- x$.chi2_pop * x$.n_eff
            df_chi   <- x$.df_chi
            p        <- switch(ha,
                "two-sided" = pchisq(chi2_obs, df_chi, lower.tail = FALSE),
                "greater"   = pchisq(chi2_obs, df_chi, lower.tail = FALSE),
                "less"      = pchisq(chi2_obs, df_chi, lower.tail = TRUE))
            z_stat   <- sqrt(chi2_obs)   # sign-less; chi\u00b2 is always positive
            se_used  <- x$.se
            scale    <- "chi2"
        } else {
            # Logit Wald test for H\u2080: V = V\u2080, V\u2080 \u2208 (0,1)
            if (!is.na(x$.z_se) && x$.z_se > 0 &&
                V > .Machine$double.eps && V < 1 - .Machine$double.eps &&
                null > .Machine$double.eps && null < 1 - .Machine$double.eps) {
                z_stat  <- (log(V/(1-V)) - log(null/(1-null))) / x$.z_se
                se_used <- x$.z_se
                scale   <- "logit"
            } else if (!is.na(x$.se) && x$.se > 0) {
                z_stat  <- (V - null) / x$.se
                se_used <- x$.se
                scale   <- "original"
            } else {
                stop("test(): no SE available for V > 0 null.", call. = FALSE)
            }
            p <- switch(ha,
                "two-sided" = 2 * pnorm(-abs(z_stat)),
                "greater"   = pnorm(z_stat, lower.tail = FALSE),
                "less"      = pnorm(z_stat, lower.tail = TRUE))
        }

        return(structure(list(
            estimate  = V, null = null, statistic = z_stat,
            se        = se_used, scale = scale, p_value = p, ha = ha,
            measure   = x$.measure, estimand = x$.estimand,
            method    = x$.method, n = x$.n, n_eff = x$.n_eff
        ), class = "corr_test"))
    }

    # -- ICC: F test [0.32.20, B-168] ------------------------------------------
    if (identical(x$.measure, "icc")) {
        if (!isTRUE(null < 1)) stop("test(): null must be below 1.", call. = FALSE)
        ft <- .icc_F(.icc_ms(x), x$.icc_form, null, ha)
        return(structure(list(
            estimate = x$.estimate, null = null, statistic = ft$F, se = NA_real_,
            scale = "F", p_value = ft$p_value, ha = ha, measure = x$.measure,
            estimand = x$.estimand, method = x$.method, n = x$.n, n_eff = x$.n_eff,
            df = c(ft$df1, ft$df2)
        ), class = "corr_test"))
    }

    # -- Hoeffding's D = 0: the fit's own test of independence [0.32.20, B-169] --
    if (identical(x$.measure, "hoeffding_d") && isTRUE(all.equal(null, 0))) {
        if (ha == "less") stop("test(): D cannot be below 0 under dependence; ",
                               "use ha = \"greater\".", call. = FALSE)
        return(structure(list(
            estimate = x$.estimate, null = 0, statistic = x$.n * x$.estimate / 30,
            se = NA_real_, scale = x$.p_method, p_value = x$.p_value, ha = ha,
            measure = x$.measure, estimand = x$.estimand, method = x$.method,
            n = x$.n, n_eff = x$.n_eff
        ), class = "corr_test"))
    }

    # -- All other measures: delegate to corrInfer_inference.R version ---------
    # Measures bounded [0,1] store logit SE in .z_se, NOT Fisher z SE.
    # They must use the original-scale Wald test (tau/SE), not atanh.
    BOUNDED_01 <- c("gk_lambda","gk_tau","theil_u")
    is_bounded_01 <- x$.measure %in% BOUNDED_01

    if (abs(null) >= 1 && !is_bounded_01)
        stop("test(): null must be strictly inside (-1, 1).", call. = FALSE)

    # -- tau_b, H0: tau_b = 0 -------------------------------------------------
    # [0.32.6] B-112. Same rule as the p-value in the fit: see .taub_zero_test().
    # null_test = NULL means the one the fit was made with.
    if (identical(x$.measure, "tau_b") && isTRUE(all.equal(null, 0)) &&
        !is.na(x$.se_null %||% NA_real_)) {      # weighted fits have no .se_null
        nt <- if (is.null(null_test)) x$.null_test %||% "zero"
              else match.arg(null_test, c("zero", "Hawkins", "independence"))
        if (identical(x$.method, "delta") && nt != "independence")
            stop("test(): this fit used method = 'delta', whose SE assumes ",
                 "independence. Refit with method = 'Hawkins' to test tau_b = 0.",
                 call. = FALSE)
        zt <- .taub_zero_test(x$.estimate, x$.se, x$.se_null %||% NA_real_,
                              x$.n, ha, nt)
        if (!is.na(zt$p))
            return(structure(list(
                estimate  = x$.estimate, null = null, statistic = zt$statistic,
                se        = zt$se, scale = zt$scale, p_value = zt$p, ha = ha,
                measure   = x$.measure, estimand = x$.estimand,
                method    = x$.method, n = x$.n, n_eff = x$.n_eff,
                null_test = nt
            ), class = "corr_test"))
    }

    st <- if (nonzero && ask != "Wald") .test_at_null(x, null, ha)

    has_z  <- !is.na(x$.z_se) && x$.z_se > 0
    has_se <- !is.na(x$.se)   && x$.se   > 0
    is_boot <- isTRUE(x$.method == "bootstrap")
    if (!is.null(st) && (ask == "score" || !(has_z || has_se) ||
                         abs(x$.estimate) >= 1 - .Machine$double.eps^0.5))
        return(st)                          # asked for, or a perfect sample: no Wald test

    # For [0,1]-bounded measures, .z_se is logit SE \u2014 do NOT use atanh.
    # Use original-scale Wald statistic instead.
    if (concordance) {
        if (!(null > 0 && null < 1))
            stop("test(): null must lie between 0 and 1 for ", x$.measure,
                 "; ", signif(x$.null %||% 0.5, 3), " means no discrimination.",
                 call. = FALSE)
        if (!has_z)
            stop("test(): this fit has no SE.", call. = FALSE)
        z_stat  <- (stats::qlogis(x$.estimate) - stats::qlogis(null)) / x$.z_se
        se_used <- x$.z_se
        scale   <- "logit"
    } else if (has_z && abs(x$.estimate) < 1 - .Machine$double.eps^0.5
        && !is_bounded_01) {
        z_stat  <- (atanh(x$.estimate) - atanh(null)) / x$.z_se
        se_used <- x$.z_se
        scale   <- "Fisher z"
    } else if (has_se) {
        z_stat  <- (x$.estimate - null) / x$.se
        se_used <- x$.se
        scale   <- if (is_boot) "bootstrap SD" else "original"
    } else {
        stop("test(): no SE available. Refit with method = 'delta', 'Hawkins', or 'bootstrap'.",
             call. = FALSE)
    }

    df <- x$.t_df %||% Inf          # Hand-Till M has one; Inf is the normal
    p <- switch(ha,
        "two-sided" = 2 * pt(-abs(z_stat), df),
        "greater"   = pt(z_stat, df, lower.tail = FALSE),
        "less"      = pt(z_stat, df, lower.tail = TRUE))

    wald <- structure(list(
        estimate  = x$.estimate, null = null, statistic = z_stat,
        se        = se_used, scale = scale, p_value = p, ha = ha,
        measure   = x$.measure, estimand = x$.estimand,
        method    = x$.method, n = x$.n, n_eff = x$.n_eff,
        df        = if (is.finite(df)) df else NULL
    ), class = "corr_test")
    if (is.null(st)) return(wald)
    out <- if (isTRUE(st$p_value >= p)) st else wald       # rejects only if both do
    out$null_test <- "both"
    out
}


## == #4  print.corr_fit() =====================================================

#' @export
print.corr_fit <- function(x, digits = 3, ...) {
    mlab  <- .measure_label(x$.measure, x$.estimand)
    kstr  <- if (!is.na(x$.n_class %||% NA)) sprintf("K=%d  ", x$.n_class) else ""
    nstr  <- sprintf("n=%d", x$.n)
    neff  <- if (!is.null(x$.n_eff) && !is.na(x$.n_eff) &&
                  abs(x$.n_eff - x$.n) > 0.5)
                 sprintf("  n_eff=%d", round(x$.n_eff)) else ""
    # Input format badge
    fmt_badge <- switch(x$.input_format %||% "",
        A = " [obs]", B = " [count-CM]", C = " [prob-CM]",
        D = " [soft-prob]", "")

    cat(sprintf(
        "Correlation fit: %s \u00b7 %s%s\n  %s%s%s\n\n",
        mlab, x$.method, fmt_badge, kstr, nstr, neff
    ))
    cat(sprintf("  Estimate : %.*f\n", digits, x$.estimate))

    pct <- round((1 - (x$.alpha %||% 0.05)) * 100)
    if (!is.na(x$.ci_lower))
        cat(sprintf("  %d%% CI   : %s\n", pct,
                    .fmt_ci(x$.ci_lower, x$.ci_upper, digits)))
    if (!is.na(x$.se))
        cat(sprintf("  SE       : %.*f\n", digits, x$.se))
    if (!is.na(x$.z_se))
        cat(sprintf("  SE (z)   : %.*f\n", digits, x$.z_se))
    if (!is.na(x$.p_value))
        cat(sprintf("  p-value  : %s  (H\u2080: \u03c6 = 0)\n",
                    .fmt_pval(x$.p_value, digits)))
    if (!is.null(x$.n_boot) && !is.na(x$.n_boot))
        cat(sprintf("  Resamples: %d\n", as.integer(x$.n_boot)))
    invisible(x)
}


## == #5  summary.corr_fit() ===================================================

#' @export
summary.corr_fit <- function(object, digits = 3, ...) {

    # -- Header block ---------------------------------------------------------
    print(object, digits = digits, ...)
    cat("\n")

    # -- Stored sufficient statistics -----------------------------------------
    has <- c(
        pi_vec = !is.null(object$.pi_vec),
        sigma  = !is.null(object$.sigma),
        dphi   = !is.null(object$.dphi),
        h1     = !is.null(object$.h1_A),
        raw    = !is.null(object$.truth_vec),
        probs  = !is.null(object$.prob_mat)
    )
    stored <- names(has)[has]
    cat(sprintf("  Stored   : %s\n",
        if (length(stored)) paste(stored, collapse = ", ")
        else "(point estimate only)"))

    # -- Data hash ------------------------------------------------------------
    if (!is.na(object$.data_hash %||% NA_character_))
        cat(sprintf("  Hash     : %s\u2026  (paired detection enabled)\n",
                    substr(object$.data_hash, 1L, 16L)))
    else
        cat("  Hash     : NA  (install 'digest' to enable paired detection)\n")

    # -- MCC-specific: min MCC + normalised estimate ---------------------------
    if (!is.null(object$.min_mcc) && !is.na(object$.min_mcc)) {
        cat(sprintf("  min_MCC  : %.*f  (theoretical floor for this dist)\n",
                    digits, object$.min_mcc))
        if (!is.null(object$.est_norm) && !is.na(object$.est_norm))
            cat(sprintf("  Norm est : %.*f  [%.*f, %.*f]\n",
                        digits, object$.est_norm,
                        digits, object$.lower_norm %||% NA_real_,
                        digits, object$.upper_norm %||% NA_real_))
    }

    # -- Class balance and per-class diagnostics -------------------------------
    tb <- object$.truth_balance %||% NA_real_
    if (!is.na(tb))
        cat(sprintf("  Balance  : %.*f  (0=max imbalance, 1=uniform)\n",
                    digits, tb))

    prec <- object$.precision %||% NULL
    rec  <- object$.recall    %||% NULL
    if (!is.null(prec) && !is.null(rec) && !is.null(object$.n_class) &&
        !is.na(object$.n_class)) {
        K <- object$.n_class
        cat(sprintf("  Per-class (K=%d):  Precision  Recall\n", K))
        for (k in seq_len(min(K, 10L))) {
            pk <- if (!is.na(prec[k])) sprintf("%.*f", digits, prec[k]) else "  NA "
            rk <- if (!is.na(rec[k]))  sprintf("%.*f", digits, rec[k])  else "  NA "
            cat(sprintf("    Class %2d :         %s      %s\n", k, pk, rk))
        }
        if (K > 10L)
            cat(sprintf("    ... %d more classes not shown.\n", K - 10L))
    }

    # -- Inference recommendation ----------------------------------------------
    if (existsFunction("suggest_method")) {
        n_eff_use <- object$.n_eff %||% object$.n
        mcc_use   <- if (!is.na(object$.estimate %||% NA)) object$.estimate else NULL
        k_use     <- object$.n_class %||% 2L
        rec_m     <- suggest_method(n_eff_use, mcc_use, k_use)
        if (!identical(rec_m, object$.method))
            cat(sprintf(
                "  Suggest  : method = '%s' recommended for these data ",
                rec_m))
        else
            cat(sprintf("  Suggest  : '%s' is appropriate for these data.",
                        object$.method))
        cat("\n")
    }

    invisible(object)
}


## == #6  vcov.corr_fit() (corrected) ==========================================

#' Asymptotic variance of a fitted correlation estimate
#'
#' For a single-estimate fit, returns the scalar asymptotic variance
#' \eqn{\hat{V}(\hat{\phi})}.
#'
#' When only \code{.z_se} is stored (Fisher z SE), the variance on the
#' original scale is recovered via the delta method:
#' \eqn{\hat{V}(\hat{\phi}) \approx \text{SE}_z^2 \cdot (1 - \hat{\phi}^2)^2}.
#'
#' When both \code{.se} and \code{.z_se} are stored (Hawkins fits),
#' \code{.se^2} is returned directly (more accurate on the original scale).
#'
#' \code{corr_profile} objects override this method to return a K \u00d7 K
#' covariance matrix of the class-specific estimates.
#'
#' @param object A \code{corr_fit} object
#' @param ...    Further arguments (unused)
#' @return Named scalar: asymptotic variance of the estimate
#' @export
vcov.corr_fit <- function(object, ...) {
    est <- object$.estimate %||% NA_real_

    if (!is.na(object$.se)) {
        # Direct SE available (simple, Hawkins both store .se)
        v <- object$.se^2
    } else if (!is.na(object$.z_se) && !is.na(est)) {
        # Fisher z only: back-transform via delta method
        # SE_orig \u2248 SE_z \u00b7 (1 \u2212 \u03c6\u00b2);  Var_orig \u2248 SE_z\u00b2 \u00b7 (1 \u2212 \u03c6\u00b2)\u00b2
        v <- (object$.z_se * (1 - est^2))^2
    } else if (!is.null(object$.dphi) && !is.null(object$.sigma)) {
        # Recompute from sufficient statistics
        n_use <- object$.n_eff %||% object$.n
        v <- as.vector(t(object$.dphi) %*% object$.sigma %*%
                       object$.dphi) / n_use
    } else {
        warning("vcov.corr_fit: SE not available in fit object.", call. = FALSE)
        return(NA_real_)
    }

    names(v) <- .measure_label(object$.measure, object$.estimand)
    v
}


## == End of corrInfer_inference.R (====================================)


## -- Internal stubs: exact MCC power path (full implementation in Session 1.4+) --

#' @noRd
.mcc_var_from_fit <- function(x) {
    # Returns NULL to force the generic Fisher-z power path.
    # The exact MCC variance computation requires .dphi and .sigma;
    # see Session 1.4 for the full implementation.
    NULL
}

#' @noRd
.compute_power_exact <- function(r1, r0, n, V_simple, V_Fisher,
                                  alpha, scale, ha) {
    # Fallback to Fisher-z approximation when exact variance is unavailable.
    za2 <- qnorm(1 - alpha / if (ha == "two-sided") 2 else 1)
    zb_num <- abs(atanh(r1) - atanh(r0)) * sqrt(n - 3)
    pnorm(zb_num - za2)
}
