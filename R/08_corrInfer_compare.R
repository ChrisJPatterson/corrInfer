# Title:  corrInfer \u2014 Paired and Independent Difference Tests
# Session: 0.24.2 (refactor of session 1.5)
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-29
# -----------------------------------------------------------------------------
# Implements .compare_two() \u2014 the workhorse for compare.corr_fit() defined
# in corrInfer_core.R #10. Replaces the session 1.5 implementation with a
# fully parameterised method \u00d7 transform API.
#
# -- Key design change (0.24.2) ------------------------------------------------
# method   = variance ESTIMATOR: "Hawkins", "delta", "Zou"
# transform = CI SCALE: "auto", "atanh", "MT", "none"
#
# These were previously conflated: "Fisher" = delta+atanh, "simple" = delta+none,
# "MT" = delta+MT. The new API separates them cleanly.
#
# transform = "auto" resolution:
#   paired   + measure on (\u22121,1)  \u2192  "MT"    [correct: diff range is (\u22122,2)]
#   paired   + measure on (0,1)   \u2192  "atanh" [correct: diff range is (\u22121,1)]
#   independent (any support)     \u2192  "atanh"
#
# Backward-compat aliases (with deprecation messages):
#   method = "Fisher"  \u2192  method = "delta", transform = "atanh"
#   method = "simple"  \u2192  method = "delta", transform = "none"
#   method = "MT"      \u2192  method = "delta", transform = "MT"
#   (old compare(method="MT") style \u2014 the transform param is the new way)
#
# -- Sections -----------------------------------------------------------------
#   #1  Transform utilities
#   #2  Design / method resolution
#   #3  Paired Hawkins path
#   #4  Paired delta path
#   #5  Paired Zou path
#   #6  Independent paths (delta, Zou, Hawkins)
#   #7  .compare_two() dispatcher
#   #8  tidy.corr_diff() (enhanced)
# -----------------------------------------------------------------------------


## == #1  Transform utilities ===================================================

#' Resolve the effective transform for a compare() call
#'
#' @param measure   Measure string (from fit$.measure)
#' @param transform User-supplied transform argument
#' @param design    Resolved design: "paired" or "independent"
#' @return One of "atanh", "MT", "none"
#' @noRd
.resolve_compare_transform <- function(measure, transform, design) {
    transform <- match.arg(transform, c("auto","atanh","MT","logit","none"))
    if (transform != "auto") return(transform)
    if (identical(measure, "brier")) return("none")      # skill has no lower limit

    support <- .measure_support(measure)  # "(-1,1)" or "(0,1)"

    if (design == "paired") {
        # Paired difference range:
        #   (-1,1) measure \u2192 diff in (-2, 2) \u2192 MT is the right transform
        #   (0, 1) measure \u2192 diff in (-1, 1) \u2192 atanh is the right transform
        return(if (support == "(-1,1)") "MT" else "atanh")
    }

    # Independent designs:
    #   (-1,1) measures: MT (diff range (-2,2); atanh fails when |\u0394| \u2265 1)
    #   (0,1)  measures: atanh (diff ALWAYS in (-1,1); logit(\u0394) undefined when \u0394 \u2264 0)
    #
    # Note on (0,1) independent: atanh is preferred over logit for the difference
    # because:
    #   (a) \u0394 = V1-V2 \u2208 (-1,1) for all (0,1) measures \u2014 atanh is always valid
    #   (b) logit(\u0394) is UNDEFINED when \u0394 \u2264 0 (i.e. when V1 \u2264 V2) \u2014 breaks half
    #       of all possible comparisons
    #   (c) The "logit combination" (log-OR) is available via transform="logit"
    #       explicitly when the user wants a CI for logit(V1)-logit(V2) rather
    #       than for the raw difference V1-V2
    if (support == "(-1,1)") return("MT")
    "atanh"    # (0,1) differences live in (-1,1) \u2192 atanh is natural and safe
}


#' Apply a variance-stabilising transform to a difference estimate
#'
#' Transforms and their derivatives (for delta-method SE propagation):
#'   MT(x)   : \u00bdlog((2+x)/(2\u2212x)), range (\u22122,2) \u2192 (\u2212\u221e,\u221e), f'= 2/(4\u2212x\u00b2)
#'   atanh(x): \u00bdlog((1+x)/(1\u2212x)), range (\u22121,1) \u2192 (\u2212\u221e,\u221e), f'= 1/(1\u2212x\u00b2)
#'   logit(x): log(x/(1\u2212x)),       range (0,1)  \u2192 (\u2212\u221e,\u221e), f'= 1/(x(1\u2212x))
#'   none    : identity
#'
#' For "logit" transform, the function expects the difference to be expressed
#' on the logit scale already (via .indep_delta_logit), so z_logit_diff and
#' the logit z_se are passed via the ci_from_method list.
#'
#' @param estimate   Raw-scale difference r1 - r2 (or V1 - V2)
#' @param se         Raw-scale SE (may be NA for Zou/logit paths)
#' @param ci_from_method  Pre-computed CI from method helper
#' @param transform  "atanh", "MT", "logit", or "none"
#' @param alpha      Significance level
#' @param ha         Alternative: "two-sided", "greater", "less"
#' @param df         Degrees of freedom of the t cutoff; Inf is the normal
#' @return Named list: ci_lower, ci_upper, z_se, p_value
#' @noRd
.apply_diff_transform <- function(estimate, se, ci_from_method,
                                   transform, alpha, ha, df = Inf) {
    za2 <- qt(1 - alpha / 2, df)            # df = Inf is the normal

    p_fn <- function(z_stat, se_z) {
        switch(ha,
            "two-sided" = 2 * pt(-abs(z_stat) / se_z, df),
            "greater"   = pt( z_stat / se_z, df, lower.tail = FALSE),
            "less"      = pt( z_stat / se_z, df, lower.tail = TRUE))
    }

    # -- Transform dispatch: resolve logit\u2192atanh promotion FIRST -------------
    # Promotion chain (applied before CI construction):
    #   logit \u2192 atanh  when z_logit_diff unavailable AND delta \u2264 0 or delta \u2265 1
    #   atanh \u2192 MT     when |delta| \u2265 1
    #
    # Process logit first so promotions chain correctly.

    # -- Logit combination: for (0,1) measures in independent designs ---------
    # The "logit" path uses pre-combined logit z-scores from .indep_delta_logit().
    # Applied to INDIVIDUAL estimates: z_logit_diff = logit(V1) - logit(V2)
    # This is always valid since V1, V2 \u2208 (0,1). The raw diff \u0394 = V1-V2 is
    # never passed to logit() directly.
    #
    # Promotion rule (mirrors atanh \u2192 MT):
    #   logit \u2192 atanh when z_logit_diff is unavailable AND delta \u2264 0 or delta \u2265 1
    #   (i.e., when someone requests logit but the logit-combination path is not
    #   available \u2014 e.g. paired design \u2014 and delta is outside (0,1) where logit
    #   of the raw difference would be undefined)
    if (transform == "logit") {
        if (!is.null(ci_from_method) && !is.null(ci_from_method$.z_logit_diff)) {
            # -- Full logit combination path (independent delta method) -----
            z_ldiff <- ci_from_method$.z_logit_diff
            lz_se   <- ci_from_method$.lz_se
            expit   <- function(x) 1 / (1 + exp(-x))
            return(list(
                ci_lower        = expit(z_ldiff - za2 * lz_se),
                ci_upper        = expit(z_ldiff + za2 * lz_se),
                z_se            = lz_se,
                p_value         = p_fn(z_ldiff, lz_se),
                transform_used  = "logit"
            ))
        }
        # -- Logit combination not available (e.g. paired design, Hawkins, Zou)
        # Promote to atanh, which is valid for the raw difference when \u0394 \u2208 (-1,1).
        # (0,1) measure diffs are always in (-1,1), so atanh always applies here.
        if (estimate <= 0 || estimate >= 1) {
            # \u0394 outside (0,1): logit(\u0394) would be undefined anyway \u2192 atanh always safe
            warning(
                ".apply_diff_transform: transform='logit' with delta=",
                round(estimate, 4), " outside (0,1); promoting to atanh.",
                call. = FALSE
            )
        } else {
            message(
                ".apply_diff_transform: logit combination path unavailable ",
                "(e.g. paired design); promoting transform='logit' to 'atanh'.",
                call. = FALSE
            )
        }
        transform <- "atanh"   # fall through to atanh branch below
    }

    # -- MT transform: f(x) = \u00bdlog((2+x)/(2-x)), valid for ALL |\u0394| < 2 ------
    # Preferred for (-1,1) measures; also the promotion target from atanh when
    # |\u0394| \u2265 1. Always valid for any difference of (-1,1)-bounded estimates.
    if (transform == "MT" && !is.na(se) && se > 0) {
        mt  <- function(x) 0.5 * log((2 + x) / (2 - x))
        mti <- function(x) 2 * (exp(2*x) - 1) / (exp(2*x) + 1)
        denom <- 4 - estimate^2
        if (is.na(denom) || denom <= 0)
            stop(".apply_diff_transform: |estimate| >= 2; impossible for bounded measures.",
                 call. = FALSE)
        mt_se <- se * 2 / denom
        z_MT  <- mt(estimate)
        return(list(
            ci_lower = mti(z_MT - za2 * mt_se),
            ci_upper = mti(z_MT + za2 * mt_se),
            z_se     = mt_se,
            p_value  = p_fn(z_MT, mt_se),
            transform_used = "MT"
        ))
    }

    # -- atanh transform: f(x) = arctanh(x), valid for |x| < 1 ---------------
    # Used for paired (0,1) differences (always in (-1,1)) and as promotion
    # target from logit when z_logit_diff unavailable.
    if (transform == "atanh" && !is.na(se) && se > 0) {
        if (abs(estimate) >= 1) {
            # Promote to MT: atanh undefined when |\u0394| \u2265 1
            warning(
                ".apply_diff_transform: |estimate| = ", round(abs(estimate), 4),
                " \u2265 1; atanh undefined. Promoting to MT.", call. = FALSE)
            mt  <- function(x) 0.5 * log((2 + x) / (2 - x))
            mti <- function(x) 2 * (exp(2*x) - 1) / (exp(2*x) + 1)
            mt_se <- se * 2 / (4 - estimate^2)
            z_MT  <- mt(estimate)
            return(list(
                ci_lower = mti(z_MT - za2 * mt_se),
                ci_upper = mti(z_MT + za2 * mt_se),
                z_se     = mt_se,
                p_value  = p_fn(z_MT, mt_se),
                transform_used = "MT"
            ))
        }
        at_se <- se / (1 - estimate^2)
        z_at  <- atanh(estimate)
        return(list(
            ci_lower = tanh(z_at - za2 * at_se),
            ci_upper = tanh(z_at + za2 * at_se),
            z_se     = at_se,
            p_value  = p_fn(z_at, at_se),
            transform_used = "atanh"
        ))
    }

    # -- Zou path: se=NA, use pre-built CI from method helper -----------------
    if (is.na(se) && !is.null(ci_from_method)) {
        return(list(
            ci_lower = ci_from_method$ci_lower,
            ci_upper = ci_from_method$ci_upper,
            z_se     = ci_from_method$z_se %||% NA_real_,
            p_value  = ci_from_method$p_value
        ))
    }

    # -- Raw scale (transform = "none", or fallback) ---------------------------
    if (!is.na(se) && se > 0) {
        return(list(
            ci_lower = estimate - za2 * se,
            ci_upper = estimate + za2 * se,
            z_se     = NA_real_,
            p_value  = p_fn(estimate, se),
            transform_used = "none"
        ))
    }

    list(ci_lower = NA_real_, ci_upper = NA_real_,
         z_se = NA_real_, p_value = NA_real_)
}


## == #1b  SE recovery utility =================================================

#' Recover raw-scale SE from a fit's stored z_se and .z_transform
#'
#' Each measure stores its SE on the transformed scale in .z_se, using the
#' Jacobian of the measure's natural transform. The inverse Jacobians are:
#'   atanh: d/d\u03c6 [atanh(\u03c6)] = 1/(1-\u03c6\u00b2)   \u2192 SE_raw = z_se \u00d7 (1-\u03c6\u00b2)
#'   logit: d/dV [logit(V)] = 1/(V(1-V)) \u2192 SE_raw = z_se \u00d7 V(1-V)
#'   MT:    d/d\u03c6 [MT(\u03c6)]   = 2/(4-\u03c6\u00b2)   \u2192 SE_raw = z_se \u00d7 (4-\u03c6\u00b2)/2
#'   none: z_se is unused; SE_raw = .se
#'
#' This is needed whenever raw-scale SEs must be combined across fits
#' (e.g. quadrature for independent designs) before applying the target
#' transform's Jacobian.
#'
#' @param fit   A corr_fit object
#' @return Numeric: raw-scale SE; NA if not recoverable
#' @noRd
.z_se_to_raw <- function(fit) {
    phi <- fit$.estimate
    if (is.na(phi)) return(NA_real_)

    # Prefer raw .se directly when available and transform is "none"
    zt <- fit$.z_transform %||% "atanh"

    if (zt == "none" || is.na(fit$.z_se)) {
        return(if (!is.na(fit$.se)) fit$.se else NA_real_)
    }

    z_se <- fit$.z_se
    if (is.na(z_se) || z_se <= 0) return(NA_real_)

    switch(zt,
        "atanh" = z_se * (1 - phi^2),
        "logit" = {
            if (phi <= 0 || phi >= 1) {
                warning(".z_se_to_raw: logit undefined at boundary (phi=",
                        round(phi,4), "); returning NA.", call. = FALSE)
                NA_real_
            } else {
                z_se * phi * (1 - phi)
            }
        },
        "MT"    = z_se * (4 - phi^2) / 2,
        "log1m" = z_se * (1 - phi),
        "log"   = z_se * phi,
        # Unknown transform: return raw .se if available
        {
            warning(".z_se_to_raw: unknown .z_transform = '", zt,
                    "'; using .se.", call. = FALSE)
            if (!is.na(fit$.se)) fit$.se else NA_real_
        }
    )
}


## == #2  Design / method resolution ===========================================

#' @noRd
.resolve_design <- function(fit1, fit2, design) {
    if (design == "paired")      return("paired")
    if (design == "independent") return("independent")
    if (.is_paired(fit1, fit2))  return("paired")
    if (is.na(fit1$.data_hash %||% NA) || is.na(fit2$.data_hash %||% NA)) {
        if (fit1$.n == fit2$.n)
            message(
                "compare(): design = 'auto' but no data hash available.\n",
                "  Both fits have n = ", fit1$.n,
                "; if they share the same subjects\n",
                "  pass design = 'paired' explicitly. Proceeding as independent."
            )
    }
    "independent"
}

#' @noRd
.resolve_method <- function(fit1, fit2, method, design_eff) {
    if (method != "auto") return(method)
    if (design_eff == "paired") {
        has_h1 <- !is.null(fit1$.h1_A) && !is.null(fit2$.h1_A)
        if (has_h1) return("Hawkins")
        has_z  <- !is.na(fit1$.z_se) && !is.na(fit2$.z_se) &&
                  !is.na(fit1$.ci_lower) && !is.na(fit2$.ci_lower)
        if (has_z) return("Zou")
        return("delta")
    }
    # Independent
    has_ci <- !is.na(fit1$.ci_lower) && !is.na(fit2$.ci_lower)
    if (has_ci) return("Zou")
    has_z  <- !is.na(fit1$.z_se) && !is.na(fit2$.z_se)
    if (has_z) return("delta")
    return("delta")
}


## == #3  Paired Hawkins path ====================================================
#
# Returns raw-scale SE plus stored g5/S5 so the dispatcher can re-derive
# the CI on any requested transform scale.
# Returns: estimate, se, z_se (=NA), p_value (raw scale), ci_lower/upper
#          (raw scale), corr12, method, S5, g5, proj5
#
# NOTE: .paired_hawkins() is redefined by each measure file that adds a
# new dispatch. The last definition in load order is active. Each override
# adds a measure-specific branch before falling through to the MCC/\u03c4_b
# 5-component path here.
#
# The dispatcher calls .paired_hawkins() and then overrides the CI using
# .apply_diff_transform() \u2014 so the CI returned here is the raw-scale default.

#' @noRd
.paired_hawkins <- function(fit1, fit2, alpha, ha) {
    # [0.31.37] REGISTRY dispatch. This function used to be REDEFINED by each
    # measure file, each copy carrying the accumulated branches plus its own,
    # on the assumption that the last definition would win. There is no
    # Collate: field, so R sources alphabetically and THIS file loads after
    # every measure file -- clobbering all of them. Measured: the active
    # version carried 4 branches while 20+ handlers sat unreachable in the
    # sources, and paired Hawkins raised "non-conformable arguments" for
    # pearson, ccc, rank_biserial and blomqvist.
    #
    # Registration is additive and resolved by name at call time, so load
    # order cannot drop a handler.
    h <- .paired_hawkins_handler(fit1$.measure)
    if (!is.null(h)) {
        # [0.31.38] OPEN-17. Each registered handler reports its OWN name --
        # "pearson_h1_paired", "ccc_h1_paired", "rank_biserial_DeLong_paired",
        # "blomqvist_h1_paired" -- where callers expect the METHOD name. Two
        # consumers tested `reported == requested` and concluded Hawkins had
        # not run: manifest_vocabulary's .compare_stratum_valid() dropped the
        # stratum, and collate_results.R's provenance gate marked survivors
        # unjudgeable. Both failed on exactly the four measures the 0.31.37
        # registry made reachable, so the fix silently reversed itself one
        # layer up.
        #
        # Hawkins DID run: on a shared-truth paired pearson fixture it returns
        # se = 0.0597077 where Zou returns 0.0618761, while `delta` returns
        # Zou's value exactly -- a real fallback. The computation was never in
        # doubt; only the label was.
        #
        # `.method` names the METHOD. `.method_impl` keeps which handler
        # served it, because that detail is what made this diagnosable.
        hres <- h(fit1, fit2, alpha, ha)
        hres$method_impl <- hres$method
        hres$method      <- "Hawkins"
        return(hres)
    }

    N    <- fit1$.n
    if (N != fit2$.n)
        stop("Hawkins paired: fit1$.n != fit2$.n \u2014 not the same subjects.",
             call. = FALSE)

    phi1 <- fit1$.estimate;  phi2 <- fit2$.estimate
    G1   <- fit1$.G;  H1 <- fit1$.H
    G2   <- fit2$.G;  H2 <- fit2$.H
    GH1  <- sqrt(G1 * H1);  GH2 <- sqrt(G2 * H2)

    proj5 <- cbind(
        h1_A1 = fit1$.h1_A,
        h1_A2 = fit2$.h1_A,
        h1_B1 = fit1$.h1_B,
        h1_B2 = fit2$.h1_B,
        h1_C  = fit1$.h1_C
    )

    is_tau_b <- identical(fit1$.measure, "tau_b")
    scale_N  <- if (is_tau_b) 2 else 1

    deMCC <- phi1 - phi2
    # [0.32.18] scale_N applies to every term. Until 0.32.17 it was on the first two
    # only, so for tau_b the tie terms had half their weight.
    g5 <- scale_N * c(
         1 / (2 * GH1),
        -1 / (2 * GH2),
        -phi1 / (4 * H1),
         phi2 / (4 * H2),
        -deMCC / (4 * G1)
    )

    S5   <- cov(proj5)
    SE   <- sqrt(4 / N * as.vector(t(g5) %*% S5 %*% g5))

    za2  <- qnorm(1 - alpha / 2)
    p    <- switch(ha,
        "two-sided" = 2 * pnorm(-abs(deMCC) / SE),
        "greater"   = pnorm(deMCC / SE, lower.tail = FALSE),
        "less"      = pnorm(deMCC / SE, lower.tail = TRUE))

    # Default CI: raw scale (dispatcher will override with transform)
    list(estimate = deMCC,
         se       = SE,
         z_se     = NA_real_,
         p_value  = p,
         ci_lower = deMCC - za2 * SE,
         ci_upper = deMCC + za2 * SE,
         corr12   = NA_real_,
         method   = "Hawkins",
         S5 = S5, g5 = g5, proj5 = proj5)
}


## == #4  Paired delta path ======================================================

#' Paired delta method
#'
#' SE\u00b2 = V1 + V2 - 2 rho sqrt(V1 V2), with rho from .paired_if_corr()
#' CI   applied by dispatcher via .apply_diff_transform()
#' @noRd
.paired_delta <- function(fit1, fit2, alpha, ha) {
    phi1  <- fit1$.estimate;  phi2 <- fit2$.estimate
    deMCC <- phi1 - phi2

    # [0.32.5] B-121. SE_diff^2 = V1 + V2 - 2 rho sqrt(V1 V2), rho from the
    # per-subject influence values. Until 0.32.4 rho was taken as 0 here.
    # A fit without a gradient (lambda with tied modes) keeps its own SE.
    N  <- fit1$.n
    V1 <- function(f) {
        if (is.null(f$.dphi)) return(f$.se^2)
        S <- f$.sigma %||% varMat(f$.pi_vec)
        as.vector(t(f$.dphi) %*% S %*% f$.dphi) / N
    }
    SE1_sq <- V1(fit1);  SE2_sq <- V1(fit2)
    rho12  <- .paired_if_corr(fit1, fit2)
    SE     <- sqrt(max(0, SE1_sq + SE2_sq - 2 * rho12 * sqrt(SE1_sq * SE2_sq)))

    za2 <- qnorm(1 - alpha / 2)
    p   <- switch(ha,
        "two-sided" = 2 * pnorm(-abs(deMCC) / SE),
        "greater"   = pnorm(deMCC / SE, lower.tail = FALSE),
        "less"      = pnorm(deMCC / SE, lower.tail = TRUE))

    # Raw-scale CI as default (dispatcher overrides via transform)
    list(estimate = deMCC,
         se       = SE,
         z_se     = NA_real_,
         p_value  = p,
         ci_lower = deMCC - za2 * SE,
         ci_upper = deMCC + za2 * SE,
         corr12   = rho12,
         method   = "delta")
}


## == #5  Paired Zou path ========================================================

#' Paired Zou: asymmetric CI from individual stored bounds + between-estimate \u03c1
#'
#' Zou CI construction: SE is not the primary output \u2014 the bounds are.
#' The transform cannot be applied post-hoc because the Zou CI is derived
#' from the individual (transformed) CIs. The p-value uses SE_diff (delta).
#' @noRd
.paired_Zou <- function(fit1, fit2, alpha, ha) {
    r1 <- fit1$.estimate;  l1 <- fit1$.ci_lower;  u1 <- fit1$.ci_upper
    r2 <- fit2$.estimate;  l2 <- fit2$.ci_lower;  u2 <- fit2$.ci_upper
    deMCC <- r1 - r2

    if (any(is.na(c(l1, u1, l2, u2)))) {
        warning("Zou (paired): individual CI is NA; falling back to delta.",
                call. = FALSE)
        return(.paired_delta(fit1, fit2, alpha, ha))
    }

    # Use .z_se_to_raw() to correctly invert the stored transform's Jacobian
    # (atanh, logit, or MT), rather than always applying the atanh formula.
    SE1 <- .z_se_to_raw(fit1);  if (is.na(SE1)) SE1 <- fit1$.se
    SE2 <- .z_se_to_raw(fit2);  if (is.na(SE2)) SE2 <- fit2$.se

    # [0.32.5] B-121. Until 0.32.4 the correlation came from subtracting the two
    # gradients cell by cell. That treats both tables as holding the same people
    # in the same cells, and gave SEs of 4-26% of the right size.
    corr_12 <- if (!is.na(SE1) && !is.na(SE2) && SE1 > 0 && SE2 > 0)
        .paired_if_corr(fit1, fit2) else 0
    SE_diff <- sqrt(max(0, SE1^2 + SE2^2 - 2 * corr_12 * SE1 * SE2))

    rL <- (r1-l1)^2 + (u2-r2)^2 - 2*corr_12*(r1-l1)*(u2-r2)
    rU <- (u1-r1)^2 + (r2-l2)^2 - 2*corr_12*(u1-r1)*(r2-l2)

    if (!is.na(rL) && rL < 0) {
        warning("Zou (paired): negative radicand; falling back to delta.",
                call. = FALSE)
        return(.paired_delta(fit1, fit2, alpha, ha))
    }
    if (!is.na(rU) && rU < 0) {
        warning("Zou (paired): negative radicand; falling back to delta.",
                call. = FALSE)
        return(.paired_delta(fit1, fit2, alpha, ha))
    }

    p <- switch(ha,
        "two-sided" = 2 * pnorm(-abs(deMCC) / SE_diff),
        "greater"   = pnorm(deMCC / SE_diff, lower.tail = FALSE),
        "less"      = pnorm(deMCC / SE_diff, lower.tail = TRUE))
    if (is.nan(p)) p <- 1     # identical fits: no difference and no spread

    list(estimate = deMCC,
         se       = SE_diff,        # used for p-value; CI is non-symmetric
         z_se     = NA_real_,
         p_value  = p,
         ci_lower = deMCC - sqrt(rL),
         ci_upper = deMCC + sqrt(rU),
         corr12   = corr_12,
         method   = "Zou",
         # Flag: Zou CI should not be overridden by transform (it IS the CI)
         .zou_ci  = TRUE)
}


## == #6  Independent paths =====================================================

#' Logit combination for independent (0,1)-bounded measures
#'
#' Analogous to the Fisher z combination for (-1,1) measures. Instead of
#' combining atanh z-scores, this combines logit z-scores:
#'   z_logit_diff = logit(V1) - logit(V2)  [= log odds ratio]
#'   SE_logit     = sqrt(z_se1^2 + z_se2^2)
#'   CI via expit(z_logit_diff \u00b1 za2 \u00b7 SE_logit)
#'
#' IMPORTANT: the CI is for logit(V1)-logit(V2) = log OR, NOT for V1-V2.
#' For a CI on the raw difference, use transform = "atanh" explicitly
#' (valid since V1-V2 \u2208 (-1,1) for (0,1)-bounded measures).
#'
#' @return Named list compatible with .compare_two() dispatch. Also stores
#'   .z_logit_diff and .lz_se for use by .apply_diff_transform("logit").
#' @noRd
.indep_delta_logit <- function(fit1, fit2, alpha, ha) {
    V1 <- fit1$.estimate;  V2 <- fit2$.estimate
    delta  <- V1 - V2

    if (is.na(fit1$.z_se) || is.na(fit2$.z_se))
        stop("Logit combination: .z_se (logit SE) not stored in one or both fits.\n",
             "  Refit with default method (logit CI requires stored .z_se).",
             call. = FALSE)

    # Combine logit z-scores in quadrature (valid for independent samples)
    lz_se    <- sqrt(fit1$.z_se^2 + fit2$.z_se^2)
    z_ldiff  <- log(V1/(1-V1)) - log(V2/(1-V2))   # = log odds ratio
    expit    <- function(x) 1 / (1 + exp(-x))

    # Raw SE (for p-value and fallback)
    SE1_raw  <- fit1$.z_se * V1 * (1 - V1)  # SE_V = z_se * V(1-V)
    SE2_raw  <- fit2$.z_se * V2 * (1 - V2)
    SE_raw   <- sqrt(SE1_raw^2 + SE2_raw^2)

    za2 <- qnorm(1 - alpha / 2)
    p   <- switch(ha,
        "two-sided" = 2 * pnorm(-abs(z_ldiff) / lz_se),
        "greater"   = pnorm( z_ldiff / lz_se, lower.tail = FALSE),
        "less"      = pnorm( z_ldiff / lz_se, lower.tail = TRUE))

    list(estimate       = delta,        # raw diff (for context)
         se             = SE_raw,
         z_se           = lz_se,        # logit-combined SE
         p_value        = p,
         ci_lower       = expit(z_ldiff - za2 * lz_se),
         ci_upper       = expit(z_ldiff + za2 * lz_se),
         corr12         = 0,
         method         = "delta",
         .z_logit_diff  = z_ldiff,
         .lz_se         = lz_se)
}

#' Independent delta: raw-scale SE from atanh z_se via Jacobian inversion
#'
#' Computes the raw-scale SE of the difference by inverting the atanh Jacobian
#' from each fit's stored z_se:
#'   se_raw_i = z_se_i \u00d7 (1 - r_i\u00b2)   [atanh back-transform]
#'   se_raw_diff = sqrt(se_raw_1\u00b2 + se_raw_2\u00b2)
#'
#' The dispatcher then applies .apply_diff_transform() with the requested scale:
#'   MT:    mt_se = se_raw \u00d7 2/(4-\u0394\u00b2)   \u2192 mti(mt(\u0394) \u00b1 za2\u00b7mt_se)
#'   atanh: at_se = se_raw / (1-\u0394\u00b2)     \u2192 tanh(atanh(\u0394) \u00b1 za2\u00b7at_se)
#'   none:  raw CI                       \u2192 \u0394 \u00b1 za2\u00b7se_raw
#'
#' Note: for (0,1) measures in independent designs, use .indep_delta_logit()
#' instead (routed by .compare_two() based on transform_eff).
#' @noRd
.indep_delta <- function(fit1, fit2, alpha, ha) {
    deMCC <- fit1$.estimate - fit2$.estimate

    if (is.na(fit1$.z_se) || is.na(fit2$.z_se)) {
        # Fall back to raw SE if z_se not stored
        SE1_raw <- fit1$.se;  SE2_raw <- fit2$.se
        if (is.na(SE1_raw) || is.na(SE2_raw))
            stop("Independent delta: neither .z_se nor .se stored in fits.",
                 call. = FALSE)
    } else {
        # Invert the stored transform's Jacobian to get raw-scale SE.
        # .z_se_to_raw() reads .z_transform and applies the correct inverse:
        #   atanh: SE_raw = z_se \u00d7 (1-\u03c6\u00b2)
        #   logit: SE_raw = z_se \u00d7 \u03c6(1-\u03c6)    \u2190 crucial for (0,1) measures
        #   MT:    SE_raw = z_se \u00d7 (4-\u03c6\u00b2)/2
        SE1_raw <- .z_se_to_raw(fit1)
        SE2_raw <- .z_se_to_raw(fit2)
    }
    SE_raw <- sqrt(SE1_raw^2 + SE2_raw^2)

    za2 <- qnorm(1 - alpha / 2)
    p   <- switch(ha,
        "two-sided" = 2 * pnorm(-abs(deMCC) / SE_raw),
        "greater"   = pnorm(deMCC / SE_raw, lower.tail = FALSE),
        "less"      = pnorm(deMCC / SE_raw, lower.tail = TRUE))

    list(estimate = deMCC,
         se       = SE_raw,
         z_se     = NA_real_,           # dispatcher applies transform
         p_value  = p,
         ci_lower = deMCC - za2 * SE_raw,  # overridden by dispatcher
         ci_upper = deMCC + za2 * SE_raw,
         corr12   = 0,
         method   = "delta")
}

#' Degrees of freedom for the difference of two independent fits
#'
#' [0.32.11] Welch's formula. A fit without .t_df counts as Inf, so the result
#' is Inf, the normal, unless a fit uses a t cutoff (Hand-Till M).
#' @noRd
.welch_df <- function(fit1, fit2) {
    d <- c(fit1$.t_df %||% Inf, fit2$.t_df %||% Inf)
    if (all(is.infinite(d))) return(Inf)
    v <- c(fit1$.se, fit2$.se)^2
    sum(v)^2 / sum(v^2 / d)
}


#' Independent Zou: asymmetric CI with rho=0 (exact for independent)
#' @noRd
.indep_Zou <- function(fit1, fit2, alpha, ha) {
    r1 <- fit1$.estimate;  l1 <- fit1$.ci_lower;  u1 <- fit1$.ci_upper
    r2 <- fit2$.estimate;  l2 <- fit2$.ci_lower;  u2 <- fit2$.ci_upper
    deMCC <- r1 - r2

    if (any(is.na(c(l1, u1, l2, u2)))) {
        warning("Zou (independent): individual CI is NA; falling back to delta.",
                call. = FALSE)
        return(.indep_delta(fit1, fit2, alpha, ha))
    }

    # Correctly invert the stored transform's Jacobian
    SE1 <- .z_se_to_raw(fit1);  if (is.na(SE1)) SE1 <- fit1$.se
    SE2 <- .z_se_to_raw(fit2);  if (is.na(SE2)) SE2 <- fit2$.se
    SE_diff <- sqrt(SE1^2 + SE2^2)

    rL <- (r1-l1)^2 + (u2-r2)^2   # rho = 0 for independent
    rU <- (u1-r1)^2 + (r2-l2)^2

    df <- .welch_df(fit1, fit2)
    p  <- switch(ha,
        "two-sided" = 2 * pt(-abs(deMCC) / SE_diff, df),
        "greater"   = pt(deMCC / SE_diff, df, lower.tail = FALSE),
        "less"      = pt(deMCC / SE_diff, df, lower.tail = TRUE))

    list(estimate = deMCC,
         se       = SE_diff,
         z_se     = NA_real_,
         p_value  = p,
         ci_lower = deMCC - sqrt(rL),
         ci_upper = deMCC + sqrt(rU),
         corr12   = 0,
         method   = "Zou",
         .zou_ci  = TRUE)
}

#' Independent Hawkins: SE in quadrature from each fit's stored .se
#' @noRd
.indep_Hawkins <- function(fit1, fit2, alpha, ha) {
    deMCC <- fit1$.estimate - fit2$.estimate
    SE1   <- fit1$.se;  SE2 <- fit2$.se

    if (is.na(SE1) || is.na(SE2))
        stop("Independent Hawkins: .se not stored. Refit with method = 'Hawkins'.",
             call. = FALSE)

    SE  <- sqrt(SE1^2 + SE2^2)
    za2 <- qnorm(1 - alpha / 2)
    p   <- switch(ha,
        "two-sided" = 2 * pnorm(-abs(deMCC) / SE),
        "greater"   = pnorm(deMCC / SE, lower.tail = FALSE),
        "less"      = pnorm(deMCC / SE, lower.tail = TRUE))

    list(estimate = deMCC,
         se       = SE,
         z_se     = NA_real_,
         p_value  = p,
         ci_lower = deMCC - za2 * SE,   # overridden by dispatcher
         ci_upper = deMCC + za2 * SE,
         corr12   = 0,
         method   = "Hawkins")
}

## Backward-compat aliases (no transform baked in \u2014 dispatcher applies transform)
#' @noRd
.paired_simple  <- function(fit1, fit2, alpha, ha) .paired_delta(fit1, fit2, alpha, ha)
#' @noRd
.indep_Fisher   <- function(fit1, fit2, alpha, ha) .indep_delta(fit1, fit2, alpha, ha)
#' @noRd
.indep_simple   <- function(fit1, fit2, alpha, ha) {
    deMCC <- fit1$.estimate - fit2$.estimate
    SE1   <- fit1$.se;  SE2 <- fit2$.se
    if (is.na(SE1) || is.na(SE2))
        stop("simple: .se not stored.", call. = FALSE)
    SE  <- sqrt(SE1^2 + SE2^2)
    za2 <- qnorm(1 - alpha / 2)
    p   <- 2 * pnorm(-abs(deMCC) / SE)
    list(estimate=deMCC, se=SE, z_se=NA_real_, p_value=p,
         ci_lower=deMCC-za2*SE, ci_upper=deMCC+za2*SE, corr12=0, method="delta")
}
#' @noRd
.paired_MT <- function(fit1, fit2, alpha, ha) {
    res <- .paired_delta(fit1, fit2, alpha, ha)
    res$method <- "delta"
    # Caller should apply MT transform; here we note it as the old path
    tr <- .apply_diff_transform(res$estimate, res$se, NULL, "MT", alpha, ha)
    res$ci_lower <- tr$ci_lower
    res$ci_upper <- tr$ci_upper
    res$z_se     <- tr$z_se
    res$p_value  <- tr$p_value
    res$method   <- "delta"
    res
}


## == #7  .compare_two() dispatcher ============================================

#' @noRd
.compare_two <- function(fit1, fit2,
                          design    = "auto",
                          method    = "auto",
                          transform = "auto",
                          alpha     = 0.05,
                          ha        = c("two-sided","greater","less")) {
    ha <- match.arg(ha)
    .validate_two_fits(fit1, fit2, ".compare_two()")
    # [0.32.13] AUC, Hand-Till M and HUM share a measure name but not a meaning,
    # and HUM's chance value, 1/K!, changes with the number of classes.
    if (identical(fit1$.measure, "auc_delong")) {
        if (!identical(fit1$.estimand, fit2$.estimand))
            stop("compare(): one fit is ", fit1$.estimand, " and the other ",
                 fit2$.estimand, ", so they estimate different quantities.",
                 call. = FALSE)
        if (identical(fit1$.estimand, "HUM") &&
            length(fit1$.n_class) != length(fit2$.n_class))
            stop("compare(): HUMs with different numbers of classes are on ",
                 "different scales.", call. = FALSE)
    }
    if (identical(fit1$.measure, "brier")) {
        if (!identical(fit1$.estimand, fit2$.estimand))
            stop("compare(): one fit is a Brier score and the other a skill score.",
                 call. = FALSE)
        if (!identical(fit1$.kind, fit2$.kind) || !identical(fit1$.at, fit2$.at) ||
            !identical(length(fit1$.n_class), length(fit2$.n_class)))
            stop("compare(): the Brier fits are for different outcomes: another number of ",
                 "classes, or another time.", call. = FALSE)
    }
    if (identical(fit1$.measure, "repeated_r") &&
        !identical(fit1$.estimand, fit2$.estimand))
        stop("compare(): one fit is the ", fit1$.estimand, " correlation and the other ",
             "the ", fit2$.estimand, " correlation, so they answer different questions.",
             call. = FALSE)
    # [0.32.10] Hand-Till M from a shared score and from class scores are
    # different quantities, so no design makes their difference meaningful.
    if (!identical(fit1$.score_type, fit2$.score_type) &&
        !is.null(fit1$.score_type) && !is.null(fit2$.score_type))
        stop("compare(): one Hand-Till fit uses a shared score and the other class ",
             "scores, so they estimate different quantities.", call. = FALSE)

    design_eff    <- .resolve_design(fit1, fit2, design)
    method_eff    <- .resolve_method(fit1, fit2, method, design_eff)
    transform_eff <- .resolve_compare_transform(fit1$.measure, transform, design_eff)

    # -- Paired dispatch -------------------------------------------------------
    if (design_eff == "paired") {

        if (method_eff == "Hawkins") {
            if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A)) {
                warning(
                    "Hawkins paired: h\u2081 projections missing; falling back to delta.",
                    call. = FALSE
                )
                method_eff <- "delta"
            } else if (fit1$.n != fit2$.n) {
                stop("Hawkins paired: fit1$.n != fit2$.n.", call. = FALSE)
            }
        }

        if (method_eff %in% c("delta","Zou") &&
            is.null(fit1$.dphi) && is.null(fit2$.dphi)) {
            if (method_eff == "delta") {
                warning("delta: .dphi missing; falling back to Zou.", call.=FALSE)
                method_eff <- "Zou"
            }
        }

        res <- switch(method_eff,
            Hawkins = .paired_hawkins(fit1, fit2, alpha, ha),
            delta   = .paired_delta  (fit1, fit2, alpha, ha),
            Zou     = .paired_Zou    (fit1, fit2, alpha, ha),
            simple  = .paired_simple (fit1, fit2, alpha, ha),  # compat alias
            stop("Unknown paired method '", method_eff, "'.", call.=FALSE)
        )

    } else {
        # -- Independent dispatch ----------------------------------------------

        if (method_eff == "delta" && is.na(fit1$.z_se) && is.na(fit2$.z_se)) {
            # Fall back to raw-SE quadrature if z_se missing
            method_eff <- "Hawkins"
        }
        if (method_eff == "Zou" &&
            (is.na(fit1$.ci_lower) || is.na(fit2$.ci_lower))) {
            warning("Zou (independent): CIs missing; falling back to delta.",
                    call. = FALSE)
            method_eff <- "delta"
        }

        # Route (0,1) measures with logit transform to the logit-combination path
        if (transform_eff == "logit" && method_eff == "delta") {
            res <- .indep_delta_logit(fit1, fit2, alpha, ha)
        } else {
            res <- switch(method_eff,
                delta   = .indep_delta  (fit1, fit2, alpha, ha),
                Zou     = .indep_Zou    (fit1, fit2, alpha, ha),
                Hawkins = .indep_Hawkins(fit1, fit2, alpha, ha),
                Fisher  = .indep_Fisher (fit1, fit2, alpha, ha),  # compat alias
                simple  = .indep_simple (fit1, fit2, alpha, ha),  # compat alias
                stop("Unknown independent method '", method_eff, "'.", call.=FALSE)
            )
        }
    }

    # -- Apply transform (override CI from method helper) ---------------------
    # Zou CI: derived from stored individual bounds; cannot be re-derived from SE.
    #   Preserve Zou bounds, but update p_value if transform demands different scale.
    # Logit: CI already built in .indep_delta_logit(); .apply_diff_transform()
    #   will find .z_logit_diff and construct the expit CI.
    # All other methods: apply .apply_diff_transform() to override raw-scale CI.
    df_eff <- res$df %||% if (design_eff == "independent") .welch_df(fit1, fit2) else Inf
    tr <- NULL  # populated below unless Zou (which has its own CI)
    if (!isTRUE(res$.zou_ci)) {
        tr <- .apply_diff_transform(
            estimate       = res$estimate,
            se             = res$se,
            ci_from_method = res,
            transform      = transform_eff,
            alpha          = alpha,
            ha             = ha,
            df             = df_eff
        )
        res$ci_lower <- tr$ci_lower
        res$ci_upper <- tr$ci_upper
        res$z_se     <- tr$z_se
        res$p_value  <- tr$p_value
    }

    # -- Assemble corr_diff ----------------------------------------------------
    # Use the EFFECTIVE transform from the result, not the requested one,
    # since logit may have promoted to atanh inside .apply_diff_transform().
    # Capture the transform actually used (may differ if promotion occurred)
    transform_actual <- if (!is.null(tr) && !is.null(tr$transform_used))
                           tr$transform_used
                       else if (isTRUE(res$.zou_ci))
                           transform_eff  # Zou uses stored CI; keep requested
                       else
                           transform_eff
    new_corr_diff(
        .estimate   = res$estimate,
        .measure    = fit1$.measure,
        .estimand   = fit1$.estimand %||% NA_character_,
        .method     = res$method,
        .method_impl = res$method_impl %||% NA_character_,
        .transform  = transform_actual,
        .design     = design_eff,
        .n          = fit1$.n,
        .n_eff      = fit1$.n_eff %||% fit1$.n,
        .alpha      = alpha,
        .se         = res$se,
        .z_se       = res$z_se,
        .corr12     = res$corr12 %||% NA_real_,
        .p_value    = res$p_value,
        .df         = if (is.finite(df_eff)) df_eff else NA_real_,
        .ci_lower   = res$ci_lower,
        .ci_upper   = res$ci_upper,
        .estimate1  = fit1$.estimate,
        .estimate2  = fit2$.estimate
    )
}


## == #8  tidy.corr_diff() (enhanced) ==========================================

#' @export
tidy.corr_diff <- function(x, ...) {
    data.frame(
        measure    = x$.measure    %||% NA_character_,
        estimand   = x$.estimand   %||% NA_character_,
        design     = x$.design     %||% NA_character_,
        method     = x$.method     %||% NA_character_,
        # [0.31.38] OPEN-17: surfaced so the harness can record WHICH handler
        # served a registry-dispatched method without inferring it from a name.
        method_impl = x$.method_impl %||% NA_character_,
        transform  = x$.transform  %||% NA_character_,
        estimate   = x$.estimate   %||% NA_real_,
        estimate1  = x$.estimate1  %||% NA_real_,
        estimate2  = x$.estimate2  %||% NA_real_,
        se         = x$.se         %||% NA_real_,
        z_se       = x$.z_se       %||% NA_real_,
        corr12     = x$.corr12     %||% NA_real_,
        p_value    = x$.p_value    %||% NA_real_,
        ci_lower   = x$.ci_lower   %||% NA_real_,
        ci_upper   = x$.ci_upper   %||% NA_real_,
        n          = x$.n          %||% NA_integer_,
        n_eff      = x$.n_eff      %||% NA_real_,
        alpha      = x$.alpha      %||% NA_real_,
        stringsAsFactors = FALSE
    )
}


## == End of 08_corrInfer_compare.R ============================================
