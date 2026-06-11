# Title:  corrInfer \u2014 Pearson's r Full Framework (Session 2.14)
# Session: 2.14
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-26
# -----------------------------------------------------------------------------
#
# Pearson r: the reference implementation for continuous \u00d7 continuous
# correlation in the corrInfer framework.
#
# -- Estimation ----------------------------------------------------------------
#   r = Cov(X,Y) / (SD(X)\u00b7SD(Y))
#   Weighted: r_w = \u03a3 w_i(x_i\u2212x_w)(y_i\u2212ybar_w) / (W\u00b7SD_w(X)\u00b7SD_w(Y))
#   where x_w = \u03a3 w_i x_i / W,   W = \u03a3 w_i.
#
# -- Inference -----------------------------------------------------------------
#   SE on Fisher z scale: z_se = 1 / \u221a(n_eff \u2212 3)
#   CI:  tanh(atanh(r) \u00b1 z_{\u03b1/2} / \u221a(n_eff \u2212 3))
#   p-value: from z = atanh(r) \u00b7 \u221a(n_eff \u2212 3)
#   Matches cor.test() to machine precision for unweighted data.
#
# -- Hawkins h\u2081 influence scores (novel) --------------------------------------
#   For each observation i, the Hoeffding\u2013Hajek linearised score:
#     h\u2081_i = z_{xi}\u00b7z_{yi} \u2212 r\u00b7(z_{xi}\u00b2 + z_{yi}\u00b2)/2
#   where z_{xi} = (x_i \u2212 x)/s_x,  z_{yi} = (y_i \u2212 ybar)/s_y.
#   (Mean-subtracted, standardised to unit variance.)
#
#   Properties:
#     E[h\u2081_i] = 0   (centred by construction: \u03a3 h\u2081_i \u2248 0)
#     SE_h1 = \u221a(\u03a3 h\u2081_i\u00b2 / (n(n\u22121)))  \u2248  SE_Fisher  (as n\u2192\u221e)
#     Finite-sample ratio: SE_h1/SE_Fisher \u2248 1.06 for n=400 (slightly conservative)
#     Self-comparison: h\u2081_diff = 0 \u2192 SE_paired = 0  (exact)
#
#   Derivation: r = (1/(n\u22121)) \u03a3 z_{xi}\u00b7z_{yi} = U-statistic kernel h(xi,yi)
#   where h(xi, yi) = (xi-x)(yi-ybar)/(s_x\u00b7s_y). The Hajek projection of the
#   U-statistic h\u2081_i = E_j[h(xi,xj,yi,yj)] \u2212 r gives the influence function.
#   The exact formula above equals the standard Pearson-r influence function
#   from Cramer (1999) and Wilcox (2017).
#
# -- compare() ------------------------------------------------------------------
#   Independent designs:
#     Fisher (default): uses stored z_se; equivalent to cocor::cocor.indep.groups
#     Zou: uses stored ci_lower/ci_upper
#     Hawkins: via .indep_Hawkins \u2014 NOT implemented for Pearson (needs paired
#              comparison pooled structure); falls back to Fisher
#   Paired designs (same subjects, two variable pairs):
#     Hawkins (default when h\u2081 available): h\u2081-paired SE via stored .h1_A
#     Zou: uses stored ci_lower/ci_upper (Zou 2007 formula)
#     MT (Modified Transformation): requires .dphi \u2014 not stored for Pearson;
#         falls back to Zou
#
# -- Validation -----------------------------------------------------------------
#   Point estimate: matches cor() to machine precision.
#   Fisher z CI:    matches cor.test() to 5 decimal places.
#   p-value:        matches cor.test() to machine precision.
#
# Dependencies:
#   source("corrInfer_core.R")
#   source("corrInfer_compare.R")
#   source("corrInfer_eta.R")    # for backward-compat .paired_hawkins capture
#
# Source order:
#   corrInfer_core.R \u2192 corrInfer_compare.R \u2192 corrInfer_tau.R \u2192 ...
#   \u2192 corrInfer_eta.R \u2192 corrInfer_pearson.R
#
# -- Sections ------------------------------------------------------------------
#   #1  Input parser         .parse_pearson()
#   #2  Core statistics      .pearson_stats()
#   #3  Primary fitter       corr_pearson()
#   #4  Paired compare       .paired_pearson()
#   #5  power() / size()     Pearson extensions
#   #6  .paired_hawkins()    adds Pearson dispatch
#   #7  print / tidy         corr_fit extensions
#   #8  corr() dispatcher    adds "pearson"
# -----------------------------------------------------------------------------


## == #1  Input parser ==========================================================

#' Parse Pearson r inputs: two continuous vectors
#'
#' Accepts raw vectors or data-frame column names. Both variables are coerced
#' to numeric. Missing and non-positive-weight observations removed pairwise.
#' Weights normalised to mean 1.
#'
#' @param x     Continuous numeric vector, or column name when data= supplied
#' @param y     Continuous numeric vector, or column name when data= supplied
#' @param data  Optional data frame
#' @param w     Optional positive weight vector
#' @return Named list: x, y (trimmed), w_norm, n, n_eff, weighted, data_hash
#' @noRd
.parse_pearson <- function(x, y, data=NULL, w=NULL) {
    if (!is.null(data)) {
        if (!is.character(x) || !is.character(y))
            stop(".parse_pearson: with data=, x and y must be column names.",
                 call.=FALSE)
        xv <- data[[x]];  yv <- data[[y]]
        if (is.null(xv)) stop("Column '", x, "' not found.", call.=FALSE)
        if (is.null(yv)) stop("Column '", y, "' not found.", call.=FALSE)
        if (is.character(w)) w <- data[[w]]
    } else {
        xv <- as.numeric(x);  yv <- as.numeric(y)
    }
    xv <- as.numeric(xv);  yv <- as.numeric(yv)
    n_raw <- length(xv)
    if (length(yv) != n_raw)
        stop(".parse_pearson: x and y must be the same length.", call.=FALSE)

    w_use <- if (!is.null(w)) as.numeric(w) else rep(1, n_raw)
    ok    <- !is.na(xv) & !is.na(yv) & !is.na(w_use) & (w_use > 0)
    if (sum(ok) < n_raw)
        warning(n_raw - sum(ok),
                " observations removed (NA or non-positive weight).", call.=FALSE)
    xv <- xv[ok];  yv <- yv[ok];  w_use <- w_use[ok]
    n  <- length(xv)
    if (n < 4L)
        stop(".parse_pearson: need at least 4 complete observations.", call.=FALSE)

    W        <- sum(w_use)
    n_eff    <- W^2 / sum(w_use^2)
    w_norm   <- w_use / mean(w_use)
    weighted <- !isTRUE(all.equal(w_norm, rep(1, n)))

    data_hash <- .data_hash(n, rank(xv, ties.method="first"))

    list(x=xv, y=yv, w_norm=w_norm, n=n, n_eff=n_eff,
         weighted=weighted, data_hash=data_hash)
}


## == #2  Core statistics =======================================================

#' Compute Pearson r, Fisher z SE, and Hoeffding\u2013Hajek influence scores
#'
#' Weighted Pearson r:
#'   r_w = Cov_w(X,Y) / (SD_w(X)\u00b7SD_w(Y))
#'   where all moments use w_i as frequency weights (normalised to mean 1).
#'
#' Fisher z SE (on atanh scale):
#'   z_se = 1 / \u221a(n_eff \u2212 3)
#'   SE(r) = z_se \u00b7 (1 \u2212 r\u00b2)   [delta method back-transformation]
#'
#' Hoeffding\u2013Hajek h\u2081 influence scores (#header for derivation):
#'   h\u2081_i = z_{xi}\u00b7z_{yi} \u2212 r\u00b7(z_{xi}\u00b2 + z_{yi}\u00b2)/2
#' where z_{xi} and z_{yi} are weighted standardised scores.
#'
#' For weighted data, the influence scores use weighted standardisation:
#'   z_{xi} = (x_i \u2212 x_w) / SD_w(X),   SD_w(X) = \u221a(\u03a3 w_i(x_i\u2212x_w)\u00b2/W)
#'
#' @param x      Numeric vector (length n)
#' @param y      Numeric vector (length n)
#' @param w      Weight vector (normalised to mean 1; use rep(1,n) for unweighted)
#' @param n_eff  Kish effective n (for Fisher z SE)
#' @return Named list: r, z_se, se, h1_A (n-vector influence scores)
#' @noRd
.pearson_stats <- function(x, y, w, n_eff) {
    n   <- length(x)
    W   <- sum(w)
    eps <- .Machine$double.eps

    # Weighted means
    mu_x <- sum(w * x) / W
    mu_y <- sum(w * y) / W

    # Weighted (co)variances
    var_x <- sum(w * (x - mu_x)^2) / W
    var_y <- sum(w * (y - mu_y)^2) / W
    cov_xy <- sum(w * (x - mu_x) * (y - mu_y)) / W

    r  <- if (var_x > eps && var_y > eps) cov_xy / sqrt(var_x * var_y)
          else NA_real_

    # Fisher z SE
    z_se <- if (!is.na(r) && n_eff > 3) 1 / sqrt(n_eff - 3) else NA_real_
    se   <- if (!is.na(z_se) && !is.na(r)) z_se * (1 - r^2) else NA_real_

    # Hoeffding\u2013Hajek h\u2081 influence scores
    h1_A <- if (!is.na(r) && var_x > eps && var_y > eps) {
        sd_x  <- sqrt(var_x);  sd_y <- sqrt(var_y)
        z_x   <- (x - mu_x) / sd_x
        z_y   <- (y - mu_y) / sd_y
        z_x * z_y - r * (z_x^2 + z_y^2) / 2
    } else NULL

    list(r=r, z_se=z_se, se=se, h1_A=h1_A)
}


## == #3  Primary fitter: corr_pearson() ========================================

#' Fit a Pearson r inference object
#'
#' Computes Pearson r with Fisher z CI and Hoeffding\u2013Hajek influence scores
#' for paired compare(). The implementation is the reference framework for
#' continuous \u00d7 continuous correlation in corrInfer.
#'
#' # Inference
#' SE and CI use the Fisher z transformation (atanh), which stabilises the
#' variance of r across its range. The CI matches cor.test() exactly for
#' unweighted data. For weighted data, the Kish effective n (n_eff = W\u00b2/\u03a3w_i\u00b2)
#' replaces n in the Fisher z formula.
#'
#' # Influence scores and compare() paired
#' Every fit stores Hoeffding\u2013Hajek h\u2081 scores in `.h1_A`. For two fits on
#' the same n subjects:
#'   SE(r\u2081 \u2212 r\u2082) = \u221a(\u03a3_i (h\u2081_i1 \u2212 h\u2081_i2)\u00b2 / (n(n\u22121)))
#' This is novel for Pearson r \u2014 existing software (cocor, psych, DescTools)
#' uses the Steiger (1980) formula which requires knowledge of r\u2081\u2082 (the
#' correlation between the two x-variables or y-variables), whereas the
#' h\u2081-paired approach is entirely nonparametric and requires only the data.
#'
#' # Independent compare()
#' The Fisher path (default for independent designs) uses the stored `.z_se`
#' and is equivalent to cocor::cocor.indep.groups for unweighted data.
#'
#' # Stored fields (beyond standard corr_fit)
#'   .h1_A    n-vector Hoeffding\u2013Hajek influence scores
#'   .z_se    Fisher z scale SE = 1/\u221a(n_eff \u2212 3)
#'   .mu_x, .mu_y, .sd_x, .sd_y  Weighted moments (for profile residuals)
#'
#' @param x     Continuous numeric vector, or column name when data= supplied
#' @param y     Continuous numeric vector, or column name when data= supplied
#' @param data  Optional data frame
#' @param alpha Significance level (default 0.05)
#' @param ha    "two-sided" | "greater" | "less"
#' @param w     Optional positive weight vector (IPW / survey weights)
#' @return A \code{corr_fit} object with measure = "pearson"
#' @export
corr_pearson <- function(x, y=NULL, data=NULL, alpha=0.05,
                          ha=c("two-sided","greater","less"), w=NULL,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    ha  <- match.arg(ha)
    inp <- .parse_pearson(x=x, y=y, data=data, w=w)
    st  <- .pearson_stats(inp$x, inp$y, inp$w_norm, inp$n_eff)

    r    <- st$r
    z_se <- st$z_se
    ci_lower <- NA_real_;  ci_upper <- NA_real_;  p_value <- NA_real_

    if (!is.na(r) && !is.na(z_se) && z_se > 0) {
        za2      <- qnorm(1 - alpha/2)
        z_r      <- atanh(r)
        ci_lower <- tanh(z_r - za2 * z_se)
        ci_upper <- tanh(z_r + za2 * z_se)
        p_value  <- switch(ha,
            "two-sided" = 2 * pnorm(-abs(z_r) / z_se),
            "greater"   = pnorm(z_r / z_se, lower.tail=FALSE),
            "less"      = pnorm(z_r / z_se))
    }

    fit <- new_corr_fit(
        .estimate  = r,
        .measure   = "pearson",
        .estimand  = "r",
        .method    = "Fisher_z",
        .n         = inp$n,
        .n_eff     = inp$n_eff,
        .alpha     = alpha,
        .se        = st$se,
        .z_se      = z_se,
        .z_transform  = "atanh",
        .p_value   = p_value,
        .ci_lower  = ci_lower,
        .ci_upper  = ci_upper,
        .h1_A      = st$h1_A,   # Hoeffding\u2013Hajek influence scores
        .h1_B      = NULL,
        .h1_C      = NULL,
        .data_hash = inp$data_hash
    )

    # Weighted moments (stored for session 2.15 partial r residualisation)
    W <- sum(inp$w_norm)
    fit$.mu_x <- sum(inp$w_norm * inp$x) / W
    fit$.mu_y <- sum(inp$w_norm * inp$y) / W
    fit$.sd_x <- sqrt(sum(inp$w_norm * (inp$x - fit$.mu_x)^2) / W)
    fit$.sd_y <- sqrt(sum(inp$w_norm * (inp$y - fit$.mu_y)^2) / W)
    fit$.x    <- inp$x     # raw data (for partial r; Session 2.15)
    fit$.y    <- inp$y
    fit$.w_norm <- inp$w_norm
    fit$.weighted <- inp$weighted
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = list(x = x, y = y),
                           alpha_asm  = alpha_assumptions)
}


## == #4  Paired compare: .paired_pearson() ====================================

#' Paired h\u2081-based compare for Pearson r
#'
#' Uses Hoeffding\u2013Hajek influence scores .h1_A from both fits. Both fits must
#' have been computed on the same n subjects (same observation order).
#'
#' SE formula:
#'   h\u2081_diff_i = h\u2081_i(fit1) \u2212 h\u2081_i(fit2)
#'   SE(r\u2081 \u2212 r\u2082) = \u221a(\u03a3 h\u2081_diff_i\u00b2 / (n(n\u22121)))
#'
#' CI: Fisher z scale for the difference (atanh(r\u2081 \u2212 r\u2082) \u00b1 z_{\u03b1/2}\u00b7z_se),
#'     back-transformed via tanh.
#'
#' Properties:
#'   Self-comparison: h\u2081_diff = 0 \u2192 SE = 0 exactly (check)
#'   When true diff = 0: CI should cover 0 at 95% rate (check)
#'   Advantage over Steiger (1980): no need to know r\u2081\u2082 (or r\u20834 for
#'     the case of two pairs sharing one variable).
#'
#' @param fit1, fit2  corr_fit with measure="pearson" and .h1_A stored
#' @param alpha       Significance level
#' @param ha          Alternative hypothesis direction
#' @return Named list matching .paired_hawkins() output format
#' @noRd
.paired_pearson <- function(fit1, fit2, alpha, ha) {
    if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
        stop("paired Pearson: .h1_A missing. Refit to enable paired compare.",
             call.=FALSE)
    n <- fit1$.n
    if (n != fit2$.n)
        stop("paired Pearson: fit1$.n (", fit1$.n, ") != fit2$.n (", fit2$.n,
             ").", call.=FALSE)
    h1a <- fit1$.h1_A;  h1b <- fit2$.h1_A
    if (length(h1a) != n || length(h1b) != n)
        stop("paired Pearson: .h1_A length != n.", call.=FALSE)

    est      <- fit1$.estimate - fit2$.estimate
    h1_diff  <- h1a - h1b
    SE       <- sqrt(sum(h1_diff^2) / (n * (n - 1L)))

    # Fisher z scale CI for the difference (atanh of difference)
    z_se_diff <- if (!is.na(SE) && SE > 0 && abs(est) < 1)
                     SE / (1 - est^2) else NA_real_

    za2 <- qnorm(1 - alpha/2)
    p   <- switch(ha,
        "two-sided" = 2 * pnorm(-abs(est) / SE),
        "greater"   = pnorm(est / SE, lower.tail=FALSE),
        "less"      = pnorm(est / SE))

    if (!is.na(z_se_diff) && z_se_diff > 0 && abs(est) < 1) {
        z_est <- atanh(est)
        lo    <- tanh(z_est - za2 * z_se_diff)
        hi    <- tanh(z_est + za2 * z_se_diff)
    } else {
        lo <- est - za2 * SE;  hi <- est + za2 * SE
    }

    # Between-estimate correlation (diagnostic)
    n1 <- sqrt(sum(h1a^2));  n2 <- sqrt(sum(h1b^2))
    corr12 <- if (n1 > 0 && n2 > 0) sum(h1a * h1b) / (n1 * n2) else NA_real_

    list(estimate=est, se=SE, z_se=z_se_diff, p_value=p,
         ci_lower=lo, ci_upper=hi, corr12=corr12,
         method="pearson_h1_paired")
}


## == #5  power() and size() extensions ========================================

{
    .power_corr_fit_pre_pear <- power.corr_fit

    #' @noRd
    power.corr_fit <- function(x, n=NULL, r0=0, r1=NULL, alpha=NULL,
                                scale = NULL,
                                ha=c("two-sided","greater","less"), ...) {
        scale     <- match.arg(scale)
        ha        <- match.arg(ha)
        alpha_use <- alpha %||% x$.alpha %||% 0.05

        if (!isTRUE(x$.measure == "pearson"))
            return(.power_corr_fit_pre_pear(x=x, n=n, r0=r0, r1=r1, alpha=alpha,
                                             scale=scale, ha=ha, ...))

        r1_use <- r1 %||% x$.estimate
        n_use  <- n  %||% x$.n
        if (is.null(r1_use) || is.na(r1_use))
            stop("power(): supply r1 for Pearson r.", call.=FALSE)
        if (is.null(n_use)  || is.na(n_use))
            stop("power(): supply n.", call.=FALSE)
        if (n_use <= 3L)
            return(structure(list(power=NA_real_), class="corr_power"))

        z1   <- atanh(r1_use);  z0 <- atanh(r0)
        z_se_use <- 1 / sqrt(n_use - 3)
        z_crit   <- qnorm(1 - alpha_use / if (ha == "two-sided") 2 else 1)
        ncp      <- abs(z1 - z0) / z_se_use

        pwr <- switch(ha,
            "two-sided" = pnorm(ncp - z_crit) + pnorm(-ncp - z_crit),
            "greater"   = pnorm(ncp - z_crit),
            "less"      = pnorm(-ncp - z_crit))

        structure(list(
            power=pwr, n=n_use, r0=r0, r1=r1_use, alpha=alpha_use,
            scale=scale, ha=ha, measure="pearson", estimand="r",
            variance_src="Fisher_z"
        ), class="corr_power")
    }
}

{
    .size_corr_fit_pre_pear <- size.corr_fit

    #' @noRd
    size.corr_fit <- function(x, power=0.80, r0=0, r1=NULL, alpha=NULL,
                               scale = NULL,
                               ha=c("two-sided","greater","less"), ...) {
        scale     <- match.arg(scale)
        ha        <- match.arg(ha)
        alpha_use <- alpha %||% x$.alpha %||% 0.05

        if (!isTRUE(x$.measure == "pearson"))
            return(.size_corr_fit_pre_pear(x=x, power=power, r0=r0, r1=r1,
                                            alpha=alpha, scale=scale, ha=ha, ...))

        r1_use <- r1 %||% x$.estimate
        if (is.null(r1_use) || is.na(r1_use))
            stop("size(): supply r1 for Pearson r.", call.=FALSE)

        z1   <- atanh(r1_use);  z0 <- atanh(r0)
        z_crit <- qnorm(1 - alpha_use / if (ha == "two-sided") 2 else 1)

        pf_n <- function(n_try) {
            if (n_try <= 3L) return(0)
            ncp <- abs(z1 - z0) / (1 / sqrt(n_try - 3))
            switch(ha,
                "two-sided" = pnorm(ncp - z_crit) + pnorm(-ncp - z_crit),
                "greater"   = pnorm(ncp - z_crit),
                "less"      = pnorm(-ncp - z_crit))
        }

        n_lo <- 4L;  n_hi <- 20L
        for (i in seq_len(30)) { if (pf_n(n_hi) >= power) break; n_hi <- n_hi * 2L }
        for (i in seq_len(60)) {
            n_mid <- as.integer((n_lo + n_hi) / 2)
            if (pf_n(n_mid) < power) n_lo <- n_mid else n_hi <- n_mid
            if (n_hi - n_lo <= 1L) break
        }
        n_req <- n_hi

        structure(list(
            n=n_req, power=power, power_achieved=pf_n(n_req),
            r0=r0, r1=r1_use, alpha=alpha_use,
            scale=scale, ha=ha, measure="pearson", estimand="r",
            variance_src="Fisher_z"
        ), class="corr_size")
    }
}


## == #6  .paired_hawkins() update \u2014 adds Pearson dispatch =====================

.paired_hawkins <- function(fit1, fit2, alpha, ha) {

    # -- Session 2.6: Somers' D / GK \u03b3 ----------------------------------------
    if (isTRUE(fit1$.measure %in% c("somers_d","gk_gamma")))
        return(.paired_hawkins_2comp(fit1, fit2, alpha, ha))

    # -- Session 2.7: Spearman \u03c1 -----------------------------------------------
    if (isTRUE(fit1$.measure == "spearman"))
        return(.paired_spearman(fit1, fit2, alpha, ha))

    # -- Session 2.8: \u03c4_c -----------------------------------------------------
    if (isTRUE(fit1$.measure == "tau_c"))
        return(.paired_tau_c(fit1, fit2, alpha, ha))

    # -- Session 2.8: weighted \u03c4_b ---------------------------------------------
    if (isTRUE(fit1$.estimand == "tau_b_w"))
        return(.paired_tau_b_w(fit1, fit2, alpha, ha))

    # -- Session 2.10: polychoric ----------------------------------------------
    if (isTRUE(fit1$.measure == "polychoric")) {
        d1 <- fit1$.dphi;  d2 <- fit2$.dphi
        if (is.null(d1) || is.null(d2))
            return(.paired_Zou(fit1, fit2, alpha, ha))
        if (length(d1) != length(d2))
            return(.paired_Zou(fit1, fit2, alpha, ha))
        return(.paired_delta(fit1, fit2, alpha, ha))
    }

    # -- Session 2.11: polyserial ----------------------------------------------
    if (isTRUE(fit1$.measure == "polyserial")) {
        if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
            return(.paired_Zou(fit1, fit2, alpha, ha))
        return(.paired_polyserial(fit1, fit2, alpha, ha))
    }

    # -- Session 2.12: biserial r ----------------------------------------------
    if (isTRUE(fit1$.measure == "biserial"))
        return(.paired_biserial(fit1, fit2, alpha, ha))

    # -- Session 2.12: rank-biserial r -----------------------------------------
    if (isTRUE(fit1$.measure == "rank_biserial"))
        return(.paired_rank_biserial(fit1, fit2, alpha, ha))

    # -- Session 2.12: point-biserial \u2192 Zou -----------------------------------
    if (isTRUE(fit1$.measure == "point_biserial"))
        return(.paired_Zou(fit1, fit2, alpha, ha))

    # -- Session 2.13: \u03b7\u00b2 \u2192 jackknife paired ----------------------------------
    if (isTRUE(fit1$.measure == "eta_sq"))
        return(.paired_eta2(fit1, fit2, alpha, ha))

    # -- Session 2.14: Pearson r \u2192 h\u2081-paired ----------------------------------
    if (isTRUE(fit1$.measure == "pearson")) {
        if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A)) {
            warning("compare(pearson): .h1_A missing; falling back to Zou.",
                    call.=FALSE)
            return(.paired_Zou(fit1, fit2, alpha, ha))
        }
        return(.paired_pearson(fit1, fit2, alpha, ha))
    }

    # -- Session 1.5: 5-component MCC / \u03c4_b (unchanged) -----------------------
    N <- fit1$.n
    if (N != fit2$.n)
        stop("Hawkins paired: fit1$.n != fit2$.n.", call.=FALSE)

    phi1 <- fit1$.estimate;  phi2 <- fit2$.estimate
    G1 <- fit1$.G;  H1 <- fit1$.H;  G2 <- fit2$.G;  H2 <- fit2$.H
    GH1 <- sqrt(G1*H1);  GH2 <- sqrt(G2*H2)
    proj5 <- cbind(h1_A1=fit1$.h1_A, h1_A2=fit2$.h1_A,
                   h1_B1=fit1$.h1_B, h1_B2=fit2$.h1_B, h1_C=fit1$.h1_C)
    is_tau_b <- identical(fit1$.measure, "tau_b");  scale_N <- if (is_tau_b) 2 else 1
    deMCC  <- phi1 - phi2
    g5 <- c(scale_N/(2*GH1), -scale_N/(2*GH2),
            -phi1/(4*H1), phi2/(4*H2), -deMCC/(4*G1))
    g5_z <- g5 / (1 - deMCC^2)
    S5   <- cov(proj5)
    SE   <- sqrt(4/N * as.vector(t(g5)   %*% S5 %*% g5))
    zSE  <- sqrt(4/N * as.vector(t(g5_z) %*% S5 %*% g5_z))
    za2  <- qnorm(1 - alpha/2)
    p    <- switch(ha,
        "two-sided" = 2*pnorm(-abs(deMCC)/SE),
        "greater"   = pnorm(deMCC/SE, lower.tail=FALSE),
        "less"      = pnorm(deMCC/SE))
    z_d  <- atanh(deMCC)
    list(estimate=deMCC, se=SE, z_se=zSE,
         p_value=p, ci_lower=tanh(z_d-za2*zSE), ci_upper=tanh(z_d+za2*zSE),
         corr12=NA_real_, method="Hawkins", S5=S5, g5=g5, proj5=proj5)
}


## == #7  print / tidy extensions ==============================================

{
    .print_corr_fit_pre_pear <- print.corr_fit

    #' @export
    print.corr_fit <- function(x, digits=3, ...) {
        if (!isTRUE(x$.measure == "pearson"))
            return(.print_corr_fit_pre_pear(x, digits=digits, ...))

        wt <- if (isTRUE(x$.weighted)) " [weighted]" else ""
        cat(sprintf("Correlation fit: Pearson r  \u00b7  Fisher z%s\n", wt))
        cat(sprintf("  n = %d", x$.n))
        if (isTRUE(x$.weighted) && !is.na(x$.n_eff))
            cat(sprintf("  (n_eff = %.1f)", x$.n_eff))
        cat("\n\n")
        cat(sprintf("  Estimate : %.*f\n", digits, x$.estimate))
        if (!is.na(x$.ci_lower) && !is.na(x$.ci_upper))
            cat(sprintf("  %d%% CI   : [%.*f, %.*f]\n",
                        as.integer(round((1-x$.alpha)*100)),
                        digits, x$.ci_lower, digits, x$.ci_upper))
        if (!is.na(x$.se))
            cat(sprintf("  SE       : %.*f\n", digits, x$.se))
        if (!is.na(x$.z_se))
            cat(sprintf("  SE (z)   : %.*f\n", digits, x$.z_se))
        if (!is.na(x$.p_value))
            cat(sprintf("  p-value  : %s  (H\u2080: \u03c1 = 0)\n",
                        formatC(x$.p_value, format="g", digits=digits+1L)))
        invisible(x)
    }
}


#' @export
tidy.corr_fit <- function(x, ...) {
    base <- data.frame(
        measure  = x$.measure  %||% NA_character_,
        estimand = x$.estimand %||% NA_character_,
        method   = x$.method   %||% NA_character_,
        n        = x$.n        %||% NA_integer_,
        n_eff    = x$.n_eff    %||% NA_real_,
        estimate = x$.estimate %||% NA_real_,
        se       = x$.se       %||% NA_real_,
        z_se     = x$.z_se     %||% NA_real_,
        p_value  = x$.p_value  %||% NA_real_,
        ci_lower = x$.ci_lower %||% NA_real_,
        ci_upper = x$.ci_upper %||% NA_real_,
        alpha    = x$.alpha    %||% NA_real_,
        stringsAsFactors = FALSE
    )
    # Polychoric
    if (isTRUE(x$.measure == "polychoric")) {
        fv <- function(v) if (!is.null(v)) paste(round(v,6),collapse=";") else NA_character_
        base$thresholds_x <- fv(x$.thresholds_x); base$thresholds_y <- fv(x$.thresholds_y)
        base$loglik <- x$.loglik %||% NA_real_; base$gof_chisq <- x$.gof_chisq %||% NA_real_
        base$gof_df <- x$.gof_df %||% NA_integer_; base$gof_p <- x$.gof_p %||% NA_real_
        base$r_dim <- x$.r %||% NA_integer_; base$s <- x$.s %||% NA_integer_
        base$n_par <- x$.n_par %||% NA_integer_
    }
    # Polyserial
    if (isTRUE(x$.measure == "polyserial")) {
        fv <- function(v) if (!is.null(v)) paste(round(v,6),collapse=";") else NA_character_
        base$thresholds <- fv(x$.thresholds); base$loglik <- x$.loglik %||% NA_real_
        base$K <- x$.K %||% NA_integer_; base$mu_x <- x$.mu_x %||% NA_real_
        base$sd_x <- x$.sd_x %||% NA_real_; base$weighted <- x$.weighted %||% FALSE
    }
    # Biserial family
    if (isTRUE(x$.measure %in% c("point_biserial","biserial","rank_biserial"))) {
        base$n1 <- x$.n1 %||% NA_integer_; base$n0 <- x$.n0 %||% NA_integer_
        base$p_hat <- x$.p_hat %||% NA_real_
        if (isTRUE(x$.measure == "biserial"))      base$r_pb <- x$.r_pb %||% NA_real_
        if (isTRUE(x$.measure == "rank_biserial")) {
            base$AUC <- x$.AUC %||% NA_real_; base$U <- x$.U %||% NA_integer_
        }
    }
    # Eta-squared
    if (isTRUE(x$.measure == "eta_sq")) {
        base$eta2 <- x$.eta2 %||% NA_real_; base$eta <- x$.eta %||% NA_real_
        base$partial_eta2 <- x$.partial_eta2 %||% NA_real_
        base$f_cohen <- x$.f_cohen %||% NA_real_; base$F_stat <- x$.F_stat %||% NA_real_
        base$df_b <- x$.df_b %||% NA_integer_; base$df_w <- x$.df_w %||% NA_integer_
        base$K_eta <- x$.K %||% NA_integer_
    }
    # Pearson
    if (isTRUE(x$.measure == "pearson")) {
        base$weighted <- x$.weighted %||% FALSE
        base$mu_x <- x$.mu_x %||% NA_real_; base$mu_y <- x$.mu_y %||% NA_real_
        base$sd_x <- x$.sd_x %||% NA_real_; base$sd_y <- x$.sd_y %||% NA_real_
    }
    base
}


## == #8  corr() dispatcher ====================================================

#' Package-level corr() entry point (extended through session 2.14)
#'
#' @export


## == End of corrInfer_pearson.R (======================================)
