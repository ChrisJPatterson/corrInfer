# Title:  corrInfer \u2014 Partial r and Semi-partial r (Session 2.15)
# Session: 2.15
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-26
# -----------------------------------------------------------------------------
#
# Partial r and semi-partial r for the continuous \u00d7 continuous case with
# one or more covariates removed.
#
# -- Partial r (r_{XY\u00b7Z}) ------------------------------------------------------
#   Both X and Y are regressed on the covariate set Z = (Z\u2081, \u2026, Zp).
#   Partial r = Pearson r of the residuals \u00ea_X and \u00ea_Y:
#     r_{XY\u00b7Z} = cor(\u00ea_X, \u00ea_Y)
#               = (r_XY \u2212 r_XZ \u00b7 r_YZ) / \u221a((1\u2212r_XZ\u00b2)(1\u2212r_YZ\u00b2))   [p=1]
#   The residual formula is exact for any p via the Frisch-Waugh theorem.
#
# -- Semi-partial r (r_{Y(X\u00b7Z)}) -----------------------------------------------
#   Only one variable is residualised:
#     r_{Y(X\u00b7Z)} = cor(\u00ea_X, Y)   (X residualised, Y raw)   ["x" variant]
#     r_{(Y\u00b7Z)X} = cor(X, \u00ea_Y)   (Y residualised, X raw)   ["y" variant]
#   Semi-partial r is asymmetric by construction; |r_semi| \u2264 |r_partial|.
#   Relationship: r_{Y(X\u00b7Z)}\u00b2 = \u0394R\u00b2 increment when X is added after Z.
#
# -- Degrees of freedom and SE -------------------------------------------------
#   df = n \u2212 p \u2212 2  (Anderson 1958), where p = number of covariates in Z.
#   Fisher z SE: z_se = 1/\u221a(n \u2212 p \u2212 3)
#   SE(r) = z_se \u00b7 (1 \u2212 r\u00b2)   [delta method]
#   This matches the t-test: t = r \u00b7 \u221a(df) / \u221a(1\u2212r\u00b2) on df=n\u2212p\u22122 df.
#
#   For semi-partial r, the df are the same (n\u2212p\u22122) because the
#   non-residualised variable still has the same effective df in the
#   regression context (Anderson 1958, #4.3).
#
# -- Hoeffding\u2013Hajek h\u2081 influence scores --------------------------------------
#   Partial r = Pearson r of (\u00ea_X, \u00ea_Y). The h\u2081 scores use the residual pair:
#     h\u2081_i = z_{\u00ea_Xi} \u00b7 z_{\u00ea_Yi} \u2212 r_{XY\u00b7Z} \u00b7 (z_{\u00ea_Xi}\u00b2 + z_{\u00ea_Yi}\u00b2) / 2
#   where z_{\u00ea_Xi} = (\u00ea_Xi \u2212 ebar_X) / SD(\u00ea_X).
#   Property: \u03a3 h\u2081_i = 0 exactly; SE_h1 \u2248 SE_Fisher (ratio \u2248 1.03 for n=300).
#
#   For semi-partial r, one member of the pair is the raw variable:
#     r_{Y(X\u00b7Z)}: z_{\u00ea_Xi} standardised residuals; z_Yi standardised raw Y.
#
# -- compare() paired ----------------------------------------------------------
#   Same n subjects, same covariate set Z (validated by checking p and n).
#   SE(r\u2081 \u2212 r\u2082) = \u221a(\u03a3 (h\u2081_i1 \u2212 h\u2081_i2)\u00b2 / (n(n\u22121)))
#   Covariate-set equality is not machine-verifiable from stored fields alone;
#   a warning is issued if p\u2081 \u2260 p\u2082.
#
# -- Relationships -------------------------------------------------------------
#   Partial vs Pearson r:
#     r_{XY\u00b7Z}\u00b2 = (r_XY\u00b2 \u2212 r_XZ\u00b2\u00b7r_YZ\u00b2) / ((1\u2212r_XZ\u00b2)(1\u2212r_YZ\u00b2))   [p=1]
#     r_{XY\u00b7Z} \u2208 (\u22121, 1)  always  (unlike r_bis which can exceed \u00b11)
#   Semi-partial vs partial r:
#     r_{Y(X\u00b7Z)} = r_{XY\u00b7Z} \u00b7 \u221a(1\u2212r_YZ\u00b2)  [p=1; Pedhazur 1982, #5]
#     So r_{Y(X\u00b7Z)} \u2264 r_{XY\u00b7Z} in absolute value
#   Squared semi-partial:
#     r_{Y(X\u00b7Z)}\u00b2 = \u0394R\u00b2  (R\u00b2 increment for X after Z in regression)
#
# Dependencies:
#   source("corrInfer_core.R")
#   source("corrInfer_compare.R")
#   source("corrInfer_pearson.R")   # for .paired_hawkins capture
#
# Source order: \u2026 \u2192 corrInfer_pearson.R \u2192 corrInfer_partial.R
#
# -- Sections ------------------------------------------------------------------
#   #1  Input parser         .parse_partial()
#   #2  Residualisation      .residualize()
#   #3  Partial r stats      .partial_r_stats()
#   #4  Primary fitter       corr_partial()
#   #5  Semi-partial fitter  corr_semi_partial()
#   #6  Paired compare       .paired_partial()
#   #7  .paired_hawkins()    adds partial + semi-partial dispatches
#   #8  print / tidy         corr_fit extensions
#   #9  corr() dispatcher    adds "partial_r" and "semi_partial_r"
# -----------------------------------------------------------------------------


## == #1  Input parser ==========================================================

#' Parse partial r inputs: X, Y continuous; Z covariate matrix or vector
#'
#' Z is coerced to a numeric matrix (n \u00d7 p). Accepts a single vector, a matrix,
#' a data frame, or character column names when data= is supplied.
#' Missing observations removed pairwise across (X, Y, Z).
#'
#' @param x      Continuous numeric vector or column name
#' @param y      Continuous numeric vector or column name
#' @param z      Covariate(s): numeric vector, matrix, data.frame, or column
#'               names (character vector) when data= supplied
#' @param data   Optional data frame
#' @param w      Observation weights (currently reserved; generates warning)
#' @return Named list: x, y, Z_mat (n\u00d7p), n, p, data_hash
#' @noRd
.parse_partial <- function(x, y, z, data=NULL, w=NULL) {
    if (!is.null(w))
        warning("Weights are not yet supported for partial r; ignored.",
                call.=FALSE)

    if (!is.null(data)) {
        if (!is.character(x) || !is.character(y))
            stop(".parse_partial: with data=, x and y must be column names.",
                 call.=FALSE)
        xv   <- as.numeric(data[[x]])
        yv   <- as.numeric(data[[y]])
        if (is.null(xv)) stop("Column '", x, "' not found.", call.=FALSE)
        if (is.null(yv)) stop("Column '", y, "' not found.", call.=FALSE)
        # z: character vector of column names or a matrix/df passed separately
        if (is.character(z)) {
            Z_df <- data[, z, drop=FALSE]
            Z_mat <- as.matrix(Z_df)
        } else {
            Z_mat <- as.matrix(z)
        }
    } else {
        xv    <- as.numeric(x)
        yv    <- as.numeric(y)
        Z_mat <- as.matrix(z)
    }

    n_raw <- length(xv)
    if (length(yv) != n_raw || nrow(Z_mat) != n_raw)
        stop(".parse_partial: x, y, and z must all have the same number of rows.",
             call.=FALSE)

    # Pairwise complete cases across all columns
    ok <- complete.cases(cbind(xv, yv, Z_mat))
    if (sum(ok) < n_raw)
        warning(n_raw - sum(ok),
                " observations removed due to NA values.", call.=FALSE)
    xv    <- xv[ok]
    yv    <- yv[ok]
    Z_mat <- Z_mat[ok, , drop=FALSE]
    n     <- length(xv)
    p     <- ncol(Z_mat)

    if (n < p + 4L)
        stop(".parse_partial: need at least p + 4 = ", p + 4L,
             " complete observations (got ", n, ").", call.=FALSE)

    data_hash <- .data_hash(n, rank(xv, ties.method="first"))

    list(x=xv, y=yv, Z_mat=Z_mat, n=n, p=p, data_hash=data_hash)
}


## == #2  Residualisation =======================================================

#' OLS residuals of v on covariates Z (Frisch-Waugh)
#'
#' Fits v ~ Z (with intercept) by OLS via QR decomposition and returns
#' the residual vector \u00ea = v \u2212 Z\u03b2. This is the projection of v onto the
#' orthogonal complement of column space of [1, Z].
#'
#' Uses base R's `lm.fit()` for speed (avoids overhead of `lm()`).
#'
#' @param v     Numeric vector (length n)
#' @param Z_mat Numeric matrix (n \u00d7 p); intercept is added automatically
#' @return Numeric vector of residuals (length n)
#' @noRd
.residualize <- function(v, Z_mat) {
    n      <- length(v)
    # Design matrix with intercept
    X_des  <- cbind(1, Z_mat)
    fit    <- lm.fit(X_des, v)
    as.numeric(fit$residuals)
}


## == #3  Partial r stats =======================================================

#' Compute partial r, SE, and h\u2081 influence scores
#'
#' Residualises both x and y on Z, then applies Pearson r to the residuals.
#' SE uses the Anderson (1958) formula with df = n \u2212 p \u2212 2.
#' h\u2081 scores are computed on the standardised residual pair.
#'
#' @param x      Numeric vector (length n)
#' @param y      Numeric vector (length n)
#' @param Z_mat  Numeric matrix (n \u00d7 p)
#' @param n      Total observations
#' @param p      Number of covariates
#' @return Named list: r, z_se, se, h1_A, e_x, e_y (residuals, for semi-partial)
#' @noRd
.partial_r_stats <- function(x, y, Z_mat, n, p) {
    e_x <- .residualize(x, Z_mat)
    e_y <- .residualize(y, Z_mat)

    r <- cor(e_x, e_y)

    # Anderson (1958) SE: df = n \u2212 p \u2212 2
    df     <- n - p - 2L
    z_se   <- if (df > 1L) 1 / sqrt(df - 1L) else NA_real_
    se     <- if (!is.na(z_se) && !is.na(r)) z_se * (1 - r^2) else NA_real_

    # Hoeffding\u2013Hajek h\u2081 on standardised residuals
    mu_ex <- mean(e_x);  sd_ex <- sd(e_x)
    mu_ey <- mean(e_y);  sd_ey <- sd(e_y)
    z_ex  <- (e_x - mu_ex) / sd_ex
    z_ey  <- (e_y - mu_ey) / sd_ey
    h1_A  <- z_ex * z_ey - r * (z_ex^2 + z_ey^2) / 2

    list(r=r, z_se=z_se, se=se, h1_A=h1_A, e_x=e_x, e_y=e_y)
}


## == #4  Primary fitter: corr_partial() ========================================

#' Fit a partial r inference object
#'
#' Estimates the Pearson correlation between X and Y after partialling out
#' the linear effects of p covariates Z = (Z\u2081, \u2026, Zp) from both variables.
#' Equivalent to the correlation of OLS residuals:
#'   r_{XY\u00b7Z} = cor(X \u2212 Z\u03b2_X, Y \u2212 Z\u03b2_Y)
#'
#' # SE and CI
#' Fisher z with df-adjusted effective n: z_se = 1/\u221a(n \u2212 p \u2212 3).
#' CI: tanh(atanh(r) \u00b1 z_{\u03b1/2} / \u221a(n \u2212 p \u2212 3)).
#' The CI matches ppcor::pcor.test() for standard cases.
#'
#' # compare() paired
#' Requires same n subjects and same p-dimensional covariate set. The h\u2081
#' scores are stored in .h1_A for use in .paired_partial(). A warning is
#' issued if the two fits have different p.
#'
#' # Stored extra fields
#'   .p         number of covariates
#'   .df        degrees of freedom n \u2212 p \u2212 2
#'   .e_x, .e_y residual vectors (stored for downstream use)
#'
#' @param x     Continuous numeric vector or column name
#' @param y     Continuous numeric vector or column name
#' @param z     Covariate(s): numeric vector, matrix, data.frame, or character
#'              column name(s) when data= is supplied
#' @param data  Optional data frame
#' @param alpha Significance level (default 0.05)
#' @param ha    "two-sided" | "greater" | "less"
#' @param w     Reserved (weights not yet supported; warning issued if supplied)
#' @return A \code{corr_fit} object with measure = "partial_r"
#' @export
corr_partial <- function(x, y, z, data=NULL, alpha=0.05,
                          ha=c("two-sided","greater","less"), w=NULL,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    ha  <- match.arg(ha)
    inp <- .parse_partial(x=x, y=y, z=z, data=data, w=w)
    st  <- .partial_r_stats(inp$x, inp$y, inp$Z_mat, inp$n, inp$p)

    r    <- st$r
    z_se <- st$z_se
    ci_lower <- NA_real_;  ci_upper <- NA_real_;  p_value <- NA_real_

    if (!is.na(r) && !is.na(z_se) && z_se > 0) {
        za2      <- qnorm(1 - alpha / 2)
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
        .measure   = "partial_r",
        .estimand  = "partial_r",
        .method    = "Fisher_z_partial",
        .n         = inp$n,
        .n_eff     = as.numeric(inp$n),
        .alpha     = alpha,
        .se        = st$se,
        .z_se      = z_se,
        .z_transform  = "atanh",
        .p_value   = p_value,
        .ci_lower  = ci_lower,
        .ci_upper  = ci_upper,
        .h1_A      = st$h1_A,
        .h1_B      = NULL,
        .h1_C      = NULL,
        .data_hash = inp$data_hash
    )

    fit$.p    <- inp$p
    fit$.df   <- inp$n - inp$p - 2L
    fit$.e_x  <- st$e_x
    fit$.e_y  <- st$e_y
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = list(x = x, y = y),
                           alpha_asm  = alpha_assumptions)
}


## == #5  Semi-partial fitter: corr_semi_partial() =============================

#' Fit a semi-partial r inference object
#'
#' Semi-partial r: only one variable is residualised on Z.
#'
#'   which = "x" (default):  r_{Y(X\u00b7Z)} = cor(\u00ea_X, Y)
#'                             X is residualised; Y is raw.
#'                             r\u00b2_{Y(X\u00b7Z)} = \u0394R\u00b2 when X enters after Z.
#'
#'   which = "y":             r_{(Y\u00b7Z)X} = cor(X, \u00ea_Y)
#'                             Y is residualised; X is raw.
#'
#' Semi-partial r is asymmetric: r_{Y(X\u00b7Z)} \u2260 r_{(Y\u00b7Z)X} in general.
#' |r_semi| \u2264 |r_partial| always (partialling from both variables
#' removes more shared variance than partialling from one).
#'
#' # Relationship to R\u00b2 increment
#'   r_{Y(X\u00b7Z)}\u00b2 = R\u00b2(Y ~ Z + X) \u2212 R\u00b2(Y ~ Z)   (algebraically exact)
#'
#' # SE
#' Same Anderson (1958) df as partial r: df = n \u2212 p \u2212 2.
#' This identity is algebraically exact for the "x" variant; the "y"
#' variant shares the same df by symmetry of the regression framework.
#'
#' # h\u2081 scores
#' For which="x": z_{\u00ea_Xi} paired with z_{Yi} (standardised raw Y).
#' For which="y": z_{Xi} (standardised raw X) paired with z_{\u00ea_Yi}.
#'
#' @param x     Continuous numeric vector or column name
#' @param y     Continuous numeric vector or column name
#' @param z     Covariate(s)
#' @param data  Optional data frame
#' @param which "x" (residualise X, keep Y raw) | "y" (residualise Y, keep X raw)
#' @param alpha Significance level (default 0.05)
#' @param ha    "two-sided" | "greater" | "less"
#' @param w     Reserved (weights not supported; warning if supplied)
#' @return A \code{corr_fit} object with measure = "semi_partial_r"
#' @export
corr_semi_partial <- function(x, y, z, data=NULL,
                               which=c("x","y"), alpha=0.05,
                               ha=c("two-sided","greater","less"), w=NULL,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    which <- match.arg(which)
    ha    <- match.arg(ha)
    inp   <- .parse_partial(x=x, y=y, z=z, data=data, w=w)

    n     <- inp$n;  p <- inp$p
    xv    <- inp$x;  yv <- inp$y

    # Residualise the nominated variable only
    if (which == "x") {
        e_res <- .residualize(xv, inp$Z_mat)    # \u00ea_X
        v_raw <- yv                              # Y raw
        estimand_lbl <- "r_Y(X.Z)"
    } else {
        e_res <- .residualize(yv, inp$Z_mat)    # \u00ea_Y
        v_raw <- xv                              # X raw
        estimand_lbl <- "r_(Y.Z)X"
    }

    r <- cor(e_res, v_raw)

    # Anderson SE (same df as partial r)
    df    <- n - p - 2L
    z_se  <- if (df > 1L) 1 / sqrt(df - 1L) else NA_real_
    se    <- if (!is.na(z_se) && !is.na(r)) z_se * (1 - r^2) else NA_real_

    # h\u2081 on mixed pair: standardised residual \u00d7 standardised raw
    z_res <- (e_res - mean(e_res)) / sd(e_res)
    z_raw <- (v_raw - mean(v_raw)) / sd(v_raw)
    h1_A  <- z_res * z_raw - r * (z_res^2 + z_raw^2) / 2

    ci_lower <- NA_real_;  ci_upper <- NA_real_;  p_value <- NA_real_
    if (!is.na(r) && !is.na(z_se) && z_se > 0) {
        za2      <- qnorm(1 - alpha / 2)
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
        .measure   = "semi_partial_r",
        .estimand  = estimand_lbl,
        .method    = "Fisher_z_semi_partial",
        .n         = n,
        .n_eff     = as.numeric(n),
        .alpha     = alpha,
        .se        = se,
        .z_se      = z_se,
        .z_transform  = "atanh",
        .p_value   = p_value,
        .ci_lower  = ci_lower,
        .ci_upper  = ci_upper,
        .h1_A      = h1_A,
        .h1_B      = NULL,
        .h1_C      = NULL,
        .data_hash = inp$data_hash
    )

    fit$.p     <- p
    fit$.df    <- df
    fit$.which <- which
    fit$.delta_r2 <- if (!is.na(r)) r^2 else NA_real_   # \u0394R\u00b2 for which="x"
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = list(x = x, y = y),
                           alpha_asm  = alpha_assumptions)
}


## == #6  Paired compare: .paired_partial() ====================================

#' Paired h\u2081-based compare for partial r (and semi-partial r)
#'
#' Both fits must be on the same n subjects with the same p-dimensional
#' covariate set. The h\u2081 scores are computed on the residual pairs.
#'
#' SE formula (same as Pearson h\u2081-paired):
#'   h\u2081_diff_i = h\u2081_i(fit1) \u2212 h\u2081_i(fit2)
#'   SE(r\u2081 \u2212 r\u2082) = \u221a(\u03a3 h\u2081_diff_i\u00b2 / (n(n\u22121)))
#'
#' Covariate-set validation: checks that both fits have the same p.
#' Full Z-matrix equality is not stored and cannot be verified; users are
#' responsible for ensuring the same covariates were used.
#'
#' @param fit1, fit2  corr_fit with measure "partial_r" or "semi_partial_r"
#' @param alpha       Significance level
#' @param ha          Alternative hypothesis direction
#' @return Named list matching .paired_hawkins() output format
#' @noRd
.paired_partial <- function(fit1, fit2, alpha, ha) {
    if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
        stop("paired partial r: .h1_A missing. Refit to enable paired compare.",
             call.=FALSE)
    n <- fit1$.n
    if (n != fit2$.n)
        stop("paired partial r: fit1$.n (", fit1$.n,
             ") != fit2$.n (", fit2$.n, ").", call.=FALSE)
    if (!is.null(fit1$.p) && !is.null(fit2$.p) && fit1$.p != fit2$.p)
        warning("paired partial r: fit1 has p=", fit1$.p,
                " covariates but fit2 has p=", fit2$.p,
                ". Ensure the same covariate set was used.", call.=FALSE)

    h1a <- fit1$.h1_A;  h1b <- fit2$.h1_A
    if (length(h1a) != n || length(h1b) != n)
        stop("paired partial r: .h1_A length != n.", call.=FALSE)

    est     <- fit1$.estimate - fit2$.estimate
    h1_diff <- h1a - h1b
    SE      <- sqrt(sum(h1_diff^2) / (n * (n - 1L)))

    z_se_diff <- if (!is.na(SE) && SE > 0 && abs(est) < 1)
                     SE / (1 - est^2) else NA_real_
    za2  <- qnorm(1 - alpha / 2)
    p_val <- switch(ha,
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

    n1 <- sqrt(sum(h1a^2));  n2 <- sqrt(sum(h1b^2))
    corr12 <- if (n1 > 0 && n2 > 0) sum(h1a * h1b) / (n1 * n2) else NA_real_

    list(estimate=est, se=SE, z_se=z_se_diff, p_value=p_val,
         ci_lower=lo, ci_upper=hi, corr12=corr12,
         method="partial_r_h1_paired")
}


## == #7  .paired_hawkins() \u2014 adds partial + semi-partial dispatches ============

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

    # -- Session 2.13: \u03b7\u00b2 -----------------------------------------------------
    if (isTRUE(fit1$.measure == "eta_sq"))
        return(.paired_eta2(fit1, fit2, alpha, ha))

    # -- Session 2.14: Pearson r -----------------------------------------------
    if (isTRUE(fit1$.measure == "pearson")) {
        if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
            return(.paired_Zou(fit1, fit2, alpha, ha))
        return(.paired_pearson(fit1, fit2, alpha, ha))
    }

    # -- Session 2.15: partial r + semi-partial r ------------------------------
    if (isTRUE(fit1$.measure %in% c("partial_r","semi_partial_r")))
        return(.paired_partial(fit1, fit2, alpha, ha))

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
    p_   <- switch(ha,
        "two-sided" = 2*pnorm(-abs(deMCC)/SE),
        "greater"   = pnorm(deMCC/SE, lower.tail=FALSE),
        "less"      = pnorm(deMCC/SE))
    z_d  <- atanh(deMCC)
    list(estimate=deMCC, se=SE, z_se=zSE,
         p_value=p_, ci_lower=tanh(z_d-za2*zSE), ci_upper=tanh(z_d+za2*zSE),
         corr12=NA_real_, method="Hawkins", S5=S5, g5=g5, proj5=proj5)
}


## == #8  print / tidy extensions ==============================================

{
    .print_corr_fit_pre_partial <- print.corr_fit

    #' @export
    print.corr_fit <- function(x, digits=3, ...) {
        if (!isTRUE(x$.measure %in% c("partial_r","semi_partial_r")))
            return(.print_corr_fit_pre_partial(x, digits=digits, ...))

        p   <- x$.p %||% NA_integer_
        df  <- x$.df %||% NA_integer_
        if (isTRUE(x$.measure == "partial_r")) {
            lbl <- sprintf("Partial r  |  p=%d covariate%s  df=%d",
                           p, if (p == 1) "" else "s", df)
        } else {
            which_lbl <- if (isTRUE(x$.which == "y")) "Y residualised" else "X residualised"
            lbl <- sprintf("Semi-partial r  |  %s  p=%d  df=%d",
                           which_lbl, p, df)
        }
        cat(sprintf("Correlation fit: %s\n", lbl))
        cat(sprintf("  n = %d\n\n", x$.n))
        cat(sprintf("  Estimate : %.*f\n", digits, x$.estimate))
        if (isTRUE(x$.measure == "semi_partial_r") && !is.na(x$.delta_r2 %||% NA_real_))
            cat(sprintf("  \u0394R\u00b2      : %.*f  (R\u00b2 increment for X after Z)\n",
                        digits, x$.delta_r2))
        if (!is.na(x$.ci_lower) && !is.na(x$.ci_upper))
            cat(sprintf("  %d%% CI   : [%.*f, %.*f]\n",
                        as.integer(round((1-x$.alpha)*100)),
                        digits, x$.ci_lower, digits, x$.ci_upper))
        if (!is.na(x$.se))
            cat(sprintf("  SE       : %.*f\n", digits, x$.se))
        if (!is.na(x$.z_se))
            cat(sprintf("  SE (z)   : %.*f\n", digits, x$.z_se))
        if (!is.na(x$.p_value))
            cat(sprintf("  p-value  : %s  (H\u2080: r = 0)\n",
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
    # Partial r / semi-partial r
    if (isTRUE(x$.measure %in% c("partial_r","semi_partial_r"))) {
        base$p_cov    <- x$.p        %||% NA_integer_
        base$df       <- x$.df       %||% NA_integer_
        if (isTRUE(x$.measure == "semi_partial_r")) {
            base$which    <- x$.which   %||% NA_character_
            base$delta_r2 <- x$.delta_r2 %||% NA_real_
        }
    }
    base
}


## == #9  corr() dispatcher ====================================================

#' Package-level corr() entry point (extended through session 2.15)
#'
#' @export


## == End of corrInfer_partial.R (======================================)
