# Title:  corrInfer \u2014 Point-biserial r, Biserial r, Rank-biserial r (Session 2.12)
# Session: 2.12
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-26
# -----------------------------------------------------------------------------
#
# Three correlation coefficients for a binary X (0/1) and continuous Y:
#
# -- Point-biserial r (r_pb) ---------------------------------------------------
#   r_pb = Pearson r(X, Y) where X is binary 0/1 (or any two-value coding)
#   Equivalent form: r_pb = (Ybar\u2081 - Ybar\u2080) / s_Y \u00b7 \u221a(p\u00b7q)
#     where Ybar\u2081 = mean(Y|X=1), Ybar\u2080 = mean(Y|X=0), p = n\u2081/n, q = 1-p
#   SE: 1/\u221a(n-3) on Fisher z scale (identical to Pearson r SE)
#   CI: atanh(r_pb) \u00b1 z_{\u03b1/2}/\u221a(n-3), back-transformed via tanh
#   compare() paired: Zou's method (via stored z_se + CI)
#
# -- Biserial r (r_bis) --------------------------------------------------------
#   Model: X arises from thresholding a latent normal at \u03b3 = \u03a6\u207b\u00b9(p)
#   r_bis = r_pb \u00b7 \u221a(p\u00b7q) / \u03c6(\u03b3)
#     where p = n\u2081/n, q = 1-p, \u03b3 = qnorm(p), \u03c6 = dnorm(\u03b3)
#   Key property: |r_bis| > |r_pb| always; r_bis can exceed \u00b11
#     (valid because \u03c1 is a latent, not observed, correlation)
#   Relationship: r_pb = r_bis \u00b7 \u03c6(\u03b3) / \u221a(p\u00b7q)  \u2190 exact inversion
#   Delta-method SE via two sources of uncertainty (r_pb and p_hat):
#     SE\u00b2(r_bis) = (\u2202/\u2202r_pb)\u00b2 \u00b7 Var(r_pb) + (\u2202/\u2202p)\u00b2 \u00b7 Var(p)
#     \u2202r_bis/\u2202r_pb = \u221a(pq)/\u03c6(\u03b3)  [= r_bis/r_pb]
#     \u2202r_bis/\u2202p    = r_pb \u00b7 dg/dp,  g(p) = \u221a(pq)/\u03c6(qnorm(p))
#     dg/dp = (1-2p)/(2\u221a(pq)\u00b7\u03c6(\u03b3)) + \u221a(pq)\u00b7\u03b3/\u03c6(\u03b3)\u00b2  [verified analytically]
#     Var(r_pb) = (1-r_pb\u00b2)\u00b2/(n-3)  [Fisher z approximation]
#     Var(p)    = p\u00b7q/n
#   Note: CI is NOT via Fisher z (r_bis is not bounded by \u00b11); use normal CI
#   compare() paired: per-obs influence scores in .h1_A (see #6)
#
# -- Rank-biserial r (r_rb) ----------------------------------------------------
#   r_rb = 2\u00b7AUC - 1  where AUC = U / (n\u2081\u00b7n\u2080), U = Mann-Whitney U statistic
#   Equivalent forms:
#     r_rb = (C - D) / (n\u2081\u00b7n\u2080)  (concordant - discordant cross-group pairs)
#     r_rb = (Ybar\u2081_rank - Ybar\u2080_rank) / n  \u00b7 2  (Glass's formula, no ties)
#   Relationship to other measures:
#     r_rb = Somers' D(Y|X)  (asymmetric Somers' D of Y given binary X)
#     r_rb \u2248 r_pb for continuous Y and moderate p (approximation only)
#   SE: DeLong (1988) U-statistic variance:
#     V\u2081i = (1/n\u2080) \u03a3j 1{y\u2081i > y\u2080j}  (group-1 per-obs proportions)
#     V\u2080j = (1/n\u2081) \u03a3i 1{y\u2081i > y\u2080j}  (group-0 per-obs proportions)
#     SE\u00b2(AUC) = Var(V\u2081)/n\u2081 + Var(V\u2080)/n\u2080
#     SE(r_rb) = 2 \u00b7 SE(AUC)
#   CI: Fisher z (atanh) for |r_rb| < 1 (conservative, standard for r_rb)
#   compare() paired: DeLong per-obs influence scores in .h1_A (group-1)
#                     and .h1_B (group-0); custom .paired_rank_biserial()
#
# -- Relationships -------------------------------------------------------------
#   r_pb = r_bis \u00b7 \u03c6(\u03b3)/\u221a(pq)         [exact conversion, loses latent info]
#   r_rb \u2248 r_pb                         [approximation, holds when Y is normal]
#   r_rb = r_pb exactly when Y is standard normal and n\u2081 = n\u2080  [special case]
#   For binary Y: r_pb = r_bis = phi coefficient (= MCC\u00b2)
#   r_rb = Somers'D  \u2190\u2192  r_pb\u00b2 \u2248 \u03b7\u00b2  [relationship to ANOVA]
#
# Dependencies:
#   source("corrInfer_core.R")       \u2014 new_corr_fit, varMat, .data_hash
#   source("corrInfer_compare.R")    \u2014 compare(), .paired_Zou
#   source("corrInfer_tau.R")        \u2014 .tau_b_stats() (used for verification)
#
# Source order: corrInfer_core.R \u2192 corrInfer_compare.R \u2192 corrInfer_tau.R
#               \u2192 ... \u2192 corrInfer_biserial.R  (can follow any session 2.x)
#
# -- Sections -----------------------------------------------------------------
#   #1  Input parser          .parse_biserial()
#   #2  Point-biserial r      .rpb_stats()  /  corr_point_biserial()
#   #3  Biserial scale factor .bis_scale()  /  biserial gradient .bis_dg_dp()
#   #4  Biserial r            .rbis_stats() /  corr_biserial()
#   #5  DeLong V-vectors      .delong_V()
#   #6  Rank-biserial r       .rrb_stats()  /  corr_rank_biserial()
#   #7  Paired compare        .paired_rank_biserial() / .paired_biserial()
#   #8  .paired_hawkins()     adds biserial + rank-biserial dispatches
#   #9  print / tidy          corr_fit extensions
#   #10 corr() dispatcher     adds "point_biserial", "biserial", "rank_biserial"
# -----------------------------------------------------------------------------


## == #1  Input parser ==========================================================

#' Parse binary X + continuous Y inputs for biserial family
#'
#' Accepts raw vectors or data-frame column names. Binary X is coerced to
#' integer 0/1 from any two-value vector (factor, logical, or numeric).
#' Missing and non-positive-weight observations are removed.
#'
#' Identifies the two groups: group 1 = {i : X_i = max(X)} and
#'                              group 0 = {i : X_i = min(X)}.
#' This convention makes group 1 the "positive" group regardless of coding.
#'
#' @param x     Binary vector or column name
#' @param y     Continuous vector or column name
#' @param data  Optional data frame
#' @param w     Optional weight vector (positive; NULL = equal weights)
#' @return Named list: y (continuous), x01 (0/1 integer), g1/g0 (indices),
#'         y1/y0 (group vectors), n, n1, n0, p_hat, q_hat, w_norm,
#'         n_eff, weighted, lx (levels), data_hash
#' @noRd
.parse_biserial <- function(x, y, data=NULL, w=NULL) {
    if (!is.null(data)) {
        if (!is.character(x) || !is.character(y))
            stop(".parse_biserial: with data=, x and y must be column names.",
                 call.=FALSE)
        xv <- data[[x]];  yv <- data[[y]]
        if (is.null(xv)) stop("Column '", x, "' not found.", call.=FALSE)
        if (is.null(yv)) stop("Column '", y, "' not found.", call.=FALSE)
        if (is.character(w)) w <- data[[w]]
    } else {
        xv <- x;  yv <- y
    }
    yv <- as.numeric(yv)
    lx <- sort(unique(xv[!is.na(xv)]))
    if (length(lx) != 2L)
        stop(".parse_biserial: x must have exactly 2 distinct values (found ",
             length(lx), ").", call.=FALSE)
    # Recode to 0/1: lower value \u2192 0, upper \u2192 1
    x01 <- as.integer(xv == lx[2L])

    n_raw <- length(yv)
    w_use <- if (!is.null(w)) as.numeric(w) else rep(1, n_raw)
    ok    <- !is.na(yv) & !is.na(x01) & !is.na(w_use) & (w_use > 0)
    if (sum(ok) < n_raw)
        warning(n_raw - sum(ok),
                " observations removed (NA or non-positive weight).", call.=FALSE)
    yv   <- yv[ok];  x01 <- x01[ok];  w_use <- w_use[ok]
    n    <- length(yv)
    if (n < 4L) stop("Need at least 4 complete observations.", call.=FALSE)
    g1 <- which(x01 == 1L);  g0 <- which(x01 == 0L)
    n1 <- length(g1);  n0 <- length(g0)
    if (n1 == 0L || n0 == 0L)
        stop("Both groups must have at least one observation.", call.=FALSE)

    W     <- sum(w_use)
    n_eff <- W^2 / sum(w_use^2)
    w_norm <- w_use / mean(w_use)
    weighted <- !isTRUE(all.equal(w_norm, rep(1, n)))

    # Weighted p_hat: \u03a3 w_i x01_i / W
    p_hat <- sum(w_norm * x01) / sum(w_norm)
    q_hat <- 1 - p_hat

    data_hash <- .data_hash(n, rank(yv, ties.method="first"))

    list(y=yv, x01=x01, g1=g1, g0=g0, y1=yv[g1], y0=yv[g0],
         n=n, n1=n1, n0=n0, p_hat=p_hat, q_hat=q_hat,
         w_norm=w_norm, n_eff=n_eff, weighted=weighted,
         lx=lx, data_hash=data_hash)
}


## == #2  Point-biserial r ======================================================

#' Compute point-biserial r statistics
#'
#' r_pb = Pearson r(x01, y) = (Ybar_1 - Ybar_0) / s_Y \u00b7 \u221a(p\u00b7q)
#'
#' For weighted observations, uses weighted Pearson r:
#'   r_pb_w = Cov_w(X, Y) / (SD_w(X) \u00b7 SD_w(Y))
#'
#' @param inp  Output of .parse_biserial()
#' @return Named list: r_pb, se, z_se, mu1, mu0, s_y
#' @noRd
.rpb_stats <- function(inp) {
    y <- inp$y;  x01 <- inp$x01;  w <- inp$w_norm;  n <- inp$n
    W <- sum(w)
    # Weighted means
    mu_x <- sum(w * x01) / W
    mu_y <- sum(w * y)   / W
    # Weighted covariance and variances
    cov_xy <- sum(w * (x01 - mu_x) * (y - mu_y)) / W
    var_x  <- sum(w * (x01 - mu_x)^2) / W
    var_y  <- sum(w * (y   - mu_y)^2) / W
    r_pb   <- if (var_x > 0 && var_y > 0) cov_xy / sqrt(var_x * var_y)
              else NA_real_

    # Fisher z SE: 1/sqrt(n_eff - 3)  [same as Pearson r]
    n_eff <- inp$n_eff
    se_z  <- if (!is.na(r_pb) && n_eff > 3) 1 / sqrt(n_eff - 3) else NA_real_
    se    <- if (!is.na(se_z) && !is.na(r_pb)) se_z * (1 - r_pb^2) else NA_real_

    # Group means and pooled SD for display
    mu1 <- if (length(inp$y1) > 0) mean(inp$y1) else NA_real_
    mu0 <- if (length(inp$y0) > 0) mean(inp$y0) else NA_real_
    s_y <- sd(y)

    list(r_pb=r_pb, se=se, z_se=se_z, mu1=mu1, mu0=mu0, s_y=s_y)
}


#' Fit a point-biserial r inference object
#'
#' Computes Pearson r between a binary group indicator X (any two-value coding)
#' and a continuous outcome Y. Inference via Fisher z transformation, identical
#' to Pearson r with n replaced by the effective n (Kish n_eff for weighted).
#'
#' @param x     Binary vector or column name
#' @param y     Continuous vector or column name
#' @param data  Optional data frame
#' @param alpha Significance level (default 0.05)
#' @param ha    "two-sided" | "greater" | "less"
#' @param w     Optional weight vector
#' @return corr_fit with measure = "point_biserial"
#' @export
corr_point_biserial <- function(x, y=NULL, data=NULL, alpha=0.05,
                                 ha=c("two-sided","greater","less"), w=NULL,
                                 method = c("auto","Fisher_z","bootstrap","jackknife"),
                                 n_boot = 500L,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    ha  <- match.arg(ha)
    inp <- .parse_biserial(x=x, y=y, data=data, w=w)
    st  <- .rpb_stats(inp)

    method <- match.arg(method)
    if (identical(method, "auto")) method <- "Fisher_z"
    r_pb <- st$r_pb;  se_z <- st$z_se;  se_local <- st$se
    boot_ci <- NULL;  n_boot_valid <- NA_integer_
    if (method %in% c("bootstrap","jackknife")) {
        rs <- .bootstrap_generic(n = length(inp$y),
                  refit = function(idx)
                      .rpb_stats(.parse_biserial(x = inp$x01[idx], y = inp$y[idx]))$r_pb,
                  n_boot = n_boot, alpha = alpha, type = method)
        n_boot_valid <- as.integer(rs$n_boot_valid)
        if (isTRUE(is.finite(rs$SE)) && rs$SE > 0) {
            se_local <- rs$SE
            se_z <- if (abs(r_pb) < 1) rs$SE/(1 - r_pb^2) else NA_real_
            if (all(is.finite(c(rs$ci_lower, rs$ci_upper))))
                boot_ci <- c(rs$ci_lower, rs$ci_upper)
        }
    }
    ci_lower <- NA_real_;  ci_upper <- NA_real_;  p_value <- NA_real_

    if (!is.na(r_pb) && !is.na(se_z) && se_z > 0) {
        za2      <- qnorm(1 - alpha/2)
        z_r      <- atanh(r_pb)
        ci_lower <- tanh(z_r - za2 * se_z)
        ci_upper <- tanh(z_r + za2 * se_z)
        p_value  <- switch(ha,
            "two-sided" = 2*pnorm(-abs(z_r)/se_z),
            "greater"   = pnorm(z_r/se_z, lower.tail=FALSE),
            "less"      = pnorm(z_r/se_z))
    }
    if (!is.null(boot_ci)) { ci_lower <- boot_ci[1];  ci_upper <- boot_ci[2] }


    fit <- new_corr_fit(
        .estimate  = r_pb,
        .measure   = "point_biserial",
        .estimand  = "r_pb",
        .method    = if (method %in% c("bootstrap","jackknife")) method else "Fisher_z",
        .n_boot    = if (identical(method,"bootstrap")) as.integer(n_boot) else NA_integer_,
        .n_boot_valid = n_boot_valid,
        .n         = inp$n,
        .n_eff     = inp$n_eff,
        .alpha     = alpha,
        .se        = se_local,
        .z_se      = se_z,
        .z_transform  = "atanh",
        .p_value   = p_value,
        .ci_lower  = ci_lower,
        .ci_upper  = ci_upper,
        .h1_A      = NULL,   # Zou-based paired via stored z_se
        .h1_B      = NULL,
        .h1_C      = NULL,
        .data_hash = inp$data_hash
    )
    fit$.n1    <- inp$n1;  fit$.n0 <- inp$n0
    fit$.p_hat <- inp$p_hat
    fit$.mu1   <- st$mu1;  fit$.mu0 <- st$mu0
    fit$.s_y   <- st$s_y
    fit$.lx    <- inp$lx
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = list(y = y, group = group),
                           alpha_asm  = alpha_assumptions)
}


## == #3  Biserial scale factor and gradient ====================================

#' Biserial scale factor g(p) = \u221a(pq) / \u03c6(\u03a6\u207b\u00b9(p)) and its derivative
#'
#' r_bis = r_pb \u00b7 g(p)
#'
#' Analytic gradient dg/dp (derived via quotient and chain rules):
#'   Let zp = \u03a6\u207b\u00b9(p), \u03c6 = dnorm(zp)
#'   g(p) = \u221a(p(1-p)) / \u03c6(zp)
#'   dg/dp = (1-2p) / (2 * sqrt(pq)\u00b7\u03c6) + \u221a(pq)\u00b7zp / \u03c6\u00b2
#'
#' Both terms verified numerically (central finite difference, h=1e-6).
#' Note: g(p) \u2192 +\u221e as p \u2192 0 or p \u2192 1 (extreme proportions are unstable).
#'
#' @param p  Proportion of group 1 in (0, 1)
#' @return Named list: g (scale factor), dg_dp (derivative)
#' @noRd
.bis_scale <- function(p) {
    eps <- 1e-8
    p   <- pmin(pmax(p, eps), 1 - eps)
    q   <- 1 - p
    zp  <- qnorm(p)
    phi <- dnorm(zp)
    g   <- sqrt(p * q) / phi
    dg_dp <- (1 - 2*p) / (2*sqrt(p*q)*phi) + sqrt(p*q)*zp / phi^2
    list(g=g, dg_dp=dg_dp)
}


## == #4  Biserial r ============================================================

#' Compute biserial r statistics and delta-method SE
#'
#' r_bis = r_pb \u00b7 g(p)  where g(p) = \u221a(pq)/\u03c6(\u03a6\u207b\u00b9(p))
#'
#' Delta-method SE propagates uncertainty through both r_pb and p_hat:
#'   Var(r_bis) \u2248 (\u2202r_bis/\u2202r_pb)\u00b2 \u00b7 Var(r_pb) + (\u2202r_bis/\u2202p)\u00b2 \u00b7 Var(p)
#'             = g(p)\u00b2 \u00b7 (1-r_pb\u00b2)\u00b2/(n-3) + r_pb\u00b2 \u00b7 g'(p)\u00b2 \u00b7 p\u00b7q/n
#'
#' Cov(r_pb, p_hat) \u2248 0 for large n (asymptotic independence of Pearson r
#' and marginal proportion for random binary X).
#'
#' CI: normal approximation directly on r_bis scale (not Fisher z \u2014 r_bis
#' is not bounded by \u00b11, so atanh is inappropriate; warn if |r_bis| > 1).
#'
#' Per-observation influence scores for paired compare:
#'   IF_i(r_bis) \u2248 g(p) \u00b7 IF_i(r_pb) + r_pb \u00b7 g'(p) \u00b7 (x_i - p) / n
#'   where IF_i(r_pb) = [(x_i-p)(y_i-ybar) - r_pb\u00b7(x_i-p)\u00b2/2] / [(n-1)\u00b7s_x\u00b7s_y]
#'     (standard Pearson r influence function on standardised scale)
#'   Stored in .h1_A; SE check: \u221a(\u03a3 h1\u00b2/(n-1)) \u2248 SE(r_bis)
#'
#' @param inp  Output of .parse_biserial()
#' @return Named list: r_bis, r_pb, se, p_hat, g, dg_dp, h1_A
#' @noRd
.rbis_stats <- function(inp) {
    n   <- inp$n;  y <- inp$y;  x01 <- inp$x01;  w <- inp$w_norm
    st  <- .rpb_stats(inp)
    r_pb <- st$r_pb
    if (is.na(r_pb)) return(list(r_bis=NA_real_, r_pb=NA_real_,
                                  se=NA_real_, p_hat=inp$p_hat,
                                  g=NA_real_, dg_dp=NA_real_, h1_A=NULL))

    p_hat <- inp$p_hat
    sc    <- .bis_scale(p_hat)
    r_bis <- r_pb * sc$g

    # Delta-method variance (two components, Cov \u2248 0)
    var_rpb  <- (1 - r_pb^2)^2 / max(inp$n_eff - 3, 1)
    var_p    <- p_hat * (1 - p_hat) / n
    var_rbis <- (sc$g)^2 * var_rpb + (r_pb * sc$dg_dp)^2 * var_p
    se       <- sqrt(max(0, var_rbis))

    # Per-observation influence scores
    # IF_i(r_pb) = (z_x_i * z_y_i - r_pb * z_x_i^2) / (n - 1)
    # where z_x = (x - p_hat)/s_x, z_y = (y - mu_y)/s_y
    W    <- sum(w)
    mu_y <- sum(w * y) / W
    s_x  <- sqrt(p_hat * (1 - p_hat))   # SD of Bernoulli
    s_y  <- sqrt(sum(w * (y - mu_y)^2) / W)
    z_x  <- (x01 - p_hat) / s_x
    z_y  <- (y   - mu_y)  / s_y

    if_pb <- (z_x * z_y - r_pb * z_x^2) / (n - 1)
    if_p  <- (x01 - p_hat) / n              # IF of p_hat

    h1_A <- sc$g * if_pb + r_pb * sc$dg_dp * if_p

    list(r_bis=r_bis, r_pb=r_pb, se=se, p_hat=p_hat,
         g=sc$g, dg_dp=sc$dg_dp, h1_A=h1_A)
}


#' Fit a biserial r inference object
#'
#' Estimates the latent Pearson correlation \u03c1 between a continuous Y and the
#' latent normal underlying a binary X, under the probit threshold model:
#'   X = 1  \u27fa  X* > \u03a6\u207b\u00b9(p),   X* ~ N(0,1) independent of Y's residual
#'   r_bis = r_pb \u00b7 \u221a(pq) / \u03c6(\u03a6\u207b\u00b9(p))
#'
#' Key property: |r_bis| \u2265 |r_pb| always; r_bis can exceed \u00b11 (it estimates a
#' latent correlation rho in the interval (-1, 1) but the estimator is biased upward in small
#' samples or when p is extreme). A warning is issued if |r_bis| > 1.
#'
#' CI: normal approximation on r_bis scale (not atanh-transformed).
#' compare() paired: uses per-obs influence scores in .h1_A.
#'
#' @param x     Binary vector or column name
#' @param y     Continuous vector or column name
#' @param data  Optional data frame
#' @param alpha Significance level (default 0.05)
#' @param ha    "two-sided" | "greater" | "less"
#' @param w     Optional weight vector
#' @return corr_fit with measure = "biserial"
#' @export
corr_biserial <- function(x, y=NULL, data=NULL, alpha=0.05,
                           ha=c("two-sided","greater","less"), w=NULL,
                           method = c("auto","delta","bootstrap","jackknife"),
                           n_boot = 500L,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    ha  <- match.arg(ha)
    inp <- .parse_biserial(x=x, y=y, data=data, w=w)
    st  <- .rbis_stats(inp)

    method <- match.arg(method)
    if (identical(method, "auto")) method <- "delta"
    r_bis <- st$r_bis;  se <- st$se
    # [0.31.26] .z_se was hardcoded NA_real_ in the assembly while
    # .z_transform declared "atanh" -- the OPEN-15 defect class. It is why
    # detect_alias_strata.R found biserial to be the ONE measure with BOTH
    # axes inert: with no .z_se, ci(scale="atanh") had nothing to re-derive
    # from, so the transform strata collapsed as well as the method strata.
    # Six nominal strata, one computation.
    z_se <- if (!is.na(se) && se > 0 && !is.na(r_bis) && abs(r_bis) < 1)
                se / (1 - r_bis^2) else NA_real_
    boot_ci <- NULL;  n_boot_valid <- NA_integer_
    if (method %in% c("bootstrap","jackknife")) {
        rs <- .bootstrap_generic(n = length(inp$y),
                  refit = function(idx)
                      .rbis_stats(.parse_biserial(x = inp$x01[idx], y = inp$y[idx]))$r_bis,
                  n_boot = n_boot, alpha = alpha, type = method)
        n_boot_valid <- as.integer(rs$n_boot_valid)
        if (isTRUE(is.finite(rs$SE)) && rs$SE > 0) {
            se   <- rs$SE
            z_se <- if (abs(r_bis) < 1) rs$SE/(1 - r_bis^2) else NA_real_
            if (all(is.finite(c(rs$ci_lower, rs$ci_upper))))
                boot_ci <- c(rs$ci_lower, rs$ci_upper)
        }
    }
    if (!is.na(r_bis) && abs(r_bis) > 1)
        warning("biserial r = ", round(r_bis, 4),
                " exceeds \u00b11 (possible in small samples or extreme p). ",
                "Check sample size and group balance.", call.=FALSE)

    ci_lower <- NA_real_;  ci_upper <- NA_real_;  p_value <- NA_real_

    if (!is.na(r_bis) && !is.na(se) && se > 0) {
        za2      <- qnorm(1 - alpha/2)
        # Normal CI on r_bis scale (NOT Fisher z; r_bis not bounded by \u00b11)
        # [0.31.30] was a Wald interval (r_bis +/- za2*se) while
        # .z_transform declared "atanh" -- verify_vocabulary.R found
        # delta/none == delta/atanh because both scales returned the same
        # stored interval. Now built on the declared scale.
        #
        # GUARD: the biserial correlation is NOT bounded by 1 in finite
        # samples (it can exceed |1| when the assumed latent normality is
        # violated), and atanh is undefined there. Falls back to Wald in that
        # case rather than emitting NaN.
        if (!is.na(z_se) && z_se > 0 && abs(r_bis) < 1) {
            zb       <- atanh(r_bis)
            ci_lower <- tanh(zb - za2 * z_se)
            ci_upper <- tanh(zb + za2 * z_se)
        } else {
            ci_lower <- r_bis - za2 * se
            ci_upper <- r_bis + za2 * se
        }
        p_value  <- switch(ha,
            "two-sided" = 2*pnorm(-abs(r_bis)/se),
            "greater"   = pnorm(r_bis/se, lower.tail=FALSE),
            "less"      = pnorm(r_bis/se))
    }
    if (!is.null(boot_ci)) { ci_lower <- boot_ci[1];  ci_upper <- boot_ci[2] }


    fit <- new_corr_fit(
        .estimate  = r_bis,
        .measure   = "biserial",
        .estimand  = "r_bis",
        .method    = if (method %in% c("bootstrap","jackknife")) method else "delta",
        .n_boot    = if (identical(method,"bootstrap")) as.integer(n_boot) else NA_integer_,
        .n_boot_valid = n_boot_valid,
        .n         = inp$n,
        .n_eff     = inp$n_eff,
        .alpha     = alpha,
        .se        = se,
        .z_se      = z_se,   # was hardcoded NA_real_
        .z_transform  = "atanh",   # not applicable (r_bis unbounded)
        .p_value   = p_value,
        .ci_lower  = ci_lower,
        .ci_upper  = ci_upper,
        .h1_A      = st$h1_A,   # n-vector influence scores for paired compare
        .h1_B      = NULL,
        .h1_C      = NULL,
        .data_hash = inp$data_hash
    )
    fit$.r_pb   <- st$r_pb
    fit$.p_hat  <- inp$p_hat
    fit$.g      <- st$g
    fit$.dg_dp  <- st$dg_dp
    fit$.n1     <- inp$n1;  fit$.n0 <- inp$n0
    fit$.lx     <- inp$lx
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = list(y = y, group = group),
                           alpha_asm  = alpha_assumptions)
}


## == #5  DeLong V-vectors for rank-biserial ====================================

#' Compute DeLong V-vectors for rank-biserial r (= 2\u00b7AUC - 1)
#'
#' V1i = (1/n0) \u03a3j 1{y1i > y0j}   (proportion of group-0 obs beaten by obs i)
#' V0j = (1/n1) \u03a3i 1{y1i > y0j}   (proportion of group-1 obs that beat obs j)
#'
#' DeLong (1988) SE formula:
#'   SE\u00b2(AUC) = Var(V1)/n1 + Var(V0)/n0
#'   SE(r_rb) = 2 \u00b7 SE(AUC)   [since r_rb = 2\u00b7AUC - 1]
#'
#' Influence scores for paired compare (n-vector h1_A):
#'   h1_A[i] = 2\u00b7(V1i - AUC)  for i \u2208 group 1
#'   h1_A[j] = 2\u00b7(V0j - AUC)  for j \u2208 group 0
#' Stored in .h1_A (length n1) and .h1_B (length n0) separately for clean
#' access in .paired_rank_biserial(). h1_full (length n) also returned.
#'
#' Complexity: O(n1*n0). For large samples (n > 2000), consider Wilcoxon.
#'
#' @param y1  Numeric outcome for group 1 (length n1)
#' @param y0  Numeric outcome for group 0 (length n0)
#' @return Named list: AUC, r_rb, U, V1 (n1-vec), V0 (n0-vec),
#'         se_auc, se_rb, h1_A (n1-vec), h1_B (n0-vec), h1_full (n-vec)
#' @noRd
.delong_V <- function(y1, y0, g1_idx, n) {
    n1 <- length(y1);  n0 <- length(y0)
    # U = \u03a3i \u03a3j 1{y1i > y0j}
    U   <- sum(outer(y1, y0, ">"))
    AUC <- U / (n1 * n0)
    r_rb <- 2 * AUC - 1

    # V-vectors (per-obs proportions)
    V1 <- vapply(seq_len(n1), function(i) mean(y1[i] > y0), numeric(1L))
    V0 <- vapply(seq_len(n0), function(j) mean(y1 > y0[j]), numeric(1L))

    # DeLong SE
    se_auc <- sqrt(var(V1)/n1 + var(V0)/n0)
    se_rb  <- 2 * se_auc

    # Influence scores (centered at AUC)
    h1_A <- 2 * (V1 - AUC)   # group-1 (length n1)
    h1_B <- 2 * (V0 - AUC)   # group-0 (length n0)

    # Full n-vector (for storage consistency)
    h1_full <- numeric(n)
    g0_idx  <- setdiff(seq_len(n), g1_idx)
    h1_full[g1_idx] <- h1_A
    h1_full[g0_idx] <- h1_B

    list(AUC=AUC, r_rb=r_rb, U=U,
         V1=V1, V0=V0,
         se_auc=se_auc, se_rb=se_rb,
         h1_A=h1_A, h1_B=h1_B, h1_full=h1_full)
}


## == #6  Rank-biserial r =======================================================

#' Fit a rank-biserial r inference object
#'
#' Computes r_rb = 2\u00b7AUC - 1 where AUC is the area under the ROC curve
#' (= U/(n1*n0), Mann-Whitney U statistic). Equivalent to Glass's formula
#' and Somers' D(Y|X) for binary X.
#'
#' SE via DeLong (1988) U-statistic variance: SE(r_rb) = 2 * sqrt(Var(V1)/n1 + Var(V0)/n0).
#' This is an unbiased nonparametric SE requiring no distributional assumptions.
#'
#' CI: Fisher z (atanh). Pairs naturally with compare() via DeLong influence scores.
#'
#' Relationships:
#'   r_rb = Somers' D(Y|X)     same numerator (C-D), same denominator n1*n0
#'   r_rb \u2248 r_pb               for normal Y
#'   r_rb > r_pb               when Y is heavy-tailed
#'
#' Stored fields beyond standard corr_fit:
#'   .AUC       \u2014 area under the ROC curve
#'   .U         \u2014 Mann-Whitney U statistic (= \u03a3_{i\u2208g1} \u03a3_{j\u2208g0} 1{y1_i > y0_j})
#'   .n1, .n0   \u2014 group sizes
#'   .h1_A      \u2014 group-1 DeLong influence scores (length n1)
#'   .h1_B      \u2014 group-0 DeLong influence scores (length n0)
#'   .h1_full   \u2014 full n-vector (h1_A at g1 indices, h1_B at g0 indices)
#'   .g1, .g0   \u2014 index vectors for group membership
#'
#' @param x     Binary vector or column name
#' @param y     Continuous vector or column name
#' @param data  Optional data frame
#' @param alpha Significance level (default 0.05)
#' @param ha    "two-sided" | "greater" | "less"
#' @param w     Optional weight vector (currently ignored with a warning)
#' @return corr_fit with measure = "rank_biserial"
#' @export
corr_rank_biserial <- function(x, y=NULL, data=NULL, alpha=0.05,
                                ha=c("two-sided","greater","less"), w=NULL,
                                method = c("auto","DeLong","bootstrap","jackknife"),
                                n_boot = 500L,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    ha  <- match.arg(ha)
    if (!is.null(w))
        warning("Weighted rank-biserial not yet implemented; weights ignored.",
                call.=FALSE)
    inp  <- .parse_biserial(x=x, y=y, data=data, w=NULL)
    dl   <- .delong_V(inp$y1, inp$y0, inp$g1, inp$n)

    method <- match.arg(method)
    if (identical(method, "auto")) method <- "DeLong"
    r_rb <- dl$r_rb;  se_rb <- dl$se_rb
    boot_ci <- NULL;  n_boot_valid <- NA_integer_
    if (method %in% c("bootstrap","jackknife")) {
        rs <- .bootstrap_generic(n = length(inp$y),
                  refit = function(idx) {
                      sub <- .parse_biserial(x = inp$x01[idx], y = inp$y[idx])
                      .delong_V(sub$y1, sub$y0, sub$g1, length(sub$y))$r_rb
                  },
                  n_boot = n_boot, alpha = alpha, type = method)
        n_boot_valid <- as.integer(rs$n_boot_valid)
        if (isTRUE(is.finite(rs$SE)) && rs$SE > 0) {
            se_rb <- rs$SE
            if (all(is.finite(c(rs$ci_lower, rs$ci_upper))))
                boot_ci <- c(rs$ci_lower, rs$ci_upper)
        }
    }
    z_se <- if (!is.na(se_rb) && se_rb > 0 && abs(r_rb) < 1)
                se_rb / (1 - r_rb^2) else NA_real_

    ci_lower <- NA_real_;  ci_upper <- NA_real_;  p_value <- NA_real_
    if (!is.na(r_rb) && !is.na(z_se) && z_se > 0) {
        za2      <- qnorm(1 - alpha/2)
        z_r      <- atanh(r_rb)
        ci_lower <- tanh(z_r - za2 * z_se)
        ci_upper <- tanh(z_r + za2 * z_se)
        p_value  <- switch(ha,
            "two-sided" = 2*pnorm(-abs(z_r)/z_se),
            "greater"   = pnorm(z_r/z_se, lower.tail=FALSE),
            "less"      = pnorm(z_r/z_se))
    } else if (!is.na(se_rb) && se_rb > 0) {
        za2      <- qnorm(1 - alpha/2)
        ci_lower <- r_rb - za2 * se_rb
        ci_upper <- r_rb + za2 * se_rb
        p_value  <- switch(ha,
            "two-sided" = 2*pnorm(-abs(r_rb)/se_rb),
            "greater"   = pnorm(r_rb/se_rb, lower.tail=FALSE),
            "less"      = pnorm(r_rb/se_rb))
    }
    if (!is.null(boot_ci)) { ci_lower <- boot_ci[1];  ci_upper <- boot_ci[2] }


    fit <- new_corr_fit(
        .estimate  = r_rb,
        .measure   = "rank_biserial",
        .estimand  = "r_rb",
        .method    = if (method %in% c("bootstrap","jackknife")) method else "DeLong",
        .n_boot    = if (identical(method,"bootstrap")) as.integer(n_boot) else NA_integer_,
        .n_boot_valid = n_boot_valid,
        .n         = inp$n,
        .n_eff     = inp$n_eff,
        .alpha     = alpha,
        .se        = se_rb,
        .z_se      = z_se,
        .z_transform  = "atanh",
        .p_value   = p_value,
        .ci_lower  = ci_lower,
        .ci_upper  = ci_upper,
        # Store group-1 influence scores in .h1_A; group-0 in .h1_B
        .h1_A      = dl$h1_A,
        .h1_B      = dl$h1_B,
        .h1_C      = NULL,
        .data_hash = inp$data_hash
    )
    fit$.AUC     <- dl$AUC
    fit$.U       <- dl$U
    fit$.n1      <- inp$n1;  fit$.n0 <- inp$n0
    fit$.g1      <- inp$g1;  fit$.g0 <- setdiff(seq_len(inp$n), inp$g1)
    fit$.h1_full <- dl$h1_full   # n-vector for reference
    fit$.lx      <- inp$lx
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = list(y = y, group = group),
                           alpha_asm  = alpha_assumptions)
}


## == #7  Paired compare functions ==============================================

#' Paired compare for biserial r via influence scores
#'
#' Uses per-obs influence scores from .h1_A (n-vector). Requires same n
#' subjects, same binary X (same group membership) across both fits.
#'
#' SE formula:
#'   h1_diff_i = h1_A_i1 - h1_A_i2
#'   SE = \u221a(\u03a3_i h1_diff_i\u00b2 / (n-1))   [sample-SD style]
#'
#' This is the standard nonparametric influence-function SE for a paired
#' difference of smooth statistics (cf. \u03c4_c, polyserial).
#'
#' @param fit1, fit2  corr_fit with measure="biserial" and .h1_A stored
#' @param alpha       Significance level
#' @param ha          Alternative hypothesis direction
#' @return Named list matching .paired_hawkins() output format
#' @noRd
.paired_biserial <- function(fit1, fit2, alpha, ha) {
    if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
        stop("paired biserial: .h1_A missing. Refit to enable paired compare.",
             call.=FALSE)
    n <- fit1$.n
    if (n != fit2$.n)
        stop("paired biserial: fit1$.n != fit2$.n.", call.=FALSE)

    h1_diff <- fit1$.h1_A - fit2$.h1_A
    est     <- fit1$.estimate - fit2$.estimate
    SE      <- sqrt(sum(h1_diff^2) / (n - 1))  # SD-style (n-1 denominator)

    za2 <- qnorm(1 - alpha/2)
    p   <- switch(ha,
        "two-sided" = 2*pnorm(-abs(est)/SE),
        "greater"   = pnorm(est/SE, lower.tail=FALSE),
        "less"      = pnorm(est/SE))
    lo  <- est - za2 * SE;  hi <- est + za2 * SE

    n1 <- sqrt(sum(fit1$.h1_A^2));  n2 <- sqrt(sum(fit2$.h1_A^2))
    corr12 <- if (n1>0 && n2>0) sum(fit1$.h1_A*fit2$.h1_A)/(n1*n2) else NA_real_

    list(estimate=est, se=SE, z_se=NA_real_, p_value=p,
         ci_lower=lo, ci_upper=hi, corr12=corr12,
         method="biserial_IF_paired")
}


#' Paired compare for rank-biserial r via DeLong influence scores
#'
#' Uses group-specific DeLong influence scores (.h1_A for group-1, .h1_B for
#' group-0). Both fits must share identical group membership (same binary X,
#' same subjects).
#'
#' SE formula (DeLong paired, analogous to DeLong 1988 #IV):
#'   h1_A_diff = h1_A1 - h1_A2  (group-1 difference, length n1)
#'   h1_B_diff = h1_B1 - h1_B2  (group-0 difference, length n0)
#'   SE\u00b2(r_rb1 - r_rb2) = Var(h1_A_diff)/n1 + Var(h1_B_diff)/n0
#'
#' This correctly accounts for within-group correlation across paired outcomes
#' and reduces to SE\u00b2(r_rb) when the two fits are identical.
#'
#' Requires: same n1 and n0 in both fits (same binary X allocation).
#'
#' @param fit1, fit2  corr_fit with measure="rank_biserial" and .h1_A/.h1_B
#' @param alpha       Significance level
#' @param ha          Alternative hypothesis direction
#' @return Named list matching .paired_hawkins() output format
#' @noRd
.paired_rank_biserial <- function(fit1, fit2, alpha, ha) {
    for (fld in c(".h1_A",".h1_B",".n1",".n0")) {
        if (is.null(fit1[[fld]]) || is.null(fit2[[fld]]))
            stop("paired rank_biserial: ", fld, " missing in fit1 or fit2.",
                 call.=FALSE)
    }
    n1 <- fit1$.n1;  n0 <- fit1$.n0
    if (n1 != fit2$.n1 || n0 != fit2$.n0)
        stop("paired rank_biserial: group sizes differ between fits (",
             "n1: ", n1, " vs ", fit2$.n1, ", ",
             "n0: ", n0, " vs ", fit2$.n0, ").", call.=FALSE)

    h1_A_diff <- fit1$.h1_A - fit2$.h1_A
    h1_B_diff <- fit1$.h1_B - fit2$.h1_B
    est <- fit1$.estimate - fit2$.estimate
    SE  <- sqrt(var(h1_A_diff)/n1 + var(h1_B_diff)/n0)

    z_se <- if (!is.na(SE) && SE > 0 && abs(est) < 1)
                SE / (1 - est^2) else NA_real_
    za2  <- qnorm(1 - alpha/2)
    p    <- switch(ha,
        "two-sided" = 2*pnorm(-abs(est)/SE),
        "greater"   = pnorm(est/SE, lower.tail=FALSE),
        "less"      = pnorm(est/SE))

    if (!is.na(z_se) && z_se > 0 && abs(est) < 1) {
        z_est <- atanh(est);  lo <- tanh(z_est - za2*z_se);  hi <- tanh(z_est + za2*z_se)
    } else { lo <- est - za2*SE;  hi <- est + za2*SE }

    # Between-measure correlation
    cov_AB <- cov(c(fit1$.h1_A, fit1$.h1_B), c(fit2$.h1_A, fit2$.h1_B))
    corr12 <- cov_AB / (sd(c(fit1$.h1_A, fit1$.h1_B)) * sd(c(fit2$.h1_A, fit2$.h1_B)))

    list(estimate=est, se=SE, z_se=z_se, p_value=p,
         ci_lower=lo, ci_upper=hi, corr12=corr12,
         method="rank_biserial_DeLong_paired")
}


## == #8  .paired_hawkins() update ==============================================

# [0.31.37] The .paired_hawkins() override that stood here was one of eleven
# cumulative copies, and every one was clobbered by 08_corrInfer_compare.R,
# which loads last under alphabetical sourcing. Replaced by additive
# registration: order-independent, and resolved by name at call time.
.register_paired_hawkins("biserial", ".paired_biserial")
.register_paired_hawkins("rank_biserial", ".paired_rank_biserial")
.register_paired_hawkins("point_biserial", ".paired_Zou")



## == #9  print / tidy extensions ==============================================

{
    .print_corr_fit_pre_bis <- print.corr_fit

    #' @export
    print.corr_fit <- function(x, digits=3, ...) {
        if (!isTRUE(x$.measure %in% c("point_biserial","biserial","rank_biserial")))
            return(.print_corr_fit_pre_bis(x, digits=digits, ...))

        lbl <- switch(x$.measure,
            "point_biserial" = "Point-biserial r  \u00b7  Fisher z",
            "biserial"       = "Biserial r  \u00b7  delta method",
            "rank_biserial"  = "Rank-biserial r  \u00b7  DeLong SE")
        n1 <- x$.n1 %||% NA;  n0 <- x$.n0 %||% NA
        cat(sprintf("Correlation fit: %s\n", lbl))
        cat(sprintf("  n=%d  (group 1: %d, group 0: %d)\n", x$.n, n1, n0))
        cat(sprintf("  p_hat = %.4f\n", x$.p_hat %||% NA_real_))
        cat("\n")
        cat(sprintf("  Estimate : %.*f\n", digits, x$.estimate))
        if (isTRUE(x$.measure == "biserial") && !is.na(x$.r_pb %||% NA_real_))
            cat(sprintf("  r_pb     : %.*f  (r_bis = r_pb \u00d7 %.4f)\n",
                        digits, x$.r_pb, x$.g %||% NA_real_))
        if (isTRUE(x$.measure == "rank_biserial") && !is.na(x$.AUC %||% NA_real_))
            cat(sprintf("  AUC      : %.*f  (U = %d)\n",
                        digits, x$.AUC, x$.U %||% NA_integer_))
        if (!is.na(x$.ci_lower) && !is.na(x$.ci_upper))
            cat(sprintf("  %d%% CI   : [%.*f, %.*f]\n",
                        as.integer(round((1-x$.alpha)*100)),
                        digits, x$.ci_lower, digits, x$.ci_upper))
        if (!is.na(x$.se))
            cat(sprintf("  SE       : %.*f\n", digits, x$.se))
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
    # Polychoric fields
    if (isTRUE(x$.measure == "polychoric")) {
        fv <- function(v) if (!is.null(v)) paste(round(v,6),collapse=";") else NA_character_
        base$thresholds_x <- fv(x$.thresholds_x);  base$thresholds_y <- fv(x$.thresholds_y)
        base$loglik <- x$.loglik %||% NA_real_;  base$gof_chisq <- x$.gof_chisq %||% NA_real_
        base$gof_df <- x$.gof_df %||% NA_integer_;  base$gof_p <- x$.gof_p %||% NA_real_
        base$r <- x$.r %||% NA_integer_;  base$s <- x$.s %||% NA_integer_
        base$n_par <- x$.n_par %||% NA_integer_
    }
    # Polyserial fields
    if (isTRUE(x$.measure == "polyserial")) {
        fv <- function(v) if (!is.null(v)) paste(round(v,6),collapse=";") else NA_character_
        base$thresholds <- fv(x$.thresholds);  base$loglik <- x$.loglik %||% NA_real_
        base$K <- x$.K %||% NA_integer_;  base$mu_x <- x$.mu_x %||% NA_real_
        base$sd_x <- x$.sd_x %||% NA_real_;  base$weighted <- x$.weighted %||% FALSE
    }
    # Biserial-family fields
    if (isTRUE(x$.measure %in% c("point_biserial","biserial","rank_biserial"))) {
        base$n1    <- x$.n1    %||% NA_integer_
        base$n0    <- x$.n0    %||% NA_integer_
        base$p_hat <- x$.p_hat %||% NA_real_
        if (isTRUE(x$.measure == "biserial"))
            base$r_pb <- x$.r_pb %||% NA_real_
        if (isTRUE(x$.measure == "rank_biserial")) {
            base$AUC <- x$.AUC %||% NA_real_
            base$U   <- x$.U   %||% NA_integer_
        }
    }
    base
}


## == #10  corr() dispatcher ====================================================

#' Package-level corr() entry point (extended through session 2.12)
#'
#' @export


## == End of corrInfer_biserial.R (=====================================)
