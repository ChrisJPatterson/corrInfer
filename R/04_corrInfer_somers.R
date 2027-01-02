# Title:  corrInfer \u2014 Somers' D + Goodman\u2013Kruskal \u03b3 (Ordinal \u00d7 Ordinal, Hawkins)
# Session: 2.6
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-21
# -----------------------------------------------------------------------------
# Both measures share the Kendall concordance kernel (C-D numerator) but differ
# in their denominators:
#
#   Somers' D(Y|X) = (C-D) / Q_x   [asymmetric; Y = response, X = predictor]
#   Somers' D(X|Y) = (C-D) / Q_y   [reverse direction]
#   GK \u03b3           = (C-D) / (C+D) [symmetric; ignores ALL tied pairs]
#
# where:
#   C   = concordant pairs, D = discordant pairs
#   Q_x = C + D + T_y  (pairs not tied on X)
#   Q_y = C + D + T_x  (pairs not tied on Y)
#   C+D = pairs not tied on either X or Y
#
# Both are U-statistics of degree 2. The Hawkins SE uses Hajek h\u2081 projections:
#
#   h\u2081_N(i)  = (1/(n-1)) \u03a3_{j\u2260i} sign(Xi-Xj)\u00b7sign(Yi-Yj)   [numerator]
#   h\u2081_Qx(i) = (1/(n-1)) \u03a3_{j\u2260i} 1{Xi\u2260Xj}                   [Somers' D denom]
#   h\u2081_Qy(i) = (1/(n-1)) \u03a3_{j\u2260i} 1{Yi\u2260Yj}                   [reverse Somers']
#   h\u2081_U(i)  = (1/(n-1)) \u03a3_{j\u2260i} 1{Xi\u2260Xj AND Yi\u2260Yj}         [GK \u03b3 denom]
#
# All four h\u2081 projections are computed simultaneously in one O(n\u00b2) vectorised
# pass (.concordance_all()). For "Fisher"/"simple" methods (no h\u2081 stored),
# Somers' D uses a Noether SE propagation; GK \u03b3 always computes Hawkins h\u2081
# (no closed-form SE is available without it).
#
# Key relationships:
#   D(Y|X)  = \u03c4_b \u00b7 sqrt(Q_y / Q_x)
#   D(X|Y)  = \u03c4_b \u00b7 sqrt(Q_x / Q_y)
#   \u03c4_b     = sqrt(D(Y|X) \u00b7 D(X|Y))          [geometric mean of directed D's]
#   D(Y|X)  = 2\u00b7(AUC \u2212 0.5)  when Y binary   [rank-biserial/ROC connection]
#   \u03b3 \u2265 |\u03c4_b| \u2265 |D(Y|X)| or |D(X|Y)| always  [fewer pairs \u2192 larger magnitude]
#   \u03b3 = \u03c4_b = D when no ties at all
#
# Paired compare():
#   Uses a 4-component Hawkins projection matrix (h\u2081_N1, h\u2081_N2, h\u2081_G1, h\u2081_G2)
#   instead of the 5-component MCC/\u03c4_b matrix. Implemented in
#   .paired_hawkins_2comp() (#4), dispatched from corrInfer_compare.R.
#
# corrInfer_compare.R modification:
#   5 lines added at the top of .paired_hawkins() to dispatch 2-component
#   measures to .paired_hawkins_2comp(). Source corrInfer_somers.R *after*
#   corrInfer_compare.R so the function is available when compare() is called.
#
# Source order (complete through session 2.6):
#   source("corrInfer_core.R")
#   source("corrInfer_mcc.R")
#   source("corrInfer_inference.R")
#   source("corrInfer_power.R")
#   source("corrInfer_compare.R")       \u2190 dispatch for 2-comp added here
#   source("corrInfer_multicompare.R")
#   source("corrInfer_profile.R")
#   source("corrInfer_cramers_v.R")
#   source("corrInfer_kappa.R")
#   source("corrInfer_gk.R")
#   source("corrInfer_tetrachoric.R")
#   source("corrInfer_tau.R")           \u2190 provides .tau_b_stats()
#   source("corrInfer_somers.R")        \u2190 this file
#
# -- Sections -----------------------------------------------------------------
#   #1  Concordance engine    .concordance_all(), .somers_d_fast(), .gamma_fast()
#   #2  Somers' D             .hawkins_somers_d(), corr_somers_d()
#   #3  Goodman\u2013Kruskal \u03b3     .hawkins_gamma(), corr_gk_gamma()
#   #4  Paired Hawkins        .paired_hawkins_2comp()
#   #5  Power / size          power.corr_fit, size.corr_fit overrides
#   #6  corr() extension
# -----------------------------------------------------------------------------


## == #1  Concordance engine ====================================================

#' Compute all concordance statistics and h\u2081 projections in one O(n\u00b2) pass
#'
#' Simultaneously computes pair counts (C, D, T_x, T_y, T_xy) and all four h\u2081
#' projections needed for Somers' D and GK \u03b3. The vectorised inner loop (over
#' all j for each fixed i) avoids the explicit R double-for loop and runs ~20\u00d7
#' faster than the pair-enumeration approach used by .tau_b_stats().
#'
#' Pair-count recovery from h\u2081 means is exact for continuous data (no floating-
#' point error in the round() step). For data with many ties the rounding may
#' differ by \u00b11 from the direct count; point estimates are computed directly
#' from the means (N, Q_x, Q_y, Ubar) and are unaffected.
#'
#' @param x  Numeric vector (length n, NA-free)
#' @param y  Numeric vector (same length)
#' @return   Named list with concordance statistics, h\u2081 vectors, and estimates
#' @noRd
.concordance_all <- function(x, y) {
    n       <- length(x)
    n_pairs <- n * (n - 1L) / 2L
    eps     <- .Machine$double.eps

    h1_N  <- numeric(n)
    h1_Qx <- numeric(n)
    h1_Qy <- numeric(n)
    h1_U  <- numeric(n)

    for (i in seq_len(n)) {
        sx_i    <- sign(x - x[i])
        sy_i    <- sign(y - y[i])
        sx_i[i] <- 0L;  sy_i[i] <- 0L
        prod_i  <- sx_i * sy_i

        h1_N[i]  <- sum(prod_i)      / (n - 1L)   # signed concordance score
        h1_Qx[i] <- sum(sx_i != 0L)  / (n - 1L)   # non-tied on X
        h1_Qy[i] <- sum(sy_i != 0L)  / (n - 1L)   # non-tied on Y
        h1_U[i]  <- sum(abs(prod_i)) / (n - 1L)   # non-tied on both
    }

    # Scaled U-statistic means  (each pair counted twice in the sums)
    N_bar  <- mean(h1_N)    # (C - D) / n_pairs
    Qx_bar <- mean(h1_Qx)   # Q_x    / n_pairs
    Qy_bar <- mean(h1_Qy)   # Q_y    / n_pairs
    U_bar  <- mean(h1_U)    # (C + D)/ n_pairs

    # Integer pair counts (exact via rounding)
    N_raw  <- round(N_bar  * n_pairs)   # C - D
    U_raw  <- round(U_bar  * n_pairs)   # C + D
    Qx_raw <- round(Qx_bar * n_pairs)   # Q_x
    Qy_raw <- round(Qy_bar * n_pairs)   # Q_y
    C_cnt  <- as.integer((N_raw + U_raw) / 2)
    D_cnt  <- as.integer(U_raw - C_cnt)
    Ty_cnt <- as.integer(Qx_raw - U_raw)       # tied on Y only
    Tx_cnt <- as.integer(Qy_raw - U_raw)       # tied on X only
    Txy_cnt <- as.integer(n_pairs - Qx_raw - Qy_raw + U_raw)  # tied on both

    # Point estimates (use means; more numerically stable than integer ratios)
    D_yx  <- if (Qx_bar > eps) N_bar / Qx_bar else NA_real_
    D_xy  <- if (Qy_bar > eps) N_bar / Qy_bar else NA_real_
    gamma <- if (U_bar  > eps) N_bar / U_bar  else NA_real_
    tau_b <- if (Qx_bar > eps && Qy_bar > eps)
                 N_bar / sqrt(Qx_bar * Qy_bar) else NA_real_

    list(
        # Point estimates
        tau_b = tau_b, D_yx = D_yx, D_xy = D_xy, gamma = gamma,
        # Pair counts
        C = C_cnt, D = D_cnt,
        T_x = Tx_cnt, T_y = Ty_cnt, T_xy = Txy_cnt,
        Q_x = Qx_raw, Q_y = Qy_raw, U = as.integer(U_raw),
        n_pairs = n_pairs,
        # Scaled U-statistic means
        N_bar = N_bar, Qx_bar = Qx_bar, Qy_bar = Qy_bar, U_bar = U_bar,
        # h\u2081 projections
        h1_N = h1_N, h1_Qx = h1_Qx, h1_Qy = h1_Qy, h1_U = h1_U
    )
}

#' Fast vectorised Somers' D for bootstrap resamples
#'
#' Uses outer() to build sign matrices \u2014 O(n\u00b2) memory/compute but no R loop.
#' More efficient than .concordance_all() for a single statistic when n \u2264 600.
#'
#' @param x, y  Numeric vectors (same length, NA-free)
#' @param estimand  "Yx" or "Xy"
#' @return  Scalar D estimate, or NA if denominator is zero
#' @noRd
.somers_d_fast <- function(x, y, estimand = "Yx") {
    sx <- sign(outer(x, x, "-"))
    sy <- sign(outer(y, y, "-"))
    p  <- sx * sy
    N_net <- sum(p[upper.tri(p)])      # C - D
    if (estimand == "Yx") {
        denom <- sum((sx != 0)[upper.tri(sx)])   # Q_x
    } else {
        denom <- sum((sy != 0)[upper.tri(sy)])   # Q_y
    }
    if (denom == 0L) NA_real_ else N_net / denom
}

#' Fast vectorised GK \u03b3 for bootstrap resamples
#'
#' @param x, y  Numeric vectors (same length, NA-free)
#' @return  Scalar \u03b3 estimate, or NA if C+D = 0
#' @noRd
.gamma_fast <- function(x, y) {
    sx <- sign(outer(x, x, "-"))
    sy <- sign(outer(y, y, "-"))
    p  <- sx * sy
    ut <- upper.tri(p)
    N_net <- sum(p[ut])
    U_sum <- sum(abs(p[ut]))   # C + D
    if (U_sum == 0L) NA_real_ else N_net / U_sum
}


## == #2  Somers' D ============================================================

#' Hawkins U-statistic SE for Somers' D
#'
#' For D(Y|X) = N / Q_x the gradient is:
#'   g_N  =  1 / Q_x        (\u2202D/\u2202N)
#'   g_Qx = -D / Q_x        (\u2202D/\u2202Q_x)
#'
#' SE\u00b2 = (4/n) \u00b7 g' \u00b7 cov(h\u2081_N, h\u2081_G) \u00b7 g
#' where h\u2081_G = h\u2081_Qx for D(Y|X) or h\u2081_Qy for D(X|Y).
#'
#' @param cs       Output of .concordance_all()
#' @param n        Sample size
#' @param estimand "Yx" or "Xy"
#' @return Named list: SE, z_se, g, g_z, S2, h1_N, h1_G, G_bar
#' @noRd
.hawkins_somers_d <- function(cs, n, estimand = "Yx") {
    D_est <- if (estimand == "Yx") cs$D_yx else cs$D_xy
    G_bar <- if (estimand == "Yx") cs$Qx_bar else cs$Qy_bar
    h1_G  <- if (estimand == "Yx") cs$h1_Qx  else cs$h1_Qy

    eps <- .Machine$double.eps
    if (is.na(D_est) || G_bar < eps)
        return(list(SE = NA_real_, z_se = NA_real_, g = NULL, g_z = NULL,
                    S2 = NULL, h1_N = cs$h1_N, h1_G = h1_G, G_bar = G_bar))

    # Delta-method gradient of D = N / G
    g <- c(
        g_N =  1 / G_bar,
        g_G = -D_est / G_bar
    )
    g_z <- if (abs(D_est) < 1 - eps^0.5)
               g / (1 - D_est^2)
           else rep(NA_real_, 2L)

    proj2 <- cbind(h1_N = cs$h1_N, h1_G = h1_G)
    S2    <- cov(proj2)

    SE   <- sqrt(pmax(0, 4 / n * as.vector(t(g)   %*% S2 %*% g)))
    z_se <- if (!any(is.na(g_z)))
                sqrt(pmax(0, 4 / n * as.vector(t(g_z) %*% S2 %*% g_z)))
            else NA_real_

    list(SE = SE, z_se = z_se, g = g, g_z = g_z, S2 = S2,
         h1_N = cs$h1_N, h1_G = h1_G, G_bar = G_bar)
}

#' Fit a Somers' D inference object
#'
#' Somers' D is an asymmetric concordance statistic that measures the
#' association between an ordinal response (Y) and an ordinal predictor (X).
#' It equals \u03c4_b re-scaled by the probability of a non-tie on X:
#'
#'   D(Y|X) = \u03c4_b \u00b7 sqrt(Q_y / Q_x)
#'
#' When Y is binary, D(Y|X) = 2\u00b7(AUC \u2212 0.5), linking it directly to the
#' area under the ROC curve.
#'
#' Methods:
#'   "Hawkins" (default) \u2014 Hawkins U-statistic SE from h\u2081 projections;
#'     stores projections in .h1_A, .h1_B, enabling compare() paired inference.
#'   "Fisher"/"simple"  \u2014 Noether-based propagation: SE(D) \u2248 SE(\u03c4_b)\u00b7\u221a(H/Gbar);
#'     no h\u2081 stored (paired compare() requires Hawkins).
#'   "bootstrap"        \u2014 bootstrap SD; uses .somers_d_fast() per resample.
#'
#' @param x        Numeric vector, or column name when data is supplied
#' @param y        Numeric vector, or column name when data is supplied
#' @param data     Optional data frame; if supplied, x and y are column names
#' @param estimand "Yx" (D(Y|X); Y = response) or "Xy" (D(X|Y); X = response)
#' @param alpha    Significance level (default 0.05)
#' @param method   "Hawkins" | "Fisher" | "simple" | "bootstrap"
#' @param transform Variance-stabilising transform for CI construction.
#'   \code{"auto"} (default) selects \code{"atanh"} for measures bounded on
#'   minus-1 to 1 and \code{"logit"} for measures bounded on 0 to 1.
#'   \code{"none"} produces raw-scale symmetric CIs.
#' @param ha       Alternative: "two-sided" | "greater" | "less"
#' @param w        Observation weights (not yet supported; reserved)
#' @param n_boot   Bootstrap resamples when method = "bootstrap"
#' @return  A \code{corr_fit} object with measure = "somers_d"
#' @export
corr_somers_d <- function(x,
                           y        = NULL,
                           data     = NULL,
                           estimand = c("Yx", "Xy"),
                           alpha    = 0.05,
                           method   = c("auto","delta","Hawkins","bootstrap"),
                     transform   = c("auto","atanh","logit","none"),
                           ha       = c("two-sided", "greater", "less"),
                           w        = NULL,
                           n_boot   = 2000L,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    estimand <- match.arg(estimand)
    method   <- match.arg(method)
    # [0.31.30] OPEN-12: "auto" was declared in match.arg() and never
    # resolved, so .method came back as the literal string "auto" and
    # .se as NA -- the documented default was non-functional. Phase P
    # could not have found this: .fit_method_guard() forced these
    # measures to delta, so the harness never called them by default.
    # [0.32.1] B-58: "auto" now resolves to Hawkins, NOT delta. The delta
    # branch below propagates the tau_b SE as SE(D) ~ SE(tau_b)*sqrt(H/Gbar),
    # and the tau_b SE it starts from is the no-ties null variance, so
    # Somers' d inherits both of that formula's defects. corr_gk_gamma() in
    # this same file already resolves "auto" to Hawkins; this makes the two
    # consistent. The proper analytic route is Cliff & Charlin (1991)
    # eq. (19), which needs the sigma machinery of their eq. (10)/(15) and is
    # a larger build -- see claude/patch_draft_tau_variance.md v4 section 4.
    if (identical(method, "auto")) method <- "Hawkins"
    transform   <- match.arg(transform)
    .check_retired_method(method, "corr_somers()")
    ha       <- match.arg(ha)

    # -- Parse inputs ----------------------------------------------------------
    if (!is.null(data)) {
        if (!is.character(x) || !is.character(y))
            stop("When 'data' is supplied, x and y must be column names.",
                 call. = FALSE)
        xv <- data[[x]];  yv <- data[[y]]
        if (is.null(xv)) stop("Column '", x, "' not found.", call. = FALSE)
        if (is.null(yv)) stop("Column '", y, "' not found.", call. = FALSE)
    } else {
        xv <- x;  yv <- y
        if (is.null(yv))
            stop("Supply y as a vector or use data= with column names.",
                 call. = FALSE)
    }
    xv <- as.numeric(xv);  yv <- as.numeric(yv)
    if (length(xv) != length(yv))
        stop("x and y must have the same length.", call. = FALSE)
    n <- length(xv)

    ok <- complete.cases(cbind(xv, yv))
    if (sum(ok) < n) {
        warning(n - sum(ok), " NA pairs removed.", call. = FALSE)
        xv <- xv[ok];  yv <- yv[ok];  n <- length(xv)
    }
    if (n < 3L)
        stop("Need at least 3 complete observations for Somers' D.", call. = FALSE)
    if (!is.null(w))
        warning("Observation weights not yet supported for Somers' D; ignored.",
                call. = FALSE)
    if (n > 500L && method == "Hawkins")
        warning("Hawkins method: O(n\u00b2) h\u2081 computation for n = ", n,
                ". Consider method = 'delta' for speed.", call. = FALSE)

    data_hash <- .data_hash(n, rank(xv, ties.method = "first"))

    # -- Concordance statistics (one O(n\u00b2) pass) -------------------------------
    cs    <- .concordance_all(xv, yv)
    D_est <- if (estimand == "Yx") cs$D_yx else cs$D_xy
    G_bar <- if (estimand == "Yx") cs$Qx_bar else cs$Qy_bar   # primary denom
    H_bar <- if (estimand == "Yx") cs$Qy_bar else cs$Qx_bar   # secondary denom

    # -- SE / CI / p-value -----------------------------------------------------
    se       <- NA_real_;  z_se     <- NA_real_
    ci_lower <- NA_real_;  ci_upper <- NA_real_;  p_value <- NA_real_
    h1_N_st  <- NULL;      h1_G_st  <- NULL

    if (!is.na(D_est)) {

        if (method == "Hawkins") {
            hw   <- .hawkins_somers_d(cs, n, estimand)
            se   <- hw$SE;  z_se <- hw$z_se
            h1_N_st <- hw$h1_N;  h1_G_st <- hw$h1_G

        } else if (method == "delta") {
            # Propagation from Noether \u03c4_b SE: SE(D) \u2248 SE(\u03c4_b) \u00b7 sqrt(H / Gbar)
            # Rationale: D(Y|X) = \u03c4_b \u00b7 sqrt(H/Gbar) and for large n the
            # ratio H/Gbar is approximately constant, so the chain rule gives
            # SE(D) \u2248 SE(\u03c4_b) \u00b7 sqrt(H/Gbar). This is slightly liberal when
            # Q_x and Q_y are highly variable; use Hawkins for exactness.
            eps <- .Machine$double.eps
            v_tau <- (2 * (2*n + 5)) / (9 * n * (n - 1))
            se_tau <- sqrt(max(0, v_tau))
            ratio  <- if (G_bar > eps) sqrt(H_bar / G_bar) else NA_real_
            se     <- if (!is.na(ratio)) se_tau * ratio else NA_real_
            z_se   <- if (!is.na(se) && se > 0 && abs(D_est) < 1)
                          se / (1 - D_est^2) else NA_real_

        } else if (method == "bootstrap") {
            if (n > 600L)
                warning("Bootstrap for Somers' D: outer() approach for n = ", n,
                        " allocates large matrices. Consider method = 'Hawkins'.",
                        call. = FALSE)
            boot_est <- replicate(as.integer(n_boot), {
                idx <- sample(n, replace = TRUE)
                tryCatch(.somers_d_fast(xv[idx], yv[idx], estimand),
                         error = function(e) NA_real_)
            })
            valid <- boot_est[!is.na(boot_est)]
            se    <- sd(valid)
            z_se  <- if (!is.na(se) && se > 0 && abs(D_est) < 1)
                         se / (1 - D_est^2) else NA_real_
        }

        # CI and p-value (Fisher z preferred; symmetric fallback)
        if (!is.na(z_se) && z_se > 0 && abs(D_est) < 1) {
            za2      <- qnorm(1 - alpha / 2)
            z_D      <- atanh(D_est)
            ci_lower <- tanh(z_D - za2 * z_se)
            ci_upper <- tanh(z_D + za2 * z_se)
            p_value  <- switch(ha,
                "two-sided" = 2 * pnorm(-abs(z_D) / z_se),
                "greater"   = pnorm(z_D / z_se, lower.tail = FALSE),
                "less"      = pnorm(z_D / z_se, lower.tail = TRUE))
        } else if (!is.na(se) && se > 0) {
            za2      <- qnorm(1 - alpha / 2)
            ci_lower <- D_est - za2 * se
            ci_upper <- D_est + za2 * se
            p_value  <- switch(ha,
                "two-sided" = 2 * pnorm(-abs(D_est) / se),
                "greater"   = pnorm(D_est / se, lower.tail = FALSE),
                "less"      = pnorm(D_est / se, lower.tail = TRUE))
        }
    }

    # -- G: all-ties warning (fire regardless of warn)
    if (!is.null(se) && !is.na(se) && se == 0)
        warning("All observations in one category or all pairs tied: ",
                "rank-based CI is undefined (G_all_ties).", call. = FALSE)

    # -- Assemble corr_fit -----------------------------------------------------
    # Storage convention (consistent with .paired_hawkins_2comp()):
    #   .h1_A = h\u2081_N   (numerator projection)
    #   .h1_B = h\u2081_G   (primary denominator projection; NULL for non-Hawkins)
    #   .h1_C = NULL    (no shared truth-marginal component; 2-comp structure)
    #   .G    = G       (primary denominator mean: Q_x for Yx, Q_y for Xy)
    #   .H    = H       (secondary denominator mean: Q_y for Yx, Q_x for Xy)
    fit <- new_corr_fit(
        .estimate  = D_est,
        .measure   = "somers_d",
        .estimand  = estimand,
        .method    = method,
        .n         = n,
        .n_eff     = as.numeric(n),
        .alpha     = alpha,
        .se        = se,
        .z_se      = z_se,
        .z_transform  = "atanh",
        .p_value   = p_value,
        .ci_lower  = ci_lower,
        .ci_upper  = ci_upper,
        .h1_A      = h1_N_st,
        .h1_B      = h1_G_st,
        .h1_C      = NULL,
        .G         = G_bar,
        .H         = H_bar,
        .data_hash = data_hash
    )
    fit$.margins <- .obs_margins(xv, yv)   # [0.32.2] planning input for power()/size()
    # Supplementary stored quantities
    fit$.xv      <- xv;  fit$.yv <- yv      # [0.32.22] for test(null = )
    fit$.D_yx    <- cs$D_yx
    fit$.D_xy    <- cs$D_xy
    fit$.tau_b   <- cs$tau_b       # reference: \u03c4_b = sqrt(D_yx \u00b7 D_xy)
    fit$.Qx_bar  <- cs$Qx_bar
    fit$.Qy_bar  <- cs$Qy_bar
    fit$.C       <- cs$C
    fit$.D_cnt   <- cs$D            # discordant count (.D is reserved for diff)
    fit$.T_x     <- cs$T_x
    fit$.T_y     <- cs$T_y
    fit$.T_xy    <- cs$T_xy
    fit$.Q_x     <- cs$Q_x
    fit$.Q_y     <- cs$Q_y
    fit$.n_pairs <- cs$n_pairs
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = NULL,
                           alpha_asm  = alpha_assumptions)
}


## == #3  Goodman\u2013Kruskal \u03b3 =====================================================

#' Hawkins U-statistic SE for GK \u03b3
#'
#' For \u03b3 = N / Ubar where Ubar = (C+D)/n_pairs the gradient is:
#'   g_N =  1 / Ubar        (\u2202\u03b3/\u2202N)
#'   g_U = -\u03b3 / Ubar        (\u2202\u03b3/\u2202Ubar)
#'
#' SE\u00b2 = (4/n) \u00b7 g' \u00b7 cov(h\u2081_N, h\u2081_U) \u00b7 g
#'
#' @param cs  Output of .concordance_all()
#' @param n   Sample size
#' @return Named list: SE, z_se, g, g_z, S2, h1_N, h1_U, U_bar
#' @noRd
.hawkins_gamma <- function(cs, n) {
    gamma <- cs$gamma
    U_bar <- cs$U_bar
    eps   <- .Machine$double.eps

    if (is.na(gamma) || U_bar < eps)
        return(list(SE = NA_real_, z_se = NA_real_, g = NULL, g_z = NULL,
                    S2 = NULL, h1_N = cs$h1_N, h1_U = cs$h1_U, U_bar = U_bar))

    g <- c(
        g_N =  1 / U_bar,
        g_U = -gamma / U_bar
    )
    g_z <- if (abs(gamma) < 1 - eps^0.5)
               g / (1 - gamma^2)
           else rep(NA_real_, 2L)

    proj2 <- cbind(h1_N = cs$h1_N, h1_U = cs$h1_U)
    S2    <- cov(proj2)

    SE   <- sqrt(pmax(0, 4 / n * as.vector(t(g)   %*% S2 %*% g)))
    z_se <- if (!any(is.na(g_z)))
                sqrt(pmax(0, 4 / n * as.vector(t(g_z) %*% S2 %*% g_z)))
            else NA_real_

    list(SE = SE, z_se = z_se, g = g, g_z = g_z, S2 = S2,
         h1_N = cs$h1_N, h1_U = cs$h1_U, U_bar = U_bar)
}

#' Fit a Goodman\u2013Kruskal \u03b3 inference object
#'
#' GK \u03b3 = (C-D)/(C+D) is a symmetric ordinal association measure that ignores
#' all tied pairs. It has the same numerator as \u03c4_b but uses only concordant +
#' discordant pairs in the denominator, making it always \u2265 |\u03c4_b| in magnitude.
#'
#' Unlike \u03c4_b, \u03b3 has no closed-form asymptotic SE formula without enumeration
#' of per-pair contributions. The Hawkins U-statistic SE (computed from h\u2081
#' projections) is therefore the only exact method implemented here. The
#' "Fisher" and "simple" aliases redirect to Hawkins with a message; bootstrap
#' is available as an alternative that avoids storing the h\u2081 projections.
#'
#' \u03b3 = \u03c4_b exactly when there are no ties on either variable.
#' |\u03b3| \u2265 max(|D(Y|X)|, |D(X|Y)|) \u2265 |\u03c4_b| always.
#'
#' @param x       Numeric vector, or column name when data is supplied
#' @param y       Numeric vector, or column name when data is supplied
#' @param data    Optional data frame; if supplied, x and y are column names
#' @param alpha   Significance level (default 0.05)
#' @param method  "Hawkins" (default) | "bootstrap" | "Fisher" | "simple"
#' @param ha      Alternative: "two-sided" | "greater" | "less"
#' @param w       Observation weights (not yet supported; reserved)
#' @param n_boot  Bootstrap resamples when method = "bootstrap"
#' @return  A \code{corr_fit} object with measure = "gk_gamma"
#' @export
corr_gk_gamma <- function(x,
                           y      = NULL,
                           data   = NULL,
                           alpha  = 0.05,
                           method = c("auto","delta","Hawkins","bootstrap"),
                           ha     = c("two-sided", "greater", "less"),
                           w      = NULL,
                           n_boot = 2000L,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    method <- match.arg(method)
    # [0.31.30] OPEN-12: "auto" was declared and never resolved -- .method came
    # back as the literal string "auto" and .se as NA, so the documented
    # default was non-functional. Phase P could not have found this:
    # .fit_method_guard() forced this measure to delta, so the harness never
    # called it by default.
    #
    # Resolves to Hawkins, NOT delta: gamma has no closed-form SE, and this
    # function already emits "no closed-form SE for gamma; using Hawkins
    # U-statistic SE" when delta is requested. Naming Hawkins says what
    # actually runs rather than routing through a label that is immediately
    # overridden -- which is also why detect_alias_strata.R reports
    # delta == Hawkins for this measure.
    if (identical(method, "auto")) method <- "Hawkins"
    ha     <- match.arg(ha)

    # -- Parse inputs ----------------------------------------------------------
    if (!is.null(data)) {
        if (!is.character(x) || !is.character(y))
            stop("When 'data' is supplied, x and y must be column names.",
                 call. = FALSE)
        xv <- data[[x]];  yv <- data[[y]]
        if (is.null(xv)) stop("Column '", x, "' not found.", call. = FALSE)
        if (is.null(yv)) stop("Column '", y, "' not found.", call. = FALSE)
    } else {
        xv <- x;  yv <- y
        if (is.null(yv))
            stop("Supply y as a vector or use data= with column names.",
                 call. = FALSE)
    }
    xv <- as.numeric(xv);  yv <- as.numeric(yv)
    if (length(xv) != length(yv))
        stop("x and y must have the same length.", call. = FALSE)
    n <- length(xv)

    ok <- complete.cases(cbind(xv, yv))
    if (sum(ok) < n) {
        warning(n - sum(ok), " NA pairs removed.", call. = FALSE)
        xv <- xv[ok];  yv <- yv[ok];  n <- length(xv)
    }
    if (n < 3L)
        stop("Need at least 3 complete observations for GK \u03b3.", call. = FALSE)
    if (!is.null(w))
        warning("Observation weights not yet supported for GK \u03b3; ignored.",
                call. = FALSE)
    if (n > 500L && method %in% c("Hawkins","delta"))
        warning("Hawkins method: O(n\u00b2) h\u2081 computation for n = ", n,
                ". Consider method = 'bootstrap' for speed.", call. = FALSE)

    data_hash <- .data_hash(n, rank(xv, ties.method = "first"))

    # -- Concordance statistics -------------------------------------------------
    cs    <- .concordance_all(xv, yv)
    gamma <- cs$gamma

    # -- SE / CI / p-value -----------------------------------------------------
    se       <- NA_real_;  z_se     <- NA_real_
    ci_lower <- NA_real_;  ci_upper <- NA_real_;  p_value <- NA_real_
    h1_N_st  <- NULL;      h1_U_st  <- NULL
    method_stored <- method   # may be relabelled to "Hawkins" below

    if (!is.na(gamma)) {

        if (method %in% c("Hawkins","delta")) {
            # No closed-form SE exists for \u03b3 \u2014 always use Hawkins.
            # "Fisher" and "simple" are accepted as aliases for user convenience.
            if (method == "delta")
                message("corr_gk_gamma(): no closed-form SE for \u03b3; ",
                        "using Hawkins U-statistic SE.")
            hw   <- .hawkins_gamma(cs, n)
            se   <- hw$SE;  z_se <- hw$z_se
            h1_N_st <- hw$h1_N;  h1_U_st <- hw$h1_U
            method_stored <- "Hawkins"

        } else if (method == "bootstrap") {
            if (n > 600L)
                warning("Bootstrap for GK \u03b3: outer() approach for n = ", n,
                        " allocates large matrices. Consider method = 'Hawkins'.",
                        call. = FALSE)
            boot_est <- replicate(as.integer(n_boot), {
                idx <- sample(n, replace = TRUE)
                tryCatch(.gamma_fast(xv[idx], yv[idx]),
                         error = function(e) NA_real_)
            })
            valid <- boot_est[!is.na(boot_est)]
            se    <- sd(valid)
            z_se  <- if (!is.na(se) && se > 0 && abs(gamma) < 1)
                         se / (1 - gamma^2) else NA_real_
        }

        # CI and p-value
        if (!is.na(z_se) && z_se > 0 && abs(gamma) < 1) {
            za2      <- qnorm(1 - alpha / 2)
            z_g      <- atanh(gamma)
            ci_lower <- tanh(z_g - za2 * z_se)
            ci_upper <- tanh(z_g + za2 * z_se)
            p_value  <- switch(ha,
                "two-sided" = 2 * pnorm(-abs(z_g) / z_se),
                "greater"   = pnorm(z_g / z_se, lower.tail = FALSE),
                "less"      = pnorm(z_g / z_se, lower.tail = TRUE))
        } else if (!is.na(se) && se > 0) {
            za2      <- qnorm(1 - alpha / 2)
            ci_lower <- gamma - za2 * se
            ci_upper <- gamma + za2 * se
            p_value  <- switch(ha,
                "two-sided" = 2 * pnorm(-abs(gamma) / se),
                "greater"   = pnorm(gamma / se, lower.tail = FALSE),
                "less"      = pnorm(gamma / se, lower.tail = TRUE))
        }
    }

    # -- Assemble corr_fit -----------------------------------------------------
    # Storage convention:
    #   .h1_A = h\u2081_N   (numerator projection; NULL for bootstrap)
    #   .h1_B = h\u2081_U   (C+D denominator projection; NULL for bootstrap)
    #   .h1_C = NULL    (2-component structure; no shared marginal)
    #   .G    = Ubar       (denominator mean, stored in both .G and .H)
    #   .H    = Ubar       (same \u2014 symmetry: both "denominators" are identical)
    fit <- new_corr_fit(
        .estimate  = gamma,
        .measure   = "gk_gamma",
        .estimand  = "gamma",
        .method    = method_stored,
        .n         = n,
        .n_eff     = as.numeric(n),
        .alpha     = alpha,
        .se        = se,
        .z_se      = z_se,
        .z_transform  = "atanh",
        .p_value   = p_value,
        .ci_lower  = ci_lower,
        .ci_upper  = ci_upper,
        .h1_A      = h1_N_st,
        .h1_B      = h1_U_st,
        .h1_C      = NULL,
        .G         = cs$U_bar,
        .H         = cs$U_bar,
        .data_hash = data_hash
    )
    fit$.U_bar   <- cs$U_bar
    fit$.xv      <- xv;  fit$.yv <- yv      # [0.32.22] for test(null = )
    fit$.tau_b   <- cs$tau_b       # \u03b3 = \u03c4_b when no ties
    fit$.D_yx    <- cs$D_yx
    fit$.D_xy    <- cs$D_xy
    fit$.C       <- cs$C
    fit$.D_cnt   <- cs$D
    fit$.n_pairs <- cs$n_pairs
    fit$.Qx_bar  <- cs$Qx_bar
    fit$.Qy_bar  <- cs$Qy_bar
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = NULL,
                           alpha_asm  = alpha_assumptions)
}


## == #4  Paired Hawkins for 2-component measures ===============================

#' Paired Hawkins SE for the difference of two Somers' D or GK \u03b3 estimates
#'
#' For \u03c8 = \u03c6\u2081 \u2212 \u03c6\u2082 where \u03c6 = N/Gbar (both numerator / single-denominator form):
#'
#'   Somers' D(Y|X):  \u03c6 = N / Q_x ,  h\u2081_G = h\u2081_Qx
#'   GK \u03b3:            \u03c6 = N / Ubar    ,  h\u2081_G = h\u2081_U
#'
#' 4-column projection matrix (n \u00d7 4):
#'   [ h\u2081_N1 | h\u2081_N2 | h\u2081_G1 | h\u2081_G2 ]
#'
#' Gradient of \u03c8 = \u03c6\u2081 \u2212 \u03c6\u2082 = N\u2081/Gbar\u2081 \u2212 N\u2082/Gbar\u2082:
#'   \u2202\u03c8/\u2202N\u2081 = +1/Gbar\u2081
#'   \u2202\u03c8/\u2202N\u2082 = -1/Gbar\u2082
#'   \u2202\u03c8/\u2202Gbar\u2081 = -\u03c6\u2081/Gbar\u2081
#'   \u2202\u03c8/\u2202Gbar\u2082 = +\u03c6\u2082/Gbar\u2082
#'
#' Note: unlike the 5-component MCC/\u03c4_b Hawkins path, there is no shared
#' truth-marginal term (h\u2081_C) \u2014 each classifier has its own denominator.
#' CI uses Fisher z on the difference (tanh/atanh).
#'
#' Called from corrInfer_compare.R:.paired_hawkins() via a measure dispatch
#' added in session 2.6 (5 lines at the top of that function).
#'
#' @param fit1, fit2  corr_fit objects with measure "somers_d" or "gk_gamma"
#' @param alpha       Significance level
#' @param ha          Alternative hypothesis direction
#' @return Named list compatible with the .compare_two() return format
#' @noRd
.paired_hawkins_2comp <- function(fit1, fit2, alpha, ha) {
    N <- fit1$.n
    if (N != fit2$.n)
        stop("Paired Hawkins (2-comp): fit1$.n != fit2$.n \u2014 not the same subjects.",
             call. = FALSE)

    phi1 <- fit1$.estimate;  phi2 <- fit2$.estimate
    G1   <- fit1$.G;          G2   <- fit2$.G

    # Guard: h\u2081 projections must be present (Hawkins method only)
    if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A) ||
        is.null(fit1$.h1_B) || is.null(fit2$.h1_B))
        stop("Paired Hawkins (2-comp): h\u2081 projections missing.\n",
             "  Refit both classifiers with method = 'Hawkins'.", call. = FALSE)

    eps   <- .Machine$double.eps
    if (is.na(G1) || G1 < eps || is.na(G2) || G2 < eps)
        stop("Paired Hawkins (2-comp): denominator G is zero or NA.", call. = FALSE)

    dePhi  <- phi1 - phi2
    can_fz <- abs(dePhi) < 1 - eps^0.5   # Fisher z valid only when |\u03c8| < 1

    # 4-column projection matrix
    proj4 <- cbind(
        h1_N1 = fit1$.h1_A,    # numerator h\u2081 for classifier 1
        h1_N2 = fit2$.h1_A,    # numerator h\u2081 for classifier 2
        h1_G1 = fit1$.h1_B,    # denominator h\u2081 for classifier 1
        h1_G2 = fit2$.h1_B     # denominator h\u2081 for classifier 2
    )

    # 4-component gradient
    g4 <- c(
         1    / G1,
        -1    / G2,
        -phi1 / G1,
         phi2 / G2
    )
    # Fisher z scale gradient: g_z = g / (1 - \u03c8\u00b2), only when |\u03c8| < 1
    g4_z <- if (can_fz) g4 / (1 - dePhi^2) else rep(NA_real_, 4L)

    S4  <- cov(proj4)
    SE  <- sqrt(pmax(0, 4 / N * as.vector(t(g4)   %*% S4 %*% g4)))
    zSE <- if (can_fz && !any(is.na(g4_z)))
               sqrt(pmax(0, 4 / N * as.vector(t(g4_z) %*% S4 %*% g4_z)))
           else NA_real_

    # p-value: prefer Fisher z scale; fall back to raw SE when |\u03c8| >= 1
    za2 <- qnorm(1 - alpha / 2)
    p   <- if (can_fz && !is.na(zSE) && zSE > 0) {
               switch(ha,
                   "two-sided" = 2 * pnorm(-abs(atanh(dePhi)) / zSE),
                   "greater"   = pnorm(atanh(dePhi) / zSE, lower.tail = FALSE),
                   "less"      = pnorm(atanh(dePhi) / zSE, lower.tail = TRUE))
           } else {
               switch(ha,
                   "two-sided" = 2 * pnorm(-abs(dePhi) / SE),
                   "greater"   = pnorm(dePhi / SE, lower.tail = FALSE),
                   "less"      = pnorm(dePhi / SE, lower.tail = TRUE))
           }

    # CI: Fisher z when |\u03c8| < 1; symmetric on linear scale otherwise
    if (can_fz && !is.na(zSE) && zSE > 0) {
        z_dePhi <- atanh(dePhi)
        lo <- tanh(z_dePhi - za2 * zSE)
        hi <- tanh(z_dePhi + za2 * zSE)
    } else {
        lo <- dePhi - za2 * SE
        hi <- dePhi + za2 * SE
    }

    list(
        estimate = dePhi,
        se       = SE,
        z_se     = zSE,
        p_value  = p,
        ci_lower = lo,
        ci_upper = hi,
        corr12   = NA_real_,
        method   = "Hawkins",
        S4       = S4,
        g4       = g4,
        proj4    = proj4
    )
}


## == #5  Power / size overrides ===============================================

#' Power calculation for Somers' D and GK \u03b3 (Fisher z approximation)
#'
#' Somers' D: uses Noether SE propagation, SE(D) \u2248 SE(\u03c4_b)\u00b7sqrt(H/Gbar).
#' When the denominator ratio is unknown at planning time (no fitted object
#' to extract from), falls back to SE(\u03c4_b) \u2014 slightly conservative since
#' sqrt(H/Gbar) \u2265 1 iff Q_y \u2265 Q_x (more ties on X than Y).
#'
#' GK \u03b3: generic Fisher z approximation (SE \u2248 1/sqrt(n-3)) \u2014 overestimates
#' true SE for most tie patterns; gives conservative power estimates for
#' planning purposes. Use bootstrap or Hawkins SE from a pilot study for
#' more accurate planning.
#'
#' @noRd
power.corr_fit <- function(x, n = NULL, r0 = 0, r1 = NULL, alpha = NULL,
                            scale = c("auto","atanh","none"),
                            ha    = c("two-sided", "greater", "less"),
                            ...) {
    scale     <- match.arg(scale, c("Fisher","simple"))
    ha        <- match.arg(ha)
    alpha_use <- alpha %||% x$.alpha %||% 0.05
    r1_use    <- r1    %||% x$.estimate
    n_use     <- n     %||% x$.n

    if (is.null(r1_use) || is.na(r1_use))
        stop("power(): provide r1 or fit with a valid estimate.", call. = FALSE)
    if (is.null(n_use) || is.na(n_use))
        stop("power(): provide n.", call. = FALSE)

    # -- Somers' D ------------------------------------------------------------
    if (identical(x$.measure, "somers_d")) {
        # SE(D(Y|X)) \u2248 SE(\u03c4_b) \u00b7 sqrt(H / Gbar)
        # At planning time, ratio from fit object (if available) else 1.
        se_n <- sqrt((2 * (2*n_use + 5)) / (9 * n_use * (n_use - 1)))
        ratio <- if (!is.null(x$.H) && !is.null(x$.G) &&
                     !is.na(x$.G)  && x$.G > .Machine$double.eps)
                     sqrt(x$.H / x$.G) else 1
        se_D  <- se_n * ratio
        z_se_D <- if (abs(r1_use) < 1) se_D / (1 - r1_use^2) else NA_real_
        if (is.na(z_se_D) || z_se_D <= 0) z_se_D <- se_D
        za    <- qnorm(1 - alpha_use / if (ha == "two-sided") 2 else 1)
        z_nc  <- abs(atanh(r1_use) - atanh(r0)) / z_se_D
        pwr   <- switch(ha,
            "two-sided" = pnorm(z_nc - za) + pnorm(-z_nc - za),
            pnorm(z_nc - za))
        return(structure(list(
            power = pwr, n = n_use, r0 = r0, r1 = r1_use,
            alpha = alpha_use, scale = scale, ha = ha,
            measure = "somers_d", estimand = x$.estimand %||% NA_character_,
            variance_src = "Noether_propagation"
        ), class = "corr_power"))
    }

    # -- GK \u03b3 -----------------------------------------------------------------
    if (identical(x$.measure, "gk_gamma")) {
        # Generic Fisher z: conservative for most tie patterns
        za2   <- qnorm(1 - alpha_use / if (ha == "two-sided") 2 else 1)
        delta <- abs(atanh(r1_use) - atanh(r0)) * sqrt(pmax(n_use - 3, 1))
        pwr   <- switch(ha,
            "two-sided" = pnorm(delta - za2) + pnorm(-delta - za2),
            pnorm(delta - za2))
        return(structure(list(
            power = pwr, n = n_use, r0 = r0, r1 = r1_use,
            alpha = alpha_use, scale = scale, ha = ha,
            measure = "gk_gamma", estimand = "gamma",
            variance_src = "Fisher_z_approx_conservative"
        ), class = "corr_power"))
    }

    # -- \u03c4_b (from corrInfer_tau.R, preserved) --------------------------------
    if (identical(x$.measure, "tau_b")) {
        se_n <- sqrt((2 * (2*n_use + 5)) / (9 * n_use * (n_use - 1)))
        z_se_n <- se_n / (1 - r1_use^2)
        za <- qnorm(1 - alpha_use / if (ha == "two-sided") 2 else 1)
        z_nc <- abs(atanh(r1_use) - atanh(r0)) / z_se_n
        pwr <- switch(ha,
            "two-sided" = pnorm(z_nc - za) + pnorm(-z_nc - za),
            pnorm(z_nc - za))
        return(structure(list(
            power = pwr, n = n_use, r0 = r0, r1 = r1_use,
            alpha = alpha_use, scale = scale, ha = ha,
            measure = "tau_b", estimand = "tau_b",
            variance_src = "Fisher_z_tau_b"
        ), class = "corr_power"))
    }

    # -- Cram\u00e9r's V: chi\u00b2 path ------------------------------------------------
    if (identical(x$.measure, "cramers_v")) {
        df  <- x$.df_chi  %||% 1L
        md  <- x$.min_dim %||% 1L
        ncp <- n_use * r1_use^2 * md
        crit <- qchisq(1 - alpha_use, df)
        pwr  <- pchisq(crit, df, ncp = ncp, lower.tail = FALSE)
        return(structure(list(
            power = pwr, n = n_use, r0 = 0, r1 = r1_use,
            alpha = alpha_use, scale = "chi2_ncp", ha = ha,
            measure = "cramers_v", estimand = x$.estimand,
            variance_src = "chi2_ncp", df = df
        ), class = "corr_power"))
    }

    # -- MCC: exact path ------------------------------------------------------
    if (identical(x$.measure, "mcc") && !is.null(x$.dphi)) {
        vv  <- .mcc_var_from_fit(x)
        pwr <- .compute_power_exact(r1_use, r0, n_use,
                                    vv$V_simple, vv$V_Fisher, alpha_use, scale, ha)
        if (is.na(pwr)) {
            za2   <- qnorm(1 - alpha_use / if (ha == "two-sided") 2 else 1)
            delta <- abs(atanh(r1_use) - atanh(r0)) * sqrt(pmax(n_use - 3, 1))
            pwr   <- switch(ha,
                "two-sided" = pnorm(delta - za2) + pnorm(-delta - za2),
                pnorm(delta - za2))
        }
        return(structure(list(
            power = pwr, n = n_use, r0 = r0, r1 = r1_use,
            alpha = alpha_use, scale = scale, ha = ha,
            measure = x$.measure, estimand = x$.estimand,
            variance_src = if (!is.null(x$.dphi)) "exact" else "Fisher_z_approx"
        ), class = "corr_power"))
    }

    # -- Generic Fisher z -----------------------------------------------------
    za2   <- qnorm(1 - alpha_use / if (ha == "two-sided") 2 else 1)
    delta <- abs(atanh(r1_use) - atanh(r0)) * sqrt(pmax(n_use - 3, 1))
    pwr   <- switch(ha,
        "two-sided" = pnorm(delta - za2) + pnorm(-delta - za2),
        pnorm(delta - za2))
    structure(list(
        power = pwr, n = n_use, r0 = r0, r1 = r1_use,
        alpha = alpha_use, scale = scale, ha = ha,
        measure = x$.measure, estimand = x$.estimand,
        variance_src = "Fisher_z_approx"
    ), class = "corr_power")
}

#' Required sample size for Somers' D and GK \u03b3 tests
#'
#' @noRd
size.corr_fit <- function(x, power = 0.80, r0 = 0, r1 = NULL, alpha = NULL,
                           scale = c("auto","atanh","none"),
                           ha    = c("two-sided", "greater", "less"), ...) {
    scale     <- match.arg(scale, c("Fisher","simple"))
    ha        <- match.arg(ha)
    alpha_use <- alpha %||% x$.alpha %||% 0.05
    r1_use    <- r1    %||% x$.estimate
    if (is.null(r1_use) || is.na(r1_use))
        stop("size(): provide r1 or fit with a valid estimate.", call. = FALSE)

    # Power function for binary search
    pf_generic <- function(m) {
        tryCatch({
            fit_tmp <- structure(
                list(.measure = x$.measure, .estimand = x$.estimand,
                     .n = m, .alpha = alpha_use, .G = x$.G, .H = x$.H,
                     .dphi = x$.dphi, .df_chi = x$.df_chi,
                     .min_dim = x$.min_dim),
                class = "corr_fit")
            pobj <- power.corr_fit(fit_tmp, n = m, r0 = r0, r1 = r1_use,
                                   alpha = alpha_use, scale = scale, ha = ha)
            pobj$power
        }, error = function(e) NA_real_)
    }

    n_lo <- 3L;  n_hi <- 10L
    for (i in seq_len(30)) { if (!is.na(pf_generic(n_hi)) && pf_generic(n_hi) >= power) break;  n_hi <- n_hi * 2L }
    for (i in seq_len(60)) {
        n_mid <- as.integer((n_lo + n_hi) / 2)
        pval  <- pf_generic(n_mid)
        if (is.na(pval) || pval < power) n_lo <- n_mid else n_hi <- n_mid
        if (n_hi - n_lo <= 1L) break
    }
    n_req <- n_hi

    structure(list(
        n              = n_req,
        power          = power,
        power_achieved = pf_generic(n_req),
        r0             = r0,
        r1             = r1_use,
        alpha          = alpha_use,
        scale          = scale,
        ha             = ha,
        measure        = x$.measure,
        estimand       = x$.estimand,
        variance_src   = if (x$.measure == "somers_d") "Noether_propagation"
                         else "Fisher_z_approx"
    ), class = "corr_size")
}


## == End of corrInfer_somers.R (=======================================)
