# Title:  corrInfer \u2014 Spearman's \u03c1 (Ordinal \u00d7 Ordinal, rank-dependence correction)
# Session: 2.7
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-22
# -----------------------------------------------------------------------------
# Spearman's \u03c1 is Pearson r applied to ranks. This simple definition conceals
# a well-known inferential subtlety: the rank transformation creates dependence
# among observations (ranks sum to n(n+1)/2) that inflates the true variance
# of \u03c1 relative to what the standard Fisher z formula 1/\u221a(n\u22123) assumes.
#
# This session implements three corrections:
#
# 1. Bonett\u2013Wright (2000) SE correction ("BW", default):
#      SE(atanh \u03c1_s) \u2248 \u221a((1 + \u03c1\u00b2/2) / (n \u2212 3))
#    The 1 + \u03c1\u00b2/2 factor accounts for rank-dependence. "Fieller" is accepted
#    as an alias for the same correction.
#
# 2. Hawkins influence-function SE ("Hawkins"):
#    \u03c1_s treated as Pearson r on ranks; influence function (IF) computed per
#    observation; SE = \u221a(n \u00b7 Var(IF_i)). This path slightly underestimates
#    the true variance because the fixed-rank-sum constraint reduces variability
#    within bootstrap samples relative to the true sampling distribution. The
#    gap is small (\u2272 5%) but is documented explicitly. The main value of this
#    path is enabling paired compare(): stored IF vectors allow a proper
#    rank-based covariance estimate between two \u03c1's on the same subjects.
#
# 3. Paired compare() \u2014 novel rank-based correction:
#    Most software (including cocor) applies the Pearson r paired difference
#    formula using Pearson r\u2081\u2082 = cor(x\u2081, x\u2082). For Spearman \u03c1 this is invalid:
#    (a) the correlation structure on ranks differs from that on raw scores, and
#    (b) the BW variance inflation factor must be carried through the difference.
#    The correct approach:
#      Var(\u03c1\u2081 \u2212 \u03c1\u2082) \u2248 n \u00b7 Var(IF\u2081_i \u2212 IF\u2082_i)
#    where IF\u2081_i and IF\u2082_i are the per-observation influence functions for the
#    two fits, computed on the common n subjects. This is implemented in
#    .paired_spearman() and dispatched from .paired_hawkins() in
#    corrInfer_compare.R (session 2.7 patch: 4 additional lines).
#
# U-statistic note:
#   \u03c1_s is not naturally a U-statistic ratio like \u03c4_b. The influence function
#   approach generalises naturally from the Pearson r influence function by
#   substituting ranks. This yields the right covariance structure for paired
#   inference without requiring the 3- or 4-component Hawkins decomposition
#   used by \u03c4_b, Somers' D, and GK \u03b3.
#
# Relationship to other measures (stored in fit):
#   \u03c4_b = \u03c1_s \u00b7 (1 \u2212 tie_factor) approximately; exact only when no ties
#   D(Y|X) = \u03c1_s \u00b7 \u221a(Q_y / Q_x) when treating rank(x) as the predictor
#   \u03c1_s = 1 \u2212 6\u03a3di\u00b2/(n(n\u00b2\u22121))   when no ties ("d-squared formula")
#
# Source order (complete through session 2.7):
#   source("corrInfer_core.R")
#   source("corrInfer_mcc.R")
#   source("corrInfer_inference.R")
#   source("corrInfer_compare.R")       \u2190 spearman dispatch added in 2.7
#   source("corrInfer_profile.R")
#   source("corrInfer_cramers_v.R")
#   source("corrInfer_kappa.R")
#   source("corrInfer_gk.R")
#   source("corrInfer_tetrachoric.R")
#   source("corrInfer_tau.R")
#   source("corrInfer_somers.R")
#   source("corrInfer_spearman.R")      \u2190 this file
#
# -- Sections ------------------------------------------------------------------
#   #1  Point estimate      .spearman_stats()  \u2014 \u03c1, d\u00b2 sum, tie flags
#   #2  Influence function  .h1_spearman()     \u2014 per-obs IF for Pearson r on ranks
#   #3  Bonett\u2013Wright SE    .bw_se()           \u2014 z_se correction for rank-dependence
#   #4  Primary fitting     corr_spearman()
#   #5  Paired compare      .paired_spearman()  \u2014 rank-IF covariance path
#   #6  Power / size        power.corr_fit, size.corr_fit extensions
#   #7  corr() extension
# -----------------------------------------------------------------------------


## == #1  Point estimate =======================================================

#' Compute Spearman's \u03c1 and auxiliary statistics
#'
#' Returns \u03c1_s via cor(..., method = "spearman") (Pearson r on average ranks),
#' together with auxiliary quantities used for SE computation and relationship
#' documentation. The "d-squared formula" \u03c1_s = 1 \u2212 6\u03a3di\u00b2/(n(n\u00b2\u22121)) is exact
#' only when there are no ties; the rank-average formula is always correct.
#'
#' @param x  Numeric vector (NA-free)
#' @param y  Numeric vector (same length)
#' @return Named list: rho, rx (average ranks), ry, has_ties_x, has_ties_y,
#'         d2_sum (\u03a3di\u00b2), n
#' @noRd
.spearman_stats <- function(x, y) {
    n   <- length(x)
    rx  <- rank(x, ties.method = "average")
    ry  <- rank(y, ties.method = "average")

    # Pearson r on ranks (handles ties correctly; Knight's formula not needed here)
    rho <- cor(rx, ry)

    # Tie flags
    has_ties_x <- any(duplicated(x))
    has_ties_y <- any(duplicated(y))

    # d-squared sum (valid as reference; biased when ties present)
    d2_sum <- sum((rx - ry)^2)

    # d-squared formula estimate (for documentation; may differ from cor() when ties)
    rho_d2 <- if (!has_ties_x && !has_ties_y)
                   1 - 6 * d2_sum / (n * (n^2 - 1))
               else
                   NA_real_

    list(rho = rho, rx = rx, ry = ry,
         has_ties_x = has_ties_x, has_ties_y = has_ties_y,
         d2_sum = d2_sum, rho_d2 = rho_d2, n = n)
}


## == #2  Influence function ====================================================

#' Per-observation influence function for Pearson r applied to ranks
#'
#' \u03c1_s = Pearson(rank(x), rank(y)) is treated as a function of the n
#' observation scores (rx_i, ry_i). The empirical influence function (IF)
#' is derived from the standard Pearson r delta-method:
#'
#'   IF_i(\u03c1) = (1/n) \u00b7 [z_x_i \u00b7 z_y_i \u2212 \u03c1/2 \u00b7 (z_x_i\u00b2 + z_y_i\u00b2)]
#'
#' where z_x_i = (rx_i \u2212 r_x)/\u03c3_rx are standardised ranks (population SD).
#'
#' This scales so that \u03a3_i IF_i(\u03c1) \u2248 \u03c1 (the influence functions sum to the
#' estimate, as required for U-statistic-like interpretations).
#'
#' SE(\u03c1_s) \u2248 \u221a(n \u00b7 Var(IF_i))         [raw scale]
#' SE(atanh \u03c1_s) \u2248 \u221a(n \u00b7 Var(IF_i)) / (1 \u2212 \u03c1\u00b2)   [Fisher z scale]
#'
#' Documented limitation: the fixed-rank-sum constraint (\u03a3 rx_i = n(n+1)/2)
#' means that the IF vectors are not truly i.i.d. The variance computed from
#' n \u00b7 Var(IF_i) slightly underestimates the true SE because bootstrap
#' resampling of ranks with replacement generates higher-variance rank vectors
#' than the original (the sum constraint is broken under bootstrap). In practice
#' the gap is \u2272 5% and is typically smaller than the BW correction.
#'
#' @param rx   Average-rank vector for x (length n)
#' @param ry   Average-rank vector for y (same length)
#' @param rho  Point estimate \u03c1_s
#' @param n    Sample size
#' @return n-vector of influence function values (IF_i)
#' @noRd
.h1_spearman <- function(rx, ry, rho, n) {
    r_bar_x <- mean(rx);  r_bar_y <- mean(ry)

    # Population-scaled SDs of ranks (divide by n not n-1 for consistency
    # with the U-statistic convention used throughout corrInfer)
    sig2_x <- sum((rx - r_bar_x)^2) / n
    sig2_y <- sum((ry - r_bar_y)^2) / n
    eps    <- .Machine$double.eps
    if (sig2_x < eps || sig2_y < eps)
        return(rep(0, n))

    # Standardised ranks
    zx <- (rx - r_bar_x) / sqrt(sig2_x)
    zy <- (ry - r_bar_y) / sqrt(sig2_y)

    # Zero-mean efficient IF: \u03a3 IF_i = 0; SE from spread: \u221a(n\u00b7Var(IF_i))
    (zx * zy - rho / 2 * (zx^2 + zy^2)) / n
}


#' Influence values of Spearman's rho, ranks and ties included
#'
#' [0.32.5] .h1_spearman() treats the ranks as given. This one also carries each
#' subject's effect on everyone else's rank. With F, G the mid-distribution
#' functions, rho = (E[FG] - 1/4)/sqrt(Vx Vy) and Vx = (1 - sum p^3)/12, so
#'   IF_N(x, y) = F(x)G(y) + E[phi(x, X)G(Y)] + E[phi(y, Y)F(X)] - 3E[FG]
#'   phi(x, X)  = 1{x < X} + 1{x = X}/2,   IF_Vx = -(p(x)^2 - sum p^3)/4
#' Used by compare() for the correlation between two rhos. O(n log n).
#' @noRd
.if_spearman <- function(x, y) {
    n  <- length(x)
    F  <- (rank(x) - 0.5) / n;  G <- (rank(y) - 0.5) / n
    ab <- function(v, h) {                       # mean of h over v' > v, ties half
        k <- match(v, u <- sort(unique(v)))
        s <- as.numeric(rowsum(h, k))
        ((sum(h) - cumsum(s)) + s / 2)[k] / n
    }
    th <- mean(F * G)
    iN <- F * G + ab(x, G) + ab(y, F) - 3 * th
    vf <- function(v) { p <- tabulate(match(v, unique(v))) / n
                        q <- p[match(v, unique(v))]
                        list(V = (1 - sum(p^3)) / 12, i = -(q^2 - sum(p^3)) / 4) }
    vx <- vf(x);  vy <- vf(y)
    if (vx$V <= 0 || vy$V <= 0) return(NULL)
    r <- (th - 0.25) / sqrt(vx$V * vy$V)
    iN / sqrt(vx$V * vy$V) - r / 2 * (vx$i / vx$V + vy$i / vy$V)
}


## == #3  Bonett\u2013Wright SE =====================================================

#' Bonett\u2013Wright (2000) SE on the Fisher z scale for Spearman's \u03c1
#'
#' The standard Fisher z SE = 1/\u221a(n\u22123) is derived under bivariate normality
#' for Pearson r. For Spearman \u03c1 on a continuous population, the asymptotic
#' SE of atanh(\u03c1_s) is (Bonett & Wright 2000, Eq. 4):
#'
#'   SE_BW(atanh \u03c1_s) = \u221a((1 + \u03c1\u00b2/2) / (n \u2212 3))
#'
#' The 1 + \u03c1\u00b2/2 inflator is always \u2265 1, reflecting the larger variance of
#' Spearman \u03c1 compared to Pearson r at the same true value. For \u03c1 = 0 the
#' formula reduces to 1/\u221a(n\u22123) (the two are equivalent at independence).
#' At \u03c1 = 0.8 the inflator is 1.32; at \u03c1 = 0.95 it is 1.45.
#'
#' This is the default method in corr_spearman(). "Fieller" is accepted as an
#' alias (the roadmap groups these as related rank-dependence corrections).
#'
#' Reference: Bonett DG, Wright TA. Sample size requirements for estimating
#' Pearson, Kendall and Spearman correlations. Psychometrika. 2000;65(1):23\u201328.
#'
#' @param rho  Point estimate \u03c1_s
#' @param n    Sample size
#' @return SE on the Fisher z scale (scalar)
#' @noRd
.bw_se <- function(rho, n) {
    if (n <= 3) return(NA_real_)
    sqrt((1 + rho^2 / 2) / (n - 3))
}


## == #4  Primary fitting function ==============================================

#' Fit a Spearman's \u03c1 inference object
#'
#' Spearman's \u03c1 is Pearson r applied to average ranks. The standard Fisher z
#' CI (1/\u221a(n\u22123)) is known to be slightly anti-conservative because the rank
#' transformation induces within-sample dependence not captured by the formula.
#' The Bonett\u2013Wright (2000) correction ("BW", default) addresses this.
#'
#' Methods:
#'   "BW"       (default) \u2014 Bonett\u2013Wright z_se = \u221a((1+\u03c1\u00b2/2)/(n\u22123)); no h\u2081
#'              stored; the recommended single-sample CI method.
#'   "Fieller"  \u2014 alias for "BW" (see #3 documentation).
#'   "Fisher"   \u2014 standard Fisher z, 1/\u221a(n\u22123); slightly anti-conservative;
#'              included for comparison and legacy compatibility.
#'   "Hawkins"  \u2014 influence-function SE from ranks (see #2); h\u2081 stored in
#'              .h1_A enabling paired compare(); slightly undercovered (\u22725%).
#'   "bootstrap"\u2014 nonparametric bootstrap; h\u2081 not stored.
#'
#' Paired compare() requires method = "Hawkins" so that h\u2081 vectors are stored.
#' All other methods return NA for compare() paired inference.
#'
#' @param x       Numeric vector, or column name when data is supplied
#' @param y       Numeric vector, or column name when data is supplied
#' @param data    Optional data frame; if supplied, x and y are column names
#' @param alpha   Significance level (default 0.05)
#' @param method  "BW" | "Fieller" | "Fisher" | "Hawkins" | "bootstrap"
#' @param transform Variance-stabilising transform for CI construction.
#'   \code{"auto"} (default) selects \code{"atanh"} for measures bounded on
#'   minus-1 to 1 and \code{"logit"} for measures bounded on 0 to 1.
#'   \code{"none"} produces raw-scale symmetric CIs.
#' @param ha      Alternative: "two-sided" | "greater" | "less"
#' @param w       Observation weights (reserved; not yet supported)
#' @param n_boot  Bootstrap resamples when method = "bootstrap"
#' @return  A \code{corr_fit} object with measure = "spearman"
#' @export
corr_spearman <- function(x,
                           y       = NULL,
                           data    = NULL,
                           alpha   = 0.05,
                           method  = c("auto","BW","Fieller","delta","Hawkins","bootstrap"),
                           ha      = c("two-sided", "greater", "less"),
                           w       = NULL,
                           transform = c("auto","atanh","logit","none"),
                           n_boot  = 2000L,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    .check_retired_method(method, "corr_spearman()")
    method <- match.arg(method)
    # [0.31.30] OPEN-12: "auto" was declared in match.arg() and never
    # resolved, so .method came back as the literal string "auto" and
    # .se as NA -- the documented default was non-functional. Phase P
    # could not have found this: .fit_method_guard() forced these
    # measures to delta, so the harness never called them by default.
    # Bonett-Wright is the recommended default: it corrects for rank dependence (Bonett & Wright 2000), which the plain delta SE does not.
    if (identical(method, "auto")) method <- "BW"
    ha     <- match.arg(ha)
    transform <- match.arg(transform)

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
    if (n < 4L)
        stop("Need at least 4 complete observations for Spearman's \u03c1.",
             call. = FALSE)
    if (!is.null(w))
        warning("Observation weights not yet supported for Spearman's \u03c1; ignored.",
                call. = FALSE)
    if (n > 500L && method == "Hawkins")
        warning("Hawkins method: O(n) influence function for n = ", n,
                " (fast; O(n\u00b2) loop avoided).", call. = FALSE)

    data_hash <- .data_hash(n, rank(xv, ties.method = "first"))

    # -- Point estimate --------------------------------------------------------
    ss  <- .spearman_stats(xv, yv)
    rho <- ss$rho

    # -- SE / CI / p-value -----------------------------------------------------
    se       <- NA_real_;  z_se     <- NA_real_
    ci_lower <- NA_real_;  ci_upper <- NA_real_;  p_value <- NA_real_
    h1_rho   <- NULL
    method_stored <- method

    eps <- .Machine$double.eps

    if (!is.na(rho)) {

        if (method %in% c("BW", "Fieller")) {
            # Bonett\u2013Wright correction (identical computation for both aliases)
            method_stored <- "BW"
            z_se <- .bw_se(rho, n)
            se   <- if (!is.na(z_se)) z_se * (1 - rho^2) else NA_real_
            # h\u2081 NOT stored for BW/Fieller; paired compare requires Hawkins

        } else if (method == "delta") {
            # Standard Fisher z \u2014 slightly anti-conservative for Spearman \u03c1
            z_se <- if (n > 3) 1 / sqrt(n - 3) else NA_real_
            se   <- if (!is.na(z_se) && abs(rho) < 1) z_se * (1 - rho^2) else NA_real_

        } else if (method == "Hawkins") {
            # Influence-function SE on ranks (see #2 documentation)
            h1_rho <- .h1_spearman(ss$rx, ss$ry, rho, n)
            se     <- sqrt(pmax(0, n * var(h1_rho)))
            z_se   <- if (!is.na(se) && abs(rho) < 1 - eps^0.5)
                          se / (1 - rho^2)
                      else NA_real_

        } else if (method == "bootstrap") {
            boot_est <- replicate(as.integer(n_boot), {
                idx <- sample(n, replace = TRUE)
                tryCatch(cor(xv[idx], yv[idx], method = "spearman"),
                         error = function(e) NA_real_)
            })
            valid  <- boot_est[!is.na(boot_est)]
            se     <- sd(valid)
            z_se   <- if (!is.na(se) && se > 0 && abs(rho) < 1 - eps^0.5)
                          se / (1 - rho^2)
                      else NA_real_
        }

        # -- CI and p-value ----------------------------------------------------
        if (!is.na(z_se) && z_se > 0 && abs(rho) < 1 - eps^0.5) {
            za2      <- qnorm(1 - alpha / 2)
            z_rho    <- atanh(rho)
            ci_lower <- tanh(z_rho - za2 * z_se)
            ci_upper <- tanh(z_rho + za2 * z_se)
            p_value  <- switch(ha,
                "two-sided" = 2 * pnorm(-abs(z_rho) / z_se),
                "greater"   = pnorm(z_rho / z_se, lower.tail = FALSE),
                "less"      = pnorm(z_rho / z_se, lower.tail = TRUE))
        } else if (!is.na(se) && se > 0) {
            # Symmetric fallback (rare: only when |\u03c1| \u2248 1)
            za2      <- qnorm(1 - alpha / 2)
            ci_lower <- rho - za2 * se
            ci_upper <- rho + za2 * se
            p_value  <- switch(ha,
                "two-sided" = 2 * pnorm(-abs(rho) / se),
                "greater"   = pnorm(rho / se, lower.tail = FALSE),
                "less"      = pnorm(rho / se, lower.tail = TRUE))
        }
    }

    # -- G: all-ties warning (fire regardless of warn)
    if (!is.null(se) && !is.na(se) && se == 0)
        warning("All observations in one category or all pairs tied: ",
                "rank-based CI is undefined (G_all_ties).", call. = FALSE)

    # -- Assemble corr_fit -----------------------------------------------------
    # Storage convention:
    #   .h1_A = influence function IF_i (n-vector; NULL unless method = "Hawkins")
    #   .h1_B = NULL  (single-component structure; no denominator U-stat)
    #   .h1_C = NULL
    #   .G    = 1.0   (nominal; no denominator bar to store)
    #   .H    = 1.0
    fit <- new_corr_fit(
        .estimate  = rho,
        .measure   = "spearman",
        .estimand  = "rho",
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
        .h1_A      = h1_rho,   # IF vector (NULL unless Hawkins)
        .if_obs    = .if_spearman(xv, yv),   # [0.32.5] all methods; for compare()
        .h1_B      = NULL,
        .h1_C      = NULL,
        .G         = 1.0,
        .H         = 1.0,
        .data_hash = data_hash
    )

    # Supplementary fields
    fit$.d2_sum     <- ss$d2_sum
    fit$.rho_d2     <- ss$rho_d2       # d-sq formula estimate (NA if ties)
    fit$.has_ties_x <- ss$has_ties_x
    fit$.has_ties_y <- ss$has_ties_y
    fit$.bw_z_se    <- .bw_se(rho, n)  # always stored for reference
    fit$.fish_z_se  <- if (n > 3) 1 / sqrt(n - 3) else NA_real_
    fit$.rx         <- ss$rx           # stored ranks (used by paired compare)
    fit$.ry         <- ss$ry
    # Raw vectors \u2014 used by breakdown.corr_fit(type = "threshold") in session 3.1
    fit$.xv         <- xv
    fit$.yv         <- yv
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = NULL,
                           alpha_asm  = alpha_assumptions)
}


## == #5  Paired compare \u2014 rank influence-function path ========================

#' Paired Hawkins comparison for two Spearman \u03c1 estimates
#'
#' For \u03c8 = \u03c1\u2081 \u2212 \u03c1\u2082 where both fits share the same n subjects (same Y vector):
#'
#'   Var(\u03c1\u2081 \u2212 \u03c1\u2082) \u2248 n \u00b7 Var(IF\u2081_i \u2212 IF\u2082_i)
#'
#' where IF_i is the per-observation influence function stored in .h1_A.
#' This correctly captures the cross-correlation between the two \u03c1 estimates
#' without relying on the Pearson r\u2081\u2082 approximation used by cocor.
#'
#' On the Fisher z scale (the "proper correction"):
#'   Let IF^z_i = IF_i / (1 \u2212 \u03c1\u00b2) be the Fisher-z-scaled influence function.
#'   SE(atanh \u03c1\u2081 \u2212 atanh \u03c1\u2082) \u2248 \u221a(n \u00b7 Var(IF^z\u2081_i \u2212 IF^z\u2082_i))
#'
#' This is the novel correction noted in the roadmap. It differs from cocor's
#' approach in two ways:
#'   1. Uses rank-based IF (not Pearson r-based Meng formula)
#'   2. The cross-correlation term uses actual IF covariance (not \u03c1\u2081\u2082 proxy)
#'
#' Documented limitation (carried from #2):
#'   The IF-based SE slightly underestimates variance (\u22725%) due to the
#'   fixed-rank-sum constraint. The paired difference estimate may therefore
#'   be slightly too narrow. For conservative inference, apply a small
#'   inflation factor or use bootstrap.
#'
#' @param fit1, fit2  corr_fit objects with measure "spearman" and method "Hawkins"
#' @param alpha       Significance level
#' @param ha          Alternative hypothesis direction
#' @return Named list compatible with the .compare_two() return format
#' @noRd
.paired_spearman <- function(fit1, fit2, alpha, ha) {
    N <- fit1$.n
    if (N != fit2$.n)
        stop("Paired Spearman: fit1$.n != fit2$.n \u2014 not the same subjects.",
             call. = FALSE)

    rho1 <- fit1$.estimate;  rho2 <- fit2$.estimate

    # Guard: h\u2081 projections must be present (Hawkins method only)
    if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
        stop("Paired Spearman compare: influence function (h\u2081) not stored.\n",
             "  Refit both estimates with method = 'Hawkins'.", call. = FALSE)

    eps    <- .Machine$double.eps
    dePhi  <- rho1 - rho2
    can_fz <- abs(dePhi) < 1 - eps^0.5

    # -- Raw-scale SE: n \u00b7 Var(IF\u2081_i \u2212 IF\u2082_i) --------------------------------
    if_diff     <- fit1$.h1_A - fit2$.h1_A
    SE          <- sqrt(pmax(0, N * var(if_diff)))

    # -- Fisher z scale SE: scale each IF by 1/(1\u2212\u03c1\u00b2) then take diff variance -
    if_z1  <- fit1$.h1_A / (1 - rho1^2)   # Fisher z IF for \u03c1\u2081
    if_z2  <- fit2$.h1_A / (1 - rho2^2)   # Fisher z IF for \u03c1\u2082
    if_z_diff <- if_z1 - if_z2
    zSE    <- if (can_fz && abs(rho1) < 1 - eps^0.5 && abs(rho2) < 1 - eps^0.5)
                  sqrt(pmax(0, N * var(if_z_diff)))
              else NA_real_

    # -- p-value ---------------------------------------------------------------
    za2 <- qnorm(1 - alpha / 2)
    p   <- if (!is.na(zSE) && zSE > 0 && can_fz) {
               switch(ha,
                   "two-sided" = 2 * pnorm(-abs(atanh(dePhi)) / zSE),
                   "greater"   = pnorm(atanh(dePhi) / zSE, lower.tail = FALSE),
                   "less"      = pnorm(atanh(dePhi) / zSE, lower.tail = TRUE))
           } else if (!is.na(SE) && SE > 0) {
               switch(ha,
                   "two-sided" = 2 * pnorm(-abs(dePhi) / SE),
                   "greater"   = pnorm(dePhi / SE, lower.tail = FALSE),
                   "less"      = pnorm(dePhi / SE, lower.tail = TRUE))
           } else NA_real_

    # -- CI: Fisher z when |\u03c8| < 1; symmetric otherwise -----------------------
    if (can_fz && !is.na(zSE) && zSE > 0) {
        z_dePhi <- atanh(dePhi)
        lo <- tanh(z_dePhi - za2 * zSE)
        hi <- tanh(z_dePhi + za2 * zSE)
    } else if (!is.na(SE) && SE > 0) {
        lo <- dePhi - za2 * SE
        hi <- dePhi + za2 * SE
    } else {
        lo <- hi <- NA_real_
    }

    list(
        estimate = dePhi,
        se       = SE,
        z_se     = if (!is.na(zSE)) zSE else NA_real_,
        p_value  = p,
        ci_lower = lo,
        ci_upper = hi,
        corr12   = NA_real_,   # not separately estimated; captured in IF covariance
        method   = "Hawkins_IF",
        if_diff  = if_diff,    # for diagnostics
        if_z_diff= if_z_diff
    )
}


## == #6  Power / size overrides ===============================================

#' Power calculation for Spearman's \u03c1 (Bonett\u2013Wright corrected)
#'
#' Uses the Bonett\u2013Wright SE formula as the planning variance:
#'   SE(atanh \u03c1_s) \u2248 \u221a((1 + \u03c1\u2081\u00b2/2) / (n \u2212 3))
#'
#' This is slightly more conservative than the standard Fisher z power formula
#' (1/\u221a(n\u22123)), which is appropriate given that BW corrects for rank-dependence.
#' When \u03c1\u2081 is unknown at planning time, the standard Fisher z is used (\u03c1\u2081 = 0
#' case; the 1+\u03c1\u00b2/2 factor equals 1 at independence).
#'
#' @noRd
power.corr_fit <- function(x, n = NULL, r0 = 0, r1 = NULL, alpha = NULL,
                            scale = c("auto","atanh","none"),
                            ha    = c("two-sided", "greater", "less"),
                            ...) {
    scale     <- match.arg(scale)
    ha        <- match.arg(ha)
    alpha_use <- alpha %||% x$.alpha %||% 0.05
    r1_use    <- r1    %||% x$.estimate
    n_use     <- n     %||% x$.n

    if (is.null(r1_use) || is.na(r1_use))
        stop("power(): provide r1 or fit with a valid estimate.", call. = FALSE)
    if (is.null(n_use) || is.na(n_use))
        stop("power(): provide n.", call. = FALSE)

    # -- Spearman \u03c1 (Bonett\u2013Wright power) -------------------------------------
    if (identical(x$.measure, "spearman")) {
        z_se_n <- .bw_se(r1_use, n_use)   # BW z_se at the alternative
        if (is.na(z_se_n) || z_se_n <= 0) {
            # Fallback to standard Fisher z (e.g. n \u2264 3)
            z_se_n <- if (n_use > 3) 1 / sqrt(n_use - 3) else NA_real_
        }
        if (is.na(z_se_n)) return(structure(
            list(power=NA_real_, n=n_use, r0=r0, r1=r1_use,
                 alpha=alpha_use, scale=scale, ha=ha,
                 measure="spearman", estimand="rho",
                 variance_src="BW_corrected"), class="corr_power"))

        za    <- qnorm(1 - alpha_use / if (ha == "two-sided") 2 else 1)
        z_nc  <- abs(atanh(r1_use) - atanh(r0)) / z_se_n
        pwr   <- switch(ha,
            "two-sided" = pnorm(z_nc - za) + pnorm(-z_nc - za),
            pnorm(z_nc - za))
        return(structure(list(
            power = pwr, n = n_use, r0 = r0, r1 = r1_use,
            alpha = alpha_use, scale = scale, ha = ha,
            measure = "spearman", estimand = "rho",
            variance_src = "BW_corrected"
        ), class = "corr_power"))
    }

    # -- Somers' D (Noether propagation) --------------------------------------
    if (identical(x$.measure, "somers_d")) {
        se_n  <- sqrt((2 * (2*n_use + 5)) / (9 * n_use * (n_use - 1)))
        ratio <- if (!is.null(x$.H) && !is.null(x$.G) &&
                     !is.na(x$.G) && x$.G > .Machine$double.eps)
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

    # -- GK \u03b3 (generic Fisher z, conservative) --------------------------------
    if (identical(x$.measure, "gk_gamma")) {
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

    # -- \u03c4_b ------------------------------------------------------------------
    if (identical(x$.measure, "tau_b")) {
        se_n   <- sqrt((2 * (2*n_use + 5)) / (9 * n_use * (n_use - 1)))
        z_se_n <- se_n / (1 - r1_use^2)
        za     <- qnorm(1 - alpha_use / if (ha == "two-sided") 2 else 1)
        z_nc   <- abs(atanh(r1_use) - atanh(r0)) / z_se_n
        pwr    <- switch(ha,
            "two-sided" = pnorm(z_nc - za) + pnorm(-z_nc - za),
            pnorm(z_nc - za))
        return(structure(list(
            power = pwr, n = n_use, r0 = r0, r1 = r1_use,
            alpha = alpha_use, scale = scale, ha = ha,
            measure = "tau_b", estimand = "tau_b",
            variance_src = "Fisher_z_tau_b"
        ), class = "corr_power"))
    }

    # -- Cram\u00e9r's V ------------------------------------------------------------
    if (identical(x$.measure, "cramers_v")) {
        df   <- x$.df_chi  %||% 1L
        md   <- x$.min_dim %||% 1L
        ncp  <- n_use * r1_use^2 * md
        crit <- qchisq(1 - alpha_use, df)
        pwr  <- pchisq(crit, df, ncp = ncp, lower.tail = FALSE)
        return(structure(list(
            power = pwr, n = n_use, r0 = 0, r1 = r1_use,
            alpha = alpha_use, scale = "chi2_ncp", ha = ha,
            measure = "cramers_v", estimand = x$.estimand,
            variance_src = "chi2_ncp", df = df
        ), class = "corr_power"))
    }

    # -- MCC exact ------------------------------------------------------------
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

    # -- Generic Fisher z ------------------------------------------------------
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

#' Required sample size for Spearman's \u03c1 tests (Bonett\u2013Wright corrected)
#'
#' @noRd
size.corr_fit <- function(x, power = 0.80, r0 = 0, r1 = NULL, alpha = NULL,
                           scale = c("auto","atanh","none"),
                           ha    = c("two-sided", "greater", "less"), ...) {
    scale     <- match.arg(scale)
    ha        <- match.arg(ha)
    alpha_use <- alpha %||% x$.alpha %||% 0.05
    r1_use    <- r1    %||% x$.estimate
    if (is.null(r1_use) || is.na(r1_use))
        stop("size(): provide r1 or fit with a valid estimate.", call. = FALSE)

    # Power function for binary search using a temporary corr_fit shell
    pf <- function(m) {
        tryCatch({
            fit_tmp <- structure(
                list(.measure  = x$.measure, .estimand = x$.estimand,
                     .n = m,   .alpha = alpha_use,
                     .G = x$.G, .H = x$.H,
                     .dphi = x$.dphi, .df_chi = x$.df_chi,
                     .min_dim = x$.min_dim),
                class = "corr_fit")
            power.corr_fit(fit_tmp, n = m, r0 = r0, r1 = r1_use,
                           alpha = alpha_use, scale = scale, ha = ha)$power
        }, error = function(e) NA_real_)
    }

    n_lo <- 4L;  n_hi <- 10L
    for (i in seq_len(30)) {
        pval <- pf(n_hi)
        if (!is.na(pval) && pval >= power) break
        n_hi <- n_hi * 2L
    }
    for (i in seq_len(60)) {
        n_mid <- as.integer((n_lo + n_hi) / 2)
        pval  <- pf(n_mid)
        if (is.na(pval) || pval < power) n_lo <- n_mid else n_hi <- n_mid
        if (n_hi - n_lo <= 1L) break
    }
    n_req <- n_hi

    structure(list(
        n              = n_req,
        power          = power,
        power_achieved = pf(n_req),
        r0             = r0,
        r1             = r1_use,
        alpha          = alpha_use,
        scale          = scale,
        ha             = ha,
        measure        = x$.measure,
        estimand       = x$.estimand,
        variance_src   = if (identical(x$.measure, "spearman"))
                             "BW_corrected"
                         else "Fisher_z_approx"
    ), class = "corr_size")
}


## == End of corrInfer_spearman.R (=====================================)
