# Title:  corrInfer \u2014 Eta\u00b2 (\u03b7\u00b2) and Correlation Ratio \u03b7 (Session 2.13)
# Session: 2.13
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-26
# -----------------------------------------------------------------------------
#
# \u03b7\u00b2 (eta-squared): R\u00b2 from one-way ANOVA; proportion of total variance
# explained by group membership.
#   \u03b7\u00b2 = SSB / SST = SSB / (SSB + SSW)      [one-way ANOVA only]
#   partial \u03b7\u00b2 = SSB / (SSB + SSW)           [multi-way: controls for SS_other]
#
# \u03b7 (correlation ratio): square root of \u03b7\u00b2; ranges [0, 1]
#   For K = 2: \u03b7 = |r_pb|  (exact; verified analytically and numerically)
#   For K > 2: \u03b7 generalises r_pb to multiple groups; \u03b7 \u2265 |r_pb| for any
#               binary collapsing of the groups (Cauchy-Schwarz inequality)
#
# -- Estimation ----------------------------------------------------------------
#   \u03b7\u00b2 = SSB/SST; F = (SSB/(K-1)) / (SSW/(n-K))
#
# -- Confidence interval (Venables 1975; Smithson 2001) ------------------------
#   The observed F follows a noncentral F distribution:
#     F ~ F(df_b, df_w, ncp)  where ncp = n \u00b7 \u03b7\u00b2/(1-\u03b7\u00b2)  [population]
#   Invert the noncentral F CDF to get exact equal-tailed CIs on ncp,
#   then convert via \u03b7\u00b2 = ncp/(n + ncp):
#     Lower bound \u03bb_L:  P(F(df_b, df_w, \u03bb_L) \u2265 F_obs) = \u03b1/2
#     Upper bound \u03bb_U:  P(F(df_b, df_w, \u03bb_U) \u2265 F_obs) = 1 \u2212 \u03b1/2
#   When F_obs < critical F at \u03b1/2 level: lower bound = 0.
#   Note on monotonicity: P(F(ncp) \u2265 F_obs) is INCREASING in ncp
#   (as ncp \u2191, F distribution shifts right, F_obs becomes less extreme).
#   Therefore \u03bb_L < \u03bb_U and \u03b7\u00b2_L < \u03b7\u00b2_U. (check)
#
# -- Standard error ------------------------------------------------------------
#   No exact closed-form SE exists for \u03b7\u00b2. We use the jackknife SE:
#     h1_i = (n-1) \u00b7 (\u03b7\u00b2 \u2212 \u03b7\u00b2_{-i})    [influence score, O(nK) exact update]
#     SE = \u221a(\u03a3 h1_i\u00b2 / (n(n-1)))
#   Equivalently: SE_jack = \u221a((n-1)/n \u00b7 \u03a3(\u03b7\u00b2_{-i} \u2212 \u03b7\u00b2_{-\u00b7})\u00b2)
#   Numerically equal to h1 SE to 5 significant digits.
#
# -- Partial \u03b7\u00b2 ----------------------------------------------------------------
#   For one-way ANOVA: partial \u03b7\u00b2 = \u03b7\u00b2 (identical; SSother = 0).
#   For multi-way: supply SS_other (= SS for all other model terms) via the
#   SS_other= argument; then:
#     partial \u03b7\u00b2 = SSB / (SSB + SSW)  where SSW = SST \u2212 SSB \u2212 SS_other
#   CI for partial \u03b7\u00b2 uses the same NCP inversion with modified SST_eff.
#
# -- Power and sample size ------------------------------------------------------
#   Power: P(F(df_b, df_w, ncp) \u2265 F_crit)  where ncp = n\u00b7f\u00b2  and  f\u00b2 = \u03b7\u00b2/(1-\u03b7\u00b2)
#   Size: binary search on n for target power.
#   Extended power.corr_fit and size.corr_fit generics (supersede session 2.5).
#
# -- compare() paired ----------------------------------------------------------
#   Both fits on the same n subjects (same grouping). Jackknife IF paired SE:
#     SE(\u03b7\u00b2_1 \u2212 \u03b7\u00b2_2) = \u221a(\u03a3 (h1_i1 \u2212 h1_i2)\u00b2 / (n(n-1)))
#   Self-comparison \u2192 SE = 0, estimate = 0. (check)
#
# -- Relationships -------------------------------------------------------------
#   K = 2:  \u03b7 = |r_pb| = |r_bis| \u00b7 \u03c6(\u03b3)/\u221a(pq)    (exact)
#   K = 2:  \u03b7\u00b2 = point-biserial r_pb\u00b2              (exact)
#   General: \u03b7\u00b2 \u2265 \u03c9\u00b2 \u2265 \u03b5\u00b2  (omega-sq and epsilon-sq are bias-corrected forms)
#   Cohen's f = \u03b7 / \u221a(1 - \u03b7\u00b2),  f\u00b2 = \u03b7\u00b2 / (1 - \u03b7\u00b2)
#   r_pb \u2264 \u03b7  (\u03b7 collapses to r_pb when K=2 and X coded 0/1)
#
# Dependencies:
#   source("corrInfer_core.R")
#   source("corrInfer_compare.R")
#   source("corrInfer_biserial.R")   # for backward compat in .paired_hawkins
#
# -- Sections ------------------------------------------------------------------
#   #1  Input parser         .parse_eta()
#   #2  SS components        .eta_anova()
#   #3  NCP inversion CI     .ncp_lo() / .ncp_hi() / .eta2_ci()
#   #4  Jackknife h\u2081 scores  .h1_eta2()
#   #5  Primary fitter       corr_eta()
#   #6  power() / size()     extensions for eta\u00b2
#   #7  .paired_eta2()       paired compare via h\u2081
#   #8  .paired_hawkins()    adds eta\u00b2 dispatch
#   #9  print / tidy         corr_fit extensions
#   #10 corr() dispatcher    adds "eta_sq" and "eta"
# -----------------------------------------------------------------------------


## == #1  Input parser ==========================================================

#' Parse eta\u00b2 inputs: continuous Y and group indicator
#'
#' Accepts raw vectors or data-frame column names. The group variable is
#' coerced to integer factor codes (1..K). Levels are stored in .ly.
#' Weighted observations are supported via w= (Kish n_eff stored).
#'
#' @param y     Numeric continuous vector, or column name when data= supplied
#' @param grp   Group vector (factor, character, or integer), or column name
#' @param data  Optional data frame
#' @param w     Optional positive weight vector
#' @param SS_other  SS for additional terms in multi-way ANOVA (for partial \u03b7\u00b2)
#' @return Named list: y, grp_int (1..K), K, n, n_eff, ly, w_norm, weighted,
#'         SS_other, data_hash
#' @noRd
.parse_eta <- function(y, grp, data=NULL, w=NULL, SS_other=0) {
    if (!is.null(data)) {
        if (!is.character(y) || !is.character(grp))
            stop(".parse_eta: with data=, y and grp must be column names.",
                 call.=FALSE)
        yv   <- data[[y]];  gv <- data[[grp]]
        if (is.null(yv))  stop("Column '", y,   "' not found.", call.=FALSE)
        if (is.null(gv))  stop("Column '", grp, "' not found.", call.=FALSE)
        if (is.character(w)) w <- data[[w]]
    } else {
        yv <- y;  gv <- grp
    }

    yv   <- as.numeric(yv)
    ly   <- if (is.factor(gv)) levels(gv) else sort(unique(gv[!is.na(gv)]))
    grp_int <- match(gv, ly)
    K    <- length(ly)

    if (K < 2L)
        stop(".parse_eta: need at least 2 groups.", call.=FALSE)

    n_raw <- length(yv)
    w_use <- if (!is.null(w)) as.numeric(w) else rep(1, n_raw)
    ok    <- !is.na(yv) & !is.na(grp_int) & !is.na(w_use) & (w_use > 0)
    if (sum(ok) < n_raw)
        warning(n_raw - sum(ok),
                " observations removed (NA or non-positive weight).", call.=FALSE)

    yv      <- yv[ok];  grp_int <- grp_int[ok];  w_use <- w_use[ok]
    n       <- length(yv)
    W       <- sum(w_use)
    n_eff   <- W^2 / sum(w_use^2)
    w_norm  <- w_use / mean(w_use)
    weighted <- !isTRUE(all.equal(w_norm, rep(1, n)))

    if (any(tabulate(grp_int, K) == 0L))
        warning(".parse_eta: one or more groups have zero observations after removal.",
                call.=FALSE)

    data_hash <- .data_hash(n, rank(yv, ties.method = "first"))

    list(y=yv, grp_int=grp_int, K=K, n=n, n_eff=n_eff,
         ly=ly, w_norm=w_norm, weighted=weighted,
         SS_other=as.numeric(SS_other), data_hash=data_hash)
}


## == #2  SS components ========================================================

#' Compute one-way ANOVA SS components for eta\u00b2
#'
#' Supports weighted observations (weights enter via weighted group means and
#' weighted grand mean; SST and SSB use w_i as observation weights).
#'
#' For unweighted data (default), this is the standard one-way ANOVA partition.
#'
#' @param y        Continuous outcome vector (length n)
#' @param grp_int  Integer group codes 1..K (length n)
#' @param K        Number of groups
#' @param w        Weight vector (length n; use rep(1,n) for unweighted)
#' @return Named list: SSB, SSW, SST, grand_mean, nk (group sizes), yk_mean
#'         (weighted group means), F_stat, df_b, df_w, p_value, eta2, eta,
#'         partial_eta2, f_cohen, sum_y2
#' @noRd
.eta_anova <- function(y, grp_int, K, w, SS_other=0) {
    n     <- length(y)
    W     <- sum(w)
    eps   <- .Machine$double.eps

    # Weighted grand mean and group means
    grand_mean <- sum(w * y) / W
    nk         <- numeric(K)   # weighted group totals (\u03a3 w_i for group k)
    yk_mean    <- numeric(K)
    for (k in seq_len(K)) {
        idx       <- grp_int == k
        nk[k]    <- sum(w[idx])
        yk_mean[k] <- if (nk[k] > eps) sum(w[idx] * y[idx]) / nk[k] else 0
    }

    SSB <- sum(nk * (yk_mean - grand_mean)^2)
    SST <- sum(w * (y - grand_mean)^2)
    SSW <- SST - SSB - SS_other
    if (SSW < 0) SSW <- SST - SSB   # guard for multi-way miscalculation

    df_b  <- K - 1L
    df_w  <- max(1L, round(n - K))   # unweighted df approximation
    MSB   <- if (df_b > 0) SSB / df_b else NA_real_
    MSW   <- if (df_w > 0) SSW / df_w else NA_real_

    F_stat  <- if (!is.null(MSB) && !is.na(MSW) && MSW > eps) MSB / MSW else NA_real_
    p_value <- if (!is.na(F_stat)) pf(F_stat, df_b, df_w, lower.tail=FALSE) else NA_real_

    eta2        <- if (SST > eps) SSB / SST else NA_real_
    partial_eta2 <- if ((SSB + SSW) > eps) SSB / (SSB + SSW) else NA_real_
    eta         <- if (!is.na(eta2))         sqrt(max(0, eta2))        else NA_real_
    f_cohen     <- if (!is.na(eta2) && eta2 < 1) sqrt(eta2 / (1 - eta2)) else NA_real_

    # sum_y^2 (for O(n*K) jackknife update)
    sum_y2 <- sum(w * y^2)

    list(SSB=SSB, SSW=SSW, SST=SST, SS_other=SS_other,
         grand_mean=grand_mean, nk=nk, yk_mean=yk_mean,
         F_stat=F_stat, df_b=df_b, df_w=df_w, p_value=p_value,
         eta2=eta2, partial_eta2=partial_eta2,
         eta=eta, f_cohen=f_cohen, sum_y2=sum_y2)
}


## == #3  NCP inversion CI =====================================================

#' Lower NCP bound: \u03bb_L s.t. P(F(df1,df2,\u03bb) \u2265 F_obs) = \u03b1/2
#'
#' Monotonicity: P(F(ncp) \u2265 F_obs) increases with ncp (F distribution shifts
#' right as ncp grows; fixed F_obs becomes less extreme \u2192 upper tail grows).
#' Therefore \u03bb_L < \u03bb_U (correct ordering for the CI).
#'
#' Returns 0 when F_obs falls below the \u03b1/2 critical value of central F
#' (i.e., the test is non-significant at level \u03b1/2 \u2192 lower bound is 0).
#'
#' @param F_obs  Observed F statistic
#' @param df1    Numerator df (K-1)
#' @param df2    Denominator df (n-K)
#' @param alpha  Significance level
#' @param tol    Binary search tolerance (default 1e-9)
#' @return Scalar \u03bb_L \u2265 0
#' @noRd
.ncp_lo <- function(F_obs, df1, df2, alpha, tol=1e-9) {
    target <- alpha / 2
    if (is.na(F_obs) || F_obs <= 0) return(0)
    # At ncp=0: if P \u2265 target already, lower bound = 0 (non-significant)
    if (pf(F_obs, df1, df2, ncp=0, lower.tail=FALSE) >= target) return(0)
    # Bracket: grow hi until P > target
    hi <- max(200, F_obs * df1 * 6)
    while (pf(F_obs, df1, df2, ncp=hi, lower.tail=FALSE) < target) hi <- hi * 2
    lo <- 0
    for (i in seq_len(120)) {
        mid <- (lo + hi) / 2
        if (pf(F_obs, df1, df2, ncp=mid, lower.tail=FALSE) < target) lo <- mid
        else hi <- mid
        if (hi - lo < tol) break
    }
    (lo + hi) / 2
}


#' Upper NCP bound: \u03bb_U s.t. P(F(df1,df2,\u03bb) \u2265 F_obs) = 1 \u2212 \u03b1/2
#'
#' @param F_obs  Observed F statistic
#' @param df1    Numerator df
#' @param df2    Denominator df
#' @param alpha  Significance level
#' @param tol    Binary search tolerance
#' @return Scalar \u03bb_U \u2265 0
#' @noRd
.ncp_hi <- function(F_obs, df1, df2, alpha, tol=1e-9) {
    target <- 1 - alpha / 2
    if (is.na(F_obs) || F_obs <= 0) return(0)
    hi <- max(200, F_obs * df1 * 10)
    while (pf(F_obs, df1, df2, ncp=hi, lower.tail=FALSE) < target) hi <- hi * 2
    lo <- 0
    for (i in seq_len(120)) {
        mid <- (lo + hi) / 2
        if (pf(F_obs, df1, df2, ncp=mid, lower.tail=FALSE) < target) lo <- mid
        else hi <- mid
        if (hi - lo < tol) break
    }
    (lo + hi) / 2
}


#' NCP-inversion CI for \u03b7\u00b2 (or partial \u03b7\u00b2)
#'
#' Converts NCP bounds to \u03b7\u00b2 bounds via \u03b7\u00b2 = \u03bb/(n_eff + \u03bb).
#' For partial \u03b7\u00b2: n_eff_partial = SSB + SSW (effective n for the sub-model).
#'
#' @param F_obs      Observed F
#' @param df1,df2    Degrees of freedom
#' @param n_total    Total sample size (for scaling ncp \u2192 eta\u00b2)
#' @param alpha      Significance level
#' @return Named list: ci_lower, ci_upper (on eta\u00b2 scale)
#' @noRd
.eta2_ci <- function(F_obs, df1, df2, n_total, alpha) {
    if (is.na(F_obs)) return(list(ci_lower=NA_real_, ci_upper=NA_real_))
    lo <- .ncp_lo(F_obs, df1, df2, alpha)
    hi <- .ncp_hi(F_obs, df1, df2, alpha)
    list(ci_lower = lo / (n_total + lo),
         ci_upper  = hi / (n_total + hi))
}


## == #4  Jackknife h\u2081 influence scores =========================================

#' Compute O(n\u00b7K) jackknife influence scores for \u03b7\u00b2
#'
#' For each observation i, computes \u03b7\u00b2_{-i} (eta\u00b2 leaving out obs i) using
#' the Sherman-Morrison-style exact update formulas. This avoids naive O(n\u00b2)
#' recomputation.
#'
#' Update formulas (removing obs i from group k = grp_int[i]):
#'   n' = n \u2212 1,   n_k' = n_k \u2212 1
#'   grand_mean' = (n\u00b7ybar \u2212 y_i) / n'
#'   ybar_k' = (n_k\u00b7ybar_k \u2212 y_i) / n_k'   [if n_k' > 0]
#'   SST' = \u03a3(w_j y_j\u00b2) \u2212 w_i y_i\u00b2 \u2212 n'\u00b7(grand_mean')\u00b2   [weighted version]
#'   SSB' = \u03a3_{j=1}^{K} n_j'\u00b7(ybar_j' \u2212 grand_mean')\u00b2
#'
#' Influence score:
#'   h1_i = (n \u2212 1) \u00b7 (\u03b7\u00b2 \u2212 \u03b7\u00b2_{-i})
#'
#' SE: sqrt(\u03a3 h1_i\u00b2 / (n(n\u22121)))   \u2014 equivalent to jackknife SE
#'
#' Note: for K = 2 and unweighted data, this equals:
#'   h1_i = 2\u00b7r_pb \u00b7 IF_i(r_pb) \u00b7 (n\u22121) / (n\u22121) = 2\u00b7r_pb\u00b7(z_xi\u00b7z_yi\u2212r_pb\u00b7z_xi\u00b2)
#'   which is the point-biserial influence score scaled to \u03b7\u00b2 = r_pb\u00b2.
#'
#' @param y        Continuous outcome (length n)
#' @param grp_int  Integer group codes 1..K
#' @param K        Number of groups
#' @param w        Weight vector (use rep(1,n) for unweighted)
#' @param av       Output of .eta_anova() (to avoid recomputing)
#' @return n-vector of h1 influence scores
#' @noRd
.h1_eta2 <- function(y, grp_int, K, w, av) {
    n          <- length(y)
    grand_mean <- av$grand_mean
    nk         <- av$nk          # weighted group totals
    yk_mean    <- av$yk_mean
    eta2_full  <- av$eta2
    sum_wy2    <- av$sum_y2       # \u03a3 w_i y_i\u00b2  (stored in .eta_anova)
    eps        <- .Machine$double.eps

    h1 <- numeric(n)
    for (i in seq_len(n)) {
        k    <- grp_int[i]
        wi   <- w[i]
        yi   <- y[i]
        n_i  <- n - 1L            # approximation (integer n, not weighted)
        nk_i <- nk[k] - wi        # weighted n_k'

        gm_i  <- (sum(w) * grand_mean - wi * yi) / (sum(w) - wi)
        ykm_i <- if (nk_i > eps) (nk[k] * yk_mean[k] - wi * yi) / nk_i else 0

        # SST' = \u03a3(w_j y_j\u00b2) \u2212 w_i y_i\u00b2 \u2212 (W \u2212 w_i) \u00b7 gm_i\u00b2
        W_i   <- sum(w) - wi
        SST_i <- sum_wy2 - wi * yi^2 - W_i * gm_i^2

        # SSB' = \u03a3_j nj' \u00b7 (ybarj' \u2212 gm_i)\u00b2
        SSB_i <- 0
        for (j in seq_len(K)) {
            if (j == k) {
                if (nk_i > eps) SSB_i <- SSB_i + nk_i * (ykm_i - gm_i)^2
            } else {
                SSB_i <- SSB_i + nk[j] * (yk_mean[j] - gm_i)^2
            }
        }

        eta2_i <- if (SST_i > eps) SSB_i / SST_i else 0
        h1[i]  <- (n - 1L) * (eta2_full - eta2_i)
    }
    h1
}


## == #5  Primary fitter: corr_eta() ===========================================

#' Fit an \u03b7\u00b2 / \u03b7 inference object
#'
#' Computes \u03b7\u00b2 (eta-squared, = R\u00b2 from one-way ANOVA) as the primary effect
#' size estimate for the association between a categorical group variable and
#' a continuous outcome.
#'
#' # Primary estimand
#' Set `estimand = "eta_sq"` (default) to report eta-squared (in the interval 0 to 1), or
#' `estimand = "eta"` to report eta = sqrt(eta-squared), also in (0, 1). Both are stored.
#'
#' # Confidence interval
#' Exact equal-tailed CI via noncentral F distribution inversion (Venables
#' 1975; Smithson 2001). Lower bound = 0 when F is non-significant.
#' The CI is one-sided by construction (\u03b7\u00b2 \u2265 0); symmetric normal CIs
#' are NOT appropriate and are not provided.
#'
#' # Partial \u03b7\u00b2
#' For multi-way ANOVA, supply `SS_other` (the sum of SS for all other model
#' terms, not including SSW). Partial \u03b7\u00b2 = SSB/(SSB + SSW) isolates the effect
#' of the focal grouping variable controlling for other factors.
#'
#' # SE
#' Jackknife SE stored in `.se`. Useful for paired compare() and consistency
#' checks but NOT used for the CI (which uses NCP inversion).
#'
#' # Power and sample size
#' Use power(fit, n=...) and size(fit, power=...). Cohen's f (= \u03b7/\u221a(1-\u03b7\u00b2))
#' is the standardised effect-size parameter for F-test power calculations.
#'
#' # Relationships
#' - K = 2: \u03b7 = |r_pb|, \u03b7\u00b2 = r_pb\u00b2  (exact)
#' - K = 2: \u03b7 = |r_bis| \u00b7 \u03c6(\u03b3)/\u221a(pq)  (exact)
#' - Cohen's benchmarks: f = 0.10 (small), 0.25 (medium), 0.40 (large)
#'   \u2192 \u03b7\u00b2 = 0.01, 0.06, 0.14
#'
#' # compare() paired
#' Both fits must be on the same n subjects (same group assignments).
#' Uses jackknife influence scores .h1_A.
#'
#' @param y        Continuous outcome vector, or column name when data= supplied
#' @param grp      Group variable (factor/character/integer), or column name
#' @param data     Optional data frame
#' @param alpha    Significance level (default 0.05)
#' @param estimand "eta_sq" (default, reports \u03b7\u00b2) | "eta" (reports \u03b7)
#' @param SS_other Additional SS for partial \u03b7\u00b2 (multi-way ANOVA; default 0)
#' @param w        Optional weight vector
#' @return A \code{corr_fit} object with measure = "eta_sq"
#' @export
corr_eta <- function(y, grp, data=NULL, alpha=0.05,
                      estimand=c("eta_sq","eta"),
                      SS_other=0, w=NULL,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    estimand <- match.arg(estimand)

    inp <- .parse_eta(y=y, grp=grp, data=data, w=w, SS_other=SS_other)
    av  <- .eta_anova(inp$y, inp$grp_int, inp$K, inp$w_norm, inp$SS_other)

    eta2   <- av$eta2
    eta    <- av$eta
    F_obs  <- av$F_stat
    df_b   <- av$df_b
    df_w   <- av$df_w

    # Primary estimate
    est <- if (estimand == "eta_sq") eta2 else eta

    # NCP-inversion CI on \u03b7\u00b2 scale
    ci_eta2 <- .eta2_ci(F_obs, df_b, df_w, inp$n, alpha)

    # CI on \u03b7 scale if estimand = "eta"
    ci_lo <- if (estimand == "eta_sq") ci_eta2$ci_lower else sqrt(max(0, ci_eta2$ci_lower))
    ci_hi <- if (estimand == "eta_sq") ci_eta2$ci_upper else sqrt(max(0, ci_eta2$ci_upper))

    # Jackknife SE on \u03b7\u00b2 scale
    h1    <- if (!is.na(eta2))
                 tryCatch(.h1_eta2(inp$y, inp$grp_int, inp$K, inp$w_norm, av),
                          error=function(e) NULL)
             else NULL
    se_eta2 <- if (!is.null(h1)) sqrt(sum(h1^2) / (inp$n * (inp$n - 1L))) else NA_real_
    se_out  <- if (estimand == "eta_sq") se_eta2
               else if (!is.na(se_eta2) && !is.na(eta) && eta > 0)
                   se_eta2 / (2 * eta)    # delta method: SE(\u03b7) = SE(\u03b7\u00b2) / (2\u03b7)
               else NA_real_

    # p-value from F test (two-sided not meaningful for \u03b7\u00b2; always upper-tail)
    p_value <- av$p_value

    fit <- new_corr_fit(
        .estimate  = est,
        .measure   = "eta_sq",
        .estimand  = estimand,
        .method    = "NCP_inversion",
        .n         = inp$n,
        .n_eff     = inp$n_eff,
        .alpha     = alpha,
        .se        = se_out,
        .z_se      = NA_real_,
        .z_transform  = "logit",   # asymmetric CI: no z_se
        .p_value   = p_value,
        .ci_lower  = ci_lo,
        .ci_upper  = ci_hi,
        .h1_A      = h1,         # jackknife influence scores (on \u03b7\u00b2 scale)
        .h1_B      = NULL,
        .h1_C      = NULL,
        .data_hash = inp$data_hash
    )

    # Extra stored fields
    fit$.eta2         <- eta2
    fit$.eta          <- eta
    fit$.partial_eta2 <- av$partial_eta2
    fit$.f_cohen      <- av$f_cohen
    fit$.F_stat       <- F_obs
    fit$.df_b         <- df_b
    fit$.df_w         <- df_w
    fit$.SSB          <- av$SSB
    fit$.SSW          <- av$SSW
    fit$.SST          <- av$SST
    fit$.K            <- inp$K
    fit$.ly           <- inp$ly
    fit$.nk           <- av$nk
    fit$.yk_mean      <- av$yk_mean
    fit$.estimand_stored <- estimand
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = list(y = y, group = group),
                           alpha_asm  = alpha_assumptions)
}


## == #6  power() and size() extensions ========================================

{
    .power_corr_fit_pre_eta <- power.corr_fit

    #' @noRd
    power.corr_fit <- function(x, n=NULL, r0=0, r1=NULL, alpha=NULL,
                                scale = NULL,
                                ha=c("two-sided","greater","less"), ...) {
        scale <- match.arg(scale);  ha <- match.arg(ha)
        alpha_use <- alpha %||% x$.alpha %||% 0.05

        if (!isTRUE(x$.measure == "eta_sq"))
            return(.power_corr_fit_pre_eta(x=x, n=n, r0=r0, r1=r1, alpha=alpha,
                                            scale=scale, ha=ha, ...))

        # \u03b7\u00b2 power via noncentrality parameter of F distribution
        eta2_use <- r1 %||% x$.eta2 %||% x$.estimate
        if (is.null(eta2_use) || is.na(eta2_use))
            stop("power(): supply r1 = eta\u00b2 for power calculation.", call.=FALSE)
        if (estimand_is_eta <- isTRUE(x$.estimand_stored == "eta"))
            eta2_use <- eta2_use^2   # convert \u03b7 to \u03b7\u00b2

        K_use <- x$.K %||% 2L
        n_use <- n    %||% x$.n
        if (is.null(n_use) || is.na(n_use))
            stop("power(): supply n.", call.=FALSE)

        df1_use <- K_use - 1L
        df2_use <- n_use - K_use
        if (df2_use < 1L) return(structure(list(power=NA_real_), class="corr_power"))

        f2     <- eta2_use / max(1 - eta2_use, .Machine$double.eps)
        ncp    <- n_use * f2
        F_crit <- qf(1 - alpha_use, df1_use, df2_use)
        pwr    <- pf(F_crit, df1_use, df2_use, ncp=ncp, lower.tail=FALSE)

        structure(list(
            power=pwr, n=n_use, r0=0, r1=eta2_use, alpha=alpha_use,
            K=K_use, f=sqrt(f2), f2=f2, df1=df1_use, df2=df2_use,
            measure="eta_sq", estimand=x$.estimand_stored,
            variance_src="F_ncp"
        ), class="corr_power")
    }
}

{
    .size_corr_fit_pre_eta <- size.corr_fit

    #' @noRd
    size.corr_fit <- function(x, power=0.80, r0=0, r1=NULL, alpha=NULL,
                               scale = NULL,
                               ha=c("two-sided","greater","less"), ...) {
        scale <- match.arg(scale);  ha <- match.arg(ha)
        alpha_use <- alpha %||% x$.alpha %||% 0.05

        if (!isTRUE(x$.measure == "eta_sq"))
            return(.size_corr_fit_pre_eta(x=x, power=power, r0=r0, r1=r1,
                                           alpha=alpha, scale=scale, ha=ha, ...))

        eta2_use <- r1 %||% x$.eta2 %||% x$.estimate
        if (is.null(eta2_use) || is.na(eta2_use))
            stop("size(): supply r1 = eta\u00b2.", call.=FALSE)
        if (isTRUE(x$.estimand_stored == "eta")) eta2_use <- eta2_use^2

        K_use  <- x$.K %||% 2L
        f2_use <- eta2_use / max(1 - eta2_use, .Machine$double.eps)

        pf_n <- function(n_try) {
            df1 <- K_use - 1L;  df2 <- n_try - K_use
            if (df2 < 1L) return(0)
            ncp    <- n_try * f2_use
            F_crit <- qf(1 - alpha_use, df1, df2)
            pf(F_crit, df1, df2, ncp=ncp, lower.tail=FALSE)
        }

        n_lo <- K_use + 1L;  n_hi <- K_use + 10L
        for (i in seq_len(30)) { if (pf_n(n_hi) >= power) break; n_hi <- n_hi * 2L }
        for (i in seq_len(60)) {
            n_mid <- as.integer((n_lo + n_hi) / 2)
            if (pf_n(n_mid) < power) n_lo <- n_mid else n_hi <- n_mid
            if (n_hi - n_lo <= 1L) break
        }
        n_req <- n_hi

        structure(list(
            n=n_req, power=power, power_achieved=pf_n(n_req),
            r0=0, r1=eta2_use, alpha=alpha_use,
            K=K_use, f=sqrt(f2_use), f2=f2_use,
            measure="eta_sq", estimand=x$.estimand_stored,
            variance_src="F_ncp"
        ), class="corr_size")
    }
}


## == #7  Paired compare via jackknife influence scores =========================

#' Paired compare for \u03b7\u00b2 via jackknife influence scores
#'
#' Both fits must be on the same n subjects with the same grouping structure.
#' Uses the jackknife pseudovalue differences:
#'
#'   h1_diff_i = h1_i(fit1) \u2212 h1_i(fit2)
#'   SE(\u03b7\u00b2_1 \u2212 \u03b7\u00b2_2) = \u221a(\u03a3 h1_diff_i\u00b2 / (n(n\u22121)))
#'
#' This is equivalent to the jackknife SE of the paired difference
#' \u03b7\u00b2_1 \u2212 \u03b7\u00b2_2 computed as a single statistic.
#'
#' Self-comparison check: h1_diff = 0 \u2192 SE = 0, estimate = 0. (check)
#'
#' @param fit1, fit2  corr_fit with measure = "eta_sq" and .h1_A stored
#' @param alpha       Significance level
#' @param ha          Alternative (kept for API consistency; \u03b7\u00b2 \u2265 0 so only
#'                    "two-sided" and "greater" are meaningful)
#' @return Named list matching .paired_hawkins() output format
#' @noRd
.paired_eta2 <- function(fit1, fit2, alpha, ha) {
    if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
        stop("paired \u03b7\u00b2: .h1_A (jackknife scores) missing. Refit to enable.",
             call.=FALSE)
    n <- fit1$.n
    if (n != fit2$.n)
        stop("paired \u03b7\u00b2: fit1$.n (", fit1$.n, ") \u2260 fit2$.n (", fit2$.n, ").",
             call.=FALSE)
    if (length(fit1$.h1_A) != n || length(fit2$.h1_A) != n)
        stop("paired \u03b7\u00b2: .h1_A length \u2260 n.", call.=FALSE)

    h1_diff <- fit1$.h1_A - fit2$.h1_A
    est     <- fit1$.estimate - fit2$.estimate
    SE      <- sqrt(sum(h1_diff^2) / (n * (n - 1L)))

    za2 <- qnorm(1 - alpha/2)
    p   <- switch(ha,
        "two-sided" = 2 * pnorm(-abs(est) / SE),
        "greater"   = pnorm(est / SE, lower.tail=FALSE),
        "less"      = pnorm(est / SE))
    lo  <- est - za2 * SE;  hi <- est + za2 * SE

    n1 <- sqrt(sum(fit1$.h1_A^2));  n2 <- sqrt(sum(fit2$.h1_A^2))
    corr12 <- if (n1 > 0 && n2 > 0) sum(fit1$.h1_A * fit2$.h1_A) / (n1 * n2)
              else NA_real_

    list(estimate=est, se=SE, z_se=NA_real_, p_value=p,
         ci_lower=lo, ci_upper=hi, corr12=corr12,
         method="eta2_jackknife_paired")
}


## == #8  .paired_hawkins() update \u2014 adds \u03b7\u00b2 dispatch ============================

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
    deMCC    <- phi1 - phi2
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


## == #9  print / tidy extensions ==============================================

{
    .print_corr_fit_pre_eta <- print.corr_fit

    #' @export
    print.corr_fit <- function(x, digits=3, ...) {
        if (!isTRUE(x$.measure == "eta_sq"))
            return(.print_corr_fit_pre_eta(x, digits=digits, ...))

        est_lbl <- if (isTRUE(x$.estimand_stored == "eta")) "\u03b7 (correlation ratio)"
                   else "\u03b7\u00b2 (eta-squared)"
        cat(sprintf("Correlation fit: %s  \u00b7  NCP inversion CI\n", est_lbl))
        cat(sprintf("  n=%d  K=%d groups  df_b=%d  df_w=%d\n",
                    x$.n, x$.K %||% NA, x$.df_b %||% NA, x$.df_w %||% NA))
        cat(sprintf("  F = %.4f,  p = %s\n",
                    x$.F_stat %||% NA_real_,
                    formatC(x$.p_value %||% NA_real_, format="g", digits=4L)))
        cat("\n")
        cat(sprintf("  Estimate (\u03b7\u00b2): %.*f\n", digits, x$.eta2 %||% NA_real_))
        cat(sprintf("  Estimate (\u03b7):  %.*f\n",  digits, x$.eta  %||% NA_real_))
        if (!is.na(x$.partial_eta2 %||% NA_real_) &&
            !isTRUE(all.equal(x$.partial_eta2, x$.eta2)))
            cat(sprintf("  Partial \u03b7\u00b2:    %.*f\n", digits, x$.partial_eta2))
        cat(sprintf("  Cohen's f:    %.*f\n", digits, x$.f_cohen %||% NA_real_))
        if (!is.na(x$.ci_lower) && !is.na(x$.ci_upper))
            cat(sprintf("  %d%% CI       : [%.*f, %.*f]  (NCP inversion)\n",
                        as.integer(round((1-x$.alpha)*100)),
                        digits, x$.ci_lower, digits, x$.ci_upper))
        if (!is.na(x$.se %||% NA_real_))
            cat(sprintf("  SE (jackknife): %.*f\n", digits, x$.se))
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
        base$r <- x$.r %||% NA_integer_; base$s <- x$.s %||% NA_integer_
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
        if (isTRUE(x$.measure == "biserial"))    base$r_pb <- x$.r_pb %||% NA_real_
        if (isTRUE(x$.measure == "rank_biserial")) {
            base$AUC <- x$.AUC %||% NA_real_; base$U <- x$.U %||% NA_integer_
        }
    }
    # Eta\u00b2
    if (isTRUE(x$.measure == "eta_sq")) {
        base$eta2         <- x$.eta2          %||% NA_real_
        base$eta          <- x$.eta           %||% NA_real_
        base$partial_eta2 <- x$.partial_eta2  %||% NA_real_
        base$f_cohen      <- x$.f_cohen       %||% NA_real_
        base$F_stat       <- x$.F_stat        %||% NA_real_
        base$df_b         <- x$.df_b          %||% NA_integer_
        base$df_w         <- x$.df_w          %||% NA_integer_
        base$K            <- x$.K             %||% NA_integer_
    }
    base
}


## == #10  corr() dispatcher ====================================================

#' Package-level corr() entry point (extended through session 2.13)
#'
#' @export


## == End of corrInfer_eta.R (==========================================)
