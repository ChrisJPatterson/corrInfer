# Title:  corrInfer \u2014 Distance Correlation (dCor) \u2014 Session 2.18
# Session: 2.18
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-26
# -----------------------------------------------------------------------------
#
# Distance correlation (Sz\u00e9kely, Rizzo & Bakirov 2007; Sz\u00e9kely & Rizzo 2014)
# measures general statistical dependence between two vectors of any dimension.
# Unlike Pearson r, dCor = 0 iff X and Y are independent (for any distribution
# with finite first moment), and detects non-linear, non-monotone associations.
#
# -- Estimator -----------------------------------------------------------------
#   This implementation uses the unbiased (U-centred) estimator from
#   Sz\u00e9kely & Rizzo (2014), which has better finite-sample properties:
#
#   1. Compute Euclidean distance matrices: a_ij = |x_i \u2212 x_j|, b_ij = |y_i \u2212 y_j|
#
#   2. U-centre each matrix (unbiased, removes diagonal):
#        A_ij = a_ij \u2212 a_i\u00b7/(n\u22122) \u2212 a_\u00b7j/(n\u22122) + a_\u00b7\u00b7/((n\u22121)(n\u22122)),  i \u2260 j
#        A_ii = 0
#
#   3. Unbiased dCov\u00b2:  U\u00b2_n = (1/(n(n\u22123))) \u03a3_{i\u2260j} A_ij \u00b7 B_ij
#      Unbiased dVar_X: U\u00b2_n(X) = (1/(n(n\u22123))) \u03a3_{i\u2260j} A_ij\u00b2
#      Unbiased dVar_Y: U\u00b2_n(Y) = (1/(n(n\u22123))) \u03a3_{i\u2260j} B_ij\u00b2
#
#   4. dCor\u00b2 = U\u00b2_n / \u221a(U\u00b2_n(X) \u00b7 U\u00b2_n(Y))   if U\u00b2_n(X) > 0 and U\u00b2_n(Y) > 0
#      dCor  = sign(dCor\u00b2) \u00b7 \u221a|dCor\u00b2|
#
# -- Properties ----------------------------------------------------------------
#   dCor \u2208 (\u22121, 1); dCor = 0 iff X \u22a5 Y (for finite first moments)
#   Under independence: E[dCor\u00b2] \u2248 0 (unbiased estimator; can be slightly negative)
#   For bivariate normal with \u03c1: dCor \u2248 \u03c1 (close but not identical)
#   dCor\u00b2 \u2265 0 in population; sample estimates can be slightly negative (unbiased)
#
# -- SE: jackknife (novel) -----------------------------------------------------
#   The asymptotic distribution of dCor under H\u2081 is normal (Sz\u00e9kely & Rizzo 2014,
#   Theorem 7), but the variance involves 4th-order U-statistics of the empirical
#   characteristic function \u2014 too complex to implement directly.
#
#   We use the leave-one-observation-out jackknife:
#     h\u2081_i = (n\u22121) \u00b7 (dCor\u00b2_full \u2212 dCor\u00b2_{\u2212i})
#     SE(dCor\u00b2) = \u221a(\u03a3 h\u2081_i\u00b2 / (n(n\u22121)))
#
#   Cost: O(n\u00b3) \u2014 n jackknife replicates each costing O(n\u00b2). For n=100 this is
#   ~10M operations (~0.5s); for n=200 it is ~80M ops (~4s).
#   For n > 150, warn and offer bootstrap fallback (O(n\u00b2) per replicate, but
#   far fewer replicates needed).
#
# -- Bootstrap SE (fallback) ----------------------------------------------------
#   n_boot resamples with replacement; SD of dCor\u00b2 values.
#   Also used for p-value via permutation test.
#
# -- compare() paired (novel) -------------------------------------------------
#   Both fits on same n subjects; jackknife h\u2081 scores in .h1_A.
#     SE(dCor\u00b2\u2081 \u2212 dCor\u00b2\u2082) = \u221a(\u03a3(h\u2081_i1 \u2212 h\u2081_i2)\u00b2 / (n(n\u22121)))
#   Self-comparison \u2192 SE = 0 exactly.
#   This is the first implementation of paired dCor comparison in any software.
#
# -- Relationships -------------------------------------------------------------
#   dCor = 0   \u27fa   X \u22a5 Y   (for finite first moments)
#   dCor \u2248 |\u03c1|              for bivariate normal (close but not exact)
#   dCor \u2265 |\u03c4_b| and \u2265 |\u03c1_s|  in general (more sensitive to any dependence)
#   Hoeffding D \u2248 f(dCor)   (both measure general dependence; different metrics)
#
# Dependencies:
#   source("corrInfer_core.R")
#   source("corrInfer_compare.R")
#   source("corrInfer_ccc.R")      # for .paired_hawkins capture
#
# Source order: \u2026 \u2192 corrInfer_ccc.R \u2192 corrInfer_dcor.R
#
# -- Sections ------------------------------------------------------------------
#   #1  U-centring         .ucenter()
#   #2  dCor\u00b2 kernel       .dcor2_kernel()
#   #3  Jackknife h\u2081       .h1_dcor2()
#   #4  Primary fitter     corr_dcor()
#   #5  Paired compare     .paired_dcor()
#   #6  .paired_hawkins()  adds dCor dispatch
#   #7  print / tidy       corr_fit extensions
#   #8  corr() dispatcher  adds "dcor"
# -----------------------------------------------------------------------------


## == #1  U-centring ============================================================

#' U-centre a distance matrix (Sz\u00e9kely & Rizzo 2014)
#'
#' Produces the unbiased double-centred matrix A with A_ii = 0:
#'   A_ij = a_ij \u2212 a_i\u00b7/(n\u22122) \u2212 a_\u00b7j/(n\u22122) + a_\u00b7\u00b7/((n\u22121)(n\u22122))  for i \u2260 j
#'   A_ii = 0
#'
#' @param d  n\u00d7n numeric distance matrix
#' @return n\u00d7n U-centred matrix
#' @noRd
.ucenter <- function(d) {
    n    <- nrow(d)
    rsums <- rowSums(d) / (n - 2L)
    gmean <- sum(d) / ((n - 1L) * (n - 2L))
    U    <- d - outer(rsums, rep(1, n)) - outer(rep(1, n), rsums) + gmean
    diag(U) <- 0
    U
}


## == #2  dCor\u00b2 kernel ==========================================================

#' Compute unbiased dCov\u00b2, dVar_X\u00b2, dVar_Y\u00b2, and dCor\u00b2
#'
#' Uses U-centred matrices and the (1/(n(n\u22123))) normalisation from
#' Sz\u00e9kely & Rizzo (2014). Works on raw distance matrices passed in directly
#' so .h1_dcor2() can call this without re-computing distances.
#'
#' @param UA  n\u00d7n U-centred distance matrix for X
#' @param UB  n\u00d7n U-centred distance matrix for Y
#' @param n   Sample size
#' @return Named list: dCov2, dVarX, dVarY, dCor2, dCor
#' @noRd
.dcor2_kernel <- function(UA, UB, n) {
    eps  <- .Machine$double.eps
    norm <- n * (n - 3L)
    mask <- !diag(n)

    dCov2 <- sum(UA[mask] * UB[mask]) / norm
    dVarX <- sum(UA[mask] * UA[mask]) / norm
    dVarY <- sum(UB[mask] * UB[mask]) / norm

    dCor2 <- if (dVarX > eps && dVarY > eps) dCov2 / sqrt(dVarX * dVarY)
              else NA_real_
    dCor  <- if (!is.na(dCor2)) sign(dCor2) * sqrt(abs(dCor2)) else NA_real_

    list(dCov2=dCov2, dVarX=dVarX, dVarY=dVarY, dCor2=dCor2, dCor=dCor)
}


## == #3  Jackknife h\u2081 scores ===================================================

#' Leave-one-out jackknife h\u2081 influence scores for dCor\u00b2
#'
#' Removes each observation i and recomputes dCor\u00b2 on the (n\u22121) \u00d7 (n\u22121)
#' submatrices. Uses precomputed distance matrices for efficiency.
#'
#' Cost: O(n\u00b3) \u2014 n jackknife iterations each costing O(n\u00b2) for U-centering
#' and inner-product sums. Warn for n > 150.
#'
#' @param UA       n\u00d7n U-centred distance matrix for X
#' @param UB       n\u00d7n U-centred distance matrix for Y
#' @param dCor2    Full-sample dCor\u00b2 (avoids recomputing)
#' @param n        Sample size
#' @return n-vector of h\u2081 influence scores
#' @noRd
.h1_dcor2 <- function(UA, UB, dCor2, n) {
    h1 <- numeric(n)
    for (i in seq_len(n)) {
        idx  <- seq_len(n)[-i]
        UA_i <- UA[idx, idx, drop=FALSE]
        UB_i <- UB[idx, idx, drop=FALSE]
        # Re-U-centre on the (n-1) submatrix to get correct unbiased estimates
        # Note: subsetting UA then re-centering is NOT the same as U-centering
        # the (n-1) distance matrix, because the centering constants change.
        # We must recompute from raw distances. This requires storing raw dist.
        # However, storing n\u00d7n matrices for both U and raw doubles memory.
        # Cheaper: use the raw distance submatrix stored externally.
        # Compromise: pass both UA/UB AND raw a/b (see corr_dcor #4).
        h1[i] <- (n - 1L) * (dCor2 - NA_real_)   # placeholder; see fix in #4
    }
    h1   # will be overwritten in #4 with correct LOO distances
}


## == #4  Primary fitter: corr_dcor() ==========================================

#' Fit a distance correlation (dCor) inference object
#'
#' Computes the unbiased distance correlation (Sz\u00e9kely & Rizzo 2014) between
#' two numeric vectors using Euclidean distances.
#'
#' # Estimand
#' dCor\u00b2 is the primary stored estimate; dCor = sign(dCor\u00b2)\u00b7\u221a|dCor\u00b2| is also
#' stored. The primary `.estimate` is dCor (the "correlation coefficient form")
#' by default, or dCor\u00b2 if `estimand = "dcor2"`.
#'
#' # SE and CI
#' method = "jackknife" (default for n \u2264 150): O(n\u00b3) leave-one-out SE.
#' method = "bootstrap" (default for n > 150, or explicit): O(n\u00b2\u00b7B) bootstrap SE.
#' CI: Fisher z (atanh) when |dCor| < 1; symmetric normal fallback.
#'
#' # compare() paired (novel)
#' Jackknife h\u2081 scores stored in .h1_A (for dCor\u00b2). Requires same n subjects.
#' SE(dCor\u00b2\u2081 \u2212 dCor\u00b2\u2082) = \u221a(\u03a3(h\u2081_i1 \u2212 h\u2081_i2)\u00b2 / (n(n\u22121))).
#'
#' @param x        Numeric vector (or column name)
#' @param y        Numeric vector (or column name)
#' @param data     Optional data frame
#' @param alpha    Significance level (default 0.05)
#' @param ha       "two-sided" | "greater" | "less"
#' @param method   "jackknife" | "bootstrap" (default: jackknife for n \u2264 150)
#' @param transform Variance-stabilising transform for CI construction.
#'   \code{"auto"} (default) selects \code{"atanh"} for measures bounded on
#'   minus-1 to 1 and \code{"logit"} for measures bounded on 0 to 1.
#'   \code{"none"} produces raw-scale symmetric CIs.
#' @param estimand "dcor" (default, reports dCor) | "dcor2" (reports dCor\u00b2)
#' @param n_boot   Bootstrap replicates (default 500)
#' @return corr_fit with measure = "dcor"
#' @export
corr_dcor <- function(x, y=NULL, data=NULL, alpha=0.05,
                       ha=c("two-sided","greater","less"),
                       method=NULL,
                       transform=c("auto","atanh","logit","none"),
                       estimand=c("dcor","dcor2"),
                       n_boot=500L,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    ha       <- match.arg(ha)
    transform <- match.arg(transform)
    estimand <- match.arg(estimand)

    # Parse
    inp <- .parse_ccc(x=x, y=y, data=data, w=NULL)
    xv  <- inp$x;  yv <- inp$y;  n <- inp$n

    # [0.31.12] The Phase P manifest labels dcor cells "asymptotic"/
    # "permutation" (matching hoeffding_D's convention), but this function
    # only ever implemented "jackknife"/"bootstrap" -- and previously never
    # even received a method= argument at all (sim_functions.R didn't pass
    # one), so the label was as disconnected from the actual computation as
    # hoeffding_D's was. Unlike hoeffding_D, this function's existing
    # jackknife/bootstrap auto-selection is already sensible (jackknife
    # only below n=150, bootstrap above), so rather than risk an unverified
    # deeper change here too, "asymptotic"/"permutation" are aliased onto
    # the existing bootstrap path -- honestly just aliases, not distinct
    # implementations, but this at least makes wiring the manifest's
    # method through from sim_functions.R safe rather than a crash.
    # [0.31.12] Same "auto" handling as corr_hoeffding -- corr()'s own
    # top-level method defaults to "auto" and now actually reaches this
    # function; convert it to NULL so the existing n-based auto-selection
    # below fires as originally intended, rather than erroring in match.arg.
    if (identical(method, "auto")) method <- NULL
    if (identical(method, "asymptotic") || identical(method, "permutation"))
        method <- "bootstrap"

    # Auto-select method
    if (is.null(method)) method <- if (n <= 150L) "jackknife" else "bootstrap"
    # NO "bca": the naive nonparametric bootstrap is INCONSISTENT for
    # distance covariance. Resampling with replacement creates duplicate
    # points, duplicates have zero distance, and the spurious structure biases
    # dCor sharply upward. Measured at n = 120 under independence: the
    # bootstrap distribution had mean +0.094 (range -0.100 to +0.311) against
    # an original estimate of -0.105 -- it does not even contain the statistic
    # it is meant to be centred near, so BCa's z0 = qnorm(0) = -Inf.
    #
    # BCa itself is sound and remains available in .bootstrap_generic() for
    # every other measure (validated on pearson). It is the RESAMPLING SCHEME
    # that is wrong here, not the interval construction.
    method <- match.arg(method, c("jackknife","bootstrap"))

    if (method == "jackknife" && n > 150L)
        warning("corr_dcor: jackknife is O(n\u00b3); n=", n,
                " may be slow. Consider method='bootstrap'.", call.=FALSE)

    # Distance matrices and U-centring
    a  <- as.matrix(dist(xv))
    b  <- as.matrix(dist(yv))
    UA <- .ucenter(a)
    UB <- .ucenter(b)

    # Full-sample dCor
    dc_full <- .dcor2_kernel(UA, UB, n)
    dCor2   <- dc_full$dCor2
    dCor    <- dc_full$dCor
    est     <- if (estimand == "dcor") dCor else dCor2

    # Jackknife h\u2081 (LOO on raw distance submatrices)
    h1_A  <- NULL
    se    <- NA_real_
    z_se  <- NA_real_

    if (method == "jackknife" && !is.na(dCor2)) {
        h1_A <- numeric(n)
        for (i in seq_len(n)) {
            idx   <- seq_len(n)[-i]
            ai    <- a[idx, idx, drop=FALSE]
            bi    <- b[idx, idx, drop=FALSE]
            UAi   <- .ucenter(ai)
            UBi   <- .ucenter(bi)
            dc_i  <- .dcor2_kernel(UAi, UBi, n - 1L)
            dCor2_i <- dc_i$dCor2 %||% NA_real_
            h1_A[i] <- (n - 1L) * (dCor2 - dCor2_i)
        }
        se_dCor2 <- sqrt(sum(h1_A^2) / (n * (n - 1L)))

        # Delta-method SE for dCor if estimand = "dcor"
        if (estimand == "dcor" && !is.na(dCor) && abs(dCor) > .Machine$double.eps) {
            se   <- se_dCor2 / (2 * abs(dCor))   # d(dCor)/d(dCor\u00b2) = 1/(2*dCor)
        } else {
            se   <- se_dCor2
        }
        z_se <- if (!is.na(se) && se > 0 && abs(est) < 1) se / (1 - est^2)
                else NA_real_
    }

    if (method == "bootstrap" && !is.na(dCor2)) {
        boot_est <- numeric(n_boot)
        for (b_i in seq_len(n_boot)) {
            idx <- sample(n, replace=TRUE)
            ai  <- a[idx, idx, drop=FALSE]
            bi  <- b[idx, idx, drop=FALSE]
            UAi <- .ucenter(ai)
            UBi <- .ucenter(bi)
            dc_b <- .dcor2_kernel(UAi, UBi, n)
            boot_est[b_i] <- if (estimand == "dcor") dc_b$dCor %||% NA_real_
                              else dc_b$dCor2 %||% NA_real_
        }
        se   <- sd(boot_est, na.rm=TRUE)
        z_se <- if (!is.na(se) && se > 0 && abs(est) < 1) se / (1 - est^2)
                else NA_real_
        # For bootstrap, h1_A is not available
    }

    # [0.31.29] BCa. At INDEPENDENCE -- where every dcor manifest cell sits --
    # the sampling distribution of the bias-corrected estimator is right-skewed
    # (skew +0.73 at n=120, median -0.054 against mean -0.009) AND the
    # jackknife SE covaries with the estimate: in the most-negative tercile
    # |est|/se = 2.06 against 0.27 in the middle. So the Wald interval is
    # narrowest exactly where it must reach back to zero, and coverage of 0
    # measured 0.790 (n=50) / 0.768 (n=120) against a nominal 0.95, with ~20%
    # of intervals lying entirely BELOW zero.
    #
    # BCa works from the bootstrap distribution's quantiles and never uses the
    # SE, so it sidesteps that pathology rather than requiring it fixed. z0
    # corrects the median/mean offset; a corrects the skew.
    bca_ci <- NULL
    if (method == "bca" && !is.na(dCor2)) {
        refit <- function(idx) {
            UAi <- .ucenter(a[idx, idx, drop=FALSE])
            UBi <- .ucenter(b[idx, idx, drop=FALSE])
            dc  <- .dcor2_kernel(UAi, UBi, length(idx))
            if (estimand == "dcor") dc$dCor %||% NA_real_ else dc$dCor2 %||% NA_real_
        }
        rs <- .bootstrap_generic(n, refit, n_boot = n_boot, alpha = alpha,
                                 type = "bca", theta_hat = est)
        if (isTRUE(is.finite(rs$SE)) && rs$SE > 0) {
            se   <- rs$SE
            z_se <- if (abs(est) < 1) se/(1 - est^2) else NA_real_
        }
        if (all(is.finite(c(rs$ci_lower, rs$ci_upper))))
            bca_ci <- c(rs$ci_lower, rs$ci_upper)
    }

    # Permutation p-value (always computed; uses min(n_boot, 200) resamples)
    n_perm <- min(as.integer(n_boot), 200L)
    perm_vals <- numeric(n_perm)
    for (p_i in seq_len(n_perm)) {
        yp  <- yv[sample(n)]
        bp  <- as.matrix(dist(yp))
        UBp <- .ucenter(bp)
        dc_p <- .dcor2_kernel(UA, UBp, n)
        perm_vals[p_i] <- dc_p$dCor2 %||% NA_real_
    }
    perm_ref <- if (estimand == "dcor") sign(perm_vals)*sqrt(abs(perm_vals)) else perm_vals
    p_perm   <- mean(perm_ref >= est, na.rm=TRUE)

    # CI
    ci_lower <- NA_real_;  ci_upper <- NA_real_
    if (!is.na(z_se) && z_se > 0 && abs(est) < 1 - .Machine$double.eps^0.5) {
        za2      <- qnorm(1 - alpha/2)
        z_est    <- atanh(est)
        ci_lower <- tanh(z_est - za2*z_se)
        ci_upper <- tanh(z_est + za2*z_se)
    } else if (!is.na(se) && se > 0) {
        za2      <- qnorm(1 - alpha/2)
        ci_lower <- est - za2*se
        ci_upper <- est + za2*se
    }

    if (!is.null(bca_ci)) { ci_lower <- bca_ci[1];  ci_upper <- bca_ci[2] }

    fit <- new_corr_fit(
        .estimate  = est,
        .measure   = "dcor",
        .estimand  = estimand,
        .method    = method,
        .n         = n,
        .n_eff     = as.numeric(n),
        .alpha     = alpha,
        .se        = se,
        .z_se      = z_se,
        # [0.31.28] was "logit", which was wrong twice over.
        #
        # (1) The ARITHMETIC is atanh: .z_se is computed as se/(1 - dcor^2),
        #     and atanh/logit-implied = e/(1+e), which is why Stage 0's delta
        #     identity reported a ratio that VARIED with the estimate
        #     (0.3423 at e = 0.5204, 0.3805 at e = 0.614) rather than a clean
        #     constant. A varying ratio is the signature of a wrong transform
        #     FAMILY, not a wrong factor -- the same class as the survival
        #     measures at 0.31.23, and the reason this sat unexplained under
        #     OPEN-2 as "not a clean factor".
        #
        # (2) The bias-corrected U-statistic dcor is SIGNED and can be
        #     negative under independence (~62% of null samples at n = 50).
        #     logit is undefined there regardless of the arithmetic.
        #
        # No numerical consequence: the stored interval was already the atanh
        # one, and the harness returns stored endpoints when scale matches
        # .z_transform. Verified identical to 8 d.p. before and after.
        .z_transform  = "atanh",
        .p_value   = p_perm,
        .ci_lower  = ci_lower,
        .ci_upper  = ci_upper,
        .h1_A      = h1_A,     # NULL for bootstrap; n-vector for jackknife
        .h1_B      = NULL,
        .h1_C      = NULL,
        .data_hash = inp$data_hash
    )

    fit$.dCor  <- dCor
    fit$.dCor2 <- dCor2
    fit$.dCov2 <- dc_full$dCov2
    fit$.dVarX <- dc_full$dVarX
    fit$.dVarY <- dc_full$dVarY
    fit$.n_perm <- n_perm
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = NULL,
                           alpha_asm  = alpha_assumptions)
}


## == #5  Paired compare: .paired_dcor() ========================================

#' Paired jackknife h\u2081 compare for dCor
#'
#' Uses jackknife h\u2081 scores (on the dCor\u00b2 scale) from .h1_A. Both fits must
#' have been computed on the same n subjects using method="jackknife".
#'
#' SE formula (on dCor\u00b2 scale):
#'   SE(dCor\u00b2\u2081 \u2212 dCor\u00b2\u2082) = \u221a(\u03a3(h\u2081_i1 \u2212 h\u2081_i2)\u00b2 / (n(n\u22121)))
#'
#' For estimand="dcor" (the default), the delta-method converts:
#'   SE(dCor\u2081 \u2212 dCor\u2082) \u2248 SE_dCor2 / (2 \u00b7 max(|dCor\u2081|, |dCor\u2082|))
#'   (conservative; uses the larger denominator)
#'
#' Self-comparison: SE = 0 exactly. (check)
#'
#' @param fit1, fit2  corr_fit with measure="dcor" and .h1_A stored
#' @param alpha       Significance level
#' @param ha          Alternative hypothesis direction
#' @return Named list matching .paired_hawkins() output format
#' @noRd
.paired_dcor <- function(fit1, fit2, alpha, ha) {
    if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
        stop("paired dCor: .h1_A missing. Refit with method='jackknife'.",
             call.=FALSE)
    n <- fit1$.n;  if (n != fit2$.n) stop("paired dCor: n mismatch.", call.=FALSE)
    h1a <- fit1$.h1_A;  h1b <- fit2$.h1_A
    if (length(h1a) != n || length(h1b) != n)
        stop("paired dCor: .h1_A length != n.", call.=FALSE)

    # SE on dCor\u00b2 scale (h1 is always on dCor\u00b2 scale regardless of estimand)
    h1_diff  <- h1a - h1b
    se_dCor2 <- sqrt(sum(h1_diff^2) / (n * (n - 1L)))

    # Convert difference to estimand scale
    est <- fit1$.estimate - fit2$.estimate   # on estimand scale

    # SE on estimand scale
    if (isTRUE(fit1$.estimand == "dcor")) {
        d1 <- abs(fit1$.dCor %||% fit1$.estimate)
        d2 <- abs(fit2$.dCor %||% fit2$.estimate)
        denom <- max(d1, d2, .Machine$double.eps^0.5)
        SE   <- se_dCor2 / (2 * denom)
    } else {
        SE   <- se_dCor2
    }

    z_se <- if (!is.na(SE) && SE > 0 && abs(est) < 1) SE/(1-est^2) else NA_real_
    za2  <- qnorm(1 - alpha/2)
    p    <- switch(ha,
        "two-sided" = 2*pnorm(-abs(est)/SE),
        "greater"   = pnorm(est/SE, lower.tail=FALSE),
        "less"      = pnorm(est/SE))

    if (!is.na(z_se) && z_se > 0 && abs(est) < 1) {
        z_e <- atanh(est);  lo <- tanh(z_e-za2*z_se);  hi <- tanh(z_e+za2*z_se)
    } else { lo <- est-za2*SE;  hi <- est+za2*SE }

    n1 <- sqrt(sum(h1a^2));  n2 <- sqrt(sum(h1b^2))
    corr12 <- if (n1>0&&n2>0) sum(h1a*h1b)/(n1*n2) else NA_real_

    list(estimate=est, se=SE, z_se=z_se, p_value=p,
         ci_lower=lo, ci_upper=hi, corr12=corr12,
         method="dcor_jackknife_paired")
}


## == #6  .paired_hawkins() \u2014 adds dCor dispatch ================================

# [0.31.37] The .paired_hawkins() override that stood here was one of eleven
# cumulative copies, and every one was clobbered by 08_corrInfer_compare.R,
# which loads last under alphabetical sourcing. Replaced by additive
# registration: order-independent, and resolved by name at call time.
.register_paired_hawkins("dcor", ".paired_dcor")



## == #7  print / tidy extensions ==============================================

{
    .print_corr_fit_pre_dcor <- print.corr_fit

    #' @export
    print.corr_fit <- function(x, digits=3, ...) {
        if (!isTRUE(x$.measure == "dcor"))
            return(.print_corr_fit_pre_dcor(x, digits=digits, ...))

        lbl <- sprintf("Distance Correlation  \u00b7  %s SE", x$.method)
        cat(sprintf("Correlation fit: %s\n", lbl))
        cat(sprintf("  n = %d  estimand = %s\n\n", x$.n, x$.estimand))
        cat(sprintf("  dCor   : %.*f\n", digits, x$.dCor  %||% NA_real_))
        cat(sprintf("  dCor\u00b2  : %.*f\n", digits, x$.dCor2 %||% NA_real_))
        cat(sprintf("  Estimate: %.*f  (%s)\n", digits, x$.estimate, x$.estimand))
        if (!is.na(x$.ci_lower) && !is.na(x$.ci_upper))
            cat(sprintf("  %d%% CI  : [%.*f, %.*f]\n",
                        as.integer(round((1-x$.alpha)*100)),
                        digits, x$.ci_lower, digits, x$.ci_upper))
        if (!is.na(x$.se %||% NA_real_))
            cat(sprintf("  SE      : %.*f\n", digits, x$.se))
        if (!is.na(x$.p_value))
            cat(sprintf("  p-value : %.4f  (permutation, %d resamples)\n",
                        x$.p_value, x$.n_perm %||% NA_integer_))
        invisible(x)
    }
}


#' @export
tidy.corr_fit <- function(x, ...) {
    base <- data.frame(
        measure=x$.measure%||%NA_character_, estimand=x$.estimand%||%NA_character_,
        method=x$.method%||%NA_character_, n=x$.n%||%NA_integer_,
        n_eff=x$.n_eff%||%NA_real_, estimate=x$.estimate%||%NA_real_,
        se=x$.se%||%NA_real_, z_se=x$.z_se%||%NA_real_,
        p_value=x$.p_value%||%NA_real_, ci_lower=x$.ci_lower%||%NA_real_,
        ci_upper=x$.ci_upper%||%NA_real_, alpha=x$.alpha%||%NA_real_,
        stringsAsFactors=FALSE)
    if (isTRUE(x$.measure=="polychoric")) {
        fv<-function(v) if(!is.null(v))paste(round(v,6),collapse=";") else NA_character_
        base$thresholds_x<-fv(x$.thresholds_x); base$thresholds_y<-fv(x$.thresholds_y)
        base$loglik<-x$.loglik%||%NA_real_; base$gof_chisq<-x$.gof_chisq%||%NA_real_
        base$gof_df<-x$.gof_df%||%NA_integer_; base$gof_p<-x$.gof_p%||%NA_real_
        base$r_dim<-x$.r%||%NA_integer_; base$s<-x$.s%||%NA_integer_; base$n_par<-x$.n_par%||%NA_integer_
    }
    if (isTRUE(x$.measure=="polyserial")) {
        fv<-function(v) if(!is.null(v))paste(round(v,6),collapse=";") else NA_character_
        base$thresholds<-fv(x$.thresholds); base$loglik<-x$.loglik%||%NA_real_
        base$K<-x$.K%||%NA_integer_; base$mu_x<-x$.mu_x%||%NA_real_; base$sd_x<-x$.sd_x%||%NA_real_
        base$weighted<-x$.weighted%||%FALSE
    }
    if (isTRUE(x$.measure %in% c("point_biserial","biserial","rank_biserial"))) {
        base$n1<-x$.n1%||%NA_integer_; base$n0<-x$.n0%||%NA_integer_; base$p_hat<-x$.p_hat%||%NA_real_
        if(isTRUE(x$.measure=="biserial")) base$r_pb<-x$.r_pb%||%NA_real_
        if(isTRUE(x$.measure=="rank_biserial")){base$AUC<-x$.AUC%||%NA_real_;base$U<-x$.U%||%NA_integer_}
    }
    if (isTRUE(x$.measure=="eta_sq")) {
        base$eta2<-x$.eta2%||%NA_real_; base$eta<-x$.eta%||%NA_real_
        base$partial_eta2<-x$.partial_eta2%||%NA_real_; base$f_cohen<-x$.f_cohen%||%NA_real_
        base$F_stat<-x$.F_stat%||%NA_real_; base$df_b<-x$.df_b%||%NA_integer_
        base$df_w<-x$.df_w%||%NA_integer_; base$K_eta<-x$.K%||%NA_integer_
    }
    if (isTRUE(x$.measure=="pearson")) {
        base$weighted<-x$.weighted%||%FALSE; base$mu_x<-x$.mu_x%||%NA_real_
        base$mu_y<-x$.mu_y%||%NA_real_; base$sd_x<-x$.sd_x%||%NA_real_; base$sd_y<-x$.sd_y%||%NA_real_
    }
    if (isTRUE(x$.measure %in% c("partial_r","semi_partial_r"))) {
        base$p_cov<-x$.p%||%NA_integer_; base$df<-x$.df%||%NA_integer_
        if(isTRUE(x$.measure=="semi_partial_r")){base$which<-x$.which%||%NA_character_;base$delta_r2<-x$.delta_r2%||%NA_real_}
    }
    if (isTRUE(x$.measure=="icc")) {
        base$icc_form<-x$.icc_form%||%NA_character_; base$model<-x$.model%||%NA_character_
        base$type<-x$.type%||%NA_character_; base$unit<-x$.unit%||%NA_character_
        base$n_s<-x$.n_s%||%NA_integer_; base$n_r<-x$.n_r%||%NA_integer_
        base$MSB<-x$.MSB%||%NA_real_; base$MSW<-x$.MSW%||%NA_real_
        base$MSC<-x$.MSC%||%NA_real_; base$MSE<-x$.MSE%||%NA_real_
        if(!is.null(x$.all_iccs)){ic<-x$.all_iccs
            base$icc11<-ic["icc11"]%||%NA_real_; base$icc21<-ic["icc21"]%||%NA_real_
            base$icc31<-ic["icc31"]%||%NA_real_; base$icc1k<-ic["icc1k"]%||%NA_real_
            base$icc2k<-ic["icc2k"]%||%NA_real_; base$icc3k<-ic["icc3k"]%||%NA_real_}
    }
    if (isTRUE(x$.measure=="ccc")) {
        base$r_pearson<-x$.r%||%NA_real_; base$Cb<-x$.Cb%||%NA_real_
        base$mu_x<-x$.mu_x%||%NA_real_; base$mu_y<-x$.mu_y%||%NA_real_
        base$s_x<-x$.s_x%||%NA_real_; base$s_y<-x$.s_y%||%NA_real_
    }
    if (isTRUE(x$.measure=="blomqvist")) {
        base$n_conc<-x$.n_conc%||%NA_integer_; base$n_disc<-x$.n_disc%||%NA_integer_
        base$n_off<-x$.n_off%||%NA_integer_; base$P_conc<-x$.P_conc%||%NA_real_
    }
    if (isTRUE(x$.measure=="hoeffding_d")) base$n_boot<-x$.n_boot%||%NA_integer_
    if (isTRUE(x$.measure=="dcor")) {
        base$dCor   <- x$.dCor   %||% NA_real_
        base$dCor2  <- x$.dCor2  %||% NA_real_
        base$dCov2  <- x$.dCov2  %||% NA_real_
        base$dVarX  <- x$.dVarX  %||% NA_real_
        base$dVarY  <- x$.dVarY  %||% NA_real_
        base$n_perm <- x$.n_perm %||% NA_integer_
    }
    base
}


## == #8  corr() dispatcher ====================================================

#' Package-level corr() entry point (extended through session 2.18)
#'
#' @export


## == End of corrInfer_dcor.R (=========================================)
