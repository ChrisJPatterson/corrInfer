# Title:  corrInfer \u2014 Kendall's \u03c4_b (Ordinal \u00d7 Ordinal, Hawkins U-statistic)
# Session: 2.5
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-19
# -----------------------------------------------------------------------------
# Kendall's \u03c4_b is explicitly a U-statistic with degree-2 kernel, making the
# Hawkins U-statistic SE the natural inference method. This is the flagship
# ordinal session: the h\u2081 Hajek projections are stored per-observation,
# enabling compare() paired via the same 5-component covariance mechanism as
# MCC Hawkins. No existing R or Python package implements this.
#
# U-statistic structure:
#   \u03c4_b = N / sqrt(Q_x \u00b7 Q_y)
#   N   = \u03a3_{i<j} sign(Xi-Xj)\u00b7sign(Yi-Yj)        [numerator U-stat]
#   Q_x = \u03a3_{i<j} 1{Xi\u2260Xj}                         [denominator X U-stat]
#   Q_y = \u03a3_{i<j} 1{Yi\u2260Yj}                         [denominator Y U-stat]
#
# Hajek h\u2081 projections (scaled: h\u2081 sums to U-statistic value):
#   h\u2081_N(i)  = (1/(n-1)) \u00b7 \u03a3_{j\u2260i} sign(Xi-Xj)\u00b7sign(Yi-Yj)
#   h\u2081_Qx(i) = (1/(n-1)) \u00b7 \u03a3_{j\u2260i} 1{Xi\u2260Xj}
#   h\u2081_Qy(i) = (1/(n-1)) \u00b7 \u03a3_{j\u2260i} 1{Yi\u2260Yj}
#
# Gradient of \u03c4_b w.r.t. (N, Q_x, Q_y) [scaled by 1/C(n,2)]:
#   g_N  = 1 / sqrt(Q_x \u00b7 Q_y)       = \u03c4_b / N
#   g_Qx = -\u03c4_b / (2\u00b7Q_x)
#   g_Qy = -\u03c4_b / (2\u00b7Q_y)
#
# SE = sqrt(4/n \u00b7 g' S g)  where S = cov(cbind(h\u2081_N, h\u2081_Qx, h\u2081_Qy))
#
# Source order: all previous sessions, then this file.
#
# -- Sections -----------------------------------------------------------------
#   #1  Point estimate      .tau_b_stats()  \u2014 concordance/discordance/ties
#   #2  h\u2081 projections      .h1_tau_b()     \u2014 O(n\u00b2) with O(n log n) note
#   #3  Hawkins SE          .hawkins_tau_b()
#   #4  Primary fitting     corr_tau_b()
#   #5  Inference overrides power.corr_fit, size.corr_fit (\u03c4 generic path)
#   #6  corr() extension
# -----------------------------------------------------------------------------


## == #1  Point estimate =======================================================

#' Compute Kendall's \u03c4_b and concordance components
#'
#' Returns all components needed for inference:
#'   C  = concordant pairs
#'   D  = discordant pairs
#'   T_x = tied pairs on X only (Xj = Xi, Yj \u2260 Yi)
#'   T_y = tied pairs on Y only (Yj = Yi, Xj \u2260 Xi)
#'   T_xy = tied on both
#'   Q_x = C + D + T_y  (pairs not tied on X)
#'   Q_y = C + D + T_x  (pairs not tied on Y)
#'   \u03c4_b = (C-D) / sqrt(Q_x \u00b7 Q_y)
#'
#' Uses R's base cor.test(method="kendall") internally for the point estimate
#' (which is already O(n log n) via the Knight algorithm), then recomputes
#' components needed for the U-statistic machinery.
#'
#' @param x  Numeric vector
#' @param y  Numeric vector (same length as x)
#' @return Named list of scalars and counts
#' @noRd
.tau_b_stats <- function(x, y) {
    n <- length(x)
    if (n != length(y)) stop(".tau_b_stats: x and y must be same length.")
    if (n < 3L)
        return(list(tau_b=NA_real_, C=NA_real_, D=NA_real_,
                    T_x=NA_real_, T_y=NA_real_, T_xy=NA_real_,
                    Q_x=NA_real_, Q_y=NA_real_, n_pairs=NA_real_))

    n_pairs <- n * (n - 1L) / 2
    # Use cor.test for the \u03c4_b estimate (Knight's O(n log n) algorithm)
    kt <- cor.test(x, y, method = "kendall", exact = FALSE)
    tau_b <- as.numeric(kt$estimate)

    # Recompute C, D, Q_x, Q_y directly for the U-statistic components
    # O(n\u00b2) \u2014 acceptable for moderate n; see #2 note for larger n
    C <- 0;  D <- 0;  T_x <- 0;  T_y <- 0;  T_xy <- 0
    for (i in seq_len(n - 1L)) {
        for (j in (i + 1L):n) {
            sx <- sign(x[j] - x[i])
            sy <- sign(y[j] - y[i])
            if (sx == 0 && sy == 0) { T_xy <- T_xy + 1; next }
            if (sx == 0) { T_x <- T_x + 1; next }
            if (sy == 0) { T_y <- T_y + 1; next }
            if (sx == sy) C <- C + 1 else D <- D + 1
        }
    }

    Q_x <- C + D + T_y   # pairs not tied on X
    Q_y <- C + D + T_x   # pairs not tied on Y

    list(tau_b = tau_b, C = C, D = D,
         T_x = T_x, T_y = T_y, T_xy = T_xy,
         Q_x = Q_x, Q_y = Q_y, n_pairs = n_pairs)
}


## == #1b  Null variance of \u03c4_b under independence, ties included =============

#' Null variance of Kendall's tau_b under independence, ties included
#'
#' [0.32.4] B-113. The exact permutation variance of S = C - D for given margins,
#' divided by tau_b's own (fixed) denominator. With t, u the tie-group sizes of
#' x and y:
#'
#'   Var(S) = [n(n-1)(2n+5) - sum t(t-1)(2t+5) - sum u(u-1)(2u+5)] / 18
#'          + sum t(t-1)(t-2) * sum u(u-1)(u-2) / (9 n(n-1)(n-2))
#'          + sum t(t-1) * sum u(u-1) / (2 n(n-1))
#'
#' Source: Valz, P. D., McLeod, A. I., & Thompson, M. E. (1995). Cumulant
#' generating function and tail probability approximations for Kendall's score
#' with tied rankings. Annals of Statistics, 23(1), 144-160, eq. (29). Checked
#' against full enumeration of the permutations at n = 7.
#'
#' 0.32.1 to 0.32.3 used the large-n limit of this,
#' (4/(9n)) (1-p3x)(1-p3y) / ((1-zx)(1-zy)), which is too small at small n.
#'
#' DO NOT substitute 2(2n+5)/(9n(n-1)): that is the no-ties form, and it is too
#' small on tied data.
#'
#' Ties are taken from the SAME equality convention as .tau_b_stats(), which
#' compares the numeric values directly; table() would use character
#' coercion and could split values differing below print precision, making
#' the variance and the statistic disagree about what a tie is.
#'
#' @param x,y numeric vectors of equal length, NAs already removed
#' @return null variance of tau_b, or NA_real_ if n < 2 or either margin is
#'   degenerate (a single distinct value, where tau_b is undefined)
#' @noRd
.var_taub_null <- function(x, y) {
    n <- length(x)
    if (n < 2L) return(NA_real_)

    # Margins by the same equality test .tau_b_stats() uses (numeric ==),
    # not table()'s character coercion.
    t <- tabulate(match(x, sort(unique(x))))
    u <- tabulate(match(y, sort(unique(y))))
    if (length(t) < 2L || length(u) < 2L) return(NA_real_)

    n0 <- n * (n - 1)
    t2 <- sum(t*(t-1));  u2 <- sum(u*(u-1))
    v  <- (n0*(2*n+5) - sum(t*(t-1)*(2*t+5)) - sum(u*(u-1)*(2*u+5))) / 18 +
          t2 * u2 / (2 * n0)
    if (n > 2)
        v <- v + sum(t*(t-1)*(t-2)) * sum(u*(u-1)*(u-2)) / (9 * n0 * (n - 2))
    denom <- (n0 - t2) * (n0 - u2) / 4      # square of tau_b's denominator
    if (!is.finite(denom) || denom <= 0) return(NA_real_)
    v / denom
}


#' Test of H0: tau_b = 0
#'
#' [0.32.6] B-112. tau_b can be 0 while x and y are related (a U shape, say). The
#' variance under independence is then too small and the independence test
#' rejects up to 14% of the time at a nominal 5%, at any n. The Hawkins SE with a
#' t(n - 2) cutoff is right there, but too small in small samples and with
#' lopsided categories: up to 15% under plain independence. So
#'   "zero"          rejects only if both do: the larger of the two p-values.
#'   "Hawkins"       estimate / se, t(n - 2).
#'   "independence"  estimate / se_null, normal. A test that x and y are
#'                   unrelated, not that tau_b is 0.
#' @param se       SE at the estimate; NA leaves only the independence test
#' @param se_null  SE under independence, from .var_taub_null()
#' @return list(p, statistic, se, scale)
#' @noRd
.taub_zero_test <- function(est, se, se_null, n, ha,
                            null_test = c("zero", "Hawkins", "independence")) {
    null_test <- match.arg(null_test)
    tail_p <- function(q, cdf) switch(ha,
        "two-sided" = 2 * cdf(-abs(q)),
        "greater"   = cdf(-q),
        "less"      = cdf(q))
    ind <- if (!is.na(se_null) && se_null > 0)
        list(p = tail_p(est / se_null, stats::pnorm), statistic = est / se_null,
             se = se_null, scale = "independence SE")
    # se = 0 happens at |tau_b| = 1, where the Hawkins SE says nothing.
    haw <- if (!is.na(se) && se > 1e-10 && n > 2)
        list(p = tail_p(est / se, function(q) stats::pt(q, n - 2)),
             statistic = est / se, se = se, scale = "SE at the estimate, t")
    out <- switch(null_test,
        independence = ind,
        Hawkins      = haw,
        zero         = if (is.null(ind)) haw else if (is.null(haw)) ind
                       else if (haw$p >= ind$p) haw else ind)
    if (is.null(out)) list(p = NA_real_, statistic = NA_real_, se = NA_real_,
                           scale = NA_character_) else out
}


## == #2  h\u2081 Hajek projections ==================================================

#' Compute Hajek h\u2081 projections for \u03c4_b
#'
#' The three h\u2081 projections are the per-observation contributions to the
#' three U-statistics (N, Q_x, Q_y). Their sample covariance drives the
#' Hawkins SE and enables compare() paired inference.
#'
#' Mathematical derivation:
#'   h\u2081_N(i)  = (1/(n-1)) \u00b7 \u03a3_{j\u2260i} sign(Xi-Xj)\u00b7sign(Yi-Yj)
#'             = (2\u00b7C_i \u2212 D_i \u2212 (n-1)) / (n-1)  [rescaled concordance per obs]
#'             where C_i = concordant pairs involving i, D_i = discordant
#'
#'   h\u2081_Qx(i) = (1/(n-1)) \u00b7 \u03a3_{j\u2260i} 1{Xi\u2260Xj}
#'             = (n - 1 - n_tied_x_i) / (n-1)
#'             where n_tied_x_i = # other observations with Xj = Xi
#'
#'   h\u2081_Qy(i) = (1/(n-1)) \u00b7 \u03a3_{j\u2260i} 1{Yi\u2260Yj}
#'             = (n - 1 - n_tied_y_i) / (n-1)
#'
#' Complexity: O(n\u00b2). For n > 2000, consider the O(n log n) merge-sort path
#' (not yet implemented; use method = "delta" for large n).
#'
#' @param x  Numeric vector (length n)
#' @param y  Numeric vector (length n)
#' @return List: h1_N, h1_Qx, h1_Qy (each an n-vector)
#' @noRd
.h1_tau_b <- function(x, y) {
    n <- length(x)

    # h\u2081_N: per-observation concordance score
    # For each i: sum_j sign(Xj-Xi)*sign(Yj-Yi) / (n-1)
    h1_N  <- numeric(n)
    h1_Qx <- numeric(n)
    h1_Qy <- numeric(n)

    for (i in seq_len(n)) {
        sx_i <- sign(x - x[i])   # n-vector
        sy_i <- sign(y - y[i])   # n-vector
        sx_i[i] <- 0;  sy_i[i] <- 0   # exclude self
        h1_N[i]  <- sum(sx_i * sy_i) / (n - 1)
        h1_Qx[i] <- sum(sx_i != 0)   / (n - 1)
        h1_Qy[i] <- sum(sy_i != 0)   / (n - 1)
    }
    list(h1_N = h1_N, h1_Qx = h1_Qx, h1_Qy = h1_Qy)
}

#' O(n log n) h\u2081_N via rank-sort (experimental; used when n > n_threshold)
#'
#' Computes h\u2081_N(i) = (1/(n-1)) \u00b7 \u03a3_{j\u2260i} sign(Xi-Xj)\u00b7sign(Yi-Yj)
#' using a merge-sort approach on Y ranks after sorting by X.
#' For each observation i (processing in X order):
#'   Among j already processed (Xj < Xi or tied-X with lower index):
#'     contribution = sign(Yi-Yj) for each j
#'   This is an order-statistic problem solvable with a BIT on Y ranks.
#'
#' Currently implemented as reference only; the O(n\u00b2) path is used by default.
#' Set options(corrInfer.tau_n_threshold = 2000) to enable once validated.
#' @noRd
.h1_N_fast <- function(x, y) {
    n   <- length(x)
    # Rank x and y (average ranks for ties)
    rx  <- rank(x, ties.method = "average")
    ry  <- rank(y, ties.method = "average")

    # BIT-based approach (placeholder; returns NULL to trigger O(n\u00b2) fallback)
    NULL
}


## == #3  Hawkins SE ===========================================================

#' Hawkins U-statistic SE for Kendall's \u03c4_b
#'
#' Computes the 3\u00d73 covariance S of (h\u2081_N, h\u2081_Qx, h\u2081_Qy) and applies the
#' delta-method gradient to get SE of \u03c4_b.
#'
#' This is the exact structural analog of .hawkins_mcc():
#'   MCC:   g = (1/(2\u00b7GH\u00bd), -\u03c6/(4H), -\u03c6/(4G))     from F/G/H decomposition
#'   \u03c4_b:   g = (1/sqrt(Q_x\u00b7Q_y), -\u03c4_b/(2\u00b7Q_x), -\u03c4_b/(2\u00b7Q_y))
#'
#' The paired compare() uses these stored h\u2081 projections with a 5-component
#' gradient \u2014 identical pattern to the MCC paired Hawkins path.
#'
#' @param ts    Output of .tau_b_stats()
#' @param h1s   Output of .h1_tau_b()
#' @param n     Sample size
#' @return List: SE, z_se, g, S3, h1_N, h1_Qx, h1_Qy
#' @noRd
.hawkins_tau_b <- function(ts, h1s, n) {
    tau_b <- ts$tau_b
    n_pairs <- ts$n_pairs

    # Scaled U-statistic means
    N_bar  <- (ts$C - ts$D) / n_pairs         # = \u03c4_a (Kendall's \u03c4_a)
    Qx_bar <- ts$Q_x / n_pairs                 # fraction not tied on X
    Qy_bar <- ts$Q_y / n_pairs                 # fraction not tied on Y

    eps <- .Machine$double.eps
    if (Qx_bar < eps || Qy_bar < eps)
        return(list(SE=NA_real_, z_se=NA_real_, g=NULL, S3=NULL,
                    h1_N=h1s$h1_N, h1_Qx=h1s$h1_Qx, h1_Qy=h1s$h1_Qy))

    # Gradient of \u03c4_b = N/sqrt(Q_x\u00b7Q_y)
    QxQy_sqrt <- sqrt(Qx_bar * Qy_bar)
    g <- c(
        g_N  =  1 / QxQy_sqrt,              # \u2202\u03c4_b/\u2202N
        g_Qx = -tau_b / (2 * Qx_bar),       # \u2202\u03c4_b/\u2202Q_x
        g_Qy = -tau_b / (2 * Qy_bar)        # \u2202\u03c4_b/\u2202Q_y
    )

    # Fisher z scale gradient: g_z = g / (1 - \u03c4_b\u00b2)
    g_z <- if (abs(tau_b) < 1 - eps^0.5) g / (1 - tau_b^2)
           else rep(NA_real_, 3)

    # 3\u00d73 Hawkins covariance
    proj3 <- cbind(h1s$h1_N, h1s$h1_Qx, h1s$h1_Qy)
    S3    <- cov(proj3)

    SE   <- sqrt(4 / n * as.vector(t(g)   %*% S3 %*% g))
    z_se <- if (!any(is.na(g_z)))
                sqrt(4 / n * as.vector(t(g_z) %*% S3 %*% g_z))
            else NA_real_

    list(SE = SE, z_se = z_se, g = g, g_z = g_z, S3 = S3,
         h1_N = h1s$h1_N, h1_Qx = h1s$h1_Qx, h1_Qy = h1s$h1_Qy,
         Qx_bar = Qx_bar, Qy_bar = Qy_bar)
}


## == #4  Primary fitting function ==============================================

#' Fit a Kendall's \u03c4_b inference object
#'
#' \u03c4_b is an explicit U-statistic with degree-2 kernel. The Hawkins method
#' uses the Hajek h\u2081 projections to compute an asymptotically exact SE
#' that accounts for the full pair structure, including ties. Stored h\u2081
#' projections enable compare() paired inference \u2014 a capability that exists
#' nowhere else in R or Python.
#'
#' For n > 500, the O(n\u00b2) h\u2081 computation may be slow; use method = "delta"
#' (delta method on the \u03c4_b scale) or method = "bootstrap" for speed.
#'
#' @param x       Numeric vector (or column name if data supplied)
#' @param y       Numeric vector (or column name if data supplied)
#' @param data    Optional data frame; if supplied, x and y are column names
#' @param alpha   Significance level (default 0.05)
#' @param method  "Hawkins" | "Fisher" | "simple" | "bootstrap"
#' @param transform Variance-stabilising transform for CI construction.
#'   \code{"auto"} (default) selects \code{"atanh"} for measures bounded on
#'   minus-1 to 1 and \code{"logit"} for measures bounded on 0 to 1.
#'   \code{"none"} produces raw-scale symmetric CIs.
#' @param ha      Alternative: "two-sided" | "greater" | "less"
#' @param w       Observation weights (not yet supported for Hawkins; reserved)
#' @param n_boot  Bootstrap resamples when method = "bootstrap"
#' @param null_test What the p-value tests. \code{"zero"} (default): that tau_b
#'   is 0, whether or not x and y are related in some other way; it rejects only
#'   if both of the next two do. \code{"Hawkins"}: the same hypothesis from the
#'   Hawkins SE alone, with a t(n - 2) cutoff; too eager in small samples and with
#'   lopsided categories. \code{"independence"}: that x and y are unrelated.
#'   With \code{method = "delta"} only \code{"independence"} is available.
#' @return A \code{corr_fit} object with measure = "tau_b"
#' @export
corr_tau_b <- function(x,
                        y       = NULL,
                        data    = NULL,
                        alpha   = 0.05,
                        method  = c("auto","delta","Hawkins","bootstrap"),
                        transform = c("auto","atanh","logit","none"),
                        ha      = c("two-sided","greater","less"),
                        w       = NULL,
                        n_boot  = 2000L,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05,
                         null_test = c("zero", "Hawkins", "independence")) {
    method <- match.arg(method)
    null_given <- !missing(null_test)
    null_test  <- match.arg(null_test)
    # [0.31.30] OPEN-12: "auto" was declared in match.arg() and never
    # resolved, so .method came back as the literal string "auto" and
    # .se as NA -- the documented default was non-functional. Phase P
    # could not have found this: .fit_method_guard() forced these
    # measures to delta, so the harness never called them by default.
    # [0.32.1] B-58: "auto" now resolves to Hawkins, NOT delta. The delta
    # branch below carries a no-ties NULL variance (Kendall 1938 eq. 6) used
    # as a non-null one. On tied data -- tau_b's whole domain -- that SE is
    # too small at the null (coverage .897 against nominal .95) and too large
    # away from it (up to 1.000). The Hawkins gradient is algebraically
    # Cliff & Charlin (1991) eq. (20), a non-null variance computed from the
    # data, and measures 0.99-1.02 against the true sd at every tied cell
    # tested. Cost is the same to within 1% at n = 100: both are dominated by
    # .tau_b_stats, not by the variance. See claude/coding_handoff_20261220.md
    # section 4.8 and claude/patch_draft_tau_variance.md v4.
    if (identical(method, "auto")) method <- "Hawkins"
    transform   <- match.arg(transform)
    .check_retired_method(method, "corr_tau()")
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
        if (is.null(yv)) stop("Supply y as a vector or use data= with column names.",
                              call. = FALSE)
    }

    xv <- as.numeric(xv);  yv <- as.numeric(yv)
    if (length(xv) != length(yv))
        stop("x and y must have the same length.", call. = FALSE)
    n <- length(xv)

    # Remove paired NAs
    ok <- complete.cases(cbind(xv, yv))
    if (sum(ok) < n) {
        warning(n - sum(ok), " NA pairs removed.", call. = FALSE)
        xv <- xv[ok];  yv <- yv[ok];  n <- length(xv)
    }

    if (n < 3L)
        stop("Need at least 3 complete observations for \u03c4_b.", call. = FALSE)

    if (!is.null(w))
        warning("Observation weights not yet supported for \u03c4_b; ignored.",
                call. = FALSE)

    data_hash <- .data_hash(n, rank(xv, ties.method = "first"))

    # -- Point estimate --------------------------------------------------------
    ts <- .tau_b_stats(xv, yv)
    tau_b <- ts$tau_b

    # -- SE path ---------------------------------------------------------------
    se <- NA_real_;  z_se <- NA_real_;  se_null <- NA_real_
    ci_lower <- NA_real_;  ci_upper <- NA_real_
    p_value  <- NA_real_
    h1_N <- h1_Qx <- h1_Qy <- g_vec <- g_z_vec <- S3_mat <- NULL
    Qx_bar <- Qy_bar <- NA_real_

    if (!is.na(tau_b)) {
        if (method == "Hawkins") {
            # h\u2081 computation: O(n\u00b2); warn for large n
            if (n > 500L)
                warning("Hawkins method: O(n\u00b2) h\u2081 computation for n=", n,
                        ". Consider method='Fisher' for speed.", call.=FALSE)
            h1s <- .h1_tau_b(xv, yv)
            hw  <- .hawkins_tau_b(ts, h1s, n)
            se   <- hw$SE;  z_se  <- hw$z_se
            h1_N <- hw$h1_N;  h1_Qx <- hw$h1_Qx;  h1_Qy <- hw$h1_Qy
            g_vec <- hw$g;  g_z_vec <- hw$g_z;  S3_mat <- hw$S3
            Qx_bar <- hw$Qx_bar;  Qy_bar <- hw$Qy_bar

        } else if (method == "delta") {
            # Asymptotic SE for Kendall's \u03c4_b (Noether 1955 no-ties formula).
            # Var(\u03c4_b) \u2248 2(2n+5) / (9n(n-1))
            # This equals Var(\u03c4_a) exactly when there are no ties and approximates
            # Var(\u03c4_b) for moderate ties. For heavy ties, use method = "Hawkins".
            v_tau_b <- (2 * (2*n + 5)) / (9 * n * (n - 1))
            se   <- sqrt(max(0, v_tau_b))
            z_se <- if (!is.na(se) && se > 0 && abs(tau_b) < 1)
                        se / (1 - tau_b^2) else NA_real_

        } else if (method == "bootstrap") {
            boot_est <- replicate(as.integer(n_boot), {
                idx <- sample(n, replace = TRUE)
                tryCatch(cor(xv[idx], yv[idx], method="kendall"),
                         error=function(e) NA_real_)
            })
            valid <- boot_est[!is.na(boot_est)]
            se    <- sd(valid)
            z_se  <- if (!is.na(se) && abs(tau_b)<1) se/(1-tau_b^2) else NA_real_
        }

        # -- Null SE, for the p-value only ------------------------------------
        # [0.32.1] B-58. The in-fit p-value tests H0: tau_b = 0, so the SE
        # it needs is the SE AT tau = 0, under ties -- not the SE at the
        # estimate. O(1) given the margins, so this costs nothing.
        v_null  <- .var_taub_null(xv, yv)
        se_null <- if (is.na(v_null)) NA_real_ else sqrt(max(0, v_null))

        # -- CI (Fisher z preferred) ------------------------------------------
        if (!is.na(z_se) && z_se > 0 && abs(tau_b) < 1) {
            za2      <- qnorm(1 - alpha/2)
            z_tau    <- atanh(tau_b)
            ci_lower <- tanh(z_tau - za2 * z_se)
            ci_upper <- tanh(z_tau + za2 * z_se)
        } else if (!is.na(se) && se > 0) {
            # Fallback: symmetric CI
            za2      <- qnorm(1 - alpha/2)
            ci_lower <- tau_b - za2 * se
            ci_upper <- tau_b + za2 * se
        }

        # -- p-value for H0: tau_b = 0 ----------------------------------------
        # [0.32.6] B-112: see .taub_zero_test(). method = "delta" has only an SE
        # that assumes independence, so it can only test independence. The CI
        # above always uses the SE at the estimate.
        if (method == "delta") {
            if (null_given && null_test != "independence")
                warning("method = 'delta' assumes independence, so the p-value ",
                        "tests independence. Use method = 'Hawkins' to test ",
                        "tau_b = 0.", call. = FALSE)
            null_test <- "independence"
        }
        p_value <- .taub_zero_test(tau_b, se, se_null, n, ha, null_test)$p
    }

    # -- G: all-ties warning (fire regardless of warn)
    if (!is.null(se) && !is.na(se) && se == 0)
        warning("All observations in one category or all pairs tied: ",
                "rank-based CI is undefined (G_all_ties).", call. = FALSE)

    # -- Assemble corr_fit -----------------------------------------------------
    fit <- new_corr_fit(
        .estimate  = tau_b,
        .measure   = "tau_b",
        .estimand  = "tau_b",
        .method    = method,
        .n         = n,
        .n_eff     = as.numeric(n),
        .alpha     = alpha,
        .se        = se,
        .z_se      = z_se,
        .z_transform  = "atanh",
        .p_value   = p_value,
        .se_null   = se_null,   # [0.32.1] B-58: SE at tau_b = 0, ties included
        .ci_lower  = ci_lower,
        .ci_upper  = ci_upper,
        # Hawkins projections (NULL for Fisher/simple/bootstrap)
        .h1_A      = h1_N,      # numerator h\u2081       \u2192 maps to MCC .h1_A
        .h1_B      = h1_Qx,     # denominator-X h\u2081   \u2192 maps to MCC .h1_B (H)
        .h1_C      = h1_Qy,     # denominator-Y h\u2081   \u2192 maps to MCC .h1_C (G)
        # Store Q values as .G/.H so .paired_hawkins() gradient is correct
        # Mapping: MCC G=1-\u03a3t\u00b2  \u2194  \u03c4_b Q_y;  MCC H=1-\u03a3p\u00b2  \u2194  \u03c4_b Q_x
        # Note: MCC g_F = 1/(2\u00b7\u221a(GH)); \u03c4_b g_N = 1/\u221a(Qx\u00b7Qy) = 2\u00b7g_F at G=Qy,H=Qx
        # The factor-of-2 difference is absorbed by the h\u2081 scaling convention
        .G         = Qy_bar,    # Q_y (denominator Y)
        .H         = Qx_bar,    # Q_x (denominator X)
        .data_hash = data_hash
    )
    # Store \u03c4_b-specific extras
    fit$.null_test <- null_test
    fit$.C       <- ts$C;    fit$.D     <- ts$D
    fit$.T_x     <- ts$T_x;  fit$.T_y   <- ts$T_y;  fit$.T_xy <- ts$T_xy
    fit$.Q_x     <- ts$Q_x;  fit$.Q_y   <- ts$Q_y
    fit$.n_pairs <- ts$n_pairs
    fit$.Qx_bar  <- Qx_bar;  fit$.Qy_bar <- Qy_bar
    fit$.g_hawk  <- g_vec;  fit$.g_z_hawk <- g_z_vec
    fit$.S3      <- S3_mat
    fit$.tau_a   <- (ts$C - ts$D) / ts$n_pairs   # Kendall's \u03c4_a for reference
    # Raw vectors \u2014 used by breakdown.corr_fit(type = "threshold") in session 3.1
    fit$.margins <- .obs_margins(xv, yv)   # [0.32.2] planning input for power()/size()
    fit$.xv      <- xv
    fit$.yv      <- yv
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = NULL,
                           alpha_asm  = alpha_assumptions)
}


## == #5  Inference overrides ===================================================

#' Power for Kendall's \u03c4_b (Fisher z approximation)
#'
#' The asymptotic distribution of atanh(\u03c4_b) is approximately normal with
#' SE \u2248 sqrt((2(2n+5)) / (9n(n-1))) \u2014 analogous to 1/sqrt(n-3) for Pearson r.
#' This gives the Fisher z power formula with an adjusted df correction.
#'
#' @noRd
power.corr_fit <- function(x, n = NULL, r0 = 0, r1 = NULL, alpha = NULL,
                            scale = NULL,
                            ha    = c("two-sided","greater","less"),
                            ...) {
    scale     <- match.arg(scale, c("Fisher","simple"))
    ha        <- match.arg(ha)
    alpha_use <- alpha %||% x$.alpha %||% 0.05
    r1_use    <- r1    %||% x$.estimate
    n_use     <- n     %||% x$.n

    # [0.32.2] tau_b, tau_c and somers_d are handled in
    # 04d_corrInfer_tau_planning.R, which wraps this function.

    # -- Cram\u00e9r's V: chi\u00b2 path -------------------------------------------------
    if (identical(x$.measure, "cramers_v")) {
        if (is.null(r1_use)||is.na(r1_use))
            stop("power(): provide r1.", call.=FALSE)
        df  <- x$.df_chi  %||% 1L
        md  <- x$.min_dim %||% 1L
        ncp <- n_use * r1_use^2 * md
        crit <- qchisq(1 - alpha_use, df)
        pwr  <- pchisq(crit, df, ncp=ncp, lower.tail=FALSE)
        return(structure(list(power=pwr,n=n_use,r0=0,r1=r1_use,
                              alpha=alpha_use,scale="chi2_ncp",ha=ha,
                              measure="cramers_v",estimand=x$.estimand,
                              variance_src="chi2_ncp",df=df),
                         class="corr_power"))
    }

    # -- MCC: variance-based path (OPEN-25) ------------------------------------
    if (identical(x$.measure, "mcc") && !is.null(x$.dphi)) {
        # OPEN-25 defect 2: this previously read `vv$V_simple` / `vv$V_Fisher`
        # from `.mcc_var_from_fit()`, which returns a NUMERIC SCALAR, not a list.
        # `$` on an atomic vector is an error in R; it never raised only because
        # `.compute_power_exact()` was a stub that never forced either argument.
        # Fix the contract FIRST -- fixing the stub alone makes power() error on
        # every mcc fit.
        # NOTE: do NOT route this through .compute_power_from_V(). That helper
        # forms SE = sqrt(V/n) on the ORIGINAL scale and then divides an atanh()
        # numerator by it, with no (1 - r^2) Jacobian -- the OPEN-22 scale
        # mismatch. V here is the asymptotic variance of MCC on the original
        # scale, so the Fisher-scale SE is SE/(1 - r1^2).
        V    <- .mcc_var_from_fit(x)
        r1_u <- r1_use;  r0_u <- r0
        pwr  <- .mcc_power_from_V(V, n_use, r0_u, r1_u, alpha_use, ha)
        vsrc <- "mcc_delta"
        if (is.na(pwr)) {
            # Honest fallback: name the arithmetic that ran, not the branch taken.
            za2   <- qnorm(1-alpha_use/if(ha=="two-sided")2 else 1)
            delta <- abs(atanh(r1_u)-atanh(r0_u))*sqrt(pmax(n_use-3,1))
            pwr   <- switch(ha,"two-sided"=pnorm(delta-za2)+pnorm(-delta-za2),
                            pnorm(delta-za2))
            vsrc  <- "Fisher_z_approx"
        }
        return(structure(list(power=pwr,n=n_use,r0=r0,r1=r1_use,
                              alpha=alpha_use,scale=scale,ha=ha,
                              measure=x$.measure,estimand=x$.estimand,
                              variance_src=vsrc),
                         class="corr_power"))
    }

    # -- Generic Fisher z ------------------------------------------------------
    za2   <- qnorm(1-alpha_use/if(ha=="two-sided")2 else 1)
    delta <- abs(atanh(r1_use)-atanh(r0))*sqrt(pmax(n_use-3,1))
    pwr   <- switch(ha,"two-sided"=pnorm(delta-za2)+pnorm(-delta-za2),
                    pnorm(delta-za2))
    structure(list(power=pwr,n=n_use,r0=r0,r1=r1_use,
                   alpha=alpha_use,scale=scale,ha=ha,
                   measure=x$.measure,estimand=x$.estimand,
                   variance_src="Fisher_z_approx"),
              class="corr_power")
}

#' Required sample size for Kendall's \u03c4_b test
#'
#' @noRd
size.corr_fit <- function(x, power=0.80, r0=0, r1=NULL, alpha=NULL,
                           scale = NULL,
                           ha=c("two-sided","greater","less"), ...) {
    scale     <- match.arg(scale, c("Fisher","simple"))
    ha        <- match.arg(ha)
    alpha_use <- alpha %||% x$.alpha %||% 0.05
    r1_use    <- r1    %||% x$.estimate

    # Cram\u00e9r's V
    if (identical(x$.measure, "cramers_v")) {
        df<-x$.df_chi%||%1L; md<-x$.min_dim%||%1L
        pf<-function(n_try){
            ncp<-n_try*r1_use^2*md; crit<-qchisq(1-alpha_use,df)
            pchisq(crit,df,ncp=ncp,lower.tail=FALSE) }
        n_lo<-2L; n_hi<-10L
        for(i in seq_len(30)){if(pf(n_hi)>=power)break; n_hi<-n_hi*2L}
        for(i in seq_len(60)){
            nm<-as.integer((n_lo+n_hi)/2)
            if(pf(nm)<power)n_lo<-nm else n_hi<-nm
            if(n_hi-n_lo<=1L)break }
        return(structure(list(n=n_hi,power=power,power_achieved=pf(n_hi),
                              r0=0,r1=r1_use,alpha=alpha_use,
                              scale="chi2_ncp",ha=ha,
                              measure="cramers_v",estimand=x$.estimand,
                              variance_src="chi2_ncp",df=df),class="corr_size"))
    }

    # MCC: variance-based path (OPEN-25) -- same broken contract as power()
    if (identical(x$.measure, "mcc") && !is.null(x$.dphi)) {
        V <-suppressWarnings(.mcc_var_from_fit(x))   # NUMERIC SCALAR, not a list
        pf<-function(n_try) .mcc_power_from_V(V,n_try,r0,r1_use,alpha_use,ha)
        n_lo<-2L; n_hi<-10L
        for(i in seq_len(30)){p<-pf(n_hi); if(is.na(p)||p>=power)break;n_hi<-n_hi*2L}
        for(i in seq_len(60)){
            nm<-as.integer((n_lo+n_hi)/2)
            p<-pf(nm); if(is.na(p)||p<power)n_lo<-nm else n_hi<-nm
            if(n_hi-n_lo<=1L)break }
        return(structure(list(n=n_hi,power=power,power_achieved=pf(n_hi),
                              r0=r0,r1=r1_use,alpha=alpha_use,
                              scale=scale,ha=ha,
                              measure=x$.measure,estimand=x$.estimand,
                              variance_src="mcc_delta"),class="corr_size"))
    }

    # Generic
    za2<-qnorm(1-alpha_use/if(ha=="two-sided")2 else 1); zb<-qnorm(power)
    zdiff<-abs(atanh(r1_use)-atanh(r0))
    n_req<-ceiling(((za2+zb)/zdiff)^2+3)
    structure(list(n=n_req,power=power,power_achieved=power,r0=r0,r1=r1_use,
                   alpha=alpha_use,scale=scale,ha=ha,
                   measure=x$.measure,estimand=x$.estimand,
                   variance_src="Fisher_z_approx"),class="corr_size")
}


## ============================================================================
## SESSION 2.8  Kendall's \u03c4_c (Stuart) + Weighted Rank Correlations
## ============================================================================
##
## Extends corrInfer_tau.R (session 2.5) with:
##
##   \u03c4_c (Stuart's \u03c4_c):
##     Correction for non-square r\u00d7c ordinal tables.
##     \u03c4_c = 2m(C\u2212D) / (n\u00b2(m\u22121))   where m = min(r, c).
##     Novel delta-method SE via \u2202\u03c4_c/\u2202\u03c0_{kl} on the multinomial probability
##     matrix \u2014 more precise than the approximate Noether SE used by DescTools
##     (which ignores the table-dimension scaling in the SE derivation).
##     Per-observation influence scores stored in .h1_A for compare() paired.
##
##   Weighted \u03c4_b (and IPW):
##     Observation-level weights w_i applied to concordant/discordant counts.
##     Sandwich SE: SE = sqrt(\u03a3_i w_i\u00b2 \u03c8_i\u00b2) / W_pairs
##     where \u03c8_i is the per-observation Hoeffding linearized score.
##     IPW enters as a special case via weights= argument.
##     Reduces to sqrt(4/n \u00b7 g'Sg) when all w_i = 1 (session 2.5 formula).
##
##   compare() paired:
##     \u03c4_c:   via stored per-observation influence scores IF_i = g_{x_i,y_i} \u2212 Ebar[g].
##            SE(\u03c4_c1 \u2212 \u03c4_c2) = sqrt(\u03a3_i (IF_i1 \u2212 IF_i2)\u00b2) / n.
##            Cov(\u03c4_c1, \u03c4_c2) = (1/n\u00b2) \u03a3_i IF_i1 \u00b7 IF_i2.
##     \u03c4_b_w: via stored per-observation \u03c8_i vectors.
##            SE(\u03c4_bw1 \u2212 \u03c4_bw2) = sqrt(\u03a3_i w_i\u00b2 (\u03c8_i1 \u2212 \u03c8_i2)\u00b2) / W_pairs.
##
## Mathematical derivation \u2014 \u2202\u03c4_c/\u2202\u03c0_{kl}:
##
##   A(\u03c0) = \u03a3_{k1<k2, l1, l2} sign(l2\u2212l1) \u00b7 \u03c0_{k1,l1} \u00b7 \u03c0_{k2,l2}
##   \u03c4_c  = 2m/(m\u22121) \u00b7 A(\u03c0)
##
##   \u2202A/\u2202\u03c0_{kl} = [\u03a3_{k'>k, l'} sign(l'\u2212l) \u00b7 \u03c0_{k',l'}]
##               + [\u03a3_{k'<k, l'} sign(l\u2212l') \u00b7 \u03c0_{k',l'}]
##              = UR[k,l] \u2212 UL[k,l] + LL[k,l] \u2212 LR[k,l]
##
##   Quadrant cumulative sums (relative to cell (k,l)):
##     UR[k,l] = \u03a3_{k'>k, l'>l} \u03c0_{k',l'}   (upper-right)
##     UL[k,l] = \u03a3_{k'>k, l'<l} \u03c0_{k',l'}   (upper-left)
##     LL[k,l] = \u03a3_{k'<k, l'<l} \u03c0_{k',l'}   (lower-left)
##     LR[k,l] = \u03a3_{k'<k, l'>l} \u03c0_{k',l'}   (lower-right)
##
##   Per-observation influence score:
##     IF_i = (2m/(m\u22121)) \u00b7 (grad_A[x_i, y_i] \u2212 Ebar[grad_A])
##     SE(\u03c4_c) = sqrt(\u03a3_i IF_i\u00b2) / n
##
## Mathematical derivation \u2014 Sandwich SE for weighted \u03c4_b:
##
##   W = \u03a3_i w_i,   W_pairs = (W\u00b2 \u2212 \u03a3_i w_i\u00b2) / 2
##   h1_N_raw[i]  = \u03a3_{j\u2260i} w_j \u00b7 sign(Xi\u2212Xj)\u00b7sign(Yi\u2212Yj)
##   h1_Qx_raw[i] = \u03a3_{j\u2260i} w_j \u00b7 1{Xi\u2260Xj}
##   h1_Qy_raw[i] = \u03a3_{j\u2260i} w_j \u00b7 1{Yi\u2260Yj}
##   \u03c8_i = g_N \u00b7 h1_N_raw[i] + g_Qx \u00b7 h1_Qx_raw[i] + g_Qy \u00b7 h1_Qy_raw[i]
##   SE_w = sqrt(\u03a3_i w_i\u00b2 \u00b7 \u03c8_i\u00b2) / W_pairs
##
##   Verification: with w_i = 1, h1_N_raw[i] = (n\u22121)\u00b7h1_N[i] (session 2.5),
##   W_pairs = n(n\u22121)/2, and SE_w = sqrt(4/n \u00b7 g'Sg) exactly. (check)
##
## Source order: all previous sessions, then this file (session 2.8 appended).
##
## -- Sections -----------------------------------------------------------------
##   #7   \u03c4_c point estimate         .tau_c_stats()
##   #8   \u03c4_c delta-method SE        .delta_se_tau_c()
##   #9   Weighted \u03c4_b helpers       .tau_b_w_stats() / .h1_tau_b_raw() /
##                                   .hawkins_tau_b_w()
##   #10  Primary fitter: \u03c4_c        corr_tau_c()
##   #11  Updated corr_tau_b()       adds weights support (supersedes #4)
##   #12  Paired compare helpers     .paired_tau_c() / .paired_tau_b_w() /
##                                   .paired_hawkins() redefined
##   #13  power() / size()           tau_c extension (supersedes #5)
##   #14  corr() dispatcher          tau_c added (supersedes #6)
## -----------------------------------------------------------------------------


## == #7  \u03c4_c point estimate ===================================================

#' Compute Kendall's \u03c4_c (Stuart) and concordance components
#'
#' Stuart's \u03c4_c corrects for non-square tables by scaling by 2m/(n\u00b2(m\u22121))
#' rather than the \u03c4_b denominator sqrt(Q_x \u00b7 Q_y). C and D are the same
#' concordant/discordant pair counts used in \u03c4_b; only the denominator
#' differs. Reuses .tau_b_stats() to avoid duplicating the O(n\u00b2) counting.
#'
#' Relationship to \u03c4_b and \u03c4_a:
#'   \u03c4_c = 2m(C\u2212D) / (n\u00b2(m\u22121)) = [m(n\u22121)/(n(m\u22121))] \u00b7 \u03c4_a
#'   As n \u2192 \u221e and m fixed: \u03c4_c \u2192 [m/(m\u22121)] \u00b7 \u03c4_a
#'   When m = 2 (2\u00d7c or r\u00d72 table): \u03c4_c = 2\u00b7\u03c4_a (known upper-bound doubling)
#'   When r = c (square table, no ties): \u03c4_c \u2248 \u03c4_b \u2248 \u03c4_a
#'
#' @param x  Numeric or factor vector (ordinal)
#' @param y  Numeric or factor vector (same length)
#' @return Named list extending .tau_b_stats() with: tau_c, m, r, c_col,
#'         lx, ly (level vectors), xi, yi (integer-coded indices 1..r, 1..c)
#' @noRd
.tau_c_stats <- function(x, y) {
    tb    <- .tau_b_stats(x, y)   # reuse O(n\u00b2) concordance counting
    lx    <- sort(unique(x))
    ly    <- sort(unique(y))
    r     <- length(lx)
    c_col <- length(ly)
    m     <- min(r, c_col)
    n     <- length(x)

    if (any(is.na(c(tb$C, tb$D))))
        return(c(tb, list(tau_c=NA_real_, m=NA_integer_, r=NA_integer_,
                           c_col=NA_integer_, lx=lx, ly=ly, xi=NULL, yi=NULL)))

    tau_c <- if (m >= 2L) 2 * m * (tb$C - tb$D) / (n^2 * (m - 1L))
             else NA_real_

    xi <- match(x, lx)   # integer rank codes 1..r
    yi <- match(y, ly)   # integer rank codes 1..c_col

    c(tb, list(tau_c=tau_c, m=m, r=r, c_col=c_col, lx=lx, ly=ly, xi=xi, yi=yi))
}


## == #8  \u03c4_c delta-method SE ==================================================

#' Compute \u2202\u03c4_c/\u2202\u03c0_{kl} and per-observation influence scores
#'
#' Implements the analytical gradient of \u03c4_c as a smooth function of the r\u00d7c
#' cell probability matrix \u03c0 (multinomial MLE). The gradient is computed via
#' quadrant cumulative sums \u2014 O(n + r\u00b7c), fast after the O(n\u00b2) point estimate.
#'
#' The influence function approach gives:
#'   IF_i(\u03c4_c) = grad_tc[x_i, y_i] \u2212 Ebar[grad_tc]   (centered)
#'   SE(\u03c4_c)  = sqrt(\u03a3_i IF_i\u00b2) / n
#'
#' This is more precise than the approximate Noether SE used by DescTools,
#' which scales the \u03c4_a variance by (2m/(n(m\u22121)))\u00b2 without propagating the
#' table-dimension structure through the multinomial covariance.
#'
#' @param xi     Integer index vector (values 1..r), length n
#' @param yi     Integer index vector (values 1..c_col), length n
#' @param r      Number of distinct x levels
#' @param c_col  Number of distinct y levels
#' @param m      min(r, c_col)
#' @param tau_c  Point estimate (used only for z_se computation)
#' @return List: grad (r\u00d7c gradient matrix), if_scores (n-vector),
#'         se, z_se, mean_g, var_g
#' @noRd
.delta_se_tau_c <- function(xi, yi, r, c_col, m, tau_c) {
    n   <- length(xi)
    eps <- .Machine$double.eps

    # -- Build estimated probability matrix ------------------------------------
    tab <- tabulate(xi + (yi - 1L) * r, nbins = r * c_col)   # fast flat index
    P   <- matrix(tab / n, nrow = r, ncol = c_col)            # r \u00d7 c

    # -- Quadrant cumulative sums ---------------------------------------------
    # P_above[k, l] = \u03a3_{k'>k} P[k', l]  (rows strictly above k)
    # P_below[k, l] = \u03a3_{k'<k} P[k', l]  (rows strictly below k)
    P_cumrow <- apply(P, 2L, cumsum)                              # r \u00d7 c
    col_tot  <- colSums(P)                                        # c-vector
    # P_above[k,l] = \u03a3_{k'>k} P[k',l] \u2014 row-broadcast subtraction (no sweep needed)
    P_above  <- matrix(col_tot, r, c_col, byrow=TRUE) - P_cumrow
    P_below  <- P_cumrow - P

    # Right / left column cumulative sums (strict: excludes the cell itself)
    right_cs <- function(v) { cs <- rev(cumsum(rev(v))); c(cs[-1L], 0) }
    left_cs  <- function(v) { cs <- cumsum(v);           c(0, cs[-length(v)]) }

    # UR[k,l] = \u03a3_{k'>k, l'>l} P[k',l']
    UR <- t(apply(P_above, 1L, right_cs))   # r \u00d7 c
    # UL[k,l] = \u03a3_{k'>k, l'<l} P[k',l']
    UL <- t(apply(P_above, 1L, left_cs))    # r \u00d7 c
    # LR[k,l] = \u03a3_{k'<k, l'>l} P[k',l']
    LR <- t(apply(P_below, 1L, right_cs))   # r \u00d7 c
    # LL[k,l] = \u03a3_{k'<k, l'<l} P[k',l']
    LL <- t(apply(P_below, 1L, left_cs))    # r \u00d7 c

    # -- Gradient -------------------------------------------------------------
    grad_A  <- UR - UL + LL - LR           # \u2202A/\u2202\u03c0_{kl}, r \u00d7 c
    scale   <- 2 * m / (m - 1)
    grad_tc <- scale * grad_A              # \u2202\u03c4_c/\u2202\u03c0_{kl}, r \u00d7 c

    # -- Multinomial delta-method variance -------------------------------------
    # Var(\u03c4_c) = (1/n) \u00b7 Var_\u03c0(grad_tc) = (1/n) \u00b7 [E[g\u00b2] \u2212 (E[g])\u00b2]
    mean_g  <- sum(P * grad_tc)                    # E_\u03c0[grad_tc]
    var_g   <- sum(P * grad_tc^2) - mean_g^2       # Var_\u03c0[grad_tc]
    se      <- sqrt(max(0, var_g / n))

    # Fisher z SE: SE(atanh \u03c4_c) \u2248 se / (1 \u2212 \u03c4_c\u00b2)
    z_se <- if (se > eps && !is.na(tau_c) && abs(tau_c) < 1 - eps^0.5)
                se / (1 - tau_c^2)
            else NA_real_

    # -- Per-observation influence scores (centered) ---------------------------
    # IF_i = grad_tc[x_i, y_i] \u2212 mean_g
    # Property: \u03a3_i IF_i = n \u00b7 (sample mean of grad_tc) \u2212 n \u00b7 mean_g \u2248 0
    # SE = sqrt(\u03a3_i IF_i\u00b2) / n = sqrt(Var_\u03c0(grad_tc) / n) (check)
    if_scores <- grad_tc[cbind(xi, yi)] - mean_g

    list(grad      = grad_tc,
         if_scores = if_scores,
         se        = se,
         z_se      = z_se,
         mean_g    = mean_g,
         var_g     = var_g,
         P         = P)
}


## == #9  Weighted \u03c4_b helpers ==================================================

#' Weighted concordance statistics for Kendall's \u03c4_b
#'
#' Computes weighted concordant/discordant pair counts. Each pair (i,j)
#' contributes weight w_i\u00b7w_j to C_w, D_w, Q_xw, Q_yw. The effective
#' denominator is W_pairs = (W\u00b2 \u2212 \u03a3 w_i\u00b2)/2 where W = \u03a3 w_i.
#'
#' Weighted \u03c4_b: \u03c4_bw = (C_w \u2212 D_w) / sqrt(Q_xw \u00b7 Q_yw)
#'
#' @param x  Numeric vector
#' @param y  Numeric vector (same length)
#' @param w  Positive weight vector (same length; pre-normalized to mean 1)
#' @return Named list: tau_b, C, D, Q_x, Q_y, N_w, W, W_pairs, Qx_bar, Qy_bar
#' @noRd
.tau_b_w_stats <- function(x, y, w) {
    n       <- length(x)
    W       <- sum(w)
    W_pairs <- (W^2 - sum(w^2)) / 2

    C_w <- 0;  D_w <- 0;  Qx_w <- 0;  Qy_w <- 0
    for (i in seq_len(n - 1L)) {
        wi <- w[i]
        for (j in (i + 1L):n) {
            wij <- wi * w[j]
            dx  <- sign(x[j] - x[i])
            dy  <- sign(y[j] - y[i])
            if (dx == 0 && dy == 0) next
            if (dx != 0) Qx_w <- Qx_w + wij
            if (dy != 0) Qy_w <- Qy_w + wij
            if (dx == 0 || dy == 0) next
            if (dx == dy) C_w <- C_w + wij else D_w <- D_w + wij
        }
    }

    N_w    <- C_w - D_w
    tau_bw <- if (Qx_w > 0 && Qy_w > 0) N_w / sqrt(Qx_w * Qy_w) else NA_real_

    list(tau_b   = tau_bw,
         C       = C_w,   D = D_w,
         Q_x     = Qx_w,  Q_y = Qy_w,
         N_w     = N_w,
         W       = W,     W_pairs = W_pairs,
         Qx_bar  = if (W_pairs > 0) Qx_w / W_pairs else NA_real_,
         Qy_bar  = if (W_pairs > 0) Qy_w / W_pairs else NA_real_,
         n_pairs = W_pairs)
}


#' Raw (unscaled) h\u2081 Hajek projections for weighted \u03c4_b
#'
#' For each observation i, computes:
#'   h1_N_raw[i]  = \u03a3_{j\u2260i} w_j \u00b7 sign(Xi\u2212Xj)\u00b7sign(Yi\u2212Yj)
#'   h1_Qx_raw[i] = \u03a3_{j\u2260i} w_j \u00b7 1{Xi\u2260Xj}
#'   h1_Qy_raw[i] = \u03a3_{j\u2260i} w_j \u00b7 1{Yi\u2260Yj}
#'
#' "Raw" means the w_j sum is not divided by any normalizing constant.
#' Relationship to session 2.5 (unweighted w_j = 1):
#'   h1_N_raw[i] = (n\u22121) \u00b7 h1_N[i]  (session 2.5, w=1)
#' This factor is compensated by W_pairs in the SE denominator.
#'
#' Complexity: O(n\u00b2). Use method = "bootstrap" for n > 500.
#'
#' @param x  Numeric vector (length n)
#' @param y  Numeric vector (length n)
#' @param w  Weight vector (length n; use rep(1, n) for the unweighted formula)
#' @return List: h1_N, h1_Qx, h1_Qy (each n-vector; raw scale)
#' @noRd
.h1_tau_b_raw <- function(x, y, w) {
    n     <- length(x)
    h1_N  <- numeric(n)
    h1_Qx <- numeric(n)
    h1_Qy <- numeric(n)

    for (i in seq_len(n)) {
        sx_i    <- sign(x - x[i])
        sy_i    <- sign(y - y[i])
        sx_i[i] <- 0;  sy_i[i] <- 0   # exclude self
        h1_N[i]  <- sum(w * sx_i * sy_i)
        h1_Qx[i] <- sum(w * (sx_i != 0))
        h1_Qy[i] <- sum(w * (sy_i != 0))
    }
    list(h1_N = h1_N, h1_Qx = h1_Qx, h1_Qy = h1_Qy)
}


#' Sandwich SE for weighted Kendall's \u03c4_b
#'
#' Applies the Hoeffding-Hajek linearization for weighted U-statistics:
#'   \u03c8_i = g_N \u00b7 h1_N_raw[i] + g_Qx \u00b7 h1_Qx_raw[i] + g_Qy \u00b7 h1_Qy_raw[i]
#'   SE_w = sqrt(\u03a3_i w_i\u00b2 \u00b7 \u03c8_i\u00b2) / W_pairs
#'
#' Verification (w_i = 1): h1_N_raw[i] = (n\u22121)\u00b7h1_N[i], W_pairs = n(n\u22121)/2,
#'   SE_w = (n\u22121)\u00b7sqrt(\u03a3_i (g^T h1_i)\u00b2) / (n(n\u22121)/2)
#'        = 2/n \u00b7 sqrt(\u03a3_i (g^T h1_i)\u00b2)
#'        = sqrt(4/n \u00b7 g'Sg)  (check)  (session 2.5 formula)
#'
#' The Fisher z SE uses z_se = SE_w / (1 \u2212 \u03c4_bw\u00b2).
#'
#' @param ts_w   Output of .tau_b_w_stats()
#' @param h1r    Output of .h1_tau_b_raw()
#' @param w      Weight vector (same used in .tau_b_w_stats())
#' @return List: SE, z_se, g (3-gradient), psi (n-vector of linearized scores)
#' @noRd
.hawkins_tau_b_w <- function(ts_w, h1r, w) {
    tau_bw  <- ts_w$tau_b
    Qx_bar  <- ts_w$Qx_bar
    Qy_bar  <- ts_w$Qy_bar
    W_pairs <- ts_w$W_pairs
    eps     <- .Machine$double.eps

    if (is.na(tau_bw) || is.na(Qx_bar) || Qx_bar < eps || Qy_bar < eps ||
        W_pairs <= 0)
        return(list(SE=NA_real_, z_se=NA_real_, g=NULL, psi=NULL))

    # Gradient of \u03c4_bw = N_w/sqrt(Q_xw\u00b7Q_yw) w.r.t. (N_w, Q_xw, Q_yw)
    g <- c(
        g_N  =  1 / sqrt(Qx_bar * Qy_bar),   # \u2202\u03c4_bw/\u2202N_w
        g_Qx = -tau_bw / (2 * Qx_bar),        # \u2202\u03c4_bw/\u2202Q_xw
        g_Qy = -tau_bw / (2 * Qy_bar)         # \u2202\u03c4_bw/\u2202Q_yw
    )

    # Linearized per-observation score
    psi <- g["g_N"] * h1r$h1_N + g["g_Qx"] * h1r$h1_Qx + g["g_Qy"] * h1r$h1_Qy

    # Sandwich SE: sqrt(\u03a3_i w_i\u00b2 \u03c8_i\u00b2) / W_pairs
    SE   <- sqrt(sum(w^2 * psi^2)) / W_pairs
    z_se <- if (!is.na(SE) && SE > eps && abs(tau_bw) < 1 - eps^0.5)
                SE / (1 - tau_bw^2)
            else NA_real_

    list(SE = SE, z_se = z_se, g = g, psi = psi)
}


## == #10  Primary fitter: corr_tau_c() ========================================

#' Fit a Kendall's \u03c4_c (Stuart) inference object
#'
#' Stuart's \u03c4_c is the appropriate concordance correlation for non-square
#' r\u00d7c ordinal tables. It corrects \u03c4_a for the maximum achievable correlation
#' given the table dimensions:
#'   \u03c4_c = 2m(C\u2212D) / (n\u00b2(m\u22121)),   m = min(r, c)
#'
#' When r = c (square table with no ties), \u03c4_c \u2248 \u03c4_b. When m = 2 (one
#' dimension is binary), \u03c4_c = 2\u00b7\u03c4_a \u2014 the factor-of-2 correction is
#' substantial.
#'
#' The delta-method SE (method = "delta") is novel. It differentiates \u03c4_c
#' as a function of the r\u00d7c cell probabilities \u03c0 (multinomial MLE), giving
#' a gradient-based SE that properly accounts for the table-dimension
#' structure. DescTools uses an approximate Noether SE which omits this.
#'
#' Per-observation influence scores are stored in .h1_A. For two fits on the
#' same n subjects (paired design), compare() uses these to compute:
#'   SE(\u03c4_c1 \u2212 \u03c4_c2) = sqrt(\u03a3_i (IF_i1 \u2212 IF_i2)\u00b2) / n
#'   corr12 = \u03a3_i IF_i1 \u00b7 IF_i2 / (||IF1|| \u00b7 ||IF2||)
#'
#' @param x      Ordinal numeric or factor vector (length n)
#' @param y      Ordinal numeric or factor vector (same length)
#' @param data   Optional data frame; x and y then column names
#' @param alpha  Significance level (default 0.05)
#' @param method "delta" (default, analytical gradient SE) | "bootstrap"
#' @param ha     "two-sided" | "greater" | "less"
#' @param n_boot Bootstrap resamples when method = "bootstrap" (default 2000)
#' @param transform Variance-stabilising transform for CI construction.
#'   \code{"auto"} (default) selects \code{"atanh"} for measures bounded
#'   on the range (-1, 1). \code{"none"} produces raw-scale symmetric CIs.

#' @return A \code{corr_fit} object with measure = "tau_c"
#' @export
corr_tau_c <- function(x,
                        y       = NULL,
                        data    = NULL,
                        alpha   = 0.05,
                        method = c("auto","delta","bootstrap"),
                        ha      = c("two-sided","greater","less"),
                        transform = c("auto","atanh","logit","none"),
                           n_boot  = 2000L,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    method <- match.arg(method)
    # [0.31.31] OPEN-12: "auto" was not even DECLARED, so the default corr() call ERRORED.
    # tau_c declared NO "auto" at all, so the DEFAULT corr() call -- which passes method = "auto" -- ERRORED outright rather than returning NA.
    if (identical(method, "auto")) method <- "delta"
    ha     <- match.arg(ha)

    # -- Parse inputs ----------------------------------------------------------
    if (!is.null(data)) {
        if (!is.character(x) || !is.character(y))
            stop("When 'data' is supplied, x and y must be column names.",
                 call.=FALSE)
        xv <- data[[x]];  yv <- data[[y]]
        if (is.null(xv)) stop("Column '", x, "' not found.", call.=FALSE)
        if (is.null(yv)) stop("Column '", y, "' not found.", call.=FALSE)
    } else {
        xv <- x;  yv <- y
        if (is.null(yv))
            stop("Supply y as a vector or use data= with column names.",
                 call.=FALSE)
    }

    # Preserve ordinal structure; convert factors via their integer codes
    if (is.factor(xv)) xv <- as.integer(xv) else xv <- as.numeric(xv)
    if (is.factor(yv)) yv <- as.integer(yv) else yv <- as.numeric(yv)

    n  <- length(xv)
    ok <- complete.cases(cbind(xv, yv))
    if (sum(ok) < n) {
        warning(n - sum(ok), " NA pairs removed.", call.=FALSE)
        xv <- xv[ok];  yv <- yv[ok];  n <- length(xv)
    }
    if (n < 3L)
        stop("Need at least 3 complete observations for \u03c4_c.", call.=FALSE)

    data_hash <- .data_hash(n, rank(xv, ties.method="first"))

    # -- Point estimate --------------------------------------------------------
    ts    <- .tau_c_stats(xv, yv)
    tau_c <- ts$tau_c
    r     <- ts$r;  c_col <- ts$c_col;  m <- ts$m

    if (!is.na(tau_c) && m < 2L)
        stop("\u03c4_c requires at least 2 distinct levels in both x and y.",
             call.=FALSE)

    # -- SE path ---------------------------------------------------------------
    se <- NA_real_;  z_se <- NA_real_
    ci_lower <- NA_real_;  ci_upper <- NA_real_
    p_value  <- NA_real_
    if_scores <- NULL;  grad_mat <- NULL

    if (!is.na(tau_c)) {
        if (method == "delta") {
            dm        <- .delta_se_tau_c(ts$xi, ts$yi, r, c_col, m, tau_c)
            se        <- dm$se
            z_se      <- dm$z_se
            if_scores <- dm$if_scores
            grad_mat  <- dm$grad
        } else {  # bootstrap
            boot_est <- replicate(as.integer(n_boot), {
                idx <- sample(n, replace=TRUE)
                tryCatch({
                    tb2 <- .tau_b_stats(xv[idx], yv[idx])
                    lx2 <- sort(unique(xv[idx]));  ly2 <- sort(unique(yv[idx]))
                    r2  <- length(lx2);  c2 <- length(ly2);  m2 <- min(r2, c2)
                    if (m2 < 2L || is.na(tb2$C)) return(NA_real_)
                    2 * m2 * (tb2$C - tb2$D) / (length(idx)^2 * (m2 - 1L))
                }, error=function(e) NA_real_)
            })
            valid <- boot_est[!is.na(boot_est)]
            se    <- if (length(valid) > 1L) sd(valid) else NA_real_
            z_se  <- if (!is.na(se) && se > 0 && abs(tau_c) < 1)
                         se / (1 - tau_c^2)
                     else NA_real_
        }
    }

    # -- CI and p-value --------------------------------------------------------
    if (!is.na(z_se) && z_se > 0 && abs(tau_c) < 1) {
        za2      <- qnorm(1 - alpha/2)
        z_tc     <- atanh(tau_c)
        ci_lower <- tanh(z_tc - za2 * z_se)
        ci_upper <- tanh(z_tc + za2 * z_se)
        p_value  <- switch(ha,
            "two-sided" = 2 * pnorm(-abs(z_tc) / z_se),
            "greater"   = pnorm(z_tc / z_se, lower.tail=FALSE),
            "less"      = pnorm(z_tc / z_se, lower.tail=TRUE))
    } else if (!is.na(se) && se > 0) {
        za2      <- qnorm(1 - alpha/2)
        ci_lower <- tau_c - za2 * se
        ci_upper <- tau_c + za2 * se
        p_value  <- switch(ha,
            "two-sided" = 2 * pnorm(-abs(tau_c) / se),
            "greater"   = pnorm(tau_c / se, lower.tail=FALSE),
            "less"      = pnorm(tau_c / se, lower.tail=TRUE))
    }

    # -- Assemble corr_fit -----------------------------------------------------
    fit <- new_corr_fit(
        .estimate  = tau_c,
        .measure   = "tau_c",
        .estimand  = "tau_c",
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
        # Influence scores in .h1_A \u2014 enable compare() paired via #12 dispatch
        .h1_A      = if_scores,   # n-vector: IF_i = g[x_i,y_i] \u2212 Ebar[g]
        .h1_B      = NULL,        # not applicable to \u03c4_c (no Q_x decomp)
        .h1_C      = NULL,
        .data_hash = data_hash
    )
    fit$.r      <- r;     fit$.c_col <- c_col;  fit$.m <- m
    fit$.xv     <- xv;    fit$.yv    <- yv       # [0.32.22] for test(null = )
    fit$.margins <- .obs_margins(xv, yv)   # [0.32.2] planning input for power()/size()
    fit$.C      <- ts$C;  fit$.D     <- ts$D
    fit$.tau_a  <- (ts$C - ts$D) / ts$n_pairs   # reference: Kendall's \u03c4_a
    fit$.tau_b  <- ts$tau_b                       # reference: \u03c4_b on same data
    fit$.grad   <- grad_mat                       # r\u00d7c gradient (NULL if bootstrap)
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = NULL,
                           alpha_asm  = alpha_assumptions)
}


## == #11  corr_tau_b() \u2014 session 2.8: adds weights support ===================
##
## Captures the session 2.5 implementation under .corr_tau_b_2_5, then
## redefines corr_tau_b() to route unweighted calls to the original and
## weighted calls to the new sandwich path. In R, the last definition of a
## function takes effect at call time; the session 2.5 code is preserved
## intact and not duplicated.

{
    .corr_tau_b_2_5 <- corr_tau_b   # save session 2.5 implementation

    # @param w  Optional positive weight vector (length n). NULL = unweighted
    #           (routes to session 2.5 implementation unchanged).
    #           Weights are internally normalized to mean 1 for numerical
    #' @export
    corr_tau_b <- function(x,
                            y      = NULL,
                            data   = NULL,
                            alpha  = 0.05,
                            method = c("auto","delta","Hawkins","bootstrap"),
                            ha     = c("two-sided","greater","less"),
                            transform = c("auto","atanh","logit","none"),
                            w      = NULL,
                            n_boot = 2000L,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05,
                            null_test = c("zero", "Hawkins", "independence")) {
        method <- match.arg(method)
        null_given <- !missing(null_test)
        null_test  <- match.arg(null_test)
        ha     <- match.arg(ha)

        # Unweighted: delegate entirely to session 2.5
        if (is.null(w))
            return(if (null_given)
                .corr_tau_b_2_5(x=x, y=y, data=data, alpha=alpha, method=method,
                                ha=ha, w=NULL, n_boot=n_boot, null_test=null_test)
            else
                .corr_tau_b_2_5(x=x, y=y, data=data, alpha=alpha, method=method,
                                ha=ha, w=NULL, n_boot=n_boot))
        if (null_given)
            warning("null_test = is not available with weights; ignored.",
                    call.=FALSE)

        # -- Weighted path -----------------------------------------------------
        # Parse data / column names
        if (!is.null(data)) {
            if (!is.character(x) || !is.character(y))
                stop("When 'data' is supplied, x and y must be column names.",
                     call.=FALSE)
            xv <- data[[x]];  yv <- data[[y]]
            if (is.null(xv)) stop("Column '", x, "' not found.", call.=FALSE)
            if (is.null(yv)) stop("Column '", y, "' not found.", call.=FALSE)
            if (is.character(w)) w <- data[[w]]
        } else {
            xv <- x;  yv <- y
            if (is.null(yv))
                stop("Supply y as vector or use data= with column names.",
                     call.=FALSE)
        }
        xv <- as.numeric(xv);  yv <- as.numeric(yv);  w <- as.numeric(w)
        n  <- length(xv)
        if (length(w) != n)
            stop("w must have the same length as x.", call.=FALSE)

        ok <- complete.cases(cbind(xv, yv)) & !is.na(w) & (w > 0)
        if (sum(ok) < n) {
            warning(n - sum(ok),
                    " observations removed (NA or non-positive weight).",
                    call.=FALSE)
            xv <- xv[ok];  yv <- yv[ok];  w <- w[ok];  n <- length(xv)
        }
        if (n < 3L)
            stop("Need at least 3 complete weighted observations.", call.=FALSE)

        # Normalize weights to mean 1 (stabilizes numerics; preserves \u03c4_bw)
        w <- w / mean(w)

        data_hash <- .data_hash(n, rank(xv, ties.method="first"))

        # -- Weighted point estimate -------------------------------------------
        ts_w   <- .tau_b_w_stats(xv, yv, w)
        tau_bw <- ts_w$tau_b

        se <- NA_real_;  z_se <- NA_real_
        ci_lower <- NA_real_;  ci_upper <- NA_real_
        p_value  <- NA_real_
        psi_vec  <- NULL;  g_vec <- NULL
        h1_A_w <- h1_B_w <- h1_C_w <- NULL

        if (!is.na(tau_bw)) {
            if (method != "bootstrap") {
                if (n > 500L)
                    warning("Weighted Hawkins: O(n\u00b2) computation for n=", n,
                            ". Consider method = 'bootstrap'.", call.=FALSE)
                h1r    <- .h1_tau_b_raw(xv, yv, w)
                hw_w   <- .hawkins_tau_b_w(ts_w, h1r, w)
                se      <- hw_w$SE;  z_se <- hw_w$z_se
                psi_vec <- hw_w$psi;  g_vec <- hw_w$g
                # Store w * raw projections for potential external use;
                # compare() paired uses .psi directly (#12 .paired_tau_b_w)
                h1_A_w  <- w * h1r$h1_N
                h1_B_w  <- w * h1r$h1_Qx
                h1_C_w  <- w * h1r$h1_Qy
            } else {
                boot_est <- replicate(as.integer(n_boot), {
                    idx <- sample(n, replace=TRUE)
                    ww  <- w[idx] / mean(w[idx])
                    tryCatch(.tau_b_w_stats(xv[idx], yv[idx], ww)$tau_b,
                             error=function(e) NA_real_)
                })
                valid <- boot_est[!is.na(boot_est)]
                se    <- if (length(valid) > 1L) sd(valid) else NA_real_
                z_se  <- if (!is.na(se) && se > 0 && abs(tau_bw) < 1)
                             se / (1 - tau_bw^2)
                         else NA_real_
            }
        }

        # CI and p-value (Fisher z preferred)
        if (!is.na(z_se) && z_se > 0 && abs(tau_bw) < 1) {
            za2      <- qnorm(1 - alpha/2)
            z_tb     <- atanh(tau_bw)
            ci_lower <- tanh(z_tb - za2 * z_se)
            ci_upper <- tanh(z_tb + za2 * z_se)
            p_value  <- switch(ha,
                "two-sided" = 2 * pnorm(-abs(z_tb) / z_se),
                "greater"   = pnorm(z_tb / z_se, lower.tail=FALSE),
                "less"      = pnorm(z_tb / z_se, lower.tail=TRUE))
        } else if (!is.na(se) && se > 0) {
            za2      <- qnorm(1 - alpha/2)
            ci_lower <- tau_bw - za2 * se
            ci_upper <- tau_bw + za2 * se
            p_value  <- switch(ha,
                "two-sided" = 2 * pnorm(-abs(tau_bw) / se),
                "greater"   = pnorm(tau_bw / se, lower.tail=FALSE),
                "less"      = pnorm(tau_bw / se, lower.tail=TRUE))
        }

        # -- Assemble corr_fit -------------------------------------------------
        n_eff <- ts_w$W^2 / sum(w^2)   # Kish effective n for IPW

        fit <- new_corr_fit(
            .estimate  = tau_bw,
            .measure   = "tau_b",
            .estimand  = "tau_b_w",       # distinguishes weighted from plain
            .method    = if (method == "bootstrap") "bootstrap" else "Hawkins_w",
            .n         = n,
            .n_eff     = n_eff,
            .alpha     = alpha,
            .se        = se,
            .z_se      = z_se,
        .z_transform  = "atanh",
            .p_value   = p_value,
            .ci_lower  = ci_lower,
            .ci_upper  = ci_upper,
            # Weighted h\u2081 projections \u2014 w_i \u00b7 \u03a3_{j\u2260i} w_j K(i,j)
            .h1_A      = h1_A_w,
            .h1_B      = h1_B_w,
            .h1_C      = h1_C_w,
            # Q values on normalized scale (for gradient storage)
            .G         = ts_w$Qy_bar,
            .H         = ts_w$Qx_bar,
            .data_hash = data_hash
        )
        fit$.w        <- w             # normalized weights (for compare())
        fit$.W_pairs  <- ts_w$W_pairs
        fit$.g_hawk   <- g_vec
        fit$.psi      <- psi_vec       # per-observation linearized scores
        fit$.C        <- ts_w$C;  fit$.D  <- ts_w$D
        fit$.Q_x      <- ts_w$Q_x;  fit$.Q_y <- ts_w$Q_y
        fit
    }
}


## == #12  Paired compare helpers for \u03c4_c and weighted \u03c4_b =====================

#' Paired IF-score compare for Kendall's \u03c4_c
#'
#' Both fits must have been computed via corr_tau_c() with method = "delta",
#' storing per-observation influence scores in .h1_A. The SE of the difference
#' follows from the joint CLT on the influence scores:
#'
#'   SE(\u03c4_c1 \u2212 \u03c4_c2) = sqrt(\u03a3_i (IF_i1 \u2212 IF_i2)\u00b2) / n
#'   corr12 = \u03a3_i IF_i1 \u00b7 IF_i2 / (||IF_1|| \u00b7 ||IF_2||)
#'
#' Both measures must share the same n subjects (identical data hash).
#'
#' @param fit1, fit2  corr_fit objects with measure = "tau_c"
#' @param alpha       Significance level
#' @param ha          Alternative hypothesis direction
#' @return Named list matching .paired_hawkins() output format
#' @noRd
.paired_tau_c <- function(fit1, fit2, alpha, ha) {
    n  <- fit1$.n
    if (n != fit2$.n)
        stop("\u03c4_c paired: fit1$.n (", fit1$.n, ") \u2260 fit2$.n (", fit2$.n,
             "). Not the same subjects.", call.=FALSE)
    if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
        stop("\u03c4_c paired: .h1_A (influence scores) missing from one or both ",
             "fits. Refit with method = 'delta'.", call.=FALSE)

    IF1  <- fit1$.h1_A
    IF2  <- fit2$.h1_A
    diff_IF <- IF1 - IF2

    est  <- fit1$.estimate - fit2$.estimate
    SE   <- sqrt(sum(diff_IF^2)) / n

    # Fisher z SE: SE(atanh(\u03c4_c1) \u2212 atanh(\u03c4_c2)) \u2248 SE / (1 \u2212 est\u00b2)
    z_se <- if (!is.na(SE) && SE > 0 && abs(est) < 1)
                SE / (1 - est^2)
            else NA_real_

    za2  <- qnorm(1 - alpha/2)
    p    <- switch(ha,
        "two-sided" = 2 * pnorm(-abs(est) / SE),
        "greater"   = pnorm(est / SE, lower.tail=FALSE),
        "less"      = pnorm(est / SE, lower.tail=TRUE))

    # CI on Fisher z scale (preferred when |est| < 1)
    if (!is.na(z_se) && z_se > 0 && abs(est) < 1) {
        z_est <- atanh(est)
        lo    <- tanh(z_est - za2 * z_se)
        hi    <- tanh(z_est + za2 * z_se)
    } else {
        lo <- est - za2 * SE
        hi <- est + za2 * SE
    }

    # Between-estimate correlation (for diagnostics / Zou CI users)
    norm1  <- sqrt(sum(IF1^2));  norm2 <- sqrt(sum(IF2^2))
    corr12 <- if (norm1 > 0 && norm2 > 0) sum(IF1 * IF2) / (norm1 * norm2)
              else NA_real_

    list(estimate = est,  se = SE,  z_se = z_se,
         p_value  = p,    ci_lower = lo,  ci_upper = hi,
         corr12   = corr12,  method = "IF_paired")
}


#' Paired sandwich compare for weighted Kendall's \u03c4_b
#'
#' Both fits must have been computed via corr_tau_b(w = ...) (session 2.8),
#' storing per-observation linearized scores in .psi and normalized weights
#' in .w. The SE of the weighted difference uses:
#'
#'   \u03c8_diff_i = \u03c8_i1 \u2212 \u03c8_i2
#'   SE(\u03c4_bw1 \u2212 \u03c4_bw2) = sqrt(\u03a3_i w_i\u00b2 \u00b7 \u03c8_diff_i\u00b2) / W_pairs
#'
#' where w and W_pairs are taken from fit1 (both fits should have the same
#' reweighting scheme if the design is truly paired).
#'
#' @param fit1, fit2  corr_fit objects with estimand = "tau_b_w"
#' @param alpha       Significance level
#' @param ha          Alternative hypothesis direction
#' @return Named list matching .paired_hawkins() output format
#' @noRd
.paired_tau_b_w <- function(fit1, fit2, alpha, ha) {
    n <- fit1$.n
    if (n != fit2$.n)
        stop("\u03c4_b weighted paired: fit1$.n \u2260 fit2$.n.", call.=FALSE)
    if (is.null(fit1$.psi) || is.null(fit2$.psi))
        stop("\u03c4_b weighted paired: .psi missing. Refit with method = 'Hawkins'.",
             call.=FALSE)

    psi1    <- fit1$.psi;   psi2 <- fit2$.psi
    w       <- fit1$.w      # normalized weights (mean 1)
    W_pairs <- fit1$.W_pairs

    if (is.null(w) || is.null(W_pairs))
        stop("\u03c4_b weighted paired: .w or .W_pairs not stored in fit1.",
             call.=FALSE)

    psi_diff <- psi1 - psi2
    est      <- fit1$.estimate - fit2$.estimate
    SE       <- sqrt(sum(w^2 * psi_diff^2)) / W_pairs

    z_se <- if (!is.na(SE) && SE > 0 && abs(est) < 1)
                SE / (1 - est^2)
            else NA_real_

    za2  <- qnorm(1 - alpha/2)
    p    <- switch(ha,
        "two-sided" = 2 * pnorm(-abs(est) / SE),
        "greater"   = pnorm(est / SE, lower.tail=FALSE),
        "less"      = pnorm(est / SE, lower.tail=TRUE))

    if (!is.na(z_se) && z_se > 0 && abs(est) < 1) {
        z_est <- atanh(est)
        lo    <- tanh(z_est - za2 * z_se)
        hi    <- tanh(z_est + za2 * z_se)
    } else {
        lo <- est - za2 * SE
        hi <- est + za2 * SE
    }

    # Between-estimate correlation via weighted \u03c8 dot product
    denom  <- sqrt(sum(w^2 * psi1^2)) * sqrt(sum(w^2 * psi2^2))
    corr12 <- if (denom > 0) sum(w^2 * psi1 * psi2) / denom else NA_real_

    list(estimate = est,  se = SE,  z_se = z_se,
         p_value  = p,    ci_lower = lo,  ci_upper = hi,
         corr12   = corr12,  method = "sandwich_w_paired")
}


#' .paired_hawkins() \u2014 session 2.8: adds \u03c4_c and tau_b_w dispatches
#'
#' Supersedes the session 1.5 definition in corrInfer_compare.R.
#' Added dispatches (before the 5-component MCC/\u03c4_b path):
#'   - measure == "tau_c"         \u2192 .paired_tau_c()   (IF-score path)
#'   - estimand == "tau_b_w"      \u2192 .paired_tau_b_w() (sandwich-w path)
#' All other measures route to the unchanged session 1.5 logic.
#' @noRd
# [0.31.37] The .paired_hawkins() override that stood here was one of eleven
# cumulative copies, and every one was clobbered by 08_corrInfer_compare.R,
# which loads last under alphabetical sourcing. Replaced by additive
# registration: order-independent, and resolved by name at call time.
.register_paired_hawkins(c("somers_d","gk_gamma"), ".paired_hawkins_2comp")
.register_paired_hawkins("spearman", ".paired_spearman")
.register_paired_hawkins("tau_c", ".paired_tau_c")



## == #13  power() and size() for \u03c4_c: see 04d_corrInfer_tau_planning.R ====
##
## [0.32.2] The block that stood here used SE(tau_c) = [2m/(m-1)] * SE(tau_a).
## tau_c is [m/(m-1)] * tau_a, so that SE was twice too large before ties were
## even considered, and size() asked for roughly four times the n.


## == End of 04_corrInfer_tau.R ========================================
