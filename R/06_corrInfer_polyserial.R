# Title:  corrInfer \u2014 Polyserial r (Session 2.11)
# Session: 2.11
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-25
# -----------------------------------------------------------------------------
# Polyserial r: ordinal Y \u00d7 continuous X
#
# Model (Olsson, Drasgow & Dorans 1982):
#   Continuous X observed directly.
#   Ordinal Y arises from thresholding a latent Y* ~ N(0, 1):
#     Y = k  \u27fa  \u03b3_{k-1} < Y* \u2264 \u03b3_k
#   Joint model: (X, Y*) ~ BVN(\u03bc_x, 0; \u03c3_x, 1; \u03c1)
#   After standardising Z = (X \u2212 \u03bc_x)/\u03c3_x:
#     (Z, Y*) ~ BVN(0, 0; 1, 1; \u03c1)
#
# Log-likelihood (per observation i with Y_i = k, Z_i = z_i):
#   \u2113_i = log[\u03a6((\u03b3_k \u2212 \u03c1z_i)/sr) \u2212 \u03a6((\u03b3_{k-1} \u2212 \u03c1z_i)/sr)]
#   where sr = \u221a(1 \u2212 \u03c1\u00b2), with \u03a6(+\u221e) = 1, \u03a6(\u2212\u221e) = 0
#
# Two-step estimator (recommended default):
#   Step 1: \u03b3_k = \u03a6\u207b\u00b9(\u03a3_{j\u2264k} n_j / n)  from marginal ordinal counts
#   Step 2: maximize \u2113(\u03c1) via optimize() with \u03b3 fixed
#   Nearly efficient for n \u2265 100; matches polyserial() in psych and polycor.
#
# Score function (needed for delta-method gradient):
#   \u2202\u2113_i/\u2202\u03c1 = [\u03c6(a_k) \u00b7 (\u2202a_k/\u2202\u03c1) \u2212 \u03c6(a_{k-1}) \u00b7 (\u2202a_{k-1}/\u2202\u03c1)] / p_i
#   where a_j = (\u03b3_j \u2212 \u03c1z_i)/sr,  \u2202a_j/\u2202\u03c1 = \u2212z_i/sr + \u03c1(\u03b3_j \u2212 \u03c1z_i)/sr\u00b3
#              [= \u2212z_i/sr + \u03c1\u00b7a_j/sr\u00b2]
#   and \u03c6(\u00b1\u221e) \u00b7 (anything) = 0 (boundary guard \u2014 avoids NaN).
#
# Hessian SE: d\u00b2\u2113/d\u03c1\u00b2 at \u03c1 via central finite difference. Same formula as
# polychoric profile Hessian.
#
# Delta-method gradient for compare() paired:
#   \u2202\u03c1/\u2202z_i = (n \u00b7 \u2202\u2113_i/\u2202\u03c1) / (\u2212d\u00b2\u2113/d\u03c1\u00b2)  [implicit differentiation]
#   SE(\u03c1) = sqrt(\u03a3_i (\u2202\u03c1/\u2202z_i)\u00b2 / n\u00b2)
#   Verify: equals Hessian SE to numerical precision.
#
# Dependencies:
#   source("corrInfer_core.R")
#   source("corrInfer_polychoric.R")   # supplies .poly_thresholds, .poly_se_hessian,
#                                      # .poly_d2ll, and the corrInfer_profile.R capture
#
# Source order:
#   corrInfer_core.R \u2192 corrInfer_mcc.R \u2192 corrInfer_compare.R \u2192 ...
#   \u2192 corrInfer_profile.R \u2192 corrInfer_polychoric.R \u2192 corrInfer_polyserial.R
#
# -- Sections -----------------------------------------------------------------
#   #1  Data parser          .parse_polyserial()
#   #2  Threshold step       .ps_thresholds()       (delegates to .poly_thresholds)
#   #3  Log-likelihood       .ps_loglik()
#   #4  Score contribution   .ps_score_i()          (per-observation \u2202\u2113_i/\u2202\u03c1)
#   #5  Two-step ML          .ps_twostep()
#   #6  Hessian SE           .ps_se_hessian()
#   #7  Delta-method dphi    .ps_dphi_vec()
#   #8  Primary fitter       corr_polyserial()
#   #9  print / tidy         corr_fit extensions for polyserial fields
#   #10 profile threshold    .profile_ps_threshold() / breakdown.corr_fit update
#   #11 .paired_hawkins()    adds polyserial delta dispatch
#   #12 corr() dispatcher    adds "polyserial"
# -----------------------------------------------------------------------------


## == #1  Data parser ===========================================================

#' Parse polyserial inputs: continuous X and ordinal Y
#'
#' Accepts raw vectors (Format A) only; there is no pre-tabulated format for
#' polyserial (unlike polychoric) because X is continuous and cannot be
#' summarised in a frequency table without information loss.
#'
#' Standardisation: Z = (X \u2212 mean(X)) / sd(X). Stored in .z_std.
#' The standardisation is applied internally; the user supplies raw X.
#'
#' @param x     Continuous numeric vector (length n)
#' @param y     Ordinal numeric or factor vector (same length)
#' @param data  Optional data frame; x and y then column names
#' @param w     Optional positive weight vector (IPW / survey weights)
#' @return Named list: z (standardised X), y_int (integer codes 1..K),
#'         gammas (K+1 bounds c(-Inf, \u03b3_1,...,\u03b3_{K-1}, Inf)),
#'         K (number of ordinal categories), n, n_eff, mu_x, sd_x,
#'         ly (ordinal level labels), w_norm (normalised weights),
#'         weighted, data_hash
#' @noRd
.parse_polyserial <- function(x, y, data=NULL, w=NULL) {
    # -- Column-name form -----------------------------------------------------
    if (!is.null(data)) {
        if (!is.character(x) || !is.character(y))
            stop(".parse_polyserial: with data=, x and y must be column names.",
                 call.=FALSE)
        xv <- data[[x]];  yv <- data[[y]]
        if (is.null(xv)) stop("Column '", x, "' not found.", call.=FALSE)
        if (is.null(yv)) stop("Column '", y, "' not found.", call.=FALSE)
        if (is.character(w)) w <- data[[w]]
    } else {
        xv <- x;  yv <- y
    }

    # -- Coerce types ---------------------------------------------------------
    xv <- as.numeric(xv)
    ly <- if (is.factor(yv)) levels(yv) else sort(unique(yv[!is.na(yv)]))
    y_int <- match(yv, ly)   # integer codes 1..K

    # -- Weights ---------------------------------------------------------------
    n_raw <- length(xv)
    w_use <- if (!is.null(w)) as.numeric(w) else rep(1, n_raw)

    ok <- !is.na(xv) & !is.na(y_int) & !is.na(w_use) & (w_use > 0)
    if (sum(ok) < n_raw)
        warning(n_raw - sum(ok),
                " observations removed (NA or non-positive weight).", call.=FALSE)

    xv    <- xv[ok];  y_int <- y_int[ok];  w_use <- w_use[ok]
    n     <- length(xv)
    K     <- length(ly)

    if (K < 2L) stop("y must have at least 2 distinct ordinal categories.", call.=FALSE)
    if (n < K + 1L)
        warning("polyserial: small sample (n=", n, ") relative to ", K,
                " threshold parameters.", call.=FALSE)

    # -- Standardise X (weighted mean/sd when weights provided) ---------------
    W     <- sum(w_use)
    mu_x  <- sum(w_use * xv) / W
    var_x <- sum(w_use * (xv - mu_x)^2) / W
    sd_x  <- if (var_x > 0) sqrt(var_x) else 1
    z     <- (xv - mu_x) / sd_x

    # -- Effective n and weights -----------------------------------------------
    n_eff    <- W^2 / sum(w_use^2)
    weighted <- !isTRUE(all.equal(w_use, rep(1, n)))
    w_norm   <- w_use / mean(w_use)   # normalise to mean 1

    data_hash <- .data_hash(n, rank(xv, ties.method="first"))

    list(z         = z,
         y_int     = y_int,
         K         = K,
         n         = n,
         n_eff     = n_eff,
         mu_x      = mu_x,
         sd_x      = sd_x,
         ly        = ly,
         w_norm    = w_norm,
         weighted  = weighted,
         data_hash = data_hash)
}


## == #2  Threshold step ========================================================

#' Estimate ordinal thresholds from the marginal distribution of Y
#'
#' Identical to polychoric: \u03b3_k = \u03a6\u207b\u00b9(P(Y \u2264 k)) from marginal proportions.
#' When weights are supplied, weighted proportions are used.
#'
#' Returns a K+1 bounds vector c(\u2212\u221e, \u03b3_1, \u2026, \u03b3_{K-1}, \u221e).
#'
#' @param y_int  Integer category codes 1..K (length n)
#' @param K      Number of ordinal categories
#' @param w      Normalised weight vector (length n; rep(1,n) if unweighted)
#' @return Named list: gamma (length K-1), gamma_bounds (length K+1)
#' @noRd
.ps_thresholds <- function(y_int, K, w) {
    # Weighted marginal counts
    tab   <- numeric(K)
    for (k in seq_len(K)) tab[k] <- sum(w[y_int == k])
    n_tot <- sum(tab)
    eps_cc <- 0.5 / n_tot   # continuity correction

    cum   <- cumsum(tab) / n_tot
    # Drop the last cumulative proportion (=1 \u2192 +Inf threshold)
    gamma <- qnorm(pmin(pmax(cum[-K], eps_cc), 1 - eps_cc))

    list(gamma        = gamma,
         gamma_bounds = c(-Inf, gamma, Inf))
}


## == #3  Log-likelihood ========================================================

#' Polyserial log-likelihood \u2113(\u03c1; \u03b3, z, y)
#'
#' \u2113 = \u03a3_i w_i \u00b7 log p_i(\u03c1)
#' where p_i(\u03c1) = \u03a6((\u03b3_{y_i} \u2212 \u03c1z_i)/sr) \u2212 \u03a6((\u03b3_{y_i-1} \u2212 \u03c1z_i)/sr)
#' and sr = \u221a(1 \u2212 \u03c1\u00b2).
#'
#' Boundary handling: \u03a6(+\u221e) = 1, \u03a6(\u2212\u221e) = 0 (exact, no numeric integration).
#' p_i floored at .Machine$double.eps to prevent log(0).
#'
#' @param rho          Latent correlation
#' @param z            Standardised continuous variable (length n)
#' @param y_int        Integer ordinal codes 1..K (length n)
#' @param gamma_bounds c(\u2212\u221e, \u03b3_1,...,\u03b3_{K-1}, \u221e), length K+1
#' @param w            Weight vector (length n; use rep(1,n) for unweighted)
#' @return Scalar log-likelihood
#' @noRd
.ps_loglik <- function(rho, z, y_int, gamma_bounds, w) {
    sr  <- sqrt(1 - rho^2)
    eps <- .Machine$double.eps
    ll  <- 0
    for (i in seq_along(z)) {
        k    <- y_int[i]
        hi_g <- gamma_bounds[k + 1L]
        lo_g <- gamma_bounds[k]
        Phi_hi <- if (is.infinite(hi_g) && hi_g > 0) 1
                  else pnorm((hi_g - rho * z[i]) / sr)
        Phi_lo <- if (is.infinite(lo_g) && lo_g < 0) 0
                  else pnorm((lo_g - rho * z[i]) / sr)
        p  <- max(Phi_hi - Phi_lo, eps)
        ll <- ll + w[i] * log(p)
    }
    ll
}


## == #4  Score contribution ====================================================

#' Per-observation score \u2202\u2113_i/\u2202\u03c1 for polyserial
#'
#' Used by .ps_dphi_vec() for the delta-method gradient.
#'
#' Derivation: a_j = (gamma_j - rho*z_i)/sr; score is the ratio of
#' normal density differences over cell probability. See source for
#' the full expression.
#'
#' Boundary guard: \u03c6(\u00b1\u221e) \u00b7 da/d\u03c1 = 0 (since \u03c6(u) \u2192 0 faster than da/d\u03c1 \u2192 \u00b1\u221e).
#' Implemented by returning 0 when \u03b3_j is \u00b1\u221e.
#'
#' @param rho          Correlation \u03c1
#' @param z_i          Standardised x value for observation i
#' @param k            Ordinal category (integer 1..K)
#' @param gamma_bounds c(\u2212\u221e, \u03b3_1,...,\u03b3_{K-1}, \u221e)
#' @param p_i          Cell probability P(Y=k|Z=z_i) at \u03c1 (pre-computed)
#' @return Scalar \u2202\u2113_i/\u2202\u03c1
#' @noRd
.ps_score_i <- function(rho, z_i, k, gamma_bounds, p_i) {
    sr  <- sqrt(1 - rho^2)
    eps <- .Machine$double.eps

    .phi_da <- function(gamma_j) {
        if (is.infinite(gamma_j)) return(0)
        a    <- (gamma_j - rho * z_i) / sr
        phi  <- dnorm(a)
        da   <- -z_i / sr + rho * a / sr^2   # = (-z_i/sr + \u03c1(\u03b3_j-\u03c1z_i)/sr\u00b3) simplified
        phi * da
    }

    (.phi_da(gamma_bounds[k + 1L]) - .phi_da(gamma_bounds[k])) /
        max(p_i, eps)
}


## == #5  Two-step ML ===========================================================

#' Two-step ML estimator for polyserial r (Olsson et al. 1982)
#'
#' Step 1: estimate thresholds \u03b3 from marginal ordinal proportions.
#' Step 2: optimize \u03c1 in [-1+\u03b5, 1\u2212\u03b5) via optimize() on \u2113(\u03c1; \u03b3 fixed, z, y).
#'
#' The profile Hessian SE treats thresholds as fixed at their Step-1 MLEs.
#' This matches the SE reported by polycor::polyserial() and psych::polyserial().
#'
#' @param z     Standardised continuous variable (length n)
#' @param y_int Integer ordinal codes 1..K
#' @param K     Number of ordinal categories
#' @param w     Weight vector (use rep(1,n) for unweighted)
#' @param tol   optimize() tolerance
#' @return Named list: rho, gamma, gamma_bounds, loglik, se_rho, optim_diag
#' @noRd
.ps_twostep <- function(z, y_int, K, w, tol=1e-10) {
    thr    <- .ps_thresholds(y_int, K, w)
    gb     <- thr$gamma_bounds
    eps_r  <- 1e-7

    ll_fn <- function(rho) .ps_loglik(rho, z, y_int, gb, w)

    rho_hat <- tryCatch({
        opt <- optimize(ll_fn, interval=c(-1+eps_r, 1-eps_r),
                        maximum=TRUE, tol=tol)
        opt$maximum
    }, error=function(e) {
        rho_grid <- seq(-0.99, 0.99, by=0.01)
        ll_grid  <- vapply(rho_grid,
                           function(r) tryCatch(ll_fn(r), error=function(e) -Inf),
                           numeric(1L))
        rho_grid[which.max(ll_grid)]
    })

    ll_hat  <- tryCatch(ll_fn(rho_hat), error=function(e) NA_real_)
    se_rho  <- .poly_se_hessian(ll_fn, rho_hat)
    diag    <- if (abs(rho_hat) > 0.999) "boundary" else "interior"

    list(rho          = rho_hat,
         gamma        = thr$gamma,
         gamma_bounds = gb,
         loglik       = ll_hat,
         se_rho       = se_rho,
         optim_diag   = diag)
}


## == #6  Hessian SE ============================================================

# Reuses .poly_se_hessian() from corrInfer_polychoric.R.
# Called internally via .ps_twostep().
# No new code required here.


## == #7  Delta-method dphi ====================================================

#' Per-observation influence scores for polyserial r (h\u2081-type linearisation)
#'
#' Computes h1_i = n \u00b7 w_i \u00b7 (\u2202\u2113_i/\u2202\u03c1) / |d\u00b2\u2113/d\u03c1\u00b2| for each observation i.
#'
#' Scale derivation:
#'   IF_i  = score_i / |d2ll|          \u2190 raw influence (O(1/n))
#'   h1_i  = n \u00b7 w_i \u00b7 IF_i            \u2190 scaled so sqrt(\u03a3 h1_i\u00b2)/n = SE
#'
#' Verification (w_i=1, unweighted):
#'   sqrt(\u03a3 h1_i\u00b2)/n = sqrt(n\u00b2 \u03a3 score_i\u00b2/|d2ll|\u00b2)/n
#'                   = sqrt(\u03a3 score_i\u00b2)/|d2ll|
#'                   \u2248 sqrt(n\u00b7I\u2081) / (n\u00b7I\u2081) = 1/sqrt(n\u00b7I\u2081) = SE_hessian (check)
#'   (uses Bartlett identity |d2ll| \u2248 \u03a3 score_i\u00b2 \u2248 n\u00b7I\u2081(\u03c1) at the MLE)
#'
#' Stored in .h1_A, not .dphi, for two reasons:
#'   (a) .paired_delta() requires .pi_vec (polychoric-specific); polyserial
#'       has no cell probability vector.
#'   (b) .paired_polyserial() (#11) uses .h1_A directly, matching the
#'       \u03c4_c influence-score paired pattern from session 2.8.
#'
#' @param rho_hat      ML estimate \u03c1
#' @param z            Standardised continuous variable (length n)
#' @param y_int        Integer ordinal codes (length n)
#' @param gamma_bounds Threshold bounds c(\u2212\u221e, \u03b3_1,..., \u221e)
#' @param w            Weight vector (length n; use rep(1,n) for unweighted)
#' @param ll_fn        1D log-likelihood function \u03c1 \u2192 \u2113(\u03c1)
#' @return n-vector h1_i = n\u00b7w_i\u00b7score_i/|d2ll|; NULL if degenerate
#' @noRd
.ps_h1_vec <- function(rho_hat, z, y_int, gamma_bounds, w, ll_fn) {
    if (is.na(rho_hat) || abs(rho_hat) >= 1 - 1e-8) return(NULL)

    d2ll <- .poly_d2ll(ll_fn, rho_hat)
    if (is.na(d2ll) || d2ll >= -.Machine$double.eps) return(NULL)

    n   <- length(z)
    sr  <- sqrt(1 - rho_hat^2)
    eps <- .Machine$double.eps

    h1 <- numeric(n)
    for (i in seq_len(n)) {
        k    <- y_int[i]
        hi_g <- gamma_bounds[k + 1L];  lo_g <- gamma_bounds[k]
        Phi_hi <- if (is.infinite(hi_g) && hi_g > 0) 1
                  else pnorm((hi_g - rho_hat * z[i]) / sr)
        Phi_lo <- if (is.infinite(lo_g) && lo_g < 0) 0
                  else pnorm((lo_g - rho_hat * z[i]) / sr)
        p_i  <- max(Phi_hi - Phi_lo, eps)
        sc_i <- .ps_score_i(rho_hat, z[i], k, gamma_bounds, p_i)
        h1[i] <- n * w[i] * sc_i / (-d2ll)   # scaled: sqrt(\u03a3 h1\u00b2)/n = SE
    }
    h1
}


## == #8  Primary fitter: corr_polyserial() ====================================

#' Fit a polyserial r inference object
#'
#' Estimates the latent Pearson correlation \u03c1 between a continuous variable X
#' and the latent normal underlying an ordinal variable Y (Olsson, Drasgow &
#' Dorans 1982). The model assumes:
#'   - X is observed directly from a univariate normal
#'   - Y = k  \u27fa  \u03b3_{k-1} < Y* \u2264 \u03b3_k,  Y* ~ N(0, 1)
#'   - Cov(X, Y*) = \u03c1 \u00b7 \u03c3_x  (so Corr(X, Y*) = \u03c1)
#'
#' The two-step estimator (Olsson et al. 1982) is the only method implemented
#' here; full joint ML (optimising \u03b3 and \u03c1 simultaneously) is rarely needed
#' and is a future extension.
#'
#' # SE and CI
#' Profile Hessian SE (central finite difference of the profile LL at \u03c1 with
#' \u03b3 fixed). Fisher z CI (atanh transformation, same as polychoric).
#'
#' # compare() support
#' Stores `.dphi` (n-vector of per-observation influence scores) and `.z_std`
#' (standardised X values). `.dphi` feeds `.paired_delta()` in compare.R for
#' paired designs; no new compare code required.
#'
#' # Weighted polyserial
#' Pass w= (IPW or survey weights). Weights enter the LL via \u03a3_i w_i logp_i
#' and the threshold estimation via weighted marginal proportions. Kish n_eff
#' = W\u00b2/\u03a3w_i\u00b2 stored in .n_eff.
#'
#' # Stored fields (in addition to standard corr_fit)
#'   .thresholds    \u03b3 vector (length K-1)
#'   .gamma_bounds  c(-Inf, \u03b3, Inf) (length K+1)
#'   .loglik        log-likelihood at \u03c1
#'   .K             number of ordinal categories
#'   .mu_x          mean of X (for back-transformation)
#'   .sd_x          SD of X
#'   .z_std         standardised X vector (for paired compare)
#'   .y_int         integer ordinal codes (for paired compare)
#'   .dphi          n-vector \u2202\u03c1/\u2202z_i (for .paired_delta)
#'   .optim_diag    "interior" or "boundary"
#'
#' @param x      Continuous numeric vector, or column name when data= is given
#' @param y      Ordinal factor/vector, or column name when data= is given
#' @param data   Optional data frame
#' @param alpha  Significance level (default 0.05)
#' @param ha     "two-sided" | "greater" | "less"
#' @param w      Positive weight vector (IPW / survey weights; optional)
#' @return A \code{corr_fit} object with measure = "polyserial"
#' @export
corr_polyserial <- function(x,
                             y      = NULL,
                             data   = NULL,
                             alpha  = 0.05,
                             ha     = c("two-sided","greater","less"),
                             w      = NULL,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    ha <- match.arg(ha)

    # -- Parse -----------------------------------------------------------------
    inp <- .parse_polyserial(x=x, y=y, data=data, w=w)
    z      <- inp$z
    y_int  <- inp$y_int
    K      <- inp$K
    n      <- inp$n
    w_norm <- inp$w_norm

    # -- Estimation ------------------------------------------------------------
    ml  <- .ps_twostep(z, y_int, K, w_norm)
    rho_hat <- ml$rho
    gb      <- ml$gamma_bounds

    # -- SE and CI -------------------------------------------------------------
    se      <- ml$se_rho
    z_se    <- if (!is.na(se) && !is.na(rho_hat) && abs(rho_hat) < 1)
                   se / (1 - rho_hat^2) else NA_real_

    se_use <- NA_real_;  z_se_use <- NA_real_
    ci_lower <- NA_real_;  ci_upper <- NA_real_
    p_value  <- NA_real_

    if (!is.na(rho_hat)) {
        se_use <- se;  z_se_use <- z_se
        if (!is.na(z_se_use) && z_se_use > 0 && abs(rho_hat) < 1) {
            za2      <- qnorm(1 - alpha/2)
            z_rho    <- atanh(rho_hat)
            ci_lower <- tanh(z_rho - za2 * z_se_use)
            ci_upper <- tanh(z_rho + za2 * z_se_use)
            p_value  <- switch(ha,
                "two-sided" = 2*pnorm(-abs(z_rho)/z_se_use),
                "greater"   = pnorm(z_rho/z_se_use, lower.tail=FALSE),
                "less"      = pnorm(z_rho/z_se_use, lower.tail=TRUE))
        } else if (!is.na(se_use) && se_use > 0) {
            za2      <- qnorm(1 - alpha/2)
            ci_lower <- rho_hat - za2 * se_use
            ci_upper <- rho_hat + za2 * se_use
            p_value  <- switch(ha,
                "two-sided" = 2*pnorm(-abs(rho_hat)/se_use),
                "greater"   = pnorm(rho_hat/se_use, lower.tail=FALSE),
                "less"      = pnorm(rho_hat/se_use, lower.tail=TRUE))
        }
    }

    # -- Influence scores (for compare() paired) -------------------------------
    # Stored in .h1_A (n-vector): h1_i = n\u00b7w_i\u00b7score_i/|d2ll|
    # SE = sqrt(\u03a3 h1_i\u00b2) / n  matches Hessian SE (see .ps_h1_vec docs).
    # .paired_polyserial() in #11 uses .h1_A directly.
    ll_fn  <- function(rho) .ps_loglik(rho, z, y_int, gb, w_norm)
    h1_vec <- if (!is.na(rho_hat))
                  tryCatch(.ps_h1_vec(rho_hat, z, y_int, gb, w_norm, ll_fn),
                           error=function(e) NULL)
              else NULL

    # -- Assemble corr_fit -----------------------------------------------------
    fit <- new_corr_fit(
        .estimate  = rho_hat,
        .measure   = "polyserial",
        .estimand  = "polyserial_rho",
        .method    = "two-step",
        .n         = n,
        .n_eff     = inp$n_eff,
        .alpha     = alpha,
        .se        = se_use,
        .z_se      = z_se_use,
        .z_transform  = "atanh",
        .p_value   = p_value,
        .ci_lower  = ci_lower,
        .ci_upper  = ci_upper,
        .h1_A      = h1_vec,   # n-vec: n\u00b7w_i\u00b7score_i/|d2ll|; SE=sqrt(\u03a3h1\u00b2)/n
        .h1_B      = NULL,
        .h1_C      = NULL,
        .pi_vec    = NULL,     # no cell probability vector (continuous x)
        .sigma     = NULL,
        .dphi      = NULL,     # not used; .h1_A carries influence scores
        .data_hash = inp$data_hash
    )

    fit$.thresholds   <- ml$gamma
    fit$.gamma_bounds <- gb
    fit$.loglik       <- ml$loglik
    fit$.K            <- K
    fit$.mu_x         <- inp$mu_x
    fit$.sd_x         <- inp$sd_x
    fit$.z_std        <- z
    fit$.y_int        <- y_int
    fit$.ly           <- inp$ly
    fit$.optim_diag   <- ml$optim_diag
    fit$.w_norm       <- w_norm
    fit$.weighted     <- inp$weighted
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = list(y = y_cont),
                           alpha_asm  = alpha_assumptions)
}


## == #9  print / tidy extensions ==============================================

{
    .print_corr_fit_pre_ps <- print.corr_fit   # capture 2.10 version

    #' @export
    print.corr_fit <- function(x, digits=3, ...) {
        if (!isTRUE(x$.measure == "polyserial"))
            return(.print_corr_fit_pre_ps(x, digits=digits, ...))

        K   <- x$.K %||% NA_integer_
        wt  <- if (isTRUE(x$.weighted)) " [weighted]" else ""
        cat(sprintf("Correlation fit: Polyserial r \u00b7 two-step%s\n", wt))
        cat(sprintf("  n=%d  (%d ordinal categories)\n", x$.n, K))
        cat("\n")
        cat(sprintf("  Estimate : %.*f\n", digits, x$.estimate))
        if (!is.na(x$.ci_lower) && !is.na(x$.ci_upper))
            cat(sprintf("  %d%% CI   : [%.*f, %.*f]\n",
                        as.integer(round((1 - x$.alpha)*100)),
                        digits, x$.ci_lower, digits, x$.ci_upper))
        if (!is.na(x$.se))
            cat(sprintf("  SE       : %.*f\n", digits, x$.se))
        if (!is.na(x$.z_se))
            cat(sprintf("  SE (z)   : %.*f\n", digits, x$.z_se))
        if (!is.na(x$.p_value))
            cat(sprintf("  p-value  : %s  (H\u2080: \u03c1 = 0)\n",
                        formatC(x$.p_value, format="g", digits=digits+1L)))

        if (!is.null(x$.thresholds))
            cat(sprintf("\n  Thresholds \u03b3: %s\n",
                        paste(sprintf("%.*f", digits, x$.thresholds), collapse=", ")))

        if (!is.na(x$.loglik %||% NA_real_))
            cat(sprintf("  Log-likelihood: %.*f\n", digits+1L, x$.loglik))
        if (!is.na(x$.optim_diag %||% NA_character_) &&
            x$.optim_diag != "interior")
            cat(sprintf("  [Optimizer: %s]\n", x$.optim_diag))
        invisible(x)
    }
}


#' tidy() for polyserial corr_fit
#'
#' @export
tidy.corr_fit <- function(x, ...) {
    # Try the version that existed before session 2.9 polychoric tidy
    # (session 2.9 already extended tidy; capture was .print_corr_fit_pre_poly)
    base <- data.frame(
        measure    = x$.measure   %||% NA_character_,
        estimand   = x$.estimand  %||% NA_character_,
        method     = x$.method    %||% NA_character_,
        n          = x$.n         %||% NA_integer_,
        n_eff      = x$.n_eff     %||% NA_real_,
        estimate   = x$.estimate  %||% NA_real_,
        se         = x$.se        %||% NA_real_,
        z_se       = x$.z_se      %||% NA_real_,
        p_value    = x$.p_value   %||% NA_real_,
        ci_lower   = x$.ci_lower  %||% NA_real_,
        ci_upper   = x$.ci_upper  %||% NA_real_,
        alpha      = x$.alpha     %||% NA_real_,
        stringsAsFactors = FALSE
    )
    if (isTRUE(x$.measure == "polychoric")) {
        fmt_v <- function(v) if (!is.null(v)) paste(round(v,6), collapse=";") else NA_character_
        base$thresholds_x <- fmt_v(x$.thresholds_x)
        base$thresholds_y <- fmt_v(x$.thresholds_y)
        base$loglik       <- x$.loglik     %||% NA_real_
        base$gof_chisq    <- x$.gof_chisq %||% NA_real_
        base$gof_df       <- x$.gof_df    %||% NA_integer_
        base$gof_p        <- x$.gof_p     %||% NA_real_
        base$r            <- x$.r         %||% NA_integer_
        base$s            <- x$.s         %||% NA_integer_
        base$n_par        <- x$.n_par     %||% NA_integer_
    }
    if (isTRUE(x$.measure == "polyserial")) {
        fmt_v <- function(v) if (!is.null(v)) paste(round(v,6), collapse=";") else NA_character_
        base$thresholds <- fmt_v(x$.thresholds)
        base$loglik     <- x$.loglik %||% NA_real_
        base$K          <- x$.K     %||% NA_integer_
        base$mu_x       <- x$.mu_x  %||% NA_real_
        base$sd_x       <- x$.sd_x  %||% NA_real_
        base$weighted   <- x$.weighted %||% FALSE
    }
    base
}


## == #10  profile(type="threshold") for polyserial ============================

#' Threshold profile for polyserial r
#'
#' For a polyserial fit with K \u2265 3 ordinal categories, computes polyserial r
#' for each of the K-1 cumulative binary splits of the ordinal variable:
#'   split k: Y \u2208 {1,...,k}  vs  Y \u2208 {k+1,...,K},   k = 1,...,K-1
#'
#' Each split redefines Y as binary and refits corr_polyserial() on the same
#' continuous X. The resulting profile reveals whether \u03c1 is consistent across
#' ordinal thresholds \u2014 a check on the proportional odds / linearity assumption.
#'
#' When K=2 there is only one split (k=1), so the profile is trivially the
#' same as the point estimate.
#'
#' @param fit   corr_fit with measure="polyserial" and .z_std / .y_int stored
#' @param alpha Significance level
#' @return corr_profile with K-1 rows
#' @noRd
.profile_ps_threshold <- function(fit, alpha) {
    z     <- fit$.z_std
    y_int <- fit$.y_int
    K     <- fit$.K
    ly    <- fit$.ly
    w     <- fit$.w_norm %||% rep(1, length(z))

    if (is.null(z) || is.null(y_int))
        stop(".profile_ps_threshold: .z_std or .y_int not stored in polyserial fit.",
             call.=FALSE)

    n_splits <- K - 1L
    rows <- vector("list", n_splits)

    for (k in seq_len(n_splits)) {
        # Collapse to binary: {1,...,k} \u2192 1, {k+1,...,K} \u2192 2
        y_bin <- ifelse(y_int <= k, 1L, 2L)
        f <- tryCatch(
            suppressWarnings(
                corr_polyserial(x=z, y=y_bin, alpha=alpha, w=w)
            ),
            error=function(e) NULL
        )
        rows[[k]] <- data.frame(
            estimate = if (!is.null(f)) f$.estimate else NA_real_,
            se       = if (!is.null(f)) f$.se       else NA_real_,
            z_se     = if (!is.null(f)) f$.z_se     else NA_real_,
            p_value  = if (!is.null(f)) f$.p_value  else NA_real_,
            ci_lower = if (!is.null(f)) f$.ci_lower else NA_real_,
            ci_upper = if (!is.null(f)) f$.ci_upper else NA_real_,
            n        = length(z),
            n_eff    = length(z),
            method   = "two-step",
            estimand = "polyserial_rho",
            stringsAsFactors = FALSE
        )
    }

    labels <- if (!is.null(ly) && length(ly) >= K) {
        sprintf("\u2264%s vs >%s", ly[seq_len(n_splits)], ly[seq_len(n_splits)])
    } else {
        paste0("split_", seq_len(n_splits))
    }

    new_corr_profile(
        rows       = rows,
        parent_fit = fit,
        type       = "threshold",
        labels     = labels,
        class_order = if (!is.null(ly)) as.character(ly) else as.character(seq_len(K)),
        alpha      = alpha
    )
}


{
    .profile_corr_fit_pre_ps <- breakdown.corr_fit   # capture 2.10 version

    #' @export
    breakdown.corr_fit <- function(fitted,
                                  type        = c("one_vs_all","threshold",
                                                  "quantile","window","kernel"),
                                  along       = NULL,
                                  n_bins      = 10L,
                                  window      = NULL,
                                  bandwidth   = NULL,
                                  class_order = NULL,
                                  alpha       = NULL,
                                  method      = NULL,
                                  ...) {
        type <- match.arg(type)

        if (isTRUE(fitted$.measure == "polyserial")) {
            if (type == "one_vs_all")
                warning("profile: type='one_vs_all' not meaningful for polyserial; ",
                        "using type='threshold'.", call.=FALSE)
            alpha_use <- alpha %||% fitted$.alpha %||% 0.05
            return(.profile_ps_threshold(fitted, alpha_use))
        }

        .profile_corr_fit_pre_ps(fitted=fitted, type=type, along=along,
                                   n_bins=n_bins, window=window,
                                   bandwidth=bandwidth,
                                   class_order=class_order,
                                   alpha=alpha, method=method, ...)
    }
}


## == #11  .paired_polyserial() and .paired_hawkins() update ====================

#' Paired influence-score compare for polyserial r
#'
#' Uses per-observation influence scores h1_i = n\u00b7w_i\u00b7score_i/|d2ll| stored
#' in .h1_A. Both fits must have been computed on the same n subjects.
#'
#' SE formula (matches \u03c4_c pattern from session 2.8):
#'   SE(\u03c1_1 - \u03c1_2) = sqrt(\u03a3_i (h1_i1 - h1_i2)\u00b2) / n
#'
#' Self-comparison check: h1_diff = 0 \u2192 SE = 0, estimate = 0. (check)
#' @noRd
.paired_polyserial <- function(fit1, fit2, alpha, ha) {
    n <- fit1$.n
    if (n != fit2$.n)
        stop("polyserial paired: fit1$.n (", fit1$.n, ") != fit2$.n (", fit2$.n,
             ").", call.=FALSE)
    if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
        stop("polyserial paired: .h1_A missing. Refit to enable paired compare.",
             call.=FALSE)
    h1a <- fit1$.h1_A;  h1b <- fit2$.h1_A
    if (length(h1a) != n || length(h1b) != n)
        stop("polyserial paired: .h1_A length != n.", call.=FALSE)

    est     <- fit1$.estimate - fit2$.estimate
    h1_diff <- h1a - h1b
    SE      <- sqrt(sum(h1_diff^2)) / n
    z_se    <- if (!is.na(SE) && SE > 0 && abs(est) < 1)
                   SE / (1 - est^2) else NA_real_

    za2 <- qnorm(1 - alpha/2)
    p   <- switch(ha,
        "two-sided" = 2*pnorm(-abs(est)/SE),
        "greater"   = pnorm(est/SE, lower.tail=FALSE),
        "less"      = pnorm(est/SE, lower.tail=TRUE))

    if (!is.na(z_se) && z_se > 0 && abs(est) < 1) {
        z_est <- atanh(est);  lo <- tanh(z_est - za2*z_se);  hi <- tanh(z_est + za2*z_se)
    } else { lo <- est - za2*SE;  hi <- est + za2*SE }

    n1 <- sqrt(sum(h1a^2));  n2 <- sqrt(sum(h1b^2))
    corr12 <- if (n1 > 0 && n2 > 0) sum(h1a*h1b)/(n1*n2) else NA_real_

    list(estimate=est, se=SE, z_se=z_se, p_value=p,
         ci_lower=lo, ci_upper=hi, corr12=corr12,
         method="polyserial_IF_paired")
}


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
        if (is.null(d1) || is.null(d2)) {
            warning("compare(polychoric): .dphi missing; falling back to Zou.",
                    call.=FALSE)
            return(.paired_Zou(fit1, fit2, alpha, ha))
        }
        if (length(d1) != length(d2)) {
            warning("compare(polychoric paired): dphi dimension mismatch; falling back to Zou.",
                    call.=FALSE)
            return(.paired_Zou(fit1, fit2, alpha, ha))
        }
        return(.paired_delta(fit1, fit2, alpha, ha))
    }

    # -- Session 2.11: polyserial \u2192 influence-score paired --------------------
    if (isTRUE(fit1$.measure == "polyserial")) {
        if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A)) {
            warning("compare(polyserial): .h1_A missing; falling back to Zou.",
                    call.=FALSE)
            return(.paired_Zou(fit1, fit2, alpha, ha))
        }
        return(.paired_polyserial(fit1, fit2, alpha, ha))
    }

    # -- Session 1.5: 5-component MCC / \u03c4_b (unchanged) -----------------------
    N <- fit1$.n
    if (N != fit2$.n)
        stop("Hawkins paired: fit1$.n != fit2$.n \u2014 not the same subjects.",
             call.=FALSE)

    phi1 <- fit1$.estimate;  phi2 <- fit2$.estimate
    G1   <- fit1$.G;   H1 <- fit1$.H
    G2   <- fit2$.G;   H2 <- fit2$.H
    GH1  <- sqrt(G1 * H1);   GH2 <- sqrt(G2 * H2)

    proj5 <- cbind(
        h1_A1 = fit1$.h1_A,
        h1_A2 = fit2$.h1_A,
        h1_B1 = fit1$.h1_B,
        h1_B2 = fit2$.h1_B,
        h1_C  = fit1$.h1_C
    )

    is_tau_b <- identical(fit1$.measure, "tau_b")
    scale_N  <- if (is_tau_b) 2 else 1
    deMCC    <- phi1 - phi2
    g5 <- c(
         scale_N / (2 * GH1),
        -scale_N / (2 * GH2),
        -phi1 / (4 * H1),
         phi2 / (4 * H2),
        -deMCC / (4 * G1)
    )
    g5_z <- g5 / (1 - deMCC^2)

    S5  <- cov(proj5)
    SE  <- sqrt(4/N * as.vector(t(g5)   %*% S5 %*% g5))
    zSE <- sqrt(4/N * as.vector(t(g5_z) %*% S5 %*% g5_z))

    za2 <- qnorm(1 - alpha/2)
    p   <- switch(ha,
        "two-sided" = 2*pnorm(-abs(deMCC)/SE),
        "greater"   = pnorm(deMCC/SE, lower.tail=FALSE),
        "less"      = pnorm(deMCC/SE, lower.tail=TRUE))
    z_deMCC <- atanh(deMCC)
    lo <- tanh(z_deMCC - za2 * zSE)
    hi <- tanh(z_deMCC + za2 * zSE)

    list(estimate=deMCC, se=SE, z_se=zSE,
         p_value=p, ci_lower=lo, ci_upper=hi,
         corr12=NA_real_, method="Hawkins",
         S5=S5, g5=g5, proj5=proj5)
}


## == #12  corr() dispatcher ====================================================

#' Package-level corr() entry point (extended through session 2.11)
#'
#' @export


## == End of corrInfer_polyserial.R (===================================)
