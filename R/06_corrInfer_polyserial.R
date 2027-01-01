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
# SE and paired compare(): .ps_influence(), one influence value per subject.
#
# Dependencies:
#   source("corrInfer_core.R")
#   source("corrInfer_polychoric.R")   # supplies .poly_thresholds
#
# Source order:
#   corrInfer_core.R \u2192 corrInfer_mcc.R \u2192 corrInfer_compare.R \u2192 ...
#   \u2192 corrInfer_profile.R \u2192 corrInfer_polychoric.R \u2192 corrInfer_polyserial.R
#
# -- Sections -----------------------------------------------------------------
#   #1  Data parser          .parse_polyserial()
#   #2  Threshold step       .ps_thresholds()       (delegates to .poly_thresholds)
#   #3  Log-likelihood       .ps_loglik()
#   #4  Influence, SE        .ps_influence()
#   #5  Two-step ML          .ps_twostep()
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
    # [0.32.20] vectorised; pnorm() is exact at +-Inf
    sr <- sqrt(1 - rho^2)
    p  <- pnorm((gamma_bounds[y_int + 1L] - rho * z) / sr) -
          pnorm((gamma_bounds[y_int]      - rho * z) / sr)
    sum(w * log(pmax(p, .Machine$double.eps)))
}


## == #4  Influence values =====================================================

#' Influence of each subject on the polyserial estimate
#'
#' [0.32.20] B-159. Allows for what was estimated before rho: the thresholds of
#' y, and the mean and SD of x. Until 0.32.19 all three were treated as known.
#'
#' With s the score of log P(y | z), and I the expected information given z,
#'   IF_rho = (s_rho - sum_j I[rho, g_j] IF_gj - I[rho, m] z - I[rho, sd] (z^2 - 1)/2)
#'            / I[rho, rho].
#' The mean and SD of x enter through z, with scores -d/dz and -z d/dz.
#'
#' @return list(IF = n-vector; se = SE of rho), weighted when w varies
#' @noRd
.ps_influence <- function(rho, z, y_int, gamma_bounds, w) {
    none <- list(IF = NULL, se = NA_real_)
    if (is.na(rho) || abs(rho) > 0.999) return(none)     # at the edge: see the warning
    used <- sort(unique(y_int));  K <- length(used)
    if (K < 2L) return(none)
    n  <- length(z)
    y  <- match(y_int, used)
    Fg <- vapply(seq_len(K - 1L), function(j) sum(w * (y <= j)) / sum(w), 0)
    V  <- .ps_influence_all(rho, z, gamma_bounds[-1L][used[-K]], Fg, w)$V
    v  <- w / mean(w) * V[cbind(seq_len(n), y)]
    list(IF = v, se = sqrt(sum(v^2)) / n)
}

#' Influence at every category of y, for each z: n x K matrices V and P = P(y | z)
#' @noRd
.ps_influence_all <- function(rho, z, g, Fg, w = rep(1, length(z))) {
    n  <- length(z);  K <- length(g) + 1L;  sr <- sqrt(1 - rho^2)
    A  <- outer(-rho * z, g, `+`) / sr                        # n x (K-1)
    d1 <- function(M) cbind(M, 0) - cbind(0, M)               # difference by category
    P  <- pmax(cbind(pnorm(A), 1) - cbind(0, pnorm(A)), .Machine$double.eps)
    ph <- dnorm(A)
    Dz <- d1(ph * (-rho / sr))
    S  <- c(list(d1(ph * (rho * A / sr^2 - z / sr))),         # rho
            lapply(seq_len(K - 1L), function(j) {
                M <- matrix(0, n, K - 1L);  M[, j] <- ph[, j] / sr;  d1(M) }),
            list(-Dz, -z * Dz))                               # mean and SD of x
    S  <- lapply(S, `/`, P)
    I1 <- vapply(S, function(M) sum(w * P * S[[1L]] * M) / sum(w), 0)
    below <- outer(seq_len(K - 1L), seq_len(K), `>=`) - Fg    # (K-1) x K
    th <- colSums(I1[1L + seq_len(K - 1L)] / dnorm(g) * below)
    V  <- (S[[1L]] - matrix(th, n, K, byrow = TRUE) -
           I1[K + 1L] * z - I1[K + 2L] * (z^2 - 1) / 2) / I1[1L]
    list(V = V, P = P)
}


## == #5  Two-step ML ===========================================================

#' Two-step ML estimator for polyserial r (Olsson et al. 1982)
#'
#' Step 1: estimate thresholds \u03b3 from marginal ordinal proportions.
#' Step 2: optimize \u03c1 in [-1+\u03b5, 1\u2212\u03b5) via optimize() on \u2113(\u03c1; \u03b3 fixed, z, y).
#'
#' The SE comes from .ps_influence().
#'
#' @param z     Standardised continuous variable (length n)
#' @param y_int Integer ordinal codes 1..K
#' @param K     Number of ordinal categories
#' @param w     Weight vector (use rep(1,n) for unweighted)
#' @param tol   optimize() tolerance
#' @return Named list: rho, gamma, gamma_bounds, loglik, optim_diag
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
    diag    <- if (abs(rho_hat) > 0.999) "boundary" else "interior"

    list(rho          = rho_hat,
         gamma        = thr$gamma,
         gamma_bounds = gb,
         loglik       = ll_hat,
         optim_diag   = diag)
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
#' The SE allows for the thresholds and the mean and SD of x being estimated.
#' Fisher z interval.
#'
#' # compare() support
#' Stores one influence value per subject in `.h1_A`, with SE = sqrt(sum(h1^2)) / n.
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
                             method = c("auto","two-step","bootstrap","jackknife"),
                             n_boot = 500L,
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
    method <- match.arg(method)
    # [0.31.27] OPEN-11 group A: no method argument existed.
    if (identical(method, "auto")) method <- "two-step"

    # [0.32.20] B-159: allows for the thresholds and the mean and SD of x
    infl    <- .ps_influence(rho_hat, z, y_int, gb, w_norm)
    se      <- infl$se
    boot_ci <- NULL;  n_boot_valid <- NA_integer_
    if (method %in% c("bootstrap","jackknife")) {
        rs <- .bootstrap_generic(
                  n = n,
                  refit = function(idx)
                      .ps_twostep(z[idx], y_int[idx], K,
                                  if (is.null(w_norm)) NULL else w_norm[idx])$rho,
                  n_boot = n_boot, alpha = alpha, type = method)
        n_boot_valid <- as.integer(rs$n_boot_valid)
        if (isTRUE(is.finite(rs$SE)) && rs$SE > 0) {
            se <- rs$SE
            if (all(is.finite(c(rs$ci_lower, rs$ci_upper))))
                boot_ci <- c(rs$ci_lower, rs$ci_upper)
        }
    }
    if (is.na(se) && isTRUE(abs(rho_hat) > 0.999))
        warning("corr_polyserial(): the estimate is at its limit, +-1, so there is no SE or ",
                "interval. Some cells of the table are probably empty.", call. = FALSE)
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

    # -- Assemble corr_fit -----------------------------------------------------
    if (!is.null(boot_ci)) { ci_lower <- boot_ci[1];  ci_upper <- boot_ci[2] }

    fit <- new_corr_fit(
        .estimate  = rho_hat,
        .measure   = "polyserial",
        .estimand  = "polyserial_rho",
        .method    = if (method %in% c("bootstrap","jackknife")) method else "two-step",
        .n_boot    = if (identical(method,"bootstrap")) as.integer(n_boot) else NA_integer_,
        .n_boot_valid = n_boot_valid,
        .n         = n,
        .n_eff     = inp$n_eff,
        .alpha     = alpha,
        .se        = se_use,
        .z_se      = z_se_use,
        .z_transform  = "atanh",
        .p_value   = p_value,
        .ci_lower  = ci_lower,
        .ci_upper  = ci_upper,
        .h1_A      = infl$IF,   # SE = sqrt(sum(h1^2)) / n
        .if_obs    = infl$IF,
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
                           raw_data   = list(y = z),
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


# [0.31.37] The .paired_hawkins() override that stood here was one of eleven
# cumulative copies, and every one was clobbered by 08_corrInfer_compare.R,
# which loads last under alphabetical sourcing. Replaced by additive
# registration: order-independent, and resolved by name at call time.
.register_paired_hawkins("polyserial", ".paired_polyserial")
.register_paired_hawkins("polychoric", ".paired_delta")



## == #11b  power() and size() for polychoric and polyserial ===================

#' Fisher z SE times sqrt(n), at a stated rho and the fit's thresholds
#' @noRd
.poly_plan_sd <- function(x, rho) {
    V <- if (identical(x$.measure, "polychoric")) {
        ab <- c(-Inf, x$.thresholds_x, Inf);  bb <- c(-Inf, x$.thresholds_y, Inf)
        .poly_influence(.poly_cell_probs(.poly_F_matrix(ab, bb, rho)), ab, bb, rho,
                        ml = identical(x$.method, "full-ML"))$se^2   # the table sums to 1
    } else {
        z <- qnorm((seq_len(400L) - 0.5) / 400);  z <- z / sqrt(mean(z^2))
        a <- .ps_influence_all(rho, z, x$.thresholds, pnorm(x$.thresholds))
        sum(a$P * a$V^2) / 400
    }
    sqrt(V) / (1 - rho^2)
}

#' [0.32.20] B-170. Both used the Pearson formula, 1 / sqrt(n - 3), which promises
#' too much power: the cut into categories loses information.
#' @noRd
.poly_plan <- function(x, n, power, r0, r1, alpha, scale, ha) {
    fn    <- if (is.null(power)) "power" else "size"
    r1    <- r1 %||% x$.estimate
    alpha <- alpha %||% x$.alpha %||% 0.05
    if (!isTRUE(abs(r0) < 1 && abs(r1) < 0.999))
        stop(fn, "(): r0 and r1 must lie between -1 and 1.", call. = FALSE)
    sd <- .poly_plan_sd(x, r1);  za <- qnorm(1 - alpha / if (ha == "two-sided") 2 else 1)
    f  <- function(n) {
        d <- (atanh(r1) - atanh(r0)) * sqrt(n) / sd
        switch(ha, "two-sided" = pnorm(d - za) + pnorm(-d - za),
               "greater" = pnorm(d - za), "less" = pnorm(-d - za))
    }
    out <- list(r0 = r0, r1 = r1, alpha = alpha, scale = scale, ha = ha,
                measure = x$.measure, estimand = x$.estimand,
                variance_src = "influence, thresholds estimated", margins_src = "from fit")
    if (is.null(power)) {
        n <- n %||% x$.n
        return(structure(c(list(power = f(n), n = n), out), class = "corr_power"))
    }
    if (r1 == r0 || (ha == "greater" && r1 < r0) || (ha == "less" && r1 > r0))
        stop("size(): r1 must differ from r0, in the direction of ha.", call. = FALSE)
    hi <- 8;  while (f(hi) < power && hi < 1e9) hi <- hi * 2
    lo <- if (hi == 8) 3 else hi / 2
    while (hi - lo > 1) { m <- (lo + hi) %/% 2; if (f(m) >= power) hi <- m else lo <- m }
    structure(c(list(n = hi, power = power, power_target = power,
                     power_achieved = f(hi)), out), class = "corr_size")
}

{
    .power_corr_fit_pre_ps <- power.corr_fit
    .size_corr_fit_pre_ps  <- size.corr_fit

    #' @noRd
    power.corr_fit <- function(x, n = NULL, r0 = 0, r1 = NULL, alpha = NULL,
                                scale = NULL, ha = c("two-sided","greater","less"), ...) {
        ha <- match.arg(ha)
        if (isTRUE(x$.measure %in% c("polychoric", "polyserial")))
            return(.poly_plan(x, n, NULL, r0, r1, alpha, scale, ha))
        .power_corr_fit_pre_ps(x = x, n = n, r0 = r0, r1 = r1, alpha = alpha,
                               scale = scale, ha = ha, ...)
    }
    #' @noRd
    size.corr_fit <- function(x, power = 0.80, r0 = 0, r1 = NULL, alpha = NULL,
                               scale = NULL, ha = c("two-sided","greater","less"), ...) {
        ha <- match.arg(ha)
        if (isTRUE(x$.measure %in% c("polychoric", "polyserial")))
            return(.poly_plan(x, NULL, power, r0, r1, alpha, scale, ha))
        .size_corr_fit_pre_ps(x = x, power = power, r0 = r0, r1 = r1, alpha = alpha,
                              scale = scale, ha = ha, ...)
    }
}


## == #12  corr() dispatcher ====================================================

#' Package-level corr() entry point (extended through session 2.11)
#'
#' @export


## == End of corrInfer_polyserial.R (===================================)
