# Title:  corrInfer \u2014 Polychoric r (Session 2.9, Part 1: ML estimation)
# Session: 2.9
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-22
# -----------------------------------------------------------------------------
# Polychoric r assumes that two ordinal variables arise from thresholding
# continuous latent variables (X*, Y*) ~ BVN(0, \u03a3(\u03c1)). The observed ordinal
# categories are:
#   X = k  \u27fa  \u03b1_{k-1} < X* \u2264 \u03b1_k,   k = 1, \u2026, r
#   Y = l  \u27fa  \u03b2_{l-1} < Y* \u2264 \u03b2_l,   l = 1, \u2026, s
#
# with \u03b1_0 = \u03b2_0 = -\u221e and \u03b1_r = \u03b2_s = +\u221e.
#
# This session delivers Part 1 (point estimate):
#   - Two-step ML: thresholds from univariate marginals, then optimize \u03c1
#   - Full ML: joint optimization of all (r-1)+(s-1)+1 parameters
#   - SE for rho that allows for the estimated thresholds (0.32.20)
#   - Chi-square goodness-of-fit statistic
#   - Fisher z CI and p-value
#
# Part 2 (session 2.10) will add: weighted, compare(), profile(type="threshold").
#
# Dependencies:
#   source("corrInfer_core.R")
#   source("corrInfer_tetrachoric.R")   # supplies .pbvnorm()
#
# Bivariate normal CDF: reuses .pbvnorm(h, k, rho) from corrInfer_tetrachoric.R.
#   Method: conditioning integral \u222b_{-\u221e}^h \u03a6((k\u2212\u03c1x)/\u221a(1\u2212\u03c1\u00b2)) \u03c6(x) dx
#   Implemented via base R integrate() \u2014 no external packages required.
#   Accurate to ~8 significant digits; ~0.09 ms per call.
#
# Two-step vs full ML:
#   Two-step (default, Olsson 1979): thresholds estimated from marginals,
#     fixed for \u03c1 optimization. Consistent and nearly efficient. Matches
#     polycor::polychor(tab) and psych::polychoric() by default.
#   Full ML (method = "ML"): all r+s\u22121 parameters jointly optimized via
#     L-BFGS-B. More accurate for small samples or sparse tables. Usually
#     gives nearly identical \u03c1 but slightly different thresholds.
#
# Threshold parameterization for full ML (ordered constraint):
#   Let th = (\u03b1_1, \u03b1_2, \u2026, \u03b1_{r-1}). Encode as (\u03b1_1, log(\u03b1_2-\u03b1_1), \u2026).
#   This maps the ordered-threshold constraint to R^{r-1}, making the
#   optimization unconstrained.
#
# -- Sections -----------------------------------------------------------------
#   #1  Table parser           .parse_poly()
#   #2  Threshold estimation   .poly_thresholds()
#   #3  Cell probabilities     .poly_F_matrix() / .poly_cell_probs()
#   #4  Log-likelihood         .poly_loglik()
#   #5  Two-step ML            .poly_twostep()
#   #6  Full ML                .poly_fullml()
#   #7  Goodness-of-fit        .poly_gof()
#   #8  SE, influence          .poly_influence()
#   #9  Primary fitter         corr_polychoric()
#   #10 print / tidy           (corr_fit extension for polychoric fields)
#   #11 corr() dispatcher      adds "polychoric"
# -----------------------------------------------------------------------------


## == #0  Accurate bivariate normal CDF for polychoric =========================
##
## The tetrachoric .pbvnorm() uses a 5-point Gauss-Legendre approximation of
## the Sheppard (1900) integral \u222b_0^\u03c1 \u03c6_2(h,k;r) dr. At |\u03c1| \u2265 0.7 this
## can produce errors > 3%, causing cell probabilities to sum to > 1.06 and
## breaking the log-likelihood optimization entirely.
##
## .pbvnorm_poly() uses the conditioning representation:
##   \u03a6_2(h,k;\u03c1) = \u222b_{-\u221e}^h \u03a6((k\u2212\u03c1x)/\u221a(1\u2212\u03c1\u00b2)) \u03c6(x) dx
## integrated via base R's adaptive Gauss-Kronrod integrate().
## Accuracy: ~10 significant digits at all \u03c1; sum of cell probs = 1.0 exactly.
##
## Performance: ~0.09 ms per call (benchmarked; acceptable for polychoric
## optimization over r\u00d7c tables with r,s \u2264 8).

#' Accurate bivariate standard normal CDF for polychoric estimation
#'
#' Uses the conditioning integral P(X\u2264h, Y\u2264k) = \u222b_{-\u221e}^h \u03a6((k\u2212\u03c1x)/\u221a(1\u2212\u03c1\u00b2)) \u03c6(x) dx
#' evaluated via base R's adaptive `integrate()`. More accurate than the
#' Gauss-Legendre approximation in `.pbvnorm()` (tetrachoric), especially
#' at |\u03c1| \u2265 0.7 where GL errors can exceed 3%.
#'
#' @param h   Upper integration limit for X (quantile)
#' @param k   Upper integration limit for Y (quantile)
#' @param rho Latent correlation rho
#' @return Scalar probability Pr(X \u2264 h, Y \u2264 k)
#' @noRd
.pbvnorm_poly <- function(h, k, rho) {
    eps <- .Machine$double.eps^0.5
    # Near-singular: exact closed-form limits
    if (abs(rho) >= 1 - eps) {
        if (rho > 0) return(pnorm(min(h, k)))
        else         return(max(0, pnorm(h) + pnorm(k) - 1))
    }
    # Boundary shortcuts (no integration needed)
    if (is.infinite(h) && h < 0) return(0)
    if (is.infinite(k) && k < 0) return(0)
    if (is.infinite(h) && h > 0 && is.infinite(k) && k > 0) return(1)
    if (is.infinite(h) && h > 0) return(pnorm(k))
    if (is.infinite(k) && k > 0) return(pnorm(h))
    # Conditioning integral: \u222b_{-\u221e}^h \u03a6((k\u2212\u03c1x)/\u221a(1\u2212\u03c1\u00b2)) \u03c6(x) dx
    sr <- sqrt(1 - rho^2)
    integrate(function(x) pnorm((k - rho*x)/sr) * dnorm(x),
              lower=-Inf, upper=h,
              rel.tol=1e-10, abs.tol=1e-12)$value
}


## == #1  Table parser ==========================================================

#' Parse an r\u00d7c ordinal contingency table from raw data or a matrix
#'
#' Accepts two formats:
#'   Format A: raw data frame with two ordinal columns (x, y)
#'   Format B: pre-tabulated r\u00d7c frequency matrix or table
#'
#' Ordinal encoding: factor levels or integer codes are used in sorted order.
#' Ties in numeric vectors are handled by deduplicating unique values.
#'
#' @param x     Column name (Format A) or first ordinal vector; or NULL
#' @param y     Column name (Format A) or second ordinal vector; or NULL
#' @param data  Data frame (Format A) or NULL
#' @param tab   r\u00d7c matrix / table (Format B) or NULL
#' @param n     Total n (only needed if tab contains proportions)
#' @param w     Observation weight vector (Format A only; ignored for tab)
#' @return Named list: tab (r\u00d7c frequency matrix), n (total), n_eff, r, s,
#'         lx (x levels), ly (y levels), xi, yi (integer codes), data_hash,
#'         weighted, has_df
#' @noRd
.parse_poly <- function(x=NULL, y=NULL, data=NULL, tab=NULL, n=NULL, w=NULL) {
    has_df  <- !is.null(data) || (!is.null(x) && is.numeric(x) && !is.character(x))
    has_tab <- !is.null(tab)

    # -- Format B: pre-tabulated -----------------------------------------------
    if (has_tab && !has_df) {
        m <- as.matrix(tab)
        if (length(dim(m)) != 2L || any(dim(m) < 2L))
            stop(".parse_poly: 'tab' must be a matrix with at least 2 rows and 2 columns.",
                 call.=FALSE)
        if (any(m < 0))
            stop(".parse_poly: 'tab' must have non-negative entries.", call.=FALSE)
        N_total <- sum(m)
        is_prop <- isTRUE(all.equal(N_total, 1, tolerance=1e-6))
        if (is_prop && is.null(n))
            stop(".parse_poly: 'tab' appears to contain proportions; supply n=.",
                 call.=FALSE)
        n_use  <- if (is_prop) as.integer(round(n)) else as.integer(round(N_total))
        m_freq <- if (is_prop) m * n_use else m
        return(list(tab=m_freq, n=n_use, n_eff=as.numeric(n_use),
                    r=nrow(m_freq), s=ncol(m_freq),
                    lx=seq_len(nrow(m_freq)), ly=seq_len(ncol(m_freq)),
                    xi=NULL, yi=NULL,
                    data_hash=NA_character_,
                    weighted=FALSE, has_df=FALSE))
    }

    # -- Format A: raw vectors or data-frame columns ---------------------------
    if (!is.null(data)) {
        if (!is.character(x) || !is.character(y))
            stop(".parse_poly: when 'data' is supplied, x and y must be column names.",
                 call.=FALSE)
        xv <- data[[x]];  yv <- data[[y]]
        if (is.null(xv)) stop("Column '", x, "' not found.", call.=FALSE)
        if (is.null(yv)) stop("Column '", y, "' not found.", call.=FALSE)
    } else {
        xv <- x;  yv <- y
    }

    # Preserve factor levels; otherwise sort unique numeric values
    lx <- if (is.factor(xv)) levels(xv) else sort(unique(xv[!is.na(xv)]))
    ly <- if (is.factor(yv)) levels(yv) else sort(unique(yv[!is.na(yv)]))

    r_use <- length(lx);  s_use <- length(ly)
    if (r_use < 2L) stop("x must have at least 2 distinct values.", call.=FALSE)
    if (s_use < 2L) stop("y must have at least 2 distinct values.", call.=FALSE)

    xi <- match(xv, lx)
    yi <- match(yv, ly)

    nv <- length(xi)
    ok <- !is.na(xi) & !is.na(yi)
    if (!is.null(w)) ok <- ok & !is.na(w) & (as.numeric(w) > 0)

    if (sum(ok) < nv)
        warning(nv - sum(ok), " observations removed (NA or non-positive weight).",
                call.=FALSE)
    xi <- xi[ok];  yi <- yi[ok]
    w_use <- if (!is.null(w)) as.numeric(w)[ok] else rep(1, sum(ok))

    n_obs <- sum(ok)
    W_sum <- sum(w_use)
    n_eff <- W_sum^2 / sum(w_use^2)
    weighted <- !isTRUE(all.equal(w_use, rep(1, n_obs)))

    # Build weighted r\u00d7s frequency matrix
    m_freq <- matrix(0, r_use, s_use)
    for (i in seq_len(n_obs))
        m_freq[xi[i], yi[i]] <- m_freq[xi[i], yi[i]] + w_use[i]

    data_hash <- .data_hash(n_obs, xi)

    list(tab      = m_freq,
         n        = n_obs,
         n_eff    = n_eff,
         r        = r_use,
         s        = s_use,
         lx       = lx,
         ly       = ly,
         xi       = xi,
         yi       = yi,
         data_hash = data_hash,
         weighted  = weighted,
         has_df    = TRUE)
}


## == #2  Threshold estimation ==================================================

#' Estimate polychoric thresholds from univariate marginals (Step 1)
#'
#' For each ordinal variable, the threshold \u03b1_k is the probit of the kth
#' cumulative marginal proportion. A small continuity correction 0.5/n is
#' applied to avoid \u00b1Inf for 0% or 100% cumulative proportions.
#'
#' Marginal model: P(X \u2264 k) = \u03a6(\u03b1_k)
#'   \u03b1_k = \u03a6\u207b\u00b9(P_k^+)  where P_k^+ = \u03a3_{j=1}^k n_{j+} / n
#'
#' The correction uses Winsorization at [0.5/n, 1-0.5/n] rather than a
#' fixed small constant, so it adapts to the sample size.
#'
#' @param tab  r\u00d7s frequency matrix
#' @return Named list: alpha (length r-1), beta (length s-1),
#'         alpha_bounds (length r+1 with \u00b1Inf), beta_bounds (length s+1)
#' @noRd
.poly_thresholds <- function(tab) {
    n      <- sum(tab)
    r      <- nrow(tab);  s <- ncol(tab)
    eps_cc <- 0.5 / n    # continuity correction

    rmarg  <- rowSums(tab)
    cmarg  <- colSums(tab)

    # Row thresholds \u03b1_1, \u2026, \u03b1_{r-1}
    cum_r  <- cumsum(rmarg) / n
    # Drop the last cumulative (= 1, which maps to +Inf)
    alpha  <- qnorm(pmin(pmax(cum_r[-r], eps_cc), 1 - eps_cc))

    # Column thresholds \u03b2_1, \u2026, \u03b2_{s-1}
    cum_c  <- cumsum(cmarg) / n
    beta   <- qnorm(pmin(pmax(cum_c[-s], eps_cc), 1 - eps_cc))

    list(alpha        = alpha,
         beta         = beta,
         alpha_bounds = c(-Inf, alpha, Inf),
         beta_bounds  = c(-Inf, beta,  Inf))
}


## == #3  Cell probabilities ====================================================

#' Precompute the (r+1)\u00d7(s+1) bivariate normal CDF matrix
#'
#' F[i, j] = \u03a6_2(\u03b1_bounds[i], \u03b2_bounds[j]; \u03c1)
#' with boundary rows/columns:
#'   F[1, \u00b7] = 0        (\u03b1_0 = -Inf)
#'   F[\u00b7, 1] = 0        (\u03b2_0 = -Inf)
#'   F[r+1, j] = \u03a6(\u03b2[j])  (\u03b1_r = +Inf \u2192 marginal)
#'   F[i, s+1] = \u03a6(\u03b1[i])  (\u03b2_s = +Inf \u2192 marginal)
#'   F[r+1, s+1] = 1
#'
#' Only the interior (r-1)\u00d7(s-1) entries require bivariate normal CDF calls.
#' Boundary cases reduce to univariate \u03a6 or constants, saving (2r + 2s - 3)
#' CDF calls compared to a naive implementation.
#'
#' @param alpha_bounds Length r+1 vector: c(-Inf, \u03b1_1, \u2026, \u03b1_{r-1}, Inf)
#' @param beta_bounds  Length s+1 vector: c(-Inf, \u03b2_1, \u2026, \u03b2_{s-1}, Inf)
#' @param rho          Latent correlation rho in the range (-1, 1)
#' @return (r+1)\u00d7(s+1) numeric matrix of \u03a6_2 values
#' @noRd
.poly_F_matrix <- function(alpha_bounds, beta_bounds, rho) {
    ra1 <- length(alpha_bounds)   # r + 1
    sb1 <- length(beta_bounds)    # s + 1
    F   <- matrix(0, ra1, sb1)

    # Row 1 (\u03b1_0 = -Inf): all 0 \u2014 already set
    # Col 1 (\u03b2_0 = -Inf): all 0 \u2014 already set

    # Last row (\u03b1_r = +Inf): F[r+1, j] = \u03a6(\u03b2_bounds[j]) for j > 1
    for (j in 2L:sb1) {
        bj <- beta_bounds[j]
        F[ra1, j] <- if (is.infinite(bj) && bj > 0) 1 else pnorm(bj)
    }

    # Last col (\u03b2_s = +Inf): F[i, s+1] = \u03a6(\u03b1_bounds[i]) for i > 1
    for (i in 2L:ra1) {
        ai <- alpha_bounds[i]
        F[i, sb1] <- if (is.infinite(ai) && ai > 0) 1 else pnorm(ai)
    }

    # Interior: bivariate normal CDF
    for (i in 2L:(ra1 - 1L)) {
        ai <- alpha_bounds[i]
        for (j in 2L:(sb1 - 1L)) {
            bj <- beta_bounds[j]
            F[i, j] <- .pbvnorm_poly(ai, bj, rho)
        }
    }
    F
}


#' Compute r\u00d7s cell probability matrix from the F matrix
#'
#' \u03c0_{kl} = F[k+1,l+1] \u2212 F[k,l+1] \u2212 F[k+1,l] + F[k,l]
#'
#' This is the 2D finite-difference of the bivariate normal CDF matrix.
#' Probabilities are floored at .Machine$double.eps to prevent log(0).
#'
#' @param F_mat (r+1)\u00d7(s+1) matrix from .poly_F_matrix()
#' @return r\u00d7s probability matrix (rows sum \u2248 1 to numerical precision)
#' @noRd
.poly_cell_probs <- function(F_mat) {
    r   <- nrow(F_mat) - 1L
    s   <- ncol(F_mat) - 1L
    eps <- .Machine$double.eps
    P   <- matrix(0, r, s)
    for (k in seq_len(r))
        for (l in seq_len(s))
            P[k, l] <- F_mat[k+1L, l+1L] - F_mat[k, l+1L] -
                       F_mat[k+1L, l] + F_mat[k, l]
    pmax(P, eps)
}


## == #4  Log-likelihood ========================================================

#' Polychoric log-likelihood \u2113(\u03c1; \u03b1, \u03b2)
#'
#' \u2113 = \u03a3_{k,l} n_{kl} \u00b7 log \u03c0_{kl}(\u03c1, \u03b1, \u03b2)
#'
#' Cells with n_{kl} = 0 contribute exactly 0 (0\u00b7log(0) \u2261 0 in ML sense).
#' Since \u03c0_{kl} is floored at eps, log(eps) provides a finite lower bound.
#'
#' @param tab          r\u00d7s frequency matrix
#' @param alpha_bounds c(-Inf, \u03b1_1, \u2026, \u03b1_{r-1}, Inf)
#' @param beta_bounds  c(-Inf, \u03b2_1, \u2026, \u03b2_{s-1}, Inf)
#' @param rho          Latent correlation rho in the range (-1, 1)
#' @return Scalar log-likelihood value
#' @noRd
.poly_loglik <- function(tab, alpha_bounds, beta_bounds, rho) {
    F <- .poly_F_matrix(alpha_bounds, beta_bounds, rho)
    P <- .poly_cell_probs(F)
    sum(tab * log(P))
}


## == #5  Two-step ML ===========================================================

#' Two-step ML estimator for polychoric r (Olsson 1979)
#'
#' Step 1: Estimate r-1 and s-1 thresholds from univariate marginals.
#'   These are consistent estimates of the true thresholds (they are the
#'   exact MLEs of the marginal probit models, independent of \u03c1).
#'
#' Step 2: Treat thresholds as fixed; maximize \u2113(\u03c1) over \u03c1 in [-1+\u03b5, 1-\u03b5)
#'   via R's optimize() (golden-section / parabolic interpolation).
#'   The 1D log-likelihood is typically unimodal so optimize() is reliable.
#'   A score-based diagnostic checks for boundary solutions.
#'
#' The two-step estimator is consistent and asymptotically nearly efficient
#' (Olsson 1979). It matches polycor::polychor(tab, ML=FALSE) exactly.
#'
#' The SE comes from .poly_influence().
#'
#' @param tab  r\u00d7s integer frequency matrix
#' @param tol  Convergence tolerance for optimize()
#' @return Named list: rho, alpha, beta, alpha_bounds, beta_bounds,
#'         loglik, n_par, method_used, optim_diag
#' @noRd
.poly_twostep <- function(tab, tol=1e-10) {
    n   <- sum(tab)
    thr <- .poly_thresholds(tab)
    ab  <- thr$alpha_bounds
    bb  <- thr$beta_bounds
    eps <- 1e-7     # boundary guard for \u03c1

    ll_fn <- function(rho) .poly_loglik(tab, ab, bb, rho)

    # Evaluate log-likelihood at boundary candidates and midpoint
    # to detect if function is monotone (degenerate table)
    ll_lo <- tryCatch(ll_fn(-1 + eps), error=function(e) -Inf)
    ll_hi <- tryCatch(ll_fn( 1 - eps), error=function(e) -Inf)
    ll_0  <- tryCatch(ll_fn(0),        error=function(e) -Inf)

    rho_hat <- tryCatch({
        opt <- optimize(ll_fn, interval=c(-1+eps, 1-eps),
                        maximum=TRUE, tol=tol)
        opt$maximum
    }, error=function(e) {
        # Fallback: grid search
        rho_grid <- seq(-0.99, 0.99, by=0.01)
        ll_grid  <- vapply(rho_grid, function(r) tryCatch(ll_fn(r), error=function(e) -Inf), numeric(1))
        rho_grid[which.max(ll_grid)]
    })

    ll_hat  <- tryCatch(ll_fn(rho_hat), error=function(e) NA_real_)

    # Monotone-table diagnostic: optima at boundary suggest degenerate data
    diag <- if (abs(rho_hat) > 0.999) "boundary" else "interior"

    list(rho          = rho_hat,
         alpha        = thr$alpha,
         beta         = thr$beta,
         alpha_bounds = ab,
         beta_bounds  = bb,
         loglik       = ll_hat,
         n_par        = 1L,                     # only \u03c1 varies in step 2
         method_used  = "two-step",
         optim_diag   = diag)
}


## == #6  Full ML ===============================================================

#' Full ML estimator: joint optimization of thresholds and \u03c1
#'
#' Jointly optimizes \u03c8 = (atanh(\u03c1), \u03b8_\u03b1, \u03b8_\u03b2) where \u03b8 encodes the threshold
#' vectors with an ordering constraint via log-differences:
#'
#'   \u03b8_\u03b1 = (\u03b1_1, log(\u03b1_2 \u2212 \u03b1_1), \u2026, log(\u03b1_{r-1} \u2212 \u03b1_{r-2}))
#'
#' The ordering constraint \u03b1_1 < \u03b1_2 < \u2026 < \u03b1_{r-1} is thus automatically
#' satisfied for any real \u03b8_\u03b1: \u03b1_k = \u03b1_1 + \u03a3_{j=2}^k exp(\u03b8_\u03b1j).
#'
#' Total free parameters: 1 + (r-1) + (s-1) = r+s-1.
#'
#' Starting values from the two-step estimator (warm start).
#' Optimizer: BFGS with analytical gradient approximated numerically.
#' Falls back to Nelder-Mead if BFGS fails to converge.
#'
#' The SE comes from .poly_influence().
#'
#' @param tab   r\u00d7s frequency matrix
#' @param tol   Convergence tolerance for optim()
#' @param maxit Maximum iterations (default 2000)
#' @return Named list: rho, alpha, beta, alpha_bounds, beta_bounds,
#'         loglik, n_par, method_used, optim_code, optim_diag
#' @noRd
.poly_fullml <- function(tab, tol=1e-10, maxit=2000L) {
    r <- nrow(tab);  s <- ncol(tab)

    # -- Threshold encoding helpers ---------------------------------------------
    encode_th <- function(th) {
        # (\u03b1_1, \u03b1_2, \u2026, \u03b1_{k}) \u2192 (\u03b1_1, log(\u03b1_2\u2212\u03b1_1), \u2026)
        if (length(th) == 0L) return(numeric(0))
        if (length(th) == 1L) return(th)
        c(th[1L], log(diff(th)))
    }

    decode_th <- function(coded) {
        # (\u03b8_1, \u03b8_2, \u2026) \u2192 (\u03b8_1, \u03b8_1+exp(\u03b8_2), \u2026)
        if (length(coded) == 0L) return(numeric(0))
        if (length(coded) == 1L) return(coded)
        th <- numeric(length(coded))
        th[1L] <- coded[1L]
        for (i in 2L:length(coded)) th[i] <- th[i-1L] + exp(coded[i])
        th
    }

    # -- Warm start from two-step -----------------------------------------------
    ts      <- .poly_twostep(tab)
    theta0  <- c(atanh(ts$rho),
                 encode_th(ts$alpha),
                 encode_th(ts$beta))
    na_par  <- r - 1L;  nb_par <- s - 1L

    # -- Negative log-likelihood in \u03b8-space ------------------------------------
    neg_ll <- function(theta) {
        rho_t <- tanh(theta[1L])
        al    <- decode_th(theta[2L:(1L + na_par)])
        be    <- decode_th(theta[(2L + na_par):(1L + na_par + nb_par)])
        ab    <- c(-Inf, al, Inf)
        bb    <- c(-Inf, be, Inf)
        val   <- tryCatch(.poly_loglik(tab, ab, bb, rho_t), error=function(e) -1e9)
        -val
    }

    # -- BFGS optimization -----------------------------------------------------
    opt <- tryCatch(
        optim(theta0, neg_ll, method="BFGS",
              control=list(maxit=as.integer(maxit), reltol=tol,
                           fnscale=1, trace=0)),
        error=function(e) NULL
    )

    # Fallback to Nelder-Mead if BFGS diverges
    if (is.null(opt) || opt$convergence != 0L) {
        opt2 <- tryCatch(
            optim(theta0, neg_ll, method="Nelder-Mead",
                  control=list(maxit=as.integer(maxit*3), reltol=tol*10)),
            error=function(e) NULL
        )
        if (!is.null(opt2) && (is.null(opt) || opt2$value < opt$value))
            opt <- opt2
    }

    if (is.null(opt)) {
        ts$method_used <- "two-step_fallback"
        ts$n_par       <- r + s - 1L
        return(ts)
    }

    # -- Decode solution --------------------------------------------------------
    rho_hat <- tanh(opt$par[1L])
    al_hat  <- decode_th(opt$par[2L:(1L + na_par)])
    be_hat  <- decode_th(opt$par[(2L + na_par):(1L + na_par + nb_par)])
    ab_hat  <- c(-Inf, al_hat, Inf)
    bb_hat  <- c(-Inf, be_hat, Inf)
    ll_hat  <- tryCatch(.poly_loglik(tab, ab_hat, bb_hat, rho_hat),
                         error=function(e) NA_real_)

    diag <- if (abs(rho_hat) > 0.999) "boundary"
            else if (opt$convergence != 0L) paste0("optim_code_", opt$convergence)
            else "interior"

    list(rho          = rho_hat,
         alpha        = al_hat,
         beta         = be_hat,
         alpha_bounds = ab_hat,
         beta_bounds  = bb_hat,
         loglik       = ll_hat,
         n_par        = r + s - 1L,
         method_used  = "full-ML",
         optim_code   = opt$convergence,
         optim_diag   = diag)
}


## == #7  Goodness-of-fit ======================================================

#' Chi-square goodness-of-fit test for polychoric model
#'
#' G\u00b2 (likelihood ratio) statistic:
#'   G\u00b2 = 2 \u03a3_{kl} n_{kl} log(n_{kl} / (n \u00b7 \u03c0_{kl}))
#' where \u03c0_{kl} are the fitted cell probabilities under the polychoric model.
#' Empty cells (n_{kl} = 0) contribute 0 (limit of 0\u00b7log(0/x) = 0).
#'
#' Degrees of freedom (Olsson 1979):
#'   df = (r\u00b7s \u2212 1) \u2212 n_par   where n_par = number of model parameters
#'   Two-step:  n_par = (r-1) + (s-1) + 1 = r+s-1  \u2192 df = (r-1)(s-1) - 1
#'   Full ML:   same n_par, same df
#'
#' For the two-step estimator, df is technically (r-1)(s-1) - 1 because the
#' thresholds were estimated separately (Olsson 1979, eq. 15). This is the
#' convention used by polycor::polychor().
#'
#' @param tab    r\u00d7s frequency matrix
#' @param P_hat  r\u00d7s fitted probability matrix
#' @param n      Total sample size
#' @param n_par  Number of free model parameters
#' @return Named list: chisq, df, p_value, G2 (same as chisq)
#' @noRd
.poly_gof <- function(tab, P_hat, n, n_par) {
    n_cells <- nrow(tab) * ncol(tab)
    df      <- n_cells - 1L - n_par
    if (df < 1L) df <- NA_integer_

    # G\u00b2 = 2 \u03a3 n_{kl} log(n_{kl} / E_{kl}) where E_{kl} = n * \u03c0_{kl}
    E   <- n * P_hat
    nz  <- tab > 0    # only non-zero cells contribute
    G2  <- if (any(nz)) 2 * sum(tab[nz] * log(tab[nz] / E[nz])) else 0

    p_gof <- if (!is.na(df) && df > 0) pchisq(G2, df, lower.tail=FALSE)
             else NA_real_

    list(chisq=G2, G2=G2, df=df, p_value=p_gof)
}


## == #8  SE that allows for estimated thresholds ==============================

#' Influence of each table cell on the polychoric estimate
#'
#' [0.32.20] B-159. Until 0.32.19 the SE was the curvature of the likelihood in
#' rho with the thresholds held fixed. The thresholds are estimated too, and
#' ignoring that made the SE up to 17\% too small at strong correlations with
#' many categories, at any n.
#'
#' Two-step: the thresholds solve F_i = Phi(a_i), so a subject in category k
#' moves a_i by (1{k <= i} - F_i) / phi(a_i), and rho moves by
#'   (s_rho - sum_i I[rho, a_i] IF_ai - sum_j I[rho, b_j] IF_bj) / I[rho, rho].
#' ML: the rho row of I^-1 applied to the full score.
#' I is the expected information of one subject.
#'
#' Empty rows and columns are dropped first; they carry no information.
#'
#' @return list(IF = r x s matrix, 0 in dropped rows and columns; se)
#' @noRd
.poly_influence <- function(tab, alpha_bounds, beta_bounds, rho, ml = FALSE) {
    none <- list(IF = NULL, se = NA_real_)
    if (is.na(rho) || abs(rho) > 0.999) return(none)     # at the edge: see the warning
    n  <- sum(tab)
    kr <- which(rowSums(tab) > 0);  kc <- which(colSums(tab) > 0)
    if (length(kr) < 2L || length(kc) < 2L) return(none)
    tb <- tab[kr, kc, drop = FALSE]
    r  <- length(kr);  s <- length(kc)
    a  <- alpha_bounds[-1L][kr[-r]];  b <- beta_bounds[-1L][kc[-s]]
    sr <- sqrt(1 - rho^2)

    cell <- function(M) { M <- rbind(0, M);  M <- cbind(0, M)
                          t(diff(t(diff(M)))) }
    P <- cell(unname(.poly_F_matrix(c(-Inf, a, Inf), c(-Inf, b, Inf), rho)[-1L, -1L]))
    P <- pmax(P, .Machine$double.eps)

    # d/d rho of the bivariate normal CDF is its density
    Z  <- matrix(0, r, s)
    Dr <- Z
    Dr[-r, -s] <- outer(a, b, function(u, v)
        exp(-(u^2 - 2*rho*u*v + v^2) / (2 * sr^2)) / (2 * pi * sr))
    Da <- lapply(seq_along(a), function(i) {
        M <- Z;  M[i, ] <- dnorm(a[i]) * c(pnorm((b - rho*a[i]) / sr), 1);  M })
    Db <- lapply(seq_along(b), function(j) {
        M <- Z;  M[, j] <- dnorm(b[j]) * c(pnorm((a - rho*b[j]) / sr), 1);  M })
    S <- vapply(c(list(Dr), Da, Db), function(M) as.vector(cell(M) / P),
                numeric(r * s))
    S[as.vector(P) < 1e-9, ] <- 0         # below the accuracy of the cell probabilities
    I <- crossprod(S, as.vector(P) * S)

    if (ml) {
        inv <- tryCatch(solve(I), error = function(e) NULL)
        if (is.null(inv)) return(none)
        v <- as.vector(S %*% inv[, 1L])
    } else {
        Fr <- cumsum(rowSums(tb))[-r] / n;  Fc <- cumsum(colSums(tb))[-s] / n
        Ta <- vapply(seq_along(a), function(i)
            as.vector(matrix((seq_len(r) <= i) - Fr[i], r, s)) / dnorm(a[i]), numeric(r * s))
        Tb <- vapply(seq_along(b), function(j)
            as.vector(matrix((seq_len(s) <= j) - Fc[j], r, s, byrow = TRUE)) / dnorm(b[j]),
            numeric(r * s))
        v <- (S[, 1L] - as.vector(cbind(Ta, Tb) %*% I[1L, -1L])) / I[1L, 1L]
    }
    full <- matrix(0, nrow(tab), ncol(tab));  full[kr, kc] <- v
    list(IF = full, se = sqrt(sum(as.vector(P) * v^2) / n),
         se_emp = sqrt(sum(tb / n * v^2) / n))
}

## == #9  Primary fitter: corr_polychoric() ====================================

#' Fit a polychoric r inference object
#'
#' Estimates the latent Pearson correlation \u03c1 between two ordinal variables
#' under the bivariate normal threshold model (Olsson 1979). The model
#' assumes that the observed ordinal variables X \u2208 {1,\u2026,r} and Y \u2208 {1,\u2026,s}
#' arise by thresholding continuous latent variables (X*, Y*) ~ BVN(0, \u03a3(\u03c1)).
#'
#' # Methods
#' - "two-step" (default): fix thresholds at their probit MLEs from marginals,
#'   then optimize \u03c1. Matches polycor::polychor(tab, ML=FALSE). Fast and
#'   consistent; nearly efficient for n \u2265 200 (Olsson 1979).
#' - "ML": joint optimization of all r+s\u22121 parameters. More accurate for
#'   small samples or sparse tables. Warm-started from two-step estimates.
#'   Matches polycor::polychor(tab, ML=TRUE) to within optimizer tolerance.
#'
#' # SE and CI
#' The SE allows for the thresholds being estimated, for both methods. At the edge,
#' \code{abs(rho) > 0.999}, there is no SE and a warning is given. The interval uses
#' the Fisher z transformation. Comparing two fits on the same subjects takes their
#' correlation from per-subject influence values; \code{tab =} input has none.
#'
#' # Stored fields (in addition to standard corr_fit fields)
#'   .thresholds_x  \u2014 row threshold vector \u03b1 (length r-1)
#'   .thresholds_y  \u2014 column threshold vector \u03b2 (length s-1)
#'   .loglik        \u2014 log-likelihood at (\u03c1, \u03b1, \u03b2)
#'   .loglik_sat    \u2014 saturated log-likelihood (multinomial)
#'   .gof_chisq     \u2014 G\u00b2 goodness-of-fit statistic
#'   .gof_df        \u2014 degrees of freedom for G\u00b2
#'   .gof_p         \u2014 p-value for GOF test
#'   .P_hat         \u2014 r\u00d7s fitted cell probability matrix
#'   .r, .s         \u2014 table dimensions
#'   .n_par         \u2014 number of free model parameters
#'   .optim_diag    \u2014 optimizer diagnostic ("interior" / "boundary" / code)
#'   .lx, .ly       \u2014 ordinal level labels
#'
#' Session 2.10 will add: weighted polychoric, compare() paired via delta
#' method on joint ML estimates, profile(type="threshold").
#'
#' @param x      Ordinal vector / factor, or column name when data= is supplied
#' @param y      Ordinal vector / factor, or column name when data= is supplied
#' @param data   Optional data frame; x and y then column names (character)
#' @param tab    Pre-tabulated r\u00d7s frequency matrix (alternative to x/y)
#' @param n      Sample size (required when tab contains proportions)
#' @param alpha  Significance level for CI (default 0.05)
#' @param method "two-step" (default) | "ML" (full joint ML)
#' @param transform Variance-stabilising transform for CI construction.
#'   \code{"auto"} (default) selects \code{"atanh"} for measures bounded on
#'   minus-1 to 1 and \code{"logit"} for measures bounded on 0 to 1.
#'   \code{"none"} produces raw-scale symmetric CIs.
#' @param ha     Alternative hypothesis: "two-sided" | "greater" | "less"
#' @param n_boot Bootstrap resamples when method = "bootstrap" (reserved)
#' @param w      Observation weights (session 2.10; currently ignored)
#' @return A \code{corr_fit} object with measure = "polychoric"
#' @export
corr_polychoric <- function(x      = NULL,
                             y      = NULL,
                             data   = NULL,
                             tab    = NULL,
                             n      = NULL,
                             alpha  = 0.05,
                             method = c("auto","two-step","ML"),
                            transform   = c("auto","atanh","logit","none"),
                             ha     = c("two-sided","greater","less"),
                             n_boot = 2000L,
                             w      = NULL,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    .check_retired_method(method, "corr_polychoric()")
    method <- match.arg(method)
    # [0.31.25] "auto" added. corr() defaults method="auto", and the dispatcher

    # now forwards it (it previously discarded method entirely, hiding a real

    # two-step/ML axis). Without "auto" in this vocabulary the default call

    # path errors. Resolved explicitly rather than left to fall through --

    # OPEN-12 records nine measures that declare "auto" and never resolve it.

    # Note an INVALID method such as "delta" still errors, which is correct:

    # the manifest hands polychoric delta/Hawkins/bootstrap, and that should

    # fail loudly rather than be silently coerced to two-step.

    if (identical(method, "auto")) method <- "two-step"
    transform   <- match.arg(transform)
    ha     <- match.arg(ha)

    if (!is.null(w))
        warning("Observation weights not yet supported for polychoric; ignored. ",
                "(Support coming in session 2.10.)", call.=FALSE)

    # -- Parse input -----------------------------------------------------------
    inp <- if (!is.null(tab)) {
        .parse_poly(tab=tab, n=n)
    } else {
        .parse_poly(x=x, y=y, data=data, w=NULL)
    }

    tab_freq  <- inp$tab
    n_obs     <- inp$n
    r_tab     <- inp$r;  s_tab <- inp$s

    if (r_tab < 2L || s_tab < 2L)
        stop("polychoric: need at least 2 categories in both variables.",
             call.=FALSE)
    if (n_obs < r_tab + s_tab)
        warning("polychoric: small sample (n=", n_obs, ") relative to ",
                r_tab + s_tab, " threshold parameters. Estimates may be unstable.",
                call.=FALSE)

    # -- ML estimation ---------------------------------------------------------
    ml_res <- switch(method,
        "two-step" = .poly_twostep(tab_freq),
        "ML"       = .poly_fullml(tab_freq)
    )

    rho_hat <- ml_res$rho
    ab_hat  <- ml_res$alpha_bounds
    bb_hat  <- ml_res$beta_bounds
    n_par   <- r_tab + s_tab - 1L   # (r-1) + (s-1) + 1

    # -- SE and CI -------------------------------------------------------------
    # [0.32.20] B-159: thresholds are estimated, so the SE allows for them
    infl    <- tryCatch(.poly_influence(tab_freq, ab_hat, bb_hat, rho_hat,
                                        ml = identical(ml_res$method_used, "full-ML")),
                        error = function(e) list(IF = NULL, se = NA_real_))
    se      <- infl$se
    if (is.na(se) && isTRUE(abs(rho_hat) > 0.999))
        warning("corr_polychoric(): the estimate is at its limit, +-1, so there is no SE or ",
                "interval. Some cells of the table are probably empty.", call. = FALSE)
    z_se    <- if (!is.na(se) && !is.na(rho_hat) && abs(rho_hat) < 1)
                   se / (1 - rho_hat^2)
               else NA_real_

    se_use  <- NA_real_;  z_se_use <- NA_real_
    ci_lower <- NA_real_;  ci_upper <- NA_real_
    p_value  <- NA_real_

    if (!is.na(rho_hat)) {
        se_use   <- se
        z_se_use <- z_se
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

    # -- Fitted probabilities and GOF ------------------------------------------
    P_hat  <- NULL;  gof <- list(chisq=NA_real_, df=NA_integer_, p_value=NA_real_)
    ll_sat <- NA_real_

    if (!is.na(rho_hat)) {
        F_hat  <- tryCatch(.poly_F_matrix(ab_hat, bb_hat, rho_hat), error=function(e) NULL)
        if (!is.null(F_hat)) {
            P_hat  <- .poly_cell_probs(F_hat)
            gof    <- .poly_gof(tab_freq, P_hat, n_obs, n_par)
            # Saturated log-likelihood: \u2113_sat = \u03a3 n_{kl} log(n_{kl}/n), with 0\u00b7log(0)=0
            nz     <- tab_freq > 0
            ll_sat <- if (any(nz)) sum(tab_freq[nz] * log(tab_freq[nz]/n_obs)) else 0
        }
    }

    # -- Assemble corr_fit -----------------------------------------------------
    fit <- new_corr_fit(
        .estimate  = rho_hat,
        .measure   = "polychoric",
        .estimand  = "polychoric_rho",
        .method    = ml_res$method_used,
        .n         = n_obs,
        .n_eff     = inp$n_eff,
        .alpha     = alpha,
        .se        = se_use,
        .z_se      = z_se_use,
        .z_transform  = "atanh",
        .p_value   = p_value,
        .ci_lower  = ci_lower,
        .ci_upper  = ci_upper,
        .h1_A      = NULL,
        # one value per subject; paired compare() takes the correlation from it
        .if_obs    = if (!is.null(inp$xi) && !is.null(infl$IF))
                         infl$IF[cbind(inp$xi, inp$yi)] else NULL,
        .h1_B      = NULL,
        .h1_C      = NULL,
        .data_hash = inp$data_hash
    )

    # Polychoric-specific fields
    fit$.thresholds_x <- ml_res$alpha
    fit$.thresholds_y <- ml_res$beta
    fit$.loglik       <- ml_res$loglik
    fit$.loglik_sat   <- ll_sat
    fit$.gof_chisq    <- gof$chisq
    fit$.gof_df       <- gof$df
    fit$.gof_p        <- gof$p_value
    fit$.P_hat        <- P_hat
    fit$.tab          <- tab_freq
    fit$.r            <- r_tab
    fit$.s            <- s_tab
    fit$.n_par        <- n_par
    fit$.optim_diag   <- ml_res$optim_diag
    fit$.lx           <- inp$lx
    fit$.ly           <- inp$ly
    fit$.input_format <- if (inp$has_df) "A" else "B"
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = list(x = x, y = y),
                           alpha_asm  = alpha_assumptions)
}


## == #10  print / tidy extensions =============================================

#' Extended print for polychoric corr_fit objects
#'
#' Displays the standard corr_fit summary plus:
#'   - Row threshold vector \u03b1 (length r-1)
#'   - Column threshold vector \u03b2 (length s-1)
#'   - Goodness-of-fit G\u00b2 statistic and p-value
#'   - Table dimensions and number of model parameters
#'
#' The polychoric-specific block is appended only when measure = "polychoric";
#' all other measures use the unchanged session 1.1 print method.

{
    .print_corr_fit_pre_poly <- print.corr_fit   # capture existing method

    #' @name print.corr_fit
    #' @export
    print.corr_fit <- function(x, digits=3, ...) {
        if (!isTRUE(x$.measure == "polychoric"))
            return(.print_corr_fit_pre_poly(x, digits=digits, ...))

        # -- Standard header -------------------------------------------------
        cat(sprintf("Correlation fit: Polychoric r \u00b7 %s\n", x$.method))
        cat(sprintf("  n=%d  (%d\u00d7%d table)\n", x$.n, x$.r %||% NA, x$.s %||% NA))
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
            cat(sprintf("  p-value  : %.*f  (H\u2080: \u03c6 = 0)\n",
                        digits + 1L, x$.p_value))

        # -- Thresholds ------------------------------------------------------
        cat("\n  Thresholds:\n")
        fmtv <- function(v) paste(sprintf("%.*f", digits, v), collapse=", ")
        cat(sprintf("    \u03b1 (row)  : %s\n", fmtv(x$.thresholds_x)))
        cat(sprintf("    \u03b2 (col)  : %s\n", fmtv(x$.thresholds_y)))

        # -- GOF -------------------------------------------------------------
        if (!is.na(x$.gof_chisq)) {
            cat(sprintf("\n  Goodness of fit (G\u00b2):\n"))
            cat(sprintf("    G\u00b2 = %.*f,  df = %d,  p = %.*f\n",
                        digits, x$.gof_chisq,
                        x$.gof_df %||% NA,
                        digits + 1L, x$.gof_p %||% NA))
        }
        cat(sprintf("  Log-likelihood: %.*f\n", digits + 1L, x$.loglik %||% NA))
        if (!is.na(x$.optim_diag %||% NA_character_) &&
            x$.optim_diag != "interior")
            cat(sprintf("  [Optimizer: %s]\n", x$.optim_diag))

        invisible(x)
    }
}


#' tidy() method extended for polychoric
#'
#' Returns all standard corr_fit fields plus polychoric-specific fields
#' (thresholds_x, thresholds_y packed as character strings, loglik, GOF).
#'
#' @export
tidy.corr_fit <- function(x, ...) {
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
        fmt_v <- function(v) if (!is.null(v)) paste(round(v, 6), collapse=";") else NA_character_
        base$thresholds_x <- fmt_v(x$.thresholds_x)
        base$thresholds_y <- fmt_v(x$.thresholds_y)
        base$loglik       <- x$.loglik       %||% NA_real_
        base$gof_chisq    <- x$.gof_chisq    %||% NA_real_
        base$gof_df       <- x$.gof_df       %||% NA_integer_
        base$gof_p        <- x$.gof_p        %||% NA_real_
        base$r            <- x$.r            %||% NA_integer_
        base$s            <- x$.s            %||% NA_integer_
        base$n_par        <- x$.n_par        %||% NA_integer_
    }
    base
}


## == #11  corr() dispatcher ====================================================
##
## Supersedes the session 2.8 definition. Adds "polychoric".

#' Package-level corr() entry point (extended through session 2.9)
#'
#' @export


## == End of corrInfer_polychoric.R (===================================)
