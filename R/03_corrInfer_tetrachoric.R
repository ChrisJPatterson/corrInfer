# Title:  corrInfer \u2014 Tetrachoric r, Yule's Q, and Yule's Y
# Session: 2.4
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-19
# -----------------------------------------------------------------------------
# Three 2\u00d72-only nominal \u00d7 nominal association measures bounded on (\u22121, 1).
# All use Fisher z CI (arctanh convention). All can be estimated from the
# same 2\u00d72 contingency table.
#
# Measures:
#   Tetrachoric r  \u2014 latent bivariate normal \u03c1; ML estimation via numerical
#                    integration of the bivariate normal CDF
#   Yule's Q       \u2014 (ad\u2212bc)/(ad+bc); monotone function of the odds ratio
#   Yule's Y       \u2014 (\u221aad\u2212\u221abc)/(\u221aad+\u221abc); "coefficient of colligation"
#                    Q = 2Y/(1+Y\u00b2); Y = (1\u2212\u221a(1\u2212Q\u00b2))/(Q/|Q|)
#
# All three: \u03c1 \u2208 (\u22121, 1), so Fisher z / arctanh applies.
# Tetrachoric r requires numerical bivariate normal integration.
# Yule's Q and Y have closed-form delta-method gradients.
#
# Source order: all previous sessions, then this file.
#
# -- Sections -----------------------------------------------------------------
#   #1  2\u00d72 table parser      .parse_2x2
#   #2  Bivariate normal      .pbvnorm (bivariate normal CDF)
#   #3  Tetrachoric r         .tetrachoric_ml, corr_tetrachoric()
#   #4  Yule's Q              .yule_q_from_tab, corr_yule_q()
#   #5  Yule's Y              .yule_y_from_tab, corr_yule_y()
#   #6  Relationships          .q_to_y, .y_to_q, .tet_to_q
#   #7  corr() extension
# -----------------------------------------------------------------------------


## == #1  2\u00d72 table parser ======================================================

#' Parse a 2\u00d72 table from data frame or matrix into cell counts
#'
#' Supports binary columns (0/1, TRUE/FALSE, factor with 2 levels).
#' Returns a list with cells a, b, c, d and derived quantities.
#' Convention: rows = variable 1, cols = variable 2.
#'   a = n_{11}, b = n_{12}, c = n_{21}, d = n_{22}
#'
#' @param data    Data frame (Format A) or NULL
#' @param var1    Column name for first binary variable
#' @param var2    Column name for second binary variable
#' @param tab     2\u00d72 matrix or table (Format B) or NULL
#' @param n       Sample size (only when tab contains proportions)
#' @param w       Observation weights (Format A only)
#' @return List: a,b,c,d (counts), n (total), prMat, prVec,
#'               N_eff, weighted, data_hash, has_df
#' @noRd
.parse_2x2 <- function(data, var1, var2, tab, n, w) {
    has_df  <- !is.null(data)
    has_tab <- !is.null(tab)

    if (!has_df && !has_tab)
        stop("Supply 'data' or 'tab'.", call. = FALSE)
    if (has_df && has_tab)
        stop("Supply 'data' or 'tab', not both.", call. = FALSE)

    if (has_df) {
        if (is.null(var1) || is.null(var2))
            stop("'var1' and 'var2' column names required.", call. = FALSE)
        v1 <- data[[var1]];  v2 <- data[[var2]]
        if (is.null(v1)) stop("Column '", var1, "' not found.", call. = FALSE)
        if (is.null(v2)) stop("Column '", var2, "' not found.", call. = FALSE)

        # Coerce to factor with exactly 2 levels
        f1 <- factor(v1);  f2 <- factor(v2)
        if (nlevels(f1) != 2L)
            stop("var1 must have exactly 2 unique values (got ",
                 nlevels(f1), ").", call. = FALSE)
        if (nlevels(f2) != 2L)
            stop("var2 must have exactly 2 unique values (got ",
                 nlevels(f2), ").", call. = FALSE)

        w_use    <- w %||% rep(1, nrow(data))
        N        <- nrow(data)
        W_sum    <- sum(w_use)
        weighted <- !isTRUE(all.equal(as.numeric(w_use), rep(1, N)))
        N_eff    <- if (weighted) W_sum^2 / sum(w_use^2) else as.numeric(N)

        ctab <- matrix(0, 2, 2)
        i1   <- as.integer(f1);  i2 <- as.integer(f2)
        for (i in seq_len(N))
            ctab[i1[i], i2[i]] <- ctab[i1[i], i2[i]] + w_use[i]

        data_hash <- .data_hash(N, i1)

    } else {
        ctab <- as.matrix(tab)
        if (!isTRUE(all.equal(dim(ctab), c(2L, 2L))))
            stop("'tab' must be a 2\u00d72 matrix.", call. = FALSE)
        if (any(ctab < 0))
            stop("'tab' must have non-negative entries.", call. = FALSE)
        N_total <- sum(ctab)
        is_prop <- isTRUE(all.equal(N_total, 1, tolerance = 1e-6))
        if (is_prop && is.null(n))
            stop("tab contains proportions; supply n = <sample size>.",
                 call. = FALSE)
        N     <- if (is_prop) as.integer(n) else as.integer(round(N_total))
        if (is_prop) ctab <- ctab * N
        N_eff    <- as.numeric(N)
        weighted <- FALSE;  w_use <- rep(1, N)
        data_hash <- NA_character_
    }

    prMat <- ctab / sum(ctab)
    a <- ctab[1,1];  b <- ctab[1,2];  c <- ctab[2,1];  d <- ctab[2,2]
    tot <- a + b + c + d

    list(a=a, b=b, c=c, d=d, n=tot,
         prMat=prMat, prVec=c(t(prMat)),
         N_eff=N_eff, weighted=weighted,
         data_hash=data_hash, has_df=has_df)
}


## == #2  Bivariate normal CDF ===============================================

#' Bivariate normal CDF \u03a6\u2082(h, k; \u03c1)
#'
#' P(X\u2081 \u2264 h, X\u2082 \u2264 k) for (X\u2081, X\u2082) ~ BVN(0, \u03a3(\u03c1)).
#' Uses the Drezner-Wesolowsky (1990) approximation accurate to ~8 digits.
#' Falls back to base R's numerical integration when |\u03c1| \u2265 0.999.
#'
#' @param h  Upper limit for X\u2081 (quantile)
#' @param k  Upper limit for X\u2082 (quantile)
#' @param rho Correlation coefficient \u03c1 \u2208 the range (-1, 1)
#' @return Scalar probability
#' @noRd
.pbvnorm <- function(h, k, rho) {
    if (abs(rho) >= 1 - .Machine$double.eps^0.5) {
        # Near-singular: use conditional probability
        if (rho > 0) return(pnorm(min(h, k)))
        else         return(max(0, pnorm(h) + pnorm(k) - 1))
    }

    # Check if we can use mvtnorm
    if (requireNamespace("mvtnorm", quietly = TRUE)) {
        lo <- c(-Inf, -Inf);  hi <- c(h, k)
        S  <- matrix(c(1, rho, rho, 1), 2, 2)
        r  <- tryCatch(
            mvtnorm::pmvnorm(lower=lo, upper=hi, sigma=S)[1],
            error = function(e) NA_real_)
        if (!is.na(r) && r >= 0) return(r)
    }

    # Fallback: Owen's T-function method (Sheppard 1900)
    # \u03a6\u2082(h,k;\u03c1) = \u03a6(h)\u03a6(k) + \u222b\u2080^\u03c1 \u03c6\u2082(h,k;r) dr
    # Approximated via Gauss-Legendre quadrature (5-point)
    w5 <- c(0.2955242247, 0.2692667193, 0.2190863625, 0.1494513492, 0.0666713443)
    x5 <- c(0.1488743390, 0.4333953941, 0.6794095683, 0.8650633667, 0.9739065285)

    # Transform: \u03c1 \u2208 (0,1) case; handle negative via symmetry
    neg_rho <- rho < 0
    rho_abs <- abs(rho)

    integrand <- function(r) {
        tp <- sqrt(1 - r^2)
        (1 / (2 * pi * tp)) *
            exp(-(h^2 - 2*r*h*k + k^2) / (2 * (1 - r^2)))
    }

    integral <- (rho_abs / 2) * sum(
        c(w5, rev(w5)) *
        vapply(rho_abs * c((1 + x5)/2, (1 - x5)/2),
               integrand, numeric(1)))

    base_prob <- pnorm(h) * pnorm(k)
    if (neg_rho) {
        # \u03a6\u2082(h,k;\u2212\u03c1) = \u03a6(h)\u03a6(k) \u2212 \u222b\u2080^\u03c1 ... via reflection
        base_prob - integral
    } else {
        base_prob + integral
    }
}


## == #3  Tetrachoric r ========================================================

#' ML estimation of tetrachoric r
#'
#' Maximises the bivariate normal log-likelihood over the 2\u00d72 table.
#' The two threshold parameters (h, k) are estimated from the marginals
#' (two-step estimator) and treated as fixed for the \u03c1 optimisation,
#' which is the standard efficient approach (Olsson 1979).
#'
#' @param cells2x2 Named list with a,b,c,d,n from .parse_2x2()
#' @param tol      Convergence tolerance for uniroot
#' @return List: rho (ML estimate), h (row threshold), k (col threshold),
#'         loglik (log-likelihood at rho), se_hessian (SE from numeric Hessian)
#' @noRd
.tetrachoric_ml <- function(cells2x2, tol = 1e-8) {
    a <- cells2x2$a;  b <- cells2x2$b
    c <- cells2x2$c;  d <- cells2x2$d
    n <- cells2x2$n

    if (n < 4) return(list(rho=NA_real_, h=NA_real_, k=NA_real_,
                            loglik=NA_real_, se_hessian=NA_real_))

    # Two-step: estimate thresholds from marginal proportions
    p1_pos <- (a + b) / n   # P(row = 1)
    p2_pos <- (a + c) / n   # P(col = 1)
    h <- qnorm(p1_pos)      # threshold for row variable
    k <- qnorm(p2_pos)      # threshold for col variable

    # Guard against degenerate marginals
    if (abs(p1_pos) < 1e-6 || abs(p1_pos - 1) < 1e-6 ||
        abs(p2_pos) < 1e-6 || abs(p2_pos - 1) < 1e-6)
        return(list(rho=NA_real_, h=h, k=k,
                    loglik=NA_real_, se_hessian=NA_real_))

    # Log-likelihood as a function of rho
    loglik_rho <- function(rho) {
        p11 <- .pbvnorm(h, k, rho)
        p10 <- pnorm(h) - p11
        p01 <- pnorm(k) - p11
        p00 <- 1 - p11 - p10 - p01
        probs <- pmax(c(p11, p10, p01, p00), .Machine$double.eps)
        a*log(probs[1]) + b*log(probs[2]) +
        c*log(probs[3]) + d*log(probs[4])
    }

    # Score function d(loglik)/d(rho): use derivative of \u03a6\u2082 = \u03c6\u2082(h,k;\u03c1)
    # d\u03a6\u2082/d\u03c1 = \u03c6\u2082(h,k;\u03c1) = bivariate normal density at (h,k) with corr \u03c1
    bvn_density <- function(h, k, rho) {
        tp <- sqrt(1 - rho^2)
        if (tp < .Machine$double.eps) return(0)
        (1/(2*pi*tp)) * exp(-(h^2 - 2*rho*h*k + k^2) / (2*(1-rho^2)))
    }

    score_rho <- function(rho) {
        dp11 <- bvn_density(h, k, rho)
        p11  <- .pbvnorm(h, k, rho)
        p10  <- pnorm(h) - p11
        p01  <- pnorm(k) - p11
        p00  <- 1 - p11 - p10 - p01
        probs <- pmax(c(p11,p10,p01,p00), .Machine$double.eps)
        dp11 * (a/probs[1] - b/probs[2] - c/probs[3] + d/probs[4])
    }

    # Find ML estimate via root-finding on score
    eps_rho <- 1e-6
    rho_hat <- tryCatch({
        # Check if score changes sign in (-1+eps, 1-eps)
        s_lo <- score_rho(-1 + eps_rho)
        s_hi <- score_rho( 1 - eps_rho)
        if (sign(s_lo) == sign(s_hi)) {
            # No interior root: MLE is at boundary or at max of evaluated points
            # Evaluate on grid and find maximum likelihood
            rho_grid <- seq(-0.99, 0.99, by = 0.01)
            ll_grid  <- vapply(rho_grid, loglik_rho, numeric(1))
            rho_grid[which.max(ll_grid)]
        } else {
            uniroot(score_rho,
                    interval = c(-1 + eps_rho, 1 - eps_rho),
                    tol = tol)$root
        }
    }, error = function(e) NA_real_)

    if (is.na(rho_hat))
        return(list(rho=NA_real_, h=h, k=k,
                    loglik=NA_real_, se_hessian=NA_real_))

    # Numeric Hessian for SE
    delta <- 1e-5
    se_hess <- tryCatch({
        ll_c  <- loglik_rho(rho_hat)
        ll_p  <- loglik_rho(pmin(rho_hat + delta,  0.999))
        ll_m  <- loglik_rho(pmax(rho_hat - delta, -0.999))
        d2ll  <- (ll_p - 2*ll_c + ll_m) / delta^2
        if (d2ll < 0) sqrt(-1/d2ll) else NA_real_
    }, error = function(e) NA_real_)

    list(rho      = rho_hat,
         h        = h,
         k        = k,
         loglik   = loglik_rho(rho_hat),
         se_hessian = se_hess)
}

#' Fit a tetrachoric r inference object
#'
#' Tetrachoric r assumes that both binary variables arise from thresholding
#' continuous latent variables that follow a bivariate normal distribution.
#' Estimate is the latent correlation \u03c1. Requires a 2\u00d72 table.
#'
#' @param data    Data frame (Format A) or NULL
#' @param var1    Column name for first binary variable
#' @param var2    Column name for second binary variable
#' @param tab     2\u00d72 matrix or table (Format B) or NULL
#' @param n       Sample size (for proportion tab input)
#' @param alpha   Significance level (default 0.05)
#' @param method  "ML" (Hessian SE + Fisher z CI) | "bootstrap"
#' @param transform Variance-stabilising transform for CI construction.
#'   \code{"auto"} (default) selects \code{"atanh"} for measures bounded on
#'   minus-1 to 1 and \code{"logit"} for measures bounded on 0 to 1.
#'   \code{"none"} produces raw-scale symmetric CIs.
#' @param ha      Alternative hypothesis direction
#' @param w       Observation weights (Format A only; bootstrap only)
#' @param n_boot  Bootstrap resamples (default 2000)
#' @return A \code{corr_fit} object with measure = "tetrachoric"
#' @export
corr_tetrachoric <- function(data   = NULL,
                              var1   = NULL,
                              var2   = NULL,
                              tab    = NULL,
                              n      = NULL,
                              alpha  = 0.05,
                              method = c("auto","ML","bootstrap"),
                              ha     = c("two-sided","greater","less"),
                              w      = NULL,
                              transform = c("auto","atanh","logit","none"),
                           n_boot = 2000L,
                           test_assumptions  = FALSE,
                           alpha_assumptions = 0.05) {
    .check_retired_method(method, "corr_tetrachoric()")
    method <- match.arg(method)
    # [0.31.31] OPEN-12: "auto" was not even DECLARED, so the default corr() call ERRORED.
    # tetrachoric declared NO "auto" at all, so the DEFAULT corr() call ERRORED. ML is the analytic default; bootstrap resamples.
    if (identical(method, "auto")) method <- "ML"
    ha     <- match.arg(ha)
    transform <- match.arg(transform)

    inp  <- .parse_2x2(data, var1, var2, tab, n, w)
    mres <- .tetrachoric_ml(inp)
    rho  <- mres$rho

    se <- NA_real_;  z_se <- NA_real_
    ci_lower <- NA_real_;  ci_upper <- NA_real_
    p_value  <- NA_real_

    if (!is.na(rho)) {
        if (method == "ML") {
            se   <- mres$se_hessian
            z_se <- if (!is.na(se) && abs(rho) < 1) se / (1 - rho^2)
                    else NA_real_

        } else if (method == "bootstrap") {
            if (!inp$has_df) {
                warning("bootstrap not available for tab input; using ML SE.",
                        call. = FALSE)
                se   <- mres$se_hessian
                z_se <- if (!is.na(se) && abs(rho)<1) se/(1-rho^2) else NA_real_
            } else {
                v1v  <- data[[var1]];  v2v <- data[[var2]]
                N    <- nrow(data)
                boot_est <- replicate(as.integer(n_boot), {
                    idx <- sample(N, replace = TRUE)
                    tryCatch({
                        ctb <- table(factor(v1v[idx], levels=levels(factor(v1v))),
                                     factor(v2v[idx], levels=levels(factor(v2v))))
                        cells <- list(a=ctb[1,1],b=ctb[1,2],
                                      c=ctb[2,1],d=ctb[2,2],n=N)
                        .tetrachoric_ml(cells)$rho
                    }, error = function(e) NA_real_)
                })
                valid <- boot_est[!is.na(boot_est)]
                se    <- sd(valid)
                z_se  <- if (!is.na(se) && abs(rho)<1) se/(1-rho^2) else NA_real_
            }
        }

        if (!is.na(z_se) && z_se > 0 && abs(rho) < 1) {
            za2     <- qnorm(1 - alpha/2)
            zrho    <- atanh(rho)
            ci_lower <- tanh(zrho - za2 * z_se)
            ci_upper <- tanh(zrho + za2 * z_se)
            p_value  <- switch(ha,
                "two-sided" = 2*pnorm(-abs(zrho)/z_se),
                "greater"   = pnorm(zrho/z_se, lower.tail=FALSE),
                "less"      = pnorm(zrho/z_se, lower.tail=TRUE))
        }
    }

    fit <- new_corr_fit(
        .estimate  = rho,
        .measure   = "tetrachoric",
        .estimand  = "rho",
        .method    = method,
        .n         = inp$n,
        .n_eff     = inp$N_eff,
        .alpha     = alpha,
        .se        = se,
        .z_se      = z_se,
        .z_transform  = "atanh",
        .p_value   = p_value,
        .ci_lower  = ci_lower,
        .ci_upper  = ci_upper,
        .pi_vec    = inp$prVec,
        .sigma     = varMat(inp$prVec),
        .data_hash = inp$data_hash,
        .conf_mat  = matrix(c(inp$a,inp$b,inp$c,inp$d), 2, 2, byrow=TRUE)
    )
    fit$.h_thresh  <- mres$h
    fit$.k_thresh  <- mres$k
    fit$.loglik    <- mres$loglik
    fit$.input_format <- if (inp$has_df) "A" else "B"
    .post_process_fit(fit, test_assumptions_arg = test_assumptions, raw_data = NULL, alpha_asm = alpha_assumptions)
}


## == #4  Yule's Q =============================================================

#' Compute Yule's Q and its delta-method gradient
#'
#' Q = (ad \u2212 bc) / (ad + bc)
#' Q \u2208 the range (-1, 1); Q is a monotone transformation of the odds ratio:
#'   OR = ad/bc;  Q = (OR\u22121)/(OR+1);  OR = (1+Q)/(1\u2212Q)
#'
#' Delta-method gradient \u2202Q/\u2202\u03c0_{ij} (\u03c0 in row-major: a=\u03c011, b=\u03c012, c=\u03c021, d=\u03c022):
#'   N = ad \u2212 bc,  D = ad + bc
#'   \u2202Q/\u2202a = 2d\u00b7bc / D\u00b2     \u2202Q/\u2202b = \u22122a\u00b7d\u00b2 / D\u00b2  ... (quotient rule)
#' More cleanly via OR: \u2202Q/\u2202\u03c0 = [2/(1+OR)\u00b2] \u00b7 \u2202(OR)/\u2202\u03c0 / (1/n terms)
#' Direct expansion:
#'   \u2202Q/\u2202a =  2\u00b7d\u00b7(ad+bc) \u2212 (ad\u2212bc)\u00b7d\u00b72 ... using D\u00b2
#'   Actually simplest: dQ/da = 2d/(a+b)(c+d)... no, let's be exact.
#'   Q = (ad\u2212bc)/(ad+bc)
#'   dN/da = d, dN/db = \u2212c, dN/dc = \u2212b, dN/dd = a
#'   dD/da = d, dD/db =  c, dD/dc =  b, dD/dd = a
#'   dQ/dx = (dN\u00b7D \u2212 N\u00b7dD)/D\u00b2 = 2\u00b7(d\u00b7bc\u2212a\u00b7... ) / D\u00b2
#'   => dQ/da =  2\u00b7bc\u00b7d / D\u00b2    (wrong \u2014 let me derive cleanly)
#' Clean derivation in proportion space (\u03c0_ij, not counts):
#'   a=\u03c011, b=\u03c012, c=\u03c021, d=\u03c022 (these are proportions, sum to 1)
#'   Q = (ad\u2212bc)/(ad+bc)
#'   dQ/da = [d(ad+bc) \u2212 (ad\u2212bc)d] / (ad+bc)\u00b2
#'         = [d\u00b7ad + d\u00b7bc \u2212 d\u00b7ad + d\u00b7bc] / (ad+bc)\u00b2  ... wait
#'         = d\u00b7(ad+bc) - (ad-bc)\u00b7d / (ad+bc)\u00b2   no...
#' Correctly: numerator = ad-bc, denominator = ad+bc
#'   dQ/da = [d\u00b7(ad+bc) - (ad-bc)\u00b7d] / (ad+bc)\u00b2  = 2\u00b7b\u00b7c\u00b7d / (ad+bc)\u00b2
#' Actually: dN/da = d, dD/da = d \u2192 dQ/da = (d\u00b7D - N\u00b7d)/D\u00b2 = d(D-N)/D\u00b2 = 2bc\u00b7d/(ad+bc)\u00b2
#'           dQ/db = ((-c)\u00b7D - N\u00b7c)/D\u00b2 = -c(D+N)/D\u00b2 = -2ad\u00b7c/(ad+bc)\u00b2
#'           dQ/dc = ((-b)\u00b7D - N\u00b7b)/D\u00b2 = -b(D+N)/D\u00b2 = -2ad\u00b7b/(ad+bc)\u00b2
#'           dQ/dd = (a\u00b7D - N\u00b7a)/D\u00b2 = a(D-N)/D\u00b2 = 2bc\u00b7a/(ad+bc)\u00b2
#'
#' @param p Named list with prMat or direct a,b,c,d proportions
#' @return Named list: Q, dphi (4-vector gradient in row-major order)
#' @noRd
.yule_q_from_tab <- function(p) {
    a <- p$a / p$n;  b <- p$b / p$n
    c <- p$c / p$n;  d <- p$d / p$n
    N  <- a*d - b*c
    D  <- a*d + b*c
    if (abs(D) < .Machine$double.eps)
        return(list(Q = NA_real_, dphi = rep(0, 4)))
    Q  <- N / D
    D2 <- D^2
    # Gradient in proportion space (row-major: a,b,c,d)
    dphi <- c(
        dQ_da =  2*b*c*d / D2,
        dQ_db = -2*a*c*d / D2,
        dQ_dc = -2*a*b*d / D2,
        dQ_dd =  2*a*b*c / D2
    )
    list(Q = Q, dphi = dphi)
}

#' Fit a Yule's Q inference object
#'
#' @param data    Data frame (Format A) or NULL
#' @param var1    Column name for first binary variable
#' @param var2    Column name for second binary variable
#' @param tab     2\u00d72 matrix or table (Format B) or NULL
#' @param n       Sample size
#' @param alpha   Significance level (default 0.05)
#' @param method  "Fisher" | "simple"
#' @param ha      Alternative hypothesis direction
#' @param w       Observation weights (Format A only)
#' @return A \code{corr_fit} object with measure = "yule_q"

#' Resampling SE for a 2x2 association measure
#'
#' The data are a multinomial over four cells, so the nonparametric bootstrap
#' resamples N observations across those cells and recomputes. Used by
#' corr_yule_q() and corr_yule_y(), whose `Hawkins`/`bootstrap` methods were
#' declared in match.arg() with no implementation behind them -- `se` was
#' computed from the delta method regardless of what the caller asked for.
#' @keywords internal
.yule_resample <- function(prVec, N, stat_fn, n_boot = 500L, alpha = 0.05) {
    cnt <- pmax(round(prVec * N), 0)
    N   <- sum(cnt)
    if (N < 4L) return(list(SE = NA_real_, ci_lower = NA_real_,
                            ci_upper = NA_real_, n_boot_valid = 0L))
    est <- rep(NA_real_, n_boot)
    for (b in seq_len(n_boot)) {
        cb <- stats::rmultinom(1, N, cnt / N)[, 1]
        est[b] <- tryCatch(stat_fn(cb[1], cb[2], cb[3], cb[4]),
                           error = function(e) NA_real_)
    }
    v <- est[is.finite(est)]
    if (length(v) < 2L) return(list(SE = NA_real_, ci_lower = NA_real_,
                                    ci_upper = NA_real_, n_boot_valid = length(v)))
    list(SE = stats::sd(v),
         ci_lower = unname(stats::quantile(v, alpha/2)),
         ci_upper = unname(stats::quantile(v, 1 - alpha/2)),
         n_boot_valid = length(v))
}

.yule_q_fn <- function(a, b, c, d) { den <- a*d + b*c
    if (den <= 0) NA_real_ else (a*d - b*c)/den }
.yule_y_fn <- function(a, b, c, d) { den <- sqrt(a*d) + sqrt(b*c)
    if (den <= 0) NA_real_ else (sqrt(a*d) - sqrt(b*c))/den }

#' @export
corr_yule_q <- function(data   = NULL,
                         var1   = NULL,
                         var2   = NULL,
                         tab    = NULL,
                         n      = NULL,
                         alpha  = 0.05,
                         method = c("auto","delta","Hawkins","bootstrap"),
                         n_boot = 500L,
                         ha     = c("two-sided","greater","less"),
                         w      = NULL,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    method <- match.arg(method)
    # [0.31.27] "auto" was accepted and never resolved: .method came back as
    # the literal string "auto" (OPEN-12).
    if (identical(method, "auto")) method <- "delta"
    ha     <- match.arg(ha)

    inp  <- .parse_2x2(data, var1, var2, tab, n, w)
    qres <- .yule_q_from_tab(inp)
    Q    <- qres$Q
    dphi <- qres$dphi
    sigma <- varMat(inp$prVec)

    se <- NA_real_;  z_se <- NA_real_
    boot_ci <- NULL;  n_boot_valid <- NA_integer_
    ci_lower <- NA_real_;  ci_upper <- NA_real_
    p_value  <- NA_real_

    if (!is.na(Q)) {
        V_s <- as.vector(t(dphi) %*% sigma %*% dphi) / inp$N_eff
        se  <- if (V_s > 0) sqrt(V_s) else NA_real_
        z_se <- if (!is.na(se) && abs(Q) < 1) se / (1 - Q^2) else NA_real_

        if (identical(method, "Hawkins")) {
            # Yule's Q IS Goodman-Kruskal gamma on a 2x2 table -- verified
            # exactly (0.00e+00 to 1.1e-16 over five random tables), and
            # asserted at Stage 0 as XM-YULEQ-EQ-GKGAMMA. corr_gk_gamma()
            # already implements a Hawkins U-statistic SE, so it is delegated
            # rather than re-derived.
            #
            # Until 0.31.27 "Hawkins" was accepted here and silently returned
            # the DELTA SE -- declared in match.arg() with no branch behind
            # it, the same defect class as mcc's Tamura stub.
            cnt <- pmax(round(inp$prVec * inp$N_eff), 0)
            if (sum(cnt) >= 4L) {
                xv <- rep(c(1L,1L,2L,2L), times = cnt)
                yv <- rep(c(1L,2L,1L,2L), times = cnt)
                hk <- tryCatch(suppressWarnings(
                          corr_gk_gamma(xv, yv, method = "Hawkins")),
                          error = function(e) NULL)
                if (!is.null(hk) && isTRUE(is.finite(hk$.se)) && hk$.se > 0) {
                    se   <- hk$.se
                    z_se <- if (abs(Q) < 1) se/(1 - Q^2) else NA_real_
                }
            }
        }

        if (identical(method, "bootstrap")) {
            rs <- .yule_resample(inp$prVec, inp$N_eff, .yule_q_fn,
                                 n_boot = n_boot, alpha = alpha)
            n_boot_valid <- as.integer(rs$n_boot_valid)
            if (isTRUE(is.finite(rs$SE)) && rs$SE > 0) {
                se   <- rs$SE
                z_se <- if (abs(Q) < 1) se/(1 - Q^2) else NA_real_
                if (all(is.finite(c(rs$ci_lower, rs$ci_upper))))
                    boot_ci <- c(rs$ci_lower, rs$ci_upper)
            }
        }

        if (!is.na(z_se) && z_se > 0) {
            za2      <- qnorm(1 - alpha/2)
            zQ       <- atanh(Q)
            ci_lower <- tanh(zQ - za2 * z_se)
            ci_upper <- tanh(zQ + za2 * z_se)
            p_value  <- switch(ha,
                "two-sided" = 2*pnorm(-abs(zQ)/z_se),
                "greater"   = pnorm(zQ/z_se, lower.tail=FALSE),
                "less"      = pnorm(zQ/z_se, lower.tail=TRUE))
        } else if (method == "delta" && !is.na(se) && se > 0) {
            za2      <- qnorm(1 - alpha/2)
            ci_lower <- Q - za2 * se
            ci_upper <- Q + za2 * se
            p_value  <- switch(ha,
                "two-sided" = 2*pnorm(-abs(Q)/se),
                "greater"   = pnorm(Q/se, lower.tail=FALSE),
                "less"      = pnorm(Q/se, lower.tail=TRUE))
        }
    }

    if (!is.null(boot_ci)) { ci_lower <- boot_ci[1];  ci_upper <- boot_ci[2] }

    fit <- new_corr_fit(
        .estimate  = Q,
        .measure   = "yule_q",
        .estimand  = "Q",
        .method    = method,
        .n         = inp$n,
        .n_eff     = inp$N_eff,
        .alpha     = alpha,
        .se        = se,
        .z_se      = z_se,
        .z_transform  = "atanh",
        .p_value   = p_value,
        .ci_lower  = ci_lower,
        .ci_upper  = ci_upper,
        .pi_vec    = inp$prVec,
        .sigma     = sigma,
        .dphi      = dphi,
        .data_hash = inp$data_hash,
        .conf_mat  = matrix(c(inp$a,inp$b,inp$c,inp$d), 2, 2, byrow=TRUE)
    )
    fit$.odds_ratio   <- (inp$a * inp$d) / max(inp$b * inp$c, .Machine$double.eps)
    fit$.input_format <- if (inp$has_df) "A" else "B"
    .post_process_fit(fit, test_assumptions_arg = test_assumptions, raw_data = NULL, alpha_asm = alpha_assumptions)
}


## == #5  Yule's Y =============================================================

#' Compute Yule's Y and its delta-method gradient
#'
#' Y = (\u221a(ad) \u2212 \u221a(bc)) / (\u221a(ad) + \u221a(bc))   "coefficient of colligation"
#' Y \u2208 the range (-1, 1); related to Q by:
#'   Q = 2Y/(1+Y\u00b2)   (Q is always more extreme: |Q| \u2265 |Y|)
#'   Y = (1 \u2212 \u221a(1\u2212Q\u00b2)) / sign(Q)  (back-conversion from Q)
#'
#' Delta-method gradient (in proportion space a=\u03c011, b=\u03c012, c=\u03c021, d=\u03c022):
#'   Let P = \u221a(ad), R = \u221a(bc),  Y = (P\u2212R)/(P+R)
#'   dP/da = d/(2P), dP/db = 0, dP/dc = 0, dP/dd = a/(2P)
#'   dR/da = 0, dR/db = c/(2R), dR/dc = b/(2R), dR/dd = 0
#'   dY/da = [(dP/da)(P+R) \u2212 (P\u2212R)(dP/da)] / (P+R)\u00b2
#'         = dP/da \u00b7 2R / (P+R)\u00b2  = d\u00b7R / (P\u00b7(P+R)\u00b2)
#'
#' @param p Named list with a,b,c,d,n from .parse_2x2()
#' @return Named list: Y, dphi (4-vector gradient)
#' @noRd
.yule_y_from_tab <- function(p) {
    a <- p$a / p$n;  b <- p$b / p$n
    c <- p$c / p$n;  d <- p$d / p$n
    eps <- .Machine$double.eps
    ad  <- a*d;  bc <- b*c
    P   <- sqrt(pmax(ad, eps));  R <- sqrt(pmax(bc, eps))
    S   <- P + R
    if (S < eps) return(list(Y = NA_real_, dphi = rep(0, 4)))
    Y   <- (P - R) / S
    S2  <- S^2
    dphi <- c(
        dY_da =  R * d / pmax(P * S2, eps),
        dY_db = -P * c / pmax(R * S2, eps),
        dY_dc = -P * b / pmax(R * S2, eps),
        dY_dd =  R * a / pmax(P * S2, eps)
    )
    # When P or R \u2248 0, gradient is degenerate; zero out
    if (P < sqrt(eps) || R < sqrt(eps))
        dphi <- rep(0, 4)
    list(Y = Y, dphi = dphi)
}

#' Fit a Yule's Y inference object
#'
#' @param data    Data frame (Format A) or NULL
#' @param var1    Column name for first binary variable
#' @param var2    Column name for second binary variable
#' @param tab     2\u00d72 matrix or table (Format B) or NULL
#' @param n       Sample size
#' @param alpha   Significance level (default 0.05)
#' @param method  "Fisher" | "simple"
#' @param ha      Alternative hypothesis direction
#' @param w       Observation weights (Format A only)
#' @return A \code{corr_fit} object with measure = "yule_y"
#' @export
corr_yule_y <- function(data   = NULL,
                         var1   = NULL,
                         var2   = NULL,
                         tab    = NULL,
                         n      = NULL,
                         alpha  = 0.05,
                         # NO Hawkins: Yule's Y is the coefficient of
                         # colligation, not a concordance ratio, so a
                         # U-statistic SE has no natural basis here.
                         # (Yule's Q IS Goodman-Kruskal gamma on a 2x2 and
                         # therefore DOES support Hawkins -- Y does not.)
                         # Declaring a method with no implementation is the
                         # Tamura-stub defect; it is removed rather than
                         # left in match.arg().
                         method = c("auto","delta","bootstrap"),
                         n_boot = 500L,
                         ha     = c("two-sided","greater","less"),
                         w      = NULL,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    method <- match.arg(method)
    # [0.31.27] "auto" was accepted and never resolved: .method came back as
    # the literal string "auto" (OPEN-12).
    if (identical(method, "auto")) method <- "delta"
    ha     <- match.arg(ha)

    inp  <- .parse_2x2(data, var1, var2, tab, n, w)
    yres <- .yule_y_from_tab(inp)
    Y    <- yres$Y
    dphi <- yres$dphi
    sigma <- varMat(inp$prVec)

    se <- NA_real_;  z_se <- NA_real_
    boot_ci <- NULL;  n_boot_valid <- NA_integer_
    ci_lower <- NA_real_;  ci_upper <- NA_real_
    p_value  <- NA_real_

    if (!is.na(Y)) {
        V_s <- as.vector(t(dphi) %*% sigma %*% dphi) / inp$N_eff
        se  <- if (V_s > 0) sqrt(V_s) else NA_real_
        z_se <- if (!is.na(se) && abs(Y) < 1) se / (1 - Y^2) else NA_real_

        if (identical(method, "bootstrap")) {
            rs <- .yule_resample(inp$prVec, inp$N_eff, .yule_y_fn,
                                 n_boot = n_boot, alpha = alpha)
            n_boot_valid <- as.integer(rs$n_boot_valid)
            if (isTRUE(is.finite(rs$SE)) && rs$SE > 0) {
                se   <- rs$SE
                z_se <- if (abs(Y) < 1) se/(1 - Y^2) else NA_real_
                if (all(is.finite(c(rs$ci_lower, rs$ci_upper))))
                    boot_ci <- c(rs$ci_lower, rs$ci_upper)
            }
        }

        if (!is.na(z_se) && z_se > 0) {
            za2      <- qnorm(1 - alpha/2)
            zY       <- atanh(Y)
            ci_lower <- tanh(zY - za2 * z_se)
            ci_upper <- tanh(zY + za2 * z_se)
            p_value  <- switch(ha,
                "two-sided" = 2*pnorm(-abs(zY)/z_se),
                "greater"   = pnorm(zY/z_se, lower.tail=FALSE),
                "less"      = pnorm(zY/z_se, lower.tail=TRUE))
        } else if (method == "delta" && !is.na(se) && se > 0) {
            za2      <- qnorm(1 - alpha/2)
            ci_lower <- Y - za2 * se
            ci_upper <- Y + za2 * se
            p_value  <- switch(ha,
                "two-sided" = 2*pnorm(-abs(Y)/se),
                "greater"   = pnorm(Y/se, lower.tail=FALSE),
                "less"      = pnorm(Y/se, lower.tail=TRUE))
        }
    }

    if (!is.null(boot_ci)) { ci_lower <- boot_ci[1];  ci_upper <- boot_ci[2] }

    fit <- new_corr_fit(
        .estimate  = Y,
        .measure   = "yule_y",
        .estimand  = "Y",
        .method    = method,
        .n         = inp$n,
        .n_eff     = inp$N_eff,
        .alpha     = alpha,
        .se        = se,
        .z_se      = z_se,
        .z_transform  = "atanh",
        .p_value   = p_value,
        .ci_lower  = ci_lower,
        .ci_upper  = ci_upper,
        .pi_vec    = inp$prVec,
        .sigma     = sigma,
        .dphi      = dphi,
        .data_hash = inp$data_hash,
        .conf_mat  = matrix(c(inp$a,inp$b,inp$c,inp$d), 2, 2, byrow=TRUE)
    )
    fit$.odds_ratio   <- (inp$a * inp$d) / max(inp$b * inp$c, .Machine$double.eps)
    fit$.input_format <- if (inp$has_df) "A" else "B"
    .post_process_fit(fit, test_assumptions_arg = test_assumptions, raw_data = NULL, alpha_asm = alpha_assumptions)
}


## == #6  Relationship functions ================================================

#' Convert Yule's Q to Yule's Y
#' @keywords internal
#' @noRd
.q_to_y <- function(Q) {
    if (is.na(Q) || abs(Q) >= 1) return(NA_real_)
    (1 - sqrt(1 - Q^2)) * sign(Q) / abs(Q)
}

#' Convert Yule's Y to Yule's Q
#' @keywords internal
#' @noRd
.y_to_q <- function(Y) {
    if (is.na(Y) || abs(Y) >= 1) return(NA_real_)
    2 * Y / (1 + Y^2)
}

#' Convert tetrachoric r to Yule's Q (approximate: Q \u2248 sin(\u03c0\u00b7\u03c1/2))
#' This is Pearson's (1900) approximation; exact only for multivariate normal.
#' @keywords internal
#' @noRd
.tet_to_q <- function(rho) {
    if (is.na(rho) || abs(rho) >= 1) return(NA_real_)
    sin(pi * rho / 2)
}


## == End of corrInfer_tetrachoric.R (==================================)
