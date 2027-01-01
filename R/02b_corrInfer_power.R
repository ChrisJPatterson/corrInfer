# corrInfer_power.R
# Session: 1.4
# Author:  Chris Patterson, USC / Imaging Genomics Center
# ─────────────────────────────────────────────────────────────────────────────
# Power and sample-size infrastructure for corrInfer.
#
# §1  MCC variance helpers
#     .mcc_var_from_fit()      exact V from stored ∇φ and Σ(π̂)
#     .mcc_var_from_prmat()    exact V from a K×K proportion matrix
# §2  Core power engine
#     .compute_power_exact()   power given V, n, r0, alpha, ha
#     .compute_power_Fisher()  Fisher z generic fallback
#     .compute_size_bisect()   binary search over power function
# §3  S3 methods: power.corr_fit, size.corr_fit (override stubs in core)
# §4  Standalone functions
#     power_mcc()              prospective study design from proportion matrix
#     size_mcc()               minimum n from proportion matrix
# §5  power_curve()            power vs n data frame
# §6  Enhanced print methods   print.corr_power, print.corr_size
# §7  Backward-compatibility wrappers: mcc_power(), mcc_sample_size()
#
# Key design decision:
#   All MCC variance helpers return the raw per-observation quadratic form
#   V = ∇φ' Σ ∇φ  (no division by n).
#   The caller always divides by the query n: SE = sqrt(V / n_query).
#   This separates the population-level variance structure from sample scaling.
# ─────────────────────────────────────────────────────────────────────────────

`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0) a else b


## ══ §1  MCC variance helpers ══════════════════════════════════════════════════

#' Exact asymptotic variance (raw quadratic form) from a corr_fit object
#'
#' Returns V = ∇φ' Σ ∇φ — the raw per-observation quadratic form.
#' SE at sample size n is sqrt(V / n).
#'
#' Three fallback paths:
#'   Path A: stored .dphi gradient vector + stored .prMat
#'   Path B: stored .h1_A influence scores
#'   Path C: stored .se (back-calculate V = se^2 * n)
#'
#' @param fit  corr_fit object with measure = "mcc"
#' @return scalar V ≥ 0, or NA_real_ if unavailable
.mcc_var_from_fit <- function(fit) {
    n <- fit$.n_eff %||% fit$.n %||% NA_real_
    if (is.na(n) || n < 2L) return(NA_real_)

    # Path A: gradient + probability matrix
    dphi  <- fit$.dphi
    prMat <- fit$.prMat
    if (!is.null(dphi) && !is.null(prMat) &&
        length(dphi) == length(prMat)) {
        pi_vec <- c(prMat)
        sigma  <- diag(pi_vec) - outer(pi_vec, pi_vec)
        V      <- as.numeric(t(dphi) %*% sigma %*% dphi)
        if (is.finite(V) && V >= 0) return(V)
    }

    # Path B: influence scores
    h1 <- fit$.h1_A
    if (!is.null(h1) && length(h1) == n) {
        V <- 4 * var(h1) * (n - 1L) / n   # approx population quadratic form
        if (is.finite(V) && V >= 0) return(V)
    }

    # Path C: back-calculate from stored SE
    se <- fit$.se
    if (!is.null(se) && is.finite(se) && se > 0) {
        return(se^2 * n)
    }

    NA_real_
}

#' Exact asymptotic variance from a K×K proportion matrix
#'
#' Computes ∇φ and Σ(π) analytically from the miM* formula.
#' Used for prospective study design (no prior fit required).
#'
#' @param prMat  K×K matrix of cell probabilities (rows sum to 1 jointly)
#' @param estimand  "miM_star" (default), "maM", or "miM"
#' @return named list with V_simple (delta method) and V_Fisher (z-scale)
.mcc_var_from_prmat <- function(prMat, estimand = "miM_star") {
    K      <- nrow(prMat)
    pi_vec <- c(t(prMat))   # row-major
    n_cell <- K * K

    # miM* gradient (Tamura et al. 2025, Appendix A)
    tv <- rowSums(prMat)   # true marginals
    pv <- colSums(prMat)   # predicted marginals
    c_val <- sum(diag(prMat))

    s2     <- sum(pi_vec)   # = 1 for proportions
    tp_dot <- sum(tv * pv)

    num  <- c_val * s2 - tp_dot
    dA2  <- s2^2 - sum(tv^2)
    dB2  <- s2^2 - sum(pv^2)
    den  <- sqrt(dA2 * dB2)

    if (!is.finite(den) || den < .Machine$double.eps)
        return(list(V_simple = NA_real_, V_Fisher = NA_real_))

    phi <- num / den

    # Gradient ∂φ/∂π_ij  (K^2 vector, row-major)
    dphi <- numeric(n_cell)
    for (i in seq_len(K)) {
        for (j in seq_len(K)) {
            idx <- (i - 1L) * K + j
            d_num  <- (if (i == j) s2 else 0) - tv[i] - pv[j] + 2 * c_val
            d_dA2  <- -2 * tv[i]
            d_dB2  <- -2 * pv[j]
            d_den  <- (d_dA2 * dB2 + dA2 * d_dB2) / (2 * den)
            dphi[idx] <- (d_num * den - num * d_den) / (den^2)
        }
    }

    sigma <- diag(pi_vec) - outer(pi_vec, pi_vec)
    V_simple <- as.numeric(t(dphi) %*% sigma %*% dphi)
    V_simple <- max(V_simple, 0)

    # Fisher z-scale variance: V_Fisher = V_simple / (1 - phi^2)^2
    V_Fisher <- if (abs(phi) < 1 - 1e-8)
        V_simple / (1 - phi^2)^2 else NA_real_

    list(V_simple = V_simple, V_Fisher = V_Fisher)
}


## ══ §2  Core power engine ═════════════════════════════════════════════════════

# .compute_power_exact() is defined in corrInfer_inference.R (Fisher-z fallback).
# .compute_power_from_V() is the power.R exact-variance version — kept under a
# distinct name to avoid the byte-compiler conflict.

.compute_power_from_V <- function(V, n, r0, r1, alpha, scale, ha) {
    if (!is.finite(V) || V <= 0 || !is.finite(n) || n < 2L)
        return(NA_real_)
    SE  <- sqrt(V / n)
    eff <- if (scale == "Fisher") (atanh(r1) - atanh(r0)) / SE
           else                   (r1 - r0) / SE
    za  <- qnorm(1 - alpha / if (ha == "two-sided") 2 else 1)
    switch(ha,
        "two-sided" = pnorm( abs(eff) - za) + pnorm(-abs(eff) - za),
        "greater"   = pnorm(     eff  - za),
        "less"      = pnorm(    -eff  - za))
}

#' Fisher z generic power (for non-MCC measures)
.compute_power_Fisher <- function(r0, r1, n, alpha, ha) {
    if (abs(r0) >= 1 || abs(r1) >= 1) return(NA_real_)
    z0  <- atanh(r0); z1 <- atanh(r1)
    SE  <- 1 / sqrt(n - 3L)
    eff <- (z1 - z0) / SE
    za  <- switch(ha,
        "two-sided" = qnorm(1 - alpha / 2),
        "greater"   = qnorm(1 - alpha),
        "less"      = qnorm(1 - alpha))
    switch(ha,
        "two-sided" = pnorm(abs(eff) - za) + pnorm(-abs(eff) - za),
        "greater"   = pnorm(eff - za),
        "less"      = pnorm(-eff - za))
}

#' Binary search for minimum n achieving target power
.compute_size_bisect <- function(power_fn, target, n_lo = 2L, n_hi = 1e6L) {
    # Ensure upper bound is sufficient
    while (isTRUE(power_fn(n_hi) < target) && n_hi < 1e8L)
        n_hi <- n_hi * 10L

    if (isTRUE(power_fn(n_hi) < target))
        return(NA_integer_)

    # Integer bisection
    while (n_hi - n_lo > 1L) {
        mid <- (n_lo + n_hi) %/% 2L
        if (isTRUE(power_fn(mid) >= target)) n_hi <- mid else n_lo <- mid
    }
    as.integer(n_hi)
}


## ══ §3  S3 methods: power.corr_fit / size.corr_fit ═══════════════════════════

#' @export
power.corr_fit <- function(x, n = NULL, r0 = 0, r1 = NULL,
                            alpha = NULL, scale = "Fisher",
                            ha = "two-sided", ...) {
    alpha_use <- alpha %||% x$.alpha %||% 0.05
    r1_use    <- r1    %||% x$.estimate
    n_use     <- n     %||% x$.n_eff %||% x$.n
    measure   <- x$.measure %||% "unknown"
    ha        <- match.arg(ha, c("two-sided","greater","less"))
    scale     <- match.arg(scale, c("Fisher","simple"))

    if (is.null(r1_use) || is.na(r1_use))
        stop("r1 (alternative value) must be specified or available from fit.",
             call. = FALSE)
    if (is.null(n_use) || is.na(n_use))
        stop("n must be specified or available from fit.", call. = FALSE)

    # MCC exact path
    if (isTRUE(measure == "mcc")) {
        V <- .mcc_var_from_fit(x)
        if (is.finite(V)) {
            pwr <- .compute_power_from_V(V, n_use, r0, r1_use,
                                         alpha_use, scale, ha)
            if (is.finite(pwr)) {
                out <- structure(list(
                    power        = pwr,
                    n            = n_use,
                    r0           = r0,
                    r1           = r1_use,
                    alpha        = alpha_use,
                    scale        = scale,
                    ha           = ha,
                    measure      = measure,
                    estimand     = x$.estimand %||% "miM_star",
                    variance_src = "exact"
                ), class = "corr_power")
                return(out)
            }
        }
    }

    # Measure-specific SE-based paths (Spearman, tau_b — stored SE)
    stored_se <- x$.se
    if (isTRUE(measure %in% c("spearman","tau_b","tau_c","somers_d",
                               "gk_gamma")) &&
        !is.null(stored_se) && is.finite(stored_se) && stored_se > 0) {
        n_fit <- x$.n_eff %||% x$.n
        if (!is.null(n_fit) && is.finite(n_fit)) {
            V   <- (stored_se^2) * n_fit   # back-calculate raw V
            pwr <- .compute_power_from_V(V, n_use, r0, r1_use,
                                         alpha_use, scale, ha)
            if (is.finite(pwr)) {
                out <- structure(list(
                    power = pwr, n = n_use, r0 = r0, r1 = r1_use,
                    alpha = alpha_use, scale = scale, ha = ha,
                    measure = measure, estimand = x$.estimand %||% measure,
                    variance_src = "stored_SE"
                ), class = "corr_power")
                return(out)
            }
        }
    }

    # Generic Fisher z fallback
    pwr <- .compute_power_Fisher(r0, r1_use, n_use, alpha_use, ha)
    structure(list(
        power        = pwr,
        n            = n_use,
        r0           = r0,
        r1           = r1_use,
        alpha        = alpha_use,
        scale        = "Fisher",
        ha           = ha,
        measure      = measure,
        estimand     = x$.estimand %||% measure,
        variance_src = "Fisher_z_approx"
    ), class = "corr_power")
}

#' @export
size.corr_fit <- function(x, power = 0.80, r0 = 0, r1 = NULL,
                           alpha = NULL, scale = "Fisher",
                           ha = "two-sided", ...) {
    alpha_use <- alpha %||% x$.alpha %||% 0.05
    r1_use    <- r1 %||% x$.estimate
    ha        <- match.arg(ha, c("two-sided","greater","less"))
    scale     <- match.arg(scale, c("Fisher","simple"))
    measure   <- x$.measure %||% "unknown"

    if (is.null(r1_use) || is.na(r1_use))
        stop("r1 must be specified or available from fit.", call. = FALSE)

    # Determine variance source (mirrors power.corr_fit logic)
    V_exact <- NULL
    var_src <- "Fisher_z_approx"

    if (isTRUE(measure == "mcc")) {
        V_exact <- .mcc_var_from_fit(x)
        if (is.finite(V_exact)) var_src <- "exact"
    }

    if (!is.null(V_exact) && is.finite(V_exact)) {
        pwr_fn <- function(n)
            .compute_power_from_V(V_exact, n, r0, r1_use,
                                  alpha_use, scale, ha)
    } else {
        pwr_fn <- function(n)
            .compute_power_Fisher(r0, r1_use, n, alpha_use, ha)
        var_src <- "Fisher_z_approx"
    }

    n_out <- .compute_size_bisect(pwr_fn, power)
    achieved <- if (!is.na(n_out)) pwr_fn(n_out) else NA_real_

    structure(list(
        n            = n_out,
        power_target = power,
        power_achieved = achieved,
        r0           = r0,
        r1           = r1_use,
        alpha        = alpha_use,
        scale        = scale,
        ha           = ha,
        measure      = measure,
        estimand     = x$.estimand %||% measure,
        variance_src = var_src
    ), class = "corr_size")
}


## ══ §4  Standalone functions ══════════════════════════════════════════════════

#' Power for MCC from a proportion matrix (prospective study design)
#'
#' @param conf_mat_prop  K×K matrix of cell probabilities
#' @param n              Sample size(s)
#' @param MCC_null       Null MCC value (default 0)
#' @param alpha          Significance level (default 0.05)
#' @param scale          "Fisher" or "simple"
#' @param ha             "two-sided", "greater", or "less"
#' @return corr_power object (or vector of power values if n is a vector)
#' @export
power_mcc <- function(conf_mat_prop, n, MCC_null = 0, alpha = 0.05,
                       scale = "Fisher", ha = "two-sided") {
    ha    <- match.arg(ha,    c("two-sided","greater","less"))
    scale <- match.arg(scale, c("Fisher","simple"))

    prMat <- as.matrix(conf_mat_prop)
    prMat <- prMat / sum(prMat)

    tv <- rowSums(prMat); pv <- colSums(prMat)
    K  <- nrow(prMat)

    # MCC true value from proportion matrix
    c_val <- sum(diag(prMat))
    tp_dot <- sum(tv * pv)
    dA2  <- 1 - sum(tv^2); dB2 <- 1 - sum(pv^2)
    den  <- sqrt(dA2 * dB2)
    r1   <- if (den > .Machine$double.eps) (c_val - tp_dot) / den else 0

    vlist <- .mcc_var_from_prmat(prMat)
    V <- if (scale == "Fisher") vlist$V_Fisher else vlist$V_simple

    pwr_vec <- vapply(n, function(ni)
        .compute_power_from_V(V, ni, MCC_null, r1, alpha, scale, ha),
        numeric(1L))

    if (length(n) == 1L) {
        structure(list(
            power = pwr_vec, n = n, r0 = MCC_null, r1 = r1,
            alpha = alpha, scale = scale, ha = ha,
            measure = "mcc", estimand = "miM_star",
            variance_src = "exact"
        ), class = "corr_power")
    } else {
        pwr_vec
    }
}

#' Minimum sample size for MCC from a proportion matrix
#'
#' @inheritParams power_mcc
#' @param power  Target power (default 0.80)
#' @return corr_size object
#' @export
size_mcc <- function(conf_mat_prop, power = 0.80, MCC_null = 0,
                      alpha = 0.05, scale = "Fisher", ha = "two-sided") {
    ha    <- match.arg(ha,    c("two-sided","greater","less"))
    scale <- match.arg(scale, c("Fisher","simple"))

    prMat <- as.matrix(conf_mat_prop) / sum(conf_mat_prop)
    tv <- rowSums(prMat); pv <- colSums(prMat)
    c_val <- sum(diag(prMat)); tp_dot <- sum(tv * pv)
    dA2  <- 1 - sum(tv^2); dB2 <- 1 - sum(pv^2)
    den  <- sqrt(dA2 * dB2)
    r1   <- if (den > .Machine$double.eps) (c_val - tp_dot) / den else 0

    vlist <- .mcc_var_from_prmat(prMat)
    V <- if (scale == "Fisher") vlist$V_Fisher else vlist$V_simple

    pwr_fn <- function(n)
        .compute_power_from_V(V, n, MCC_null, r1, alpha, scale, ha)

    n_out    <- .compute_size_bisect(pwr_fn, power)
    achieved <- if (!is.na(n_out)) pwr_fn(n_out) else NA_real_

    structure(list(
        n = n_out, power_target = power, power_achieved = achieved,
        r0 = MCC_null, r1 = r1, alpha = alpha, scale = scale, ha = ha,
        measure = "mcc", estimand = "miM_star", variance_src = "exact"
    ), class = "corr_size")
}


## ══ §5  power_curve() ════════════════════════════════════════════════════════

#' Power curve (power vs n) for a corr_fit or MCC proportion matrix
#'
#' @param x       corr_fit object or K×K proportion matrix
#' @param n_seq   Integer vector of sample sizes to evaluate
#' @param r0      Null value (default 0)
#' @param r1      Alternative (default: estimate from fit or MCC from matrix)
#' @param alpha   Significance level (default 0.05)
#' @param scale   "Fisher" or "simple"
#' @param ha      "two-sided", "greater", or "less"
#' @return data.frame with columns n, power; attributes n_80pct, n_90pct
#' @export
power_curve <- function(x, n_seq = NULL, r0 = 0, r1 = NULL,
                         alpha = 0.05, scale = "Fisher",
                         ha = "two-sided") {
    ha    <- match.arg(ha,    c("two-sided","greater","less"))
    scale <- match.arg(scale, c("Fisher","simple"))

    if (is.null(n_seq))
        n_seq <- unique(round(exp(seq(log(10), log(2000), length.out = 40L))))

    is_matrix <- is.matrix(x) || is.data.frame(x)

    if (is_matrix) {
        prMat  <- as.matrix(x) / sum(x)
        tv <- rowSums(prMat); pv <- colSums(prMat)
        c_val <- sum(diag(prMat)); tp_dot <- sum(tv * pv)
        dA2 <- 1 - sum(tv^2); dB2 <- 1 - sum(pv^2)
        r1_use <- if (sqrt(dA2*dB2) > .Machine$double.eps)
            (c_val - tp_dot) / sqrt(dA2*dB2) else 0
        vlist <- .mcc_var_from_prmat(prMat)
        V     <- if (scale == "Fisher") vlist$V_Fisher else vlist$V_simple
        pwr_fn <- function(n)
            .compute_power_from_V(V, n, r0, r1_use, alpha, scale, ha)
        measure <- "mcc"; vsrc <- "exact"
    } else {
        # corr_fit path
        r1_use <- r1 %||% x$.estimate
        measure <- x$.measure %||% "unknown"
        V_ex <- if (isTRUE(measure == "mcc")) .mcc_var_from_fit(x) else NULL

        if (isTRUE(measure %in% .TAU_FAMILY)) {
            # [0.32.2] Same arithmetic as power(); this used a generic Fisher z.
            pwr_fn <- function(n)
                power.corr_fit(x, n = n, r0 = r0, r1 = r1_use, alpha = alpha,
                               ha = ha)$power
            vsrc <- power.corr_fit(x, n = n_seq[1L], r0 = r0, r1 = r1_use,
                                   alpha = alpha, ha = ha)$variance_src
        } else if (!is.null(V_ex) && is.finite(V_ex)) {
            pwr_fn <- function(n)
                .compute_power_from_V(V_ex, n, r0, r1_use, alpha, scale, ha)
            vsrc <- "exact"
        } else {
            pwr_fn <- function(n)
                .compute_power_Fisher(r0, r1_use, n, alpha, ha)
            vsrc <- "Fisher_z_approx"
        }
    }

    pwr_vec <- vapply(n_seq, pwr_fn, numeric(1L))
    pwr_vec <- pmax(0, pmin(1, pwr_vec))

    out <- data.frame(n = n_seq, power = pwr_vec)

    n_80 <- n_seq[which(pwr_vec >= 0.80)[1L]] %||% NA_integer_
    n_90 <- n_seq[which(pwr_vec >= 0.90)[1L]] %||% NA_integer_

    attr(out, "r0")           <- r0
    attr(out, "r1")           <- r1_use
    attr(out, "alpha")        <- alpha
    attr(out, "scale")        <- scale
    attr(out, "ha")           <- ha
    attr(out, "measure")      <- measure
    attr(out, "variance_src") <- vsrc
    attr(out, "n_80pct")      <- n_80
    attr(out, "n_90pct")      <- n_90

    class(out) <- c("corr_power_curve", "data.frame")
    out
}


## ══ §6  Enhanced print methods ════════════════════════════════════════════════

#' @export
print.corr_power <- function(x, digits = 4, ...) {
    cat(sprintf("Power analysis — %s (%s)\n",
                x$measure %||% "?", x$estimand %||% "?"))
    s <- if (identical(x$estimand, "AUC")) "AUC" else "rho"
    cat(sprintf("  H0: %s = %-8.*f  H1: %s = %-8.*f  [%s]\n",
                s, digits, x$r0, s, digits, x$r1, x$ha))
    cat(sprintf("  n = %-6d  alpha = %.*f\n", x$n, digits, x$alpha))
    cat(sprintf("  Power     : %.*f\n", digits, x$power))
    cat(sprintf("  Variance  : %s\n", x$variance_src %||% "unknown"))
    if (!is.null(x$margins_src))
        cat(sprintf("  %s   : %s\n", if (identical(x$measure, "icc")) "Raters " else "Margins", x$margins_src))
    if (isTRUE(is.finite(x$mc_se)))
        cat(sprintf("  Simulated : %d runs, Monte Carlo SE %.4f\n", x$nsim, x$mc_se))
    invisible(x)
}

#' @export
print.corr_size <- function(x, digits = 0, ...) {
    cat(sprintf("Sample size — %s (%s)\n",
                x$measure %||% "?", x$estimand %||% "?"))
    s <- if (identical(x$estimand, "AUC")) "AUC" else "rho"
    cat(sprintf("  H0: %s = %-8.*f  H1: %s = %.*f  [%s]\n",
                s, 4, x$r0, s, 4, x$r1, x$ha))
    cat(sprintf("  Target power: %.4f  alpha = %.4f\n",
                x$power_target %||% x$power, x$alpha))
    cat(sprintf("  n required  : %d\n", x$n))
    cat(sprintf("  Achieved    : %.4f\n", x$power_achieved))
    cat(sprintf("  Variance    : %s\n", x$variance_src %||% "unknown"))
    if (!is.null(x$margins_src))
        cat(sprintf("  %s     : %s\n", if (identical(x$measure, "icc")) "Raters " else "Margins", x$margins_src))
    if (isTRUE(is.finite(x$mc_se)))
        cat(sprintf("  Simulated   : %d runs, Monte Carlo SE %.4f\n", x$nsim, x$mc_se))
    invisible(x)
}

#' @export
print.corr_power_curve <- function(x, ...) {
    cat(sprintf("Power curve — %s\n", attr(x, "measure") %||% "?"))
    cat(sprintf("  H1: rho = %.4f  alpha = %.4f  [%s]\n",
                attr(x, "r1"), attr(x, "alpha"), attr(x, "ha")))
    n80 <- attr(x, "n_80pct"); n90 <- attr(x, "n_90pct")
    if (!is.na(n80)) cat(sprintf("  n for 80%% power : %d\n", n80))
    if (!is.na(n90)) cat(sprintf("  n for 90%% power : %d\n", n90))
    cat(sprintf("  Variance src    : %s\n", attr(x, "variance_src")))
    cat(sprintf("  (showing %d of %d points)\n", min(10L, nrow(x)), nrow(x)))
    idx <- unique(round(seq(1L, nrow(x), length.out = min(10L, nrow(x)))))
    print(x[idx, ], row.names = FALSE, digits = 4)
    invisible(x)
}

#' @export
tidy.corr_power <- function(x, ...) {
    tibble::tibble(
        measure      = x$measure %||% NA_character_,
        estimand     = x$estimand %||% NA_character_,
        r0           = x$r0,
        r1           = x$r1,
        n            = x$n,
        alpha        = x$alpha,
        power        = x$power,
        ha           = x$ha,
        variance_src = x$variance_src %||% NA_character_
    )
}

#' @export
tidy.corr_size <- function(x, ...) {
    tibble::tibble(
        measure        = x$measure %||% NA_character_,
        estimand       = x$estimand %||% NA_character_,
        r0             = x$r0,
        r1             = x$r1,
        n              = x$n,
        alpha          = x$alpha,
        power_target   = x$power_target %||% x$power,
        power_achieved = x$power_achieved,
        ha             = x$ha,
        variance_src   = x$variance_src %||% NA_character_
    )
}


## ══ §7  Backward-compatibility wrappers ══════════════════════════════════════

#' @export
mcc_power <- function(conf_mat_prop, MCC_null = 0, n, alpha = 0.05,
                       method = "Fisher", ha = "two-sided") {
    .Deprecated("power_mcc")
    res <- power_mcc(conf_mat_prop, n = n, MCC_null = MCC_null,
                      alpha = alpha, scale = method, ha = ha)
    res$power
}

#' @export
mcc_sample_size <- function(conf_mat_prop, MCC_null = 0, power = 0.80,
                              alpha = 0.05, method = "Fisher",
                              ha = "two-sided") {
    .Deprecated("size_mcc")
    res <- size_mcc(conf_mat_prop, power = power, MCC_null = MCC_null,
                     alpha = alpha, scale = method, ha = ha)
    list(n = res$n, power_achieved = res$power_achieved,
         MCC_alt = res$r1, MCC_null = res$r0)
}

## ══ End of corrInfer_power.R ══════════════════════════════════════════════════
