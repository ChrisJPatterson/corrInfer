# Title:  corrInfer — Assumption testing infrastructure
# Session: 0.25.8
# Author: Chris Patterson, USC / Imaging Genomics Center
# Load order: 09b — after 09_corrInfer_dispatch, knows all measure corr_fit types
# ── corrInfer assumption testing infrastructure ────────────────────────────────
#
# Three layers:
#   1. Internal primitives (.test_*): run one test, return corr_test_result list
#   2. corr_assumptions S3 class: aggregates results, has print/format methods
#   3. check_assumptions() generic: dispatches on corr_fit, selects & runs tests
#   4. validate_data(): pre-flight batch checker for multiple measures
#
# passed criterion: effect-size based (primary); p_value stored as secondary.
# Thresholds for normality:
#   |skewness|       < 1.0  → pass   1.0-2.0 → warn   > 2.0 → fail
#   |excess_kurtosis|< 3.5  → pass   3.5-7.0 → warn   > 7.0 → fail
# ──────────────────────────────────────────────────────────────────────────────


# ── Default test selection by measure ─────────────────────────────────────────

.default_assumption_tests <- list(
    pearson        = c("normality_sw_x", "normality_sw_y", "linearity_reset"),
    ccc            = c("normality_sw_x", "normality_sw_y"),
    partial        = c("normality_sw_x", "normality_sw_y", "linearity_reset"),
    semi_partial   = c("normality_sw_x", "normality_sw_y"),
    blomqvist      = character(0),
    dcor           = character(0),
    hoeffding      = character(0),
    spearman       = character(0),
    tau_b          = character(0),
    tau_c          = character(0),
    somers_d       = character(0),
    gk_gamma       = character(0),
    polychoric     = c("normality_mardia"),
    polyserial     = c("normality_sw_y"),
    biserial       = c("normality_sw_y", "homoscedasticity_levene"),
    point_biserial = character(0),
    rank_biserial  = character(0),
    eta            = c("homoscedasticity_levene"),
    eta_sq         = c("homoscedasticity_levene"),
    kappa          = character(0),
    cramers_v      = character(0),
    gk_lambda      = c("degeneracy_lambda"),
    gk_tau         = character(0),
    theil_u        = character(0),
    icc            = c("normality_sw_resid"),
    auc            = character(0),
    harrell_c      = character(0),
    uno_c          = character(0),
    mcc            = c("sparsity_mcc", "class_balance_mcc", "n_eff_adequacy_mcc")
)


# ── Internal test primitives ───────────────────────────────────────────────────

#' Build a standardised corr_test_result list
#' @noRd
.make_test_result <- function(test, variable = NA_character_, H0 = NA_character_,
                               statistic = NA_real_, p_value = NA_real_,
                               effect_value = NA_real_, effect_label = "effect",
                               threshold_lo = NA_real_, threshold_hi = NA_real_,
                               passed_significance = NA, passed_effect_size = NA,
                               alpha = 0.05, note = "") {
    passed <- if (!is.na(passed_effect_size)) passed_effect_size else passed_significance
    structure(
        list(test = test, variable = variable, H0 = H0,
             statistic = statistic, p_value = p_value,
             effect_value = effect_value, effect_label = effect_label,
             threshold_lo = threshold_lo, threshold_hi = threshold_hi,
             passed_significance = passed_significance,
             passed_effect_size  = passed_effect_size,
             passed = passed, alpha = alpha, note = note),
        class = "corr_test_result"
    )
}

#' Shapiro-Wilk normality test with effect-size (skewness / excess kurtosis)
#' @noRd
.test_normality_sw <- function(x, var_name = "x", alpha = 0.05) {
    x <- x[is.finite(x)]
    n <- length(x)

    if (n < 3L)
        return(.make_test_result("shapiro_wilk", var_name, "normality",
                                  note = paste0("n = ", n, " < 3; test not computable")))

    sw <- tryCatch(shapiro.test(x), error = function(e) NULL)
    p  <- if (!is.null(sw)) sw$statistic[[1L]] else NA_real_
    pv <- if (!is.null(sw)) sw$p.value         else NA_real_

    sk  <- if (n >= 3L) {
        m2 <- mean((x - mean(x))^2); m3 <- mean((x - mean(x))^3)
        m3 / m2^1.5
    } else NA_real_
    ku  <- if (n >= 4L) {
        m2 <- mean((x - mean(x))^2); m4 <- mean((x - mean(x))^4)
        m4 / m2^2 - 3
    } else NA_real_

    skb <- abs(sk); kub <- abs(ku)
    es_pass <- (!is.na(skb) && skb < 2.0) && (!is.na(kub) && kub < 7.0)
    sig_pass <- !is.na(pv) && pv > alpha

    note <- if (!is.na(skb)) {
        tier_sk <- if (skb < 1.0) "negligible" else if (skb < 2.0) "moderate" else "substantial"
        tier_ku <- if (kub < 3.5) "negligible" else if (kub < 7.0) "moderate" else "substantial"
        sprintf("|skewness| = %.2f (%s), |excess kurtosis| = %.2f (%s)",
                skb, tier_sk, kub, tier_ku)
    } else ""

    .make_test_result(
        test                = "shapiro_wilk",
        variable            = var_name,
        H0                  = "univariate normality",
        statistic           = unname(p),
        p_value             = unname(pv),
        effect_value        = skb,
        effect_label        = "|skewness|",
        threshold_lo        = 1.0,
        threshold_hi        = 2.0,
        passed_significance = sig_pass,
        passed_effect_size  = es_pass,
        alpha               = alpha,
        note                = note
    )
}

#' Mardia bivariate normality test (skewness + kurtosis)
#' @noRd
.test_normality_mardia <- function(x, y, alpha = 0.05) {
    ok  <- is.finite(x) & is.finite(y)
    mat <- cbind(x[ok], y[ok])
    n   <- nrow(mat)

    if (n < 5L)
        return(.make_test_result("mardia", NA_character_, "bivariate normality",
                                  note = paste0("n = ", n, " < 5; test not computable")))

    mu  <- colMeans(mat)
    S   <- cov(mat)
    Sinv <- tryCatch(solve(S), error = function(e) NULL)
    if (is.null(Sinv))
        return(.make_test_result("mardia", NA_character_, "bivariate normality",
                                  note = "covariance matrix singular"))

    D2   <- apply(mat, 1L, function(r) { d <- r - mu; as.numeric(t(d) %*% Sinv %*% d) })
    b1p  <- mean(D2^(3/2))          # Mardia skewness (should be ~0)
    b2p  <- mean(D2^2)              # Mardia kurtosis (should be ~p*(p+2) = 8)

    # Skewness test: b1p/6 ~ chi-sq df=p*(p+1)*(p+2)/6 = 4
    sk_stat <- n * b1p / 6
    sk_pv   <- pchisq(sk_stat, df = 4, lower.tail = FALSE)
    # Kurtosis test: (b2p - 8)/sqrt(8*8/n) ~ N(0,1)
    ku_stat <- (b2p - 8) / sqrt(8 * 8 / n)
    ku_pv   <- 2 * pnorm(-abs(ku_stat))

    # Effect sizes: standardised departures
    sk_es <- abs(b1p) / 8                        # fraction of max expected
    ku_es <- abs(b2p - 8) / sqrt(8 * 8 / max(n, 1))

    es_pass  <- sk_es < 0.5 && ku_es < 2.0       # moderate thresholds
    sig_pass <- min(sk_pv, ku_pv) > alpha

    .make_test_result(
        test                = "mardia",
        variable            = "bivariate(x,y)",
        H0                  = "bivariate normality",
        statistic           = unname(sk_stat),
        p_value             = unname(min(sk_pv, ku_pv)),
        effect_value        = round(sk_es, 4),
        effect_label        = "standardised_skewness",
        threshold_lo        = 0.25,
        threshold_hi        = 0.50,
        passed_significance = sig_pass,
        passed_effect_size  = es_pass,
        alpha               = alpha,
        note                = sprintf("Mardia b1p = %.3f, b2p = %.3f (expected 0 and 8)",
                                       b1p, b2p)
    )
}

#' Levene's test for homoscedasticity (deviations from group medians)
#' @noRd
.test_homoscedasticity_levene <- function(y, group, alpha = 0.05) {
    ok    <- is.finite(y) & !is.na(group)
    y     <- y[ok]; group <- as.factor(group[ok])
    n     <- length(y)
    glevs <- levels(group)
    k     <- length(glevs)

    if (k < 2L || n < k + 1L)
        return(.make_test_result("levene", "group", "homoscedasticity",
                                  note = "insufficient groups or observations"))

    grp_med <- tapply(y, group, median, na.rm = TRUE)
    z <- abs(y - grp_med[as.character(group)])

    # One-way ANOVA on z
    grand_mean <- mean(z)
    ss_between <- sum(tapply(z, group, function(zi) length(zi) * (mean(zi) - grand_mean)^2))
    ss_within  <- sum((z - tapply(z, group, mean)[as.character(group)])^2)
    df1 <- k - 1L; df2 <- n - k
    if (df2 < 1L || ss_within == 0)
        return(.make_test_result("levene", "group", "homoscedasticity",
                                  note = "degenerate within-group variance"))

    F_stat <- (ss_between / df1) / (ss_within / df2)
    pv     <- pf(F_stat, df1, df2, lower.tail = FALSE)

    # Effect size: max/min variance ratio
    grp_var <- tapply(y, group, var, na.rm = TRUE)
    grp_var <- grp_var[grp_var > 0]
    vr <- if (length(grp_var) >= 2L) max(grp_var) / min(grp_var) else NA_real_

    es_pass  <- !is.na(vr) && vr < 4.0
    sig_pass <- pv > alpha

    .make_test_result(
        test                = "levene",
        variable            = "group",
        H0                  = "homoscedasticity",
        statistic           = unname(F_stat),
        p_value             = unname(pv),
        effect_value        = round(vr, 3),
        effect_label        = "max/min variance ratio",
        threshold_lo        = 2.0,
        threshold_hi        = 4.0,
        passed_significance = sig_pass,
        passed_effect_size  = es_pass,
        alpha               = alpha,
        note                = sprintf("Variance ratio max/min = %.2f", vr %||% NA)
    )
}

#' RESET-style linearity test (omitted polynomial terms)
#' @noRd
.test_linearity_reset <- function(x, y, alpha = 0.05) {
    ok <- is.finite(x) & is.finite(y)
    x  <- x[ok]; y <- y[ok]
    n  <- length(x)

    if (n < 10L)
        return(.make_test_result("reset", "x", "linearity",
                                  note = paste0("n = ", n, " < 10; test not computable")))

    # Fit linear model, get fitted values, add fitted^2 and fitted^3
    lm1  <- lm(y ~ x)
    yhat <- fitted(lm1)
    lm2  <- tryCatch(lm(y ~ x + I(yhat^2) + I(yhat^3)), error = function(e) NULL)
    if (is.null(lm2))
        return(.make_test_result("reset", "x", "linearity", note = "RESET fit failed"))

    # F-test comparing restricted (linear) vs unrestricted (+ poly) models
    ss1  <- sum(resid(lm1)^2); ss2 <- sum(resid(lm2)^2)
    df1  <- 2L; df2 <- n - 4L
    if (df2 < 1L || ss2 == 0)
        return(.make_test_result("reset", "x", "linearity", note = "degenerate RESET"))

    F_stat <- ((ss1 - ss2) / df1) / (ss2 / df2)
    pv     <- pf(F_stat, df1, df2, lower.tail = FALSE)

    # Effect size: incremental R² from nonlinear terms
    r2_lin  <- summary(lm1)$r.squared
    r2_full <- summary(lm2)$r.squared
    delta_r2 <- max(0, r2_full - r2_lin)

    es_pass  <- delta_r2 < 0.02
    sig_pass <- pv > alpha

    .make_test_result(
        test                = "reset",
        variable            = "x",
        H0                  = "linearity (no omitted polynomial terms)",
        statistic           = unname(F_stat),
        p_value             = unname(pv),
        effect_value        = round(delta_r2, 4),
        effect_label        = "delta_R2 (nonlinear increment)",
        threshold_lo        = 0.01,
        threshold_hi        = 0.02,
        passed_significance = sig_pass,
        passed_effect_size  = es_pass,
        alpha               = alpha,
        note                = sprintf("Incremental R² from nonlinear terms: %.4f", delta_r2)
    )
}

#' Lambda degeneracy structural check (no distributional test — purely structural)
#' @noRd
.test_degeneracy_lambda <- function(fit) {
    est <- fit$.estimate
    se  <- fit$.se
    degen <- !is.na(est) && abs(est) < 1e-12 && (is.null(se) || is.na(se) || se == 0)
    .make_test_result(
        test                = "degeneracy_lambda",
        variable            = "lambda",
        H0                  = "lambda is not degenerate at 0",
        statistic           = unname(est %||% NA_real_),
        p_value             = NA_real_,
        effect_value        = unname(est %||% NA_real_),
        effect_label        = "lambda estimate",
        passed_significance = NA,
        passed_effect_size  = !degen,
        note = if (degen)
            "lambda = 0: all rows have the same modal column prediction (C1_lambda_degenerate)"
        else ""
    )
}

#' Normality of ICC residuals
#' @noRd
.test_normality_sw_resid <- function(Y_matrix, alpha = 0.05) {
    resid_vec <- as.vector(Y_matrix - rowMeans(Y_matrix, na.rm = TRUE))
    .test_normality_sw(resid_vec, var_name = "residuals", alpha = alpha)
}


#' MCC sparsity check: minimum non-zero cell count (threshold: 5, per chi-sq rule)
#' @noRd
.test_sparsity_mcc <- function(fit) {
    cm  <- fit$.conf_mat
    if (is.null(cm))
        return(.make_test_result("sparsity_mcc", "confusion_matrix", "no sparse cells",
                                  note = "conf_mat not stored in fit"))
    nz       <- cm[cm > 0L]
    min_nz   <- if (length(nz) > 0L) min(nz) else 0L
    n_empty  <- sum(cm == 0L)
    n_cells  <- length(cm)
    pct_empty <- round(100 * n_empty / n_cells, 1)
    es_pass  <- min_nz >= 5L
    .make_test_result(
        test               = "sparsity_mcc",
        variable           = "confusion_matrix",
        H0                 = "no sparse cells (min cell >= 5)",
        statistic          = as.numeric(min_nz),
        p_value            = NA_real_,
        effect_value       = as.numeric(min_nz),
        effect_label       = "min non-zero cell count",
        threshold_lo       = 5,
        threshold_hi       = 5,
        passed_significance = NA,
        passed_effect_size  = es_pass,
        note = sprintf("min non-zero cell = %d; %d of %d cells empty (%.0f%%)",
                        min_nz, n_empty, n_cells, pct_empty)
    )
}

#' MCC class balance check: max/min true-class marginal ratio (threshold: 10:1)
#' @noRd
.test_class_balance_mcc <- function(fit) {
    cm <- fit$.conf_mat
    if (is.null(cm))
        return(.make_test_result("class_balance_mcc", "row_marginals", "balanced classes",
                                  note = "conf_mat not stored in fit"))
    row_marg <- rowSums(cm)
    if (any(row_marg == 0L))
        return(.make_test_result("class_balance_mcc", "row_marginals", "balanced classes",
                                  passed_effect_size = FALSE,
                                  note = "one or more classes have zero observations"))
    ratio    <- max(row_marg) / min(row_marg)
    es_pass  <- ratio <= 10
    .make_test_result(
        test               = "class_balance_mcc",
        variable           = "row_marginals",
        H0                 = "max/min class count ratio <= 10",
        statistic          = round(ratio, 2),
        p_value            = NA_real_,
        effect_value       = round(ratio, 2),
        effect_label       = "max/min class count ratio",
        threshold_lo       = 5,
        threshold_hi       = 10,
        passed_significance = NA,
        passed_effect_size  = es_pass,
        note = sprintf("class counts: %s; max/min ratio = %.1f",
                        paste(sort(row_marg, decreasing = TRUE), collapse = ":"), ratio)
    )
}

#' MCC effective sample size adequacy: n_eff / K^2 (threshold: >= 5)
#' @noRd
.test_n_eff_adequacy_mcc <- function(fit) {
    n_eff   <- fit$.n_eff   %||% fit$.n
    n_class <- fit$.n_class %||% 2L
    if (is.null(n_eff) || is.na(n_eff))
        return(.make_test_result("n_eff_adequacy_mcc", "n_eff", "n_eff / K^2 >= 5",
                                  note = "n_eff not stored in fit"))
    ratio    <- n_eff / (n_class^2)
    es_pass  <- ratio >= 5
    .make_test_result(
        test               = "n_eff_adequacy_mcc",
        variable           = "n_eff",
        H0                 = "n_eff / K^2 >= 5 (delta_quad SE reliability)",
        statistic          = round(ratio, 2),
        p_value            = NA_real_,
        effect_value       = round(ratio, 2),
        effect_label       = "n_eff / K^2",
        threshold_lo       = 5,
        threshold_hi       = 5,
        passed_significance = NA,
        passed_effect_size  = es_pass,
        note = sprintf("n_eff = %d, K = %d, n_eff/K^2 = %.1f (need >= 5 for delta_quad reliability)",
                        as.integer(n_eff), as.integer(n_class), ratio)
    )
}


# ── Dispatch: run named test given data ────────────────────────────────────────

.run_named_test <- function(test_name, fit, data, alpha) {
    switch(test_name,
        normality_sw_x       = if (!is.null(data$x))
                                   .test_normality_sw(data$x, "x", alpha)
                               else .make_test_result("shapiro_wilk","x","normality",
                                                       note="data$x not supplied"),
        normality_sw_y       = if (!is.null(data$y))
                                   .test_normality_sw(data$y, "y", alpha)
                               else .make_test_result("shapiro_wilk","y","normality",
                                                       note="data$y not supplied"),
        normality_sw_resid   = if (!is.null(data$Y_matrix))
                                   .test_normality_sw_resid(data$Y_matrix, alpha)
                               else .make_test_result("shapiro_wilk","residuals","normality",
                                                       note="data$Y_matrix not supplied"),
        normality_mardia     = if (!is.null(data$x) && !is.null(data$y))
                                   .test_normality_mardia(data$x, data$y, alpha)
                               else .make_test_result("mardia","bivariate","bivariate normality",
                                                       note="data$x or data$y not supplied"),
        homoscedasticity_levene = if (!is.null(data$y) && !is.null(data$group))
                                   .test_homoscedasticity_levene(data$y, data$group, alpha)
                               else .make_test_result("levene","group","homoscedasticity",
                                                       note="data$y or data$group not supplied"),
        linearity_reset      = if (!is.null(data$x) && !is.null(data$y))
                                   .test_linearity_reset(data$x, data$y, alpha)
                               else .make_test_result("reset","x","linearity",
                                                       note="data$x or data$y not supplied"),
        degeneracy_lambda    = .test_degeneracy_lambda(fit),
        sparsity_mcc         = .test_sparsity_mcc(fit),
        class_balance_mcc    = .test_class_balance_mcc(fit),
        n_eff_adequacy_mcc   = .test_n_eff_adequacy_mcc(fit),
        .make_test_result(test_name, note = paste0("unknown test: ", test_name))
    )
}


# ── corr_assumptions S3 class ─────────────────────────────────────────────────

#' Create a corr_assumptions object
#' @noRd
new_corr_assumptions <- function(measure, n, alpha, tests) {
    passed_vec   <- vapply(tests, function(t) isTRUE(t$passed), logical(1))
    overall_pass <- all(passed_vec, na.rm = TRUE)
    failed_tests <- names(tests)[!passed_vec & !is.na(passed_vec)]
    structure(
        list(measure = measure, n = n, alpha = alpha, tests = tests,
             overall_pass = overall_pass, failed_tests = failed_tests),
        class = "corr_assumptions"
    )
}

#' @export
print.corr_assumptions <- function(x, ...) {
    cat(sprintf("Assumption checks for corr_%s  (n = %d, alpha = %.2f)\n",
                x$measure, x$n, x$alpha))
    cat(strrep("\u2500", 72), "\n")
    cat(sprintf("  %-28s %-12s %-10s %s\n",
                "Test", "Statistic", "p-value", "Result"))
    cat(strrep("\u2500", 72), "\n")
    for (nm in names(x$tests)) {
        t <- x$tests[[nm]]
        stat_str <- if (!is.na(t$statistic)) sprintf("%.4f", t$statistic) else "N/A"
        pv_str   <- if (!is.na(t$p_value))   sprintf("%.4f", t$p_value)  else "N/A"
        res_str  <- if (is.na(t$passed)) "N/A"
                    else if (t$passed)   "PASS \u2713"
                    else                 "FAIL \u2717"
        cat(sprintf("  %-28s %-12s %-10s %s\n",
                    substr(nm, 1L, 27L), stat_str, pv_str, res_str))
        if (nchar(t$note) > 0L)
            cat(sprintf("    %s\n", t$note))
    }
    cat(strrep("\u2500", 72), "\n")
    cat(sprintf("Overall: %s  (effect-size based; p-value stored separately)\n",
                if (x$overall_pass) "PASS \u2713" else "FAIL \u2717"))
    invisible(x)
}

#' @export
format.corr_assumptions <- function(x, compact = FALSE, ...) {
    if (compact) {
        # [0.31.13] Report passed_significance and passed_effect_size
        # separately rather than the collapsed t$passed verdict, which
        # previously let the effect-size heuristic silently override the
        # actual significance test whenever both were available (confirmed
        # concretely: genuine exponential data with Shapiro-Wilk p=5.19e-12
        # still reported as overall PASS, since |skewness|/|kurtosis| fell
        # under the lenient effect-size thresholds). Both sub-verdicts are
        # now visible independently, so they can be compared against each
        # other across cells rather than collapsed into one number that
        # hides which criterion actually drove the result. NA is preserved
        # as N/A for whichever sub-verdict genuinely doesn't apply to a
        # given test (e.g. the MCC structural checks only ever compute an
        # effect-size verdict, never a significance one).
        .fmt_subverdict <- function(v) if (is.na(v)) "N/A" else if (v) "PASS" else "FAIL"
        parts <- vapply(names(x$tests), function(nm) {
            t <- x$tests[[nm]]
            if (is.na(t$passed_significance) && is.na(t$passed_effect_size)) {
                paste0(nm, ":N/A")
            } else {
                sprintf("%s:sig=%s,eff=%s", nm,
                        .fmt_subverdict(t$passed_significance),
                        .fmt_subverdict(t$passed_effect_size))
            }
        }, character(1))
        if (length(parts) == 0L) return("no_tests")
        paste(parts, collapse = " ")
    } else {
        paste(capture.output(print(x)), collapse = "\n")
    }
}

#' @export
summary.corr_assumptions <- function(object, ...) {
    cat(sprintf("corr_%s: %d test(s) — %s\n",
                object$measure,
                length(object$tests),
                if (object$overall_pass) "all PASS"
                else paste("FAIL:", paste(object$failed_tests, collapse = ", "))))
    invisible(object)
}


# ── check_assumptions() S3 generic ────────────────────────────────────────────

#' Check statistical assumptions for a fitted correlation measure
#'
#' @param x     A \code{corr_fit} object returned by any \code{corr_xxx()} function.
#' @param data  Named list supplying the raw data needed for formal tests.
#'              Contents depend on the measure:
#'   \itemize{
#'     \item Bivariate continuous/ordinal: \code{list(x = ..., y = ...)}
#'     \item Group vs continuous: \code{list(y = ..., group = ...)}
#'     \item ICC (rating matrix): \code{list(Y_matrix = ...)}
#'   }
#'   \code{NULL} runs only tests that do not require raw data (e.g. structural
#'   degeneracy checks).
#' @param tests Character vector of test names, or \code{"auto"} to select
#'   appropriate tests for the measure automatically.
#' @param alpha Significance level (used for \code{passed_significance}; the
#'   primary \code{passed} criterion is effect-size based).
#' @return A \code{corr_assumptions} object.
#' @export
check_assumptions <- function(x, ...) UseMethod("check_assumptions")

#' @export
check_assumptions.corr_fit <- function(x, data = NULL,
                                        tests = "auto", alpha = 0.05, ...) {
    measure <- x$.measure %||% "unknown"
    n       <- x$.n       %||% NA_integer_

    # Select tests
    if (identical(tests, "auto")) {
        tests <- .default_assumption_tests[[measure]] %||% character(0)
    }

    # If no tests applicable, return empty object
    if (length(tests) == 0L)
        return(new_corr_assumptions(measure, n, alpha,
                                    list(note = .make_test_result(
                                        "no_tests",
                                        note = paste0("No assumption tests defined for '",
                                                      measure, "'")))))

    results <- setNames(
        lapply(tests, .run_named_test, fit = x, data = data %||% list(), alpha = alpha),
        tests
    )

    new_corr_assumptions(measure, n, alpha, results)
}


# ── validate_data() pre-flight batch checker ───────────────────────────────────

#' Validate data against assumptions for one or more correlation measures
#'
#' @param df       A data frame containing the variables to be analysed.
#' @param measures Character vector of measure names (e.g. \code{c("pearson","polychoric")}).
#' @param vars     Named list mapping data roles to column names.
#'   Common roles: \code{x}, \code{y}, \code{group}, \code{time}, \code{status}, \code{risk}.
#' @param alpha    Significance level.
#' @return A data frame with columns \code{measure}, \code{test}, \code{passed},
#'   \code{statistic}, \code{p_value}, \code{effect_value}, \code{note}.
#' @export
validate_data <- function(df, measures, vars, alpha = 0.05) {
    extract <- function(role) {
        nm <- vars[[role]]
        if (!is.null(nm) && nm %in% names(df)) df[[nm]] else NULL
    }
    data_list <- list(
        x        = extract("x"),
        y        = extract("y"),
        group    = extract("group"),
        Y_matrix = extract("Y_matrix")
    )

    rows <- lapply(measures, function(meas) {
        stub <- structure(
            list(.measure = meas, .n = if (!is.null(data_list$x)) length(data_list$x)
                                        else if (!is.null(data_list$y)) length(data_list$y)
                                        else NA_integer_),
            class = "corr_fit"
        )
        asm <- tryCatch(
            check_assumptions(stub, data = data_list, alpha = alpha),
            error = function(e) NULL
        )
        if (is.null(asm)) return(NULL)
        lapply(names(asm$tests), function(tnm) {
            t <- asm$tests[[tnm]]
            data.frame(
                measure      = meas,
                test         = tnm,
                passed       = t$passed,
                statistic    = t$statistic,
                p_value      = t$p_value,
                effect_value = t$effect_value,
                effect_label = t$effect_label,
                note         = t$note,
                stringsAsFactors = FALSE
            )
        })
    })

    rows_flat <- unlist(rows, recursive = FALSE)
    if (length(rows_flat) == 0L) return(data.frame())
    do.call(rbind, rows_flat)
}
