# Title:  corrInfer \u2014 Core Infrastructure
# SHIP-STAMP: 20260812-r4
# Session: 1.1
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-19
# -----------------------------------------------------------------------------
# Foundation layer for the corrInfer package (Scheme A + D).
# Defines the corr_fit S3 class, all generic functions, and all S3 methods.
# Statistical implementations for specific measures are added in later sessions.
#
# Naming conventions (new vs old MCC_Functions.R):
#   .se        \u2190 .SE          .z_se      \u2190 .zSE
#   .p_value   \u2190 .pval        .ci_lower  \u2190 .lowerCI
#   .ci_upper  \u2190 .upperCI     .n         \u2190 .N
#   .n_eff     \u2190 .N_eff       .n_class   \u2190 .nClass
#
# -- Sections -----------------------------------------------------------------
#   #1   Internal utilities      %||%, .data_hash, format helpers, .measure_label
#   #2   Covariance helpers      varMat, build_sigma_weighted[_tensor]
#   #3   IPW helper              compute_ipw (generalized)
#   #4   Generic definitions     ci, test, compare, profile, power, size
#   #5   corr_fit constructor    new_corr_fit()
#   #6   S3 methods: print       print.corr_fit, summary.corr_fit
#   #7   S3 methods: confint/vcov  confint.corr_fit, vcov.corr_fit
#   #8   S3 methods: ci / test   ci.corr_fit, test.corr_fit
#   #9   S3 methods: power/size  power.corr_fit, size.corr_fit
#   #10  S3 methods: compare     compare.corr_fit (stub \u2192 session 1.5)
#   #11  S3 methods: breakdown     breakdown.corr_fit (stub \u2192 session 1.7)
#   #12  broom integration       tidy.corr_fit, glance.corr_fit
#   #13  corr_diff class         new_corr_diff(), print.corr_diff
#   #14  corr_compare class      print.corr_compare
#   #15  corr_power / corr_size  print methods
#   #16  corr_test class         print.corr_test
#   #17  Internal validators     .check_corr_fit, .validate_two_fits, .is_paired
# -----------------------------------------------------------------------------


## == #1  Internal utilities ==================================================

#' Null-coalescing operator
#' @noRd
`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0) a else b

#' Data hash for paired-design auto-detection
#'
#' Hashes (n, truth_vec) \u2014 sufficient to confirm that two fits saw the same
#' subjects with the same outcome labels without storing the full data frame.
#'
#' @param n          Integer sample size
#' @param truth_vec  Integer vector of true class labels (length n)
#' @return 16-character hex string, or NA_character_ if digest unavailable
#' @noRd
.data_hash <- function(n, truth_vec) {
    if (!requireNamespace("digest", quietly = TRUE)) {
        warning(
            "Package 'digest' not installed; paired auto-detection disabled. ",
            "Install digest or pass design = 'paired' explicitly.",
            call. = FALSE
        )
        return(NA_character_)
    }
    digest::digest(
        list(n = as.integer(n), truth = as.integer(truth_vec)),
        algo = "xxhash64"
    )
}

#' Per-subject influence values of a table-based measure
#'
#' [0.32.5] B-121. Subject s sits in cell (i, j), so its influence on phi(pi) is
#' the gradient at that cell, centred. Two fits on the same subjects can then be
#' correlated subject by subject, whatever the two tables look like.
#' @param dphi  gradient of the measure, row-major over the cells
#' @param i,j   row and column index of each subject
#' @param C     number of columns
#' @param w     observation weights, or NULL
#' @return n-vector, or NULL if there is no usable gradient
#' @noRd
.if_table <- function(dphi, i, j, C, w = NULL) {
    if (is.null(dphi) || anyNA(dphi) || is.null(i) || is.null(j) ||
        length(i) == 0L || length(i) != length(j)) return(NULL)
    w <- if (is.null(w)) rep(1, length(i)) else as.numeric(w) / mean(w)
    d <- dphi[(as.integer(i) - 1L) * C + as.integer(j)]
    w[is.na(d)] <- 0;  d[is.na(d)] <- 0
    unname(w * (d - sum(w * d) / sum(w)))
}

#' Correlation between two estimates made on the same subjects
#'
#' Uses the per-subject influence values in .if_obs. Returns 0, with a message,
#' when either fit has none (a fit made from a table, for example): the subjects
#' cannot then be matched, and 0 gives a wider interval whenever the two
#' estimates are positively correlated.
#' @noRd
.paired_if_corr <- function(fit1, fit2) {
    a <- fit1$.if_obs;  b <- fit2$.if_obs
    if (is.null(a) || is.null(b) || length(a) != length(b)) {
        message("compare(): these fits hold no subject-level values, so the two ",
                "estimates are treated as uncorrelated.")
        return(0)
    }
    d <- sqrt(sum(a^2) * sum(b^2))
    if (!is.finite(d) || d <= 0) return(0)
    max(-1, min(1, sum(a * b) / d))
}

#' Format p-value for printing
#' @noRd
.fmt_pval <- function(p, digits = 3) {
    if (is.null(p) || length(p) == 0) return("NA")
    # Vectorised path
    sapply(p, function(pi) {
        if (is.na(pi)) return("NA")
        if (pi < 0.001) return("< 0.001")
        if (pi > 0.999) return("> 0.999")
        formatC(pi, digits = digits, format = "f")
    })
}

#' Format a CI pair for printing
#' @noRd
.fmt_ci <- function(lo, hi, digits = 3) {
    if (is.na(lo) || is.na(hi)) return("[NA, NA]")
    sprintf("[%.*f, %.*f]", digits, lo, digits, hi)
}

#' Human-readable label for a measure + estimand combination
#' @noRd
.measure_label <- function(measure, estimand = NA_character_) {
    base <- switch(as.character(measure),
        mcc          = "MCC",
        tau_b        = "Kendall \u03c4\u1d47",
        tau_c        = "Kendall \u03c4\u1d9c",
        spearman     = "Spearman \u03c1",
        kappa        = "Cohen \u03ba",
        kappa_w      = "Weighted \u03ba",
        cramers_v    = "Cram\u00e9r V",
        gk_lambda    = "Goodman\u2013Kruskal \u03bb",
        gk_tau       = "Goodman\u2013Kruskal \u03c4",
        theil_u      = "Theil U",
        tetrachoric  = "Tetrachoric r",
        yule_q       = "Yule Q",
        yule_y       = "Yule Y",
        somers_d     = "Somers D",
        gk_gamma     = "Goodman\u2013Kruskal \u03b3",
        polychoric   = "Polychoric r",
        polyserial   = "Polyserial r",
        pearson      = "Pearson r",
        partial_r    = "Partial r",
        icc          = "ICC",
        ccc          = "Lin CCC",
        dcor         = "Distance correlation",
        hoeffding    = "Hoeffding D",
        blomqvist    = "Blomqvist \u03b2",
        pb_r         = "Point-biserial r",
        biserial     = "Biserial r",
        rank_biserial = "Rank-biserial r",
        eta          = "\u03b7 (correlation ratio)",
        harrell_c    = "Harrell C",
        uno_c        = "Uno C",
        auc          = "AUC",
        as.character(measure)   # fall-through: use the string as-is
    )
    # Append estimand if it meaningfully differs (e.g., miM_star, maM, miM)
    est <- as.character(estimand %||% NA)
    if (!is.na(est) && nchar(est) > 0 && est != as.character(measure))
        base <- paste0(base, " (", est, ")")
    base
}


## == #2  Covariance helpers ====================================================

#' Multinomial covariance matrix for a K\u00b2-length probability vector
#'
#' Returns diag(p) - p %*% t(p), the asymptotic variance matrix of the
#' empirical cell-proportion vector under a multinomial distribution.
#'
#' @param p Numeric probability vector (sums to 1)
#' @return Symmetric matrix of dimension length(p) \u00d7 length(p)
#' Generic resampling SE for measures with a single analytic method
#'
#' Ten measures (`pearson`, `ccc`, `blomqvist`, `partial_r`, `semi_partial_r`,
#' `point_biserial`, `biserial`, `rank_biserial`, `polyserial`, `eta_sq`) plus
#' `yule_q`/`yule_y` had exactly one SE method and no `method` argument at all.
#' The simulation manifest nonetheless enumerated `delta`/`Hawkins`/`bootstrap`
#' strata for them, all of which were one computation (OPEN-11).
#'
#' A second, independent SE is worth more than a tidier manifest. It is what
#' caught the survival variance defect: a resampling estimate shares none of an
#' influence function's algebra, so agreement is real evidence and disagreement
#' localises the fault. That check did not exist for any measure in this group.
#'
#' @param n        number of observations (rows) to resample
#' @param refit    function(idx) returning a single numeric estimate for the
#'                 resampled subset, or NA if that resample is degenerate
#' @param n_boot   replicates (bootstrap) -- ignored when type = "jackknife"
#' @param alpha    for the percentile interval
#' @param type     "bootstrap" (resample with replacement) or "jackknife"
#'                 (delete-one). Jackknife is deterministic and cheap at
#'                 O(n) refits, which matters for measures whose estimator is
#'                 itself O(n^2); bootstrap gives a percentile interval, which
#'                 jackknife does not.
#'
#' @return list(SE, ci_lower, ci_upper, n_boot_valid)

# ── paired-Hawkins dispatch registry ──────────────────────────────────────
#
# WHY A REGISTRY. `.paired_hawkins()` was previously REDEFINED by each measure
# file, each copy carrying the accumulated branches plus its own, on the
# assumption that the last definition would win. R sources files
# alphabetically and there is no Collate: field, so
# `08_corrInfer_compare.R` loads AFTER every measure file and its base
# definition clobbered all of them.
#
# Measured on the installed package: the active `.paired_hawkins()` was 37
# lines carrying branches for somers_d, gk_gamma, spearman and tau_c only.
# Handlers for pearson, ccc, biserial, rank_biserial, blomqvist, polychoric,
# polyserial, eta_sq, partial_r, icc, dcor, auc_delong, harrell_c and uno_c
# were all present in the sources and NONE was reachable. The symptom was
# `compare(design = "paired", method = "Hawkins")` raising "non-conformable
# arguments" for those measures -- a whole file of code silently not running,
# with nothing failing at build time.
#
# Registration is ADDITIVE, so load order cannot drop a handler. Handlers are
# stored BY NAME and resolved at call time, so a file may register before the
# function it names is defined.
.PAIRED_HAWKINS_REG <- new.env(parent = emptyenv())

#' Register a paired-Hawkins handler for a measure
#' @param measure  measure name as it appears in `fit$.measure`
#' @param fn_name  handler function name, resolved at call time
#' @keywords internal
.register_paired_hawkins <- function(measure, fn_name) {
    for (m in measure) assign(m, fn_name, envir = .PAIRED_HAWKINS_REG)
    invisible(TRUE)
}

#' Look up a registered handler, or NULL
#' @keywords internal
.paired_hawkins_handler <- function(measure) {
    if (is.null(measure) || is.na(measure)) return(NULL)
    if (!exists(measure, envir = .PAIRED_HAWKINS_REG, inherits = FALSE)) return(NULL)
    nm <- get(measure, envir = .PAIRED_HAWKINS_REG, inherits = FALSE)
    f  <- tryCatch(get(nm, mode = "function"), error = function(e) NULL)
    if (is.null(f))
        warning(sprintf("paired-Hawkins handler '%s' registered for '%s' but not found",
                        nm, measure), call. = FALSE)
    f
}

#' Which measures have a registered handler (for Stage 0)
#' @keywords internal
.paired_hawkins_registered <- function() sort(ls(.PAIRED_HAWKINS_REG))

#' @keywords internal
.bootstrap_generic <- function(n, refit, n_boot = 500L, alpha = 0.05,
                               type = c("bootstrap", "jackknife", "bca"),
                               theta_hat = NULL) {
    type <- match.arg(type)

    # ── BCa: bias-corrected and accelerated percentile interval ─────────────
    # Needed where the sampling distribution is skewed and/or the analytic SE
    # is unreliable. It uses the bootstrap DISTRIBUTION's quantiles and never
    # touches the SE, which matters for dcor at independence: there the
    # jackknife SE is SMALLEST exactly where the estimate is most negative
    # (most-negative tercile |est|/se = 2.06 against 0.27 in the middle), so a
    # Wald interval is narrowest precisely where it must reach back to zero.
    #
    #   z0 = qnorm( proportion of bootstrap replicates below theta_hat )
    #        -- corrects a median/mean offset
    #   a  = sum(u^3) / (6 * sum(u^2)^{3/2}), u from JACKKNIFE values
    #        -- corrects skew, and corrects the SE varying with the parameter
    #
    # Efron & Tibshirani (1993) ch. 14. Costs one bootstrap pass AND one
    # jackknife pass (n refits), so it is O(n) more expensive than percentile.
    if (type == "bca") {
        if (is.null(theta_hat)) theta_hat <- tryCatch(as.numeric(refit(seq_len(n)))[1],
                                                      error = function(e) NA_real_)
        bs <- .bootstrap_generic(n, refit, n_boot = n_boot, alpha = alpha,
                                 type = "bootstrap")
        jk <- rep(NA_real_, n)
        for (i in seq_len(n))
            jk[i] <- tryCatch(as.numeric(refit(seq_len(n)[-i]))[1],
                              error = function(e) NA_real_)
        jk <- jk[is.finite(jk)]
        if (!isTRUE(is.finite(theta_hat)) || length(jk) < 3L ||
            !isTRUE(is.finite(bs$SE)))
            return(bs)                       # fall back to percentile

        est <- attr(bs, "replicates")
        if (is.null(est)) return(bs)
        prop <- mean(est < theta_hat)
        if (prop <= 0 || prop >= 1) return(bs)
        z0 <- stats::qnorm(prop)
        u  <- mean(jk) - jk
        d2 <- sum(u^2)
        a  <- if (d2 > 0) sum(u^3) / (6 * d2^(3/2)) else 0
        zl <- stats::qnorm(alpha/2);  zu <- stats::qnorm(1 - alpha/2)
        adj <- function(z) {
            den <- 1 - a*(z0 + z)
            if (!isTRUE(is.finite(den)) || den == 0) return(NA_real_)
            stats::pnorm(z0 + (z0 + z)/den)
        }
        a1 <- adj(zl);  a2 <- adj(zu)
        if (!isTRUE(is.finite(a1)) || !isTRUE(is.finite(a2)) || a1 >= a2)
            return(bs)
        return(list(SE           = bs$SE,
                    ci_lower     = unname(stats::quantile(est, a1)),
                    ci_upper     = unname(stats::quantile(est, a2)),
                    n_boot_valid = bs$n_boot_valid,
                    z0 = z0, a = a))
    }

    if (type == "jackknife") {
        # Delete-one. Uses no distributional assumption and no U-statistic
        # algebra, so agreement with an analytic SE tests the derivation
        # rather than re-testing one assumption twice -- which is exactly how
        # the 0.31.22 survival variance fix was validated.
        v <- rep(NA_real_, n)
        for (i in seq_len(n))
            v[i] <- tryCatch(as.numeric(refit(seq_len(n)[-i]))[1],
                             error = function(e) NA_real_)
        ok <- v[is.finite(v)]
        if (length(ok) < 2L)
            return(list(SE = NA_real_, ci_lower = NA_real_,
                        ci_upper = NA_real_, n_boot_valid = length(ok)))
        m  <- length(ok)
        se <- sqrt((m - 1)/m * sum((ok - mean(ok))^2))
        return(list(SE = se, ci_lower = NA_real_, ci_upper = NA_real_,
                    n_boot_valid = m))
    }

    # NOT replicate(): it builds an anonymous function(...) whose `...`
    # shadows any enclosing one, a trap already hit once in this package.
    est <- rep(NA_real_, n_boot)
    for (b in seq_len(n_boot)) {
        idx <- sample.int(n, n, replace = TRUE)
        est[b] <- tryCatch(as.numeric(refit(idx))[1],
                           error = function(e) NA_real_)
    }
    v <- est[is.finite(est)]
    if (length(v) < 2L)
        return(list(SE = NA_real_, ci_lower = NA_real_,
                    ci_upper = NA_real_, n_boot_valid = length(v)))
    out <- list(SE           = stats::sd(v),
                ci_lower     = unname(stats::quantile(v, alpha/2)),
                ci_upper     = unname(stats::quantile(v, 1 - alpha/2)),
                n_boot_valid = length(v))
    # replicates attached so the BCa branch can reuse them rather than
    # resampling twice
    attr(out, "replicates") <- v
    out
}

#' @export
varMat <- function(p) {
    mat        <- -outer(p, p)
    diag(mat)  <- p * (1 - p)
    mat
}

#' Sandwich covariance for a K\u00b2-length weighted cell-proportion vector
#'
#' Used by corr_mcc() (Format A/D) when observation weights are present.
#' Equivalent to the HC0 sandwich estimator applied to the cell indicator.
#'
#' @param TRUTH    Integer vector of true class indices (1-based)
#' @param PRED     Integer vector of predicted class indices (1-based)
#' @param prVec    Numeric K\u00b2-vector of weighted cell proportions
#' @param w        Numeric weight vector (length n)
#' @param nClass   Integer number of classes K
#' @return K\u00b2 \u00d7 K\u00b2 sandwich covariance matrix
#' @export
build_sigma_weighted <- function(TRUTH, PRED, prVec, w, nClass) {
    W  <- sum(w)
    sw <- matrix(0, nClass^2, nClass^2)
    for (i in seq_along(TRUTH)) {
        idx    <- (TRUTH[i] - 1L) * nClass + PRED[i]
        e      <- rep(0, nClass^2);  e[idx] <- 1
        r      <- e - prVec
        sw     <- sw + w[i]^2 * outer(r, r)
    }
    sw / W^2
}

#' Sandwich covariance for a K\u00b3-length weighted cell-proportion tensor
#'
#' Used by compare() (paired design, Format A/D) when observation weights are present.
#'
#' @param TRUTH    Integer vector of true class indices (1-based)
#' @param PRED1    Integer vector of classifier-1 predictions (1-based)
#' @param PRED2    Integer vector of classifier-2 predictions (1-based)
#' @param prVec    Numeric K\u00b3-vector of weighted cell proportions
#' @param w        Numeric weight vector (length n)
#' @param nClass   Integer number of classes K
#' @return K\u00b3 \u00d7 K\u00b3 sandwich covariance matrix
#' @export
build_sigma_weighted_tensor <- function(TRUTH, PRED1, PRED2, prVec, w, nClass) {
    W  <- sum(w)
    sw <- matrix(0, nClass^3, nClass^3)
    for (i in seq_along(TRUTH)) {
        idx    <- PRED1[i] + (PRED2[i] - 1L)*nClass + (TRUTH[i] - 1L)*nClass^2
        e      <- rep(0, nClass^3);  e[idx] <- 1
        r      <- e - prVec
        sw     <- sw + w[i]^2 * outer(r, r)
    }
    sw / W^2
}


## == #3  IPW helper ============================================================

#' Compute inverse probability weights for group-level reweighting
#'
#' Reweights observations so that the distribution of grouping variables
#' in the sample matches a target (population) distribution.
#' Weights are Winsorized at the 95th percentile to limit instability.
#'
#' @param data         Data frame containing grouping column(s)
#' @param group_cols   Character vector of grouping column names
#' @param target_props Data frame with the same grouping columns plus a
#'                     \code{p_target} column giving target proportions
#'                     (must sum to 1)
#' @param winsor_q     Quantile for Winsorization (default 0.95)
#' @return \code{data} with an added \code{ipw} column
#' @export
compute_ipw <- function(data, group_cols, target_props, winsor_q = 0.95) {
    if (!requireNamespace("dplyr", quietly = TRUE))
        stop("compute_ipw requires dplyr. Install with install.packages('dplyr').",
             call. = FALSE)

    n   <- nrow(data)
    # Compute empirical proportions per group
    out <- dplyr::add_count(data, dplyr::across(dplyr::all_of(group_cols)),
                            name = ".n_group") |>
           dplyr::mutate(.p_actual = .n_group / n) |>
           dplyr::left_join(target_props, by = group_cols)

    if (!"p_target" %in% names(out))
        stop("target_props must contain a 'p_target' column.", call. = FALSE)
    if (any(is.na(out$p_target)))
        warning("Some group combinations in data have no target proportion; IPW = NA.",
                call. = FALSE)

    out <- dplyr::mutate(out,
        ipw = p_target / .p_actual,
        ipw = pmin(ipw, quantile(ipw, winsor_q, na.rm = TRUE))
    )
    out$.n_group <- NULL;  out$.p_actual <- NULL
    out
}


## == #4  Generic function definitions =========================================

#' Confidence interval for a fitted correlation object
#'
#' Derives CI bounds from quantities stored in a \code{corr_fit} at fit time.
#' No data re-access required.
#'
#' @param x     A \code{corr_fit} object returned by \code{corr()}
#' @param level Confidence level; default 0.95
#' @param scale Override transform scale: \code{"auto"} (default, uses stored
#'   \code{.z_transform}), \code{"Fisher"} (atanh), \code{"logit"}, or
#'   \code{"simple"} (raw scale).
#' @param ...   Further arguments passed to methods
#' @return Named numeric vector with \code{lower} and \code{upper} elements
#' @export
ci <- function(x, level = 0.95, scale = NULL, ...) UseMethod("ci")

#' Hypothesis test for a fitted correlation object
#'
#' Wald test from quantities stored in the \code{corr_fit} object.
#'
#' @param x    A \code{corr_fit} object
#' @param null Null hypothesis value (default 0)
#' @param ha   Alternative: \code{"two-sided"}, \code{"greater"}, \code{"less"}
#' @param ...  Further arguments passed to methods
#' @return A \code{corr_test} object
#' @export
test <- function(x, null = 0, ha = "two-sided", ...) UseMethod("test")

#' Compare two or more fitted correlation objects
#'
#' For two fits: returns a \code{corr_diff} object with the difference estimate,
#' SE, CI, and p-value. Paired design is auto-detected via stored data hashes.
#' For three or more fits: returns a \code{corr_compare} data frame of all
#' pairwise comparisons with multiplicity correction.
#'
#' @param fit1     A \code{corr_fit} object
#' @param fit2     A \code{corr_fit} object, or omitted when passing a list
#' @param ...      Additional \code{corr_fit} objects for pairwise comparison
#' @param design   \code{"auto"} (default), \code{"paired"}, \code{"independent"}
#' @param method   SE/comparison method: \code{"auto"}, \code{"Hawkins"},
#'                 \code{"delta"}, \code{"delta_quad"}, \code{"Zou"}, or \code{"MT"}
#' @param transform Variance-stabilising transform; see \code{\link{corr}} for choices.
#' @param p_adjust Multiple comparison correction: \code{"BH"}, \code{"bonferroni"},
#'                 \code{"holm"}, \code{"none"}
#' @param alpha    Significance level (default 0.05)
#' @param ha       Alternative hypothesis direction
#' @return A \code{corr_diff} (two fits) or \code{corr_compare} (three+) object
#' @export
compare <- function(fit1, fit2 = NULL, ...,
                    design = "auto", method = "auto",
                    transform = "auto",
                    alpha = 0.05,
                    ha = "two-sided",
                    p_adjust = "BH") UseMethod("compare")

#' Decompose a fitted correlation into per-class or per-stratum estimates
#'
#' Dispatches on \code{type}: for nominal measures, \code{"one_vs_all"} or
#' \code{"threshold"}; for ordinal, \code{"threshold"} or \code{"window"};
#' for continuous, \code{"quantile"}, \code{"window"}, or \code{"kernel"}.
#' The full implementation is in \code{corrInfer_profile.R}, which overrides
#' this stub after alphabetical load ordering.
#'
#' @param x A \code{corr_fit} object
#' @param ... Arguments passed to the method (e.g., \code{type}, \code{alpha};
#'   see \code{\link{breakdown.corr_fit}} for full details)
#' @return A \code{corr_profile} object
#' @export
breakdown <- function(x, ...) UseMethod("breakdown")

#' @export
breakdown.corr_fit <- function(x, ...) {
    # Full implementation in 08_corrInfer_profile.R (loaded after this file)
    stop("breakdown.corr_fit() requires corrInfer_profile.R to be loaded.",
         call. = FALSE)
}

#' Power analysis for a correlation measure
#'
#' Uses the Fisher z approximation, which is accurate for all correlation-like
#' measures bounded on the range (-1, 1). Measure-specific power functions (e.g., for
#' Kendall \u03c4 where the asymptotic variance differs) will override this default
#' in the relevant measure session.
#'
#' Note: shadows \code{base::power} (numeric exponentiation) within the package
#' namespace. Use \code{base::power()} for the numeric function if needed.
#'
#' @param x     A \code{corr_fit} object, or a character measure name
#' @param n     Sample size; if NULL uses \code{x$.n}
#' @param r0    Null hypothesis value (default 0)
#' @param r1    Effect size (alternative value); if NULL uses \code{x$.estimate}
#' @param alpha Significance level; if NULL uses \code{x$.alpha}
#' @param ...   Further arguments passed to methods
#' @return A \code{corr_power} object
#' @export
power <- function(x, n = NULL, r0 = 0, r1 = NULL, alpha = NULL, ...)
    UseMethod("power")

#' Required sample size for a target power level
#'
#' Inverts the Fisher z power formula via the closed-form solution.
#'
#' @param x       A \code{corr_fit} object, or a character measure name
#' @param power   Target power (default 0.80)
#' @param r0      Null hypothesis value (default 0)
#' @param r1      Effect size; if NULL uses \code{x$.estimate}
#' @param alpha   Significance level; if NULL uses \code{x$.alpha}
#' @param ...     Further arguments passed to methods
#' @return A \code{corr_size} object
#' @export
size <- function(x, power = 0.80, r0 = 0, r1 = NULL, alpha = NULL, ...)
    UseMethod("size")



## == #3b  Transform helpers ===================================================

#' Measure support group
#'
#' Returns the natural support of a measure: \code{"the range (-1, 1)"} or \code{"(0, 1)"}.
#' Used by \code{.resolve_transform()} to validate and auto-select transforms.
#' @noRd
.measure_support <- function(measure) {
    group1 <- c(
        "mcc", "kappa", "spearman", "tau_b", "tau_c", "somers_d",
        "gk_gamma", "pearson", "partial_r", "semi_partial_r", "ccc",
        "polychoric", "polyserial", "point_biserial", "biserial",
        "rank_biserial", "blomqvist", "tetrachoric", "yule_q", "yule_y", "icc",
        "repeated_r"
    )
    group2 <- c(
        "cramers_v", "gk_lambda", "gk_tau", "theil_u", "eta", "eta_sq",
        "auc_delong", "harrell_c", "uno_c", "hoeffding_d", "dcor"
    )
    if (measure %in% group1) return("(-1,1)")
    if (measure %in% group2) return("(0,1)")
    warning(".measure_support: unknown measure '", measure,
            "'; assuming (-1,1) support.", call. = FALSE)
    "(-1,1)"
}

#' Validate and resolve the transform argument
#'
#' Returns the effective transform string: \code{"atanh"}, \code{"logit"},
#' or \code{"none"}. Errors on cross-support mismatches.
#' @noRd
.resolve_transform <- function(measure, transform = "auto") {
    transform <- match.arg(transform, c("auto", "atanh", "logit", "none"))
    if (transform == "none") return("none")

    support <- .measure_support(measure)

    if (transform == "auto")
        return(if (support == "(-1,1)") "atanh" else "logit")

    if (transform == "atanh" && support != "(-1,1)")
        stop("transform = 'atanh' is not valid for measure '", measure,
             "', which is bounded on ", support, ".\n",
             "  Use transform = 'logit' or transform = 'auto'.",
             call. = FALSE)

    if (transform == "logit" && support != "(0,1)")
        stop("transform = 'logit' is not valid for measure '", measure,
             "', which is bounded on ", support, ".\n",
             "  Use transform = 'atanh' or transform = 'auto'.",
             call. = FALSE)

    transform
}

#' Convert raw-scale SE to transformed-scale SE
#'
#' Chain-rule propagation: SE_z = SE / |f'(phi)| where f is the transform.
#' @noRd
.se_to_z_se <- function(se, estimate, transform) {
    if (is.na(se) || se <= 0) return(NA_real_)
    eps <- .Machine$double.eps^0.5
    if (transform == "atanh") {
        if (abs(estimate) >= 1 - eps) return(NA_real_)
        return(se / (1 - estimate^2))
    }
    if (transform == "logit") {
        if (estimate <= eps || estimate >= 1 - eps) return(NA_real_)
        return(se / (estimate * (1 - estimate)))
    }
    NA_real_   # transform = "none"
}

#' Build CI and p-value from stored SE quantities and transform
#'
#' Central CI construction used by all measure fitting functions.
#' Returns a list with \code{lower}, \code{upper}, \code{p_value}.
#' @noRd
.apply_transform_ci <- function(estimate, se, z_se, transform, alpha, ha,
                                df = Inf) {
    eps  <- .Machine$double.eps^0.5
    za2  <- qt(1 - alpha / if (ha == "two-sided") 2 else 1, df)   # Inf: normal

    # [0.31.11] FIX: all three branches below previously required se/z_se
    # STRICTLY > 0, discarding an exact-zero (genuinely zero sampling
    # variability) as NA rather than returning a valid zero-width CI at the
    # point estimate. Same root cause and fix as the gk_lambda/gk_tau/
    # theil_u se==0 issue in 03_corrInfer_gk.R, found here independently
    # since this shared function is the actual CI-construction endpoint
    # reached via recompute_ci() for every measure, not just those three.
    # p_value is deliberately left requiring a strictly positive SE --
    # a z-statistic divided by 0 is genuinely undefined, unlike the CI.

    # -- atanh / Fisher z -----------------------------------------------------
    if (transform == "atanh" && !is.na(z_se) && z_se >= 0 &&
        !is.na(estimate) && abs(estimate) < 1 - eps) {
        z_est <- atanh(estimate)
        pv    <- if (z_se > 0) switch(ha,
            "two-sided" = 2 * pt(abs(z_est) / z_se, df, lower.tail = FALSE),
            "greater"   = pt(z_est / z_se, df, lower.tail = FALSE),
            "less"      = pt(z_est / z_se, df)) else NA_real_
        if (z_se == 0) return(list(lower = estimate, upper = estimate, p_value = pv))
        return(list(lower   = tanh(z_est - za2 * z_se),
                    upper   = tanh(z_est + za2 * z_se),
                    p_value = pv))
    }

    # -- logit ----------------------------------------------------------------
    if (transform == "logit" && !is.na(z_se) && z_se >= 0 &&
        !is.na(estimate) && estimate > eps && estimate < 1 - eps) {
        lgt  <- log(estimate / (1 - estimate))
        pv   <- if (z_se > 0) switch(ha,
            "two-sided" = 2 * pt(abs(lgt) / z_se, df, lower.tail = FALSE),
            "greater"   = pt(lgt / z_se, df, lower.tail = FALSE),
            "less"      = pt(lgt / z_se, df)) else NA_real_
        if (z_se == 0) return(list(lower = estimate, upper = estimate, p_value = pv))
        expit <- function(x) 1 / (1 + exp(-x))
        return(list(lower   = expit(lgt - za2 * z_se),
                    upper   = expit(lgt + za2 * z_se),
                    p_value = pv))
    }

    # -- none / fallback: raw scale --------------------------------------------
    if (!is.na(se) && se >= 0 && !is.na(estimate)) {
        pv <- if (se > 0) switch(ha,
            "two-sided" = 2 * pt(abs(estimate) / se, df, lower.tail = FALSE),
            "greater"   = pt(estimate / se, df, lower.tail = FALSE),
            "less"      = pt(estimate / se, df)) else NA_real_
        if (se == 0) return(list(lower = estimate, upper = estimate, p_value = pv))
        return(list(lower   = estimate - za2 * se,
                    upper   = estimate + za2 * se,
                    p_value = pv))
    }

    list(lower = NA_real_, upper = NA_real_, p_value = NA_real_)
}

#' Default method suggestion for non-MCC measures
#' @noRd
.suggest_method_default <- function(n, hawkins_available = FALSE) {
    if (n < 50)                         return("bootstrap")
    if (hawkins_available && n >= 50)   return("Hawkins")
    return("delta")
}

#' Hard-error guard for retired method names
#'
#' Called at the top of every corr_*() function to catch \"Fisher\" and
#' \"simple\" passed by users upgrading from corrInfer < 0.24.0.
#' @noRd
.check_retired_method <- function(method, fn_name = "corr()") {
    if (identical(method, "Fisher") || identical(method, "simple")) {
        stop(
            "method = '", method, "' is not valid as of corrInfer 0.24.0.\n",
            "  The CI scale is now controlled by the 'transform' argument.\n",
            "  Use method = 'delta' for the standard delta-method SE, and\n",
            "  transform = 'auto' (default) for the recommended scale.\n",
            "  See ?", fn_name, " for details.",
            call. = FALSE
        )
    }
}



#' @noRd
## == #5  corr_fit constructor ==================================================

#' Construct a validated corr_fit object
#'
#' Called internally by measure-specific fitting functions (e.g., the MCC
#' implementation in session 1.2). Users should not call this directly.
#'
#' Required fields: \code{.estimate}, \code{.measure}, \code{.method},
#' \code{.z_transform},
#' \code{.n}, \code{.alpha}. All other fields default to NULL or NA.
#'
#' Intermediate quantities stored for downstream use without data re-access:
#' \itemize{
#'   \item \code{.pi_vec}   K\u00b2-vector of cell probabilities \u03c0ij
#'   \item \code{.sigma}    K\u00b2 \u00d7 K\u00b2 multinomial covariance \u03a3(\u03c0)
#'   \item \code{.dphi}     K\u00b2-vector gradient \u2207\u03c6 w.r.t. \u03c0 (MCC loss gradient)
#'   \item \code{.G}        \u221a(1 \u2212 \u03a3\u03c0\u00b2i\u208a) denominator scalar
#'   \item \code{.H}        \u221a(1 \u2212 \u03a3\u03c0\u00b2\u208ai) denominator scalar
#'   \item \code{.h1_A}     n-vector Hawkins h\u2081 projection (numerator)
#'   \item \code{.h1_B}     n-vector Hawkins h\u2081 projection (denominator)
#'   \item \code{.h1_C}     n-vector Hawkins h\u2081 projection (truth marginal)
#' }
#'
#' @param ...  Named field = value pairs (see field list above)
#' @return S3 object of class \code{"corr_fit"}
new_corr_fit <- function(...) {
    fields <- list(...)

    # -- Validate required fields ----------------------------------------------
    req     <- c(".estimate", ".measure", ".method", ".n", ".alpha")
    missing <- setdiff(req, names(fields))
    if (length(missing) > 0)
        stop("new_corr_fit: missing required field(s): ",
             paste(missing, collapse = ", "), call. = FALSE)

    # -- Type coercion on required fields --------------------------------------
    fields[[".estimate"]] <- as.numeric(fields[[".estimate"]])
    fields[[".n"]]        <- as.integer(fields[[".n"]])
    fields[[".alpha"]]    <- as.numeric(fields[[".alpha"]])
    fields[[".measure"]]  <- as.character(fields[[".measure"]])
    fields[[".method"]]   <- as.character(fields[[".method"]])

    # -- Defaults for optional scalar / matrix / vector fields -----------------
    defaults <- list(
        # Core inference scalars
        .estimand  = NA_character_,
        .n_class   = NA_integer_,
        .n_eff     = as.numeric(fields[[".n"]]),
        .se        = NA_real_,
        .z_se       = NA_real_,
        .z_transform = NA_character_,   # "atanh", "logit", or "none"
        .p_value    = NA_real_,
        .ci_lower  = NA_real_,
        .ci_upper  = NA_real_,
        # Sufficient statistics for downstream inference (no data re-access)
        .pi_vec    = NULL,   # K\u00b2-vector
        .sigma     = NULL,   # K\u00b2 \u00d7 K\u00b2 matrix
        .dphi      = NULL,   # K\u00b2-vector gradient \u2207\u03c6
        .G         = NA_real_,
        .H         = NA_real_,
        # Hawkins U-statistic projections (method = "Hawkins" only)
        .h1_A      = NULL,   # n-vector: numerator h\u2081
        .h1_B      = NULL,   # n-vector: denominator h\u2081
        .h1_C      = NULL,   # n-vector: truth-marginal h\u2081
        .if_obs    = NULL,   # [0.32.5] n-vector: influence value per subject
        # Data provenance
        .conf_mat  = NULL,   # K \u00d7 K confusion matrix
        .data_hash = NA_character_,
        # Optional raw data (for bootstrap and paired detection fallback)
        .truth_vec = NULL,   # integer n-vector
        .pred_vec  = NULL,   # integer n-vector
        .prob_mat  = NULL    # n \u00d7 K soft-probability matrix (Format D)
    )
    for (nm in names(defaults))
        if (is.null(fields[[nm]])) fields[[nm]] <- defaults[[nm]]

    structure(fields, class = "corr_fit")
}


## == #6  S3 methods: print / summary ==========================================

#' @param x      A \code{corr_fit} object
#' @param digits Number of digits to display (default 3)
#' @param ...    Further arguments (ignored)
#' @export
print.corr_fit <- function(x, digits = 3, ...) {
    mlab <- .measure_label(x$.measure, x$.estimand)
    kstr <- if (!is.na(x$.n_class)) sprintf("K = %d, ", x$.n_class) else ""
    neff <- if (!is.null(x$.n_eff) && !is.na(x$.n_eff) &&
                 abs(x$.n_eff - x$.n) > 0.5)
                sprintf(", n_eff = %d", round(x$.n_eff)) else ""
    cat(sprintf("Correlation fit: %s \u00b7 %s  [%sn = %d%s]\n\n",
                mlab, x$.method, kstr, x$.n, neff))
    cat(sprintf("  Estimate : %.*f\n", digits, x$.estimate))

    pct <- round((1 - x$.alpha) * 100)
    if (!is.na(x$.ci_lower))
        cat(sprintf("  %d%% CI   : %s\n", pct,
                    .fmt_ci(x$.ci_lower, x$.ci_upper, digits)))

    if (!is.na(x$.se))
        cat(sprintf("  SE       : %.*f\n", digits, x$.se))
    if (!is.na(x$.z_se))
        cat(sprintf("  SE (z)   : %.*f\n", digits, x$.z_se))
    if (!is.na(x$.p_value))
        cat(sprintf("  p-value  : %s  (H\u2080: \u03c6 = 0)\n",
                    .fmt_pval(x$.p_value, digits)))
    invisible(x)
}

#' @export
summary.corr_fit <- function(object, digits = 3, ...) {
    print(object, digits = digits, ...)
    cat("\n")

    # Report which intermediate quantities are stored
    has <- c(
        pi_vec = !is.null(object$.pi_vec),
        sigma  = !is.null(object$.sigma),
        dphi   = !is.null(object$.dphi),
        h1     = !is.null(object$.h1_A),
        raw    = !is.null(object$.truth_vec)
    )
    stored <- names(has)[has]
    cat(sprintf("  Stored   : %s\n",
                if (length(stored)) paste(stored, collapse = ", ")
                else "point estimate only"))

    if (!is.na(object$.data_hash))
        cat(sprintf("  Hash     : %s  (paired detection)\n",
                    substr(object$.data_hash, 1L, 12L)))
    invisible(object)
}


## == #7  S3 methods: confint / vcov ===========================================

#' @export
confint.corr_fit <- function(object, parm = NULL, level = 0.95, ...) {
    bounds <- ci(object, level = level, ...)
    matrix(
        c(bounds["lower"], bounds["upper"]),
        nrow     = 1L,
        dimnames = list(
            .measure_label(object$.measure, object$.estimand),
            c("lower", "upper")
        )
    )
}

#' @export
vcov.corr_fit <- function(object, ...) {
    # For a single estimate: return the scalar asymptotic variance.
    # corr_profile subclass overrides this to return a K \u00d7 K covariance matrix.
    se <- if (!is.na(object$.se)) {
        object$.se
    } else if (!is.na(object$.z_se) && !is.na(object$.estimate)) {
        # Back-transform from Fisher z scale via delta method
        object$.z_se * (1 - object$.estimate^2)
    } else {
        NA_real_
    }
    if (is.na(se)) {
        warning("vcov.corr_fit: SE not available in fit object.", call. = FALSE)
        return(NA_real_)
    }
    v        <- se^2
    names(v) <- .measure_label(object$.measure, object$.estimand)
    v
}


## == #8  S3 methods: ci / test ================================================

#' @export
ci.corr_fit <- function(x, level = 0.95, method = NULL, ...) {
    alpha      <- 1 - level
    za2        <- qnorm(1 - alpha / 2)
    est        <- x$.estimate
    use_method <- method %||% x$.method

    # -- Route by available stored quantities ----------------------------------
    has_z  <- !is.na(x$.z_se)
    has_se <- !is.na(x$.se)

    if (use_method %in% c("delta","delta_quad","Hawkins","Tamura") && has_z) {
        # Fisher z interval \u2014 back-transformed; recommended for all measures
        z_est <- atanh(est)
        lo    <- tanh(z_est - za2 * x$.z_se)
        hi    <- tanh(z_est + za2 * x$.z_se)

    } else if (grepl("simple|delta", use_method, ignore.case = TRUE) && has_se) {
        # Symmetric delta-method CI on original scale
        lo <- est - za2 * x$.se
        hi <- est + za2 * x$.se

    } else if (!is.na(x$.ci_lower)) {
        # Pre-computed at fit time (e.g., bootstrap percentile)
        lo <- x$.ci_lower
        hi <- x$.ci_upper

    } else if (has_z) {
        # Fallback to Fisher z if any z_se is available
        z_est <- atanh(est)
        lo    <- tanh(z_est - za2 * x$.z_se)
        hi    <- tanh(z_est + za2 * x$.z_se)

    } else if (has_se) {
        lo <- est - za2 * x$.se
        hi <- est + za2 * x$.se

    } else {
        stop(
            "ci.corr_fit: no SE available in this fit object.\n",
            "Refit with method = 'delta', 'Hawkins', or 'bootstrap'.",
            call. = FALSE
        )
    }
    c(lower = lo, upper = hi)
}

#' @export
# test.corr_fit removed at 0.31.40 -- this was the oldest of three copies
# and was dead code (R sourced R/ alphabetically, so 03 won). It applied
# atanh over a logit .z_se for every [0,1] measure. Single definition now
# lives in R/02_corrInfer_inference.R.



## == #9  S3 methods: power / size =============================================

#' Power for a correlation coefficient test
#'
#' Computes the power of a one- or two-sided test for a correlation
#' coefficient against a null value, given sample size.
#' @param x      A \code{corr_fit} object
#' @param n      Sample size (integer). If \code{NULL} uses \code{x$.n}
#' @param r0     Null correlation (default 0)
#' @param r1     Alternative correlation. If \code{NULL} uses the estimate
#' @param alpha  Significance level (default: from fit)
#' @param scale  CI transform scale (currently unused in power calculation;
#'   accepted for API consistency with other inference functions)
#' @param ha     Alternative hypothesis direction
#' @param ...    Additional arguments
#' @return Numeric power value in the interval (0, 1)
#' @export
power.corr_fit <- function(x, n = NULL, r0 = 0, r1 = NULL, alpha = NULL,
                           scale = NULL, ha = "two-sided", ...) {
    .check_corr_fit(x, "power()")
    alpha_use <- alpha %||% x$.alpha %||% 0.05
    r1_use    <- r1    %||% x$.estimate
    n_use     <- n     %||% x$.n

    if (is.null(r1_use) || is.na(r1_use))
        stop("power(): provide r1 or a corr_fit with a valid estimate.",
             call. = FALSE)
    if (abs(r1_use) >= 1)
        stop("power(): r1 must be strictly inside (\u22121, 1).", call. = FALSE)

    # Fisher z power (accurate for all bounded correlation measures)
    za2   <- qnorm(1 - alpha_use / 2)
    delta <- abs(atanh(r1_use) - atanh(r0)) * sqrt(pmax(n_use - 3, 1))
    pwr   <- pnorm(delta - za2) + pnorm(-delta - za2)

    structure(list(
        power    = pwr,
        n        = n_use,
        r0       = r0,
        r1       = r1_use,
        alpha    = alpha_use,
        measure  = x$.measure,
        estimand = x$.estimand
    ), class = "corr_power")
}

#' Sample size for a correlation coefficient test
#'
#' Finds the minimum n achieving target power.
#' @param x       A \code{corr_fit} object
#' @param r1      Alternative correlation (required)
#' @param r0      Null correlation (default 0)
#' @param power   Target power (default 0.80)
#' @param alpha   Significance level (default: from fit)
#' @param scale  CI transform scale (accepted for API consistency)
#' @param ha      Alternative hypothesis direction
#' @param ...     Additional arguments
#' @return Integer minimum sample size
#' @export
size.corr_fit <- function(x, power = 0.80, r0 = 0, r1 = NULL, alpha = NULL,
                          scale = NULL, ha = "two-sided", ...) {
    .check_corr_fit(x, "size()")
    alpha_use <- alpha %||% x$.alpha %||% 0.05
    r1_use    <- r1    %||% x$.estimate

    if (is.null(r1_use) || is.na(r1_use))
        stop("size(): provide r1 or a corr_fit with a valid estimate.",
             call. = FALSE)
    if (abs(r1_use) >= 1)
        stop("size(): r1 must be strictly inside (\u22121, 1).", call. = FALSE)

    za2   <- qnorm(1 - alpha_use / 2)
    zb    <- qnorm(power)
    zdiff <- abs(atanh(r1_use) - atanh(r0))
    n_raw <- ceiling(((za2 + zb) / zdiff)^2 + 3)

    structure(list(
        n        = n_raw,
        power    = power,
        r0       = r0,
        r1       = r1_use,
        alpha    = alpha_use,
        measure  = x$.measure,
        estimand = x$.estimand
    ), class = "corr_size")
}



## == #10  S3 method: compare ================================================

#' @export
compare.corr_fit <- function(fit1, fit2 = NULL, ...,
                             design    = c("auto","paired","independent"),
                             method    = c("auto","Hawkins","delta","Zou"),
                             transform = c("auto","atanh","MT","logit","none"),
                             p_adjust  = c("BH","bonferroni","holm","none"),
                             ha        = c("two-sided","greater","less"),
                             alpha     = 0.05) {
    design    <- match.arg(design)
    p_adjust  <- match.arg(p_adjust)
    ha        <- match.arg(ha)
    transform <- match.arg(transform, c("auto","atanh","MT","logit","none"))

    # Backward compat: retired method names \u2014 resolve BEFORE match.arg(method)
    if (identical(method, "Fisher")) {
        message("compare(): method = 'Fisher' is deprecated; use method = 'delta', transform = 'atanh'.")
        method <- "delta"; if (transform == "auto") transform <- "atanh"
    } else if (identical(method, "simple")) {
        message("compare(): method = 'simple' is deprecated; use method = 'delta', transform = 'none'.")
        method <- "delta"; if (transform == "auto") transform <- "none"
    } else if (identical(method, "MT")) {
        message("compare(): method = 'MT' is deprecated; use method = 'delta', transform = 'MT'.")
        method <- "delta"; if (transform == "auto") transform <- "MT"
    } else if (identical(method, "Wald")) {
        message("compare(): method = 'Wald' is deprecated; use method = 'delta', transform = 'none'.")
        method <- "delta"; if (transform == "auto") transform <- "none"
    }
    method <- match.arg(method)

    # Gather all corr_fit objects from positional and ... arguments
    extra <- Filter(function(f) inherits(f, "corr_fit"), list(...))
    fits  <- c(list(fit1), if (!is.null(fit2)) list(fit2), extra)

    if (length(fits) < 2)
        stop("compare() requires at least two corr_fit objects.", call. = FALSE)
    lapply(fits, .check_corr_fit, caller = "compare()")

    if (length(fits) == 2) {
        .compare_two(fits[[1]], fits[[2]],
                     design = design, method = method,
                     transform = transform,
                     alpha = alpha, ha = ha)
    } else {
        pair_idx <- combn(length(fits), 2)
        pairs    <- lapply(seq_len(ncol(pair_idx)), function(col)
                           pair_idx[, col])
        rows  <- lapply(pairs, function(idx)
            tidy(.compare_two(fits[[idx[1]]], fits[[idx[2]]],
                              design = design, method = method,
                              transform = transform,
                              alpha = alpha, ha = ha)))
        out              <- do.call(rbind, rows)
        out$p_adj        <- p.adjust(out$p_value, method = p_adjust)
        out$significant  <- out$p_adj < alpha
        # Add classifier labels (clf1, clf2, ...) when names not available
        out$label1 <- paste0("clf", pair_idx[1, ])
        out$label2 <- paste0("clf", pair_idx[2, ])
        attr(out, "p_adjust") <- p_adjust
        attr(out, "alpha")    <- alpha
        attr(out, "design")   <- design
        attr(out, "method")   <- method
        attr(out, "transform") <- transform
        attr(out, "measure")  <- fits[[1]]$.measure
        attr(out, "estimand") <- fits[[1]]$.estimand %||% NA_character_
        attr(out, "n_fits")   <- length(fits)
        class(out) <- c("corr_compare", "data.frame")
        out
    }
}

## == #11  S3 method: breakdown (stub) ===========================================
# Defined in #4 as breakdown.corr_fit \u2014 no additional stub needed here.


## == #12  broom integration ====================================================

#' @param x   A \code{corr_fit} object
#' @param ... Further arguments (ignored)
#' @export
tidy.corr_fit <- function(x, ...) {
    data.frame(
        measure  = x$.measure   %||% NA_character_,
        estimand = x$.estimand  %||% NA_character_,
        method   = x$.method    %||% NA_character_,
        n        = x$.n         %||% NA_integer_,
        n_eff    = x$.n_eff     %||% NA_real_,
        n_class  = x$.n_class   %||% NA_integer_,
        estimate = x$.estimate  %||% NA_real_,
        se       = x$.se        %||% NA_real_,
        z_se     = x$.z_se      %||% NA_real_,
        p_value  = x$.p_value   %||% NA_real_,
        ci_lower = x$.ci_lower  %||% NA_real_,
        ci_upper = x$.ci_upper  %||% NA_real_,
        alpha    = x$.alpha     %||% NA_real_,
        stringsAsFactors = FALSE
    )
}

#' @export
glance.corr_fit <- function(x, ...) {
    data.frame(
        measure  = x$.measure  %||% NA_character_,
        estimand = x$.estimand %||% NA_character_,
        method   = x$.method   %||% NA_character_,
        n        = x$.n        %||% NA_integer_,
        n_class  = x$.n_class  %||% NA_integer_,
        estimate = x$.estimate %||% NA_real_,
        p_value  = x$.p_value  %||% NA_real_,
        stringsAsFactors = FALSE
    )
}


## == #13  corr_diff class ======================================================

#' Construct a corr_diff result object
#'
#' Called internally by \code{.compare_two()}. Not for direct use.
#'
#' @param ...  Named field = value pairs
#' @return S3 object of class \code{"corr_diff"}
new_corr_diff <- function(...) {
    fields <- list(...)
    req    <- c(".estimate", ".measure", ".method", ".design", ".n", ".alpha")
    miss   <- setdiff(req, names(fields))
    if (length(miss) > 0)
        stop("new_corr_diff: missing required field(s): ",
             paste(miss, collapse = ", "), call. = FALSE)

    defaults <- list(
        .estimand  = NA_character_,
        .transform = NA_character_,
        .se        = NA_real_,
        .z_se      = NA_real_,
        .corr12    = NA_real_,   # Zou correlation \u03c1(\u03c6\u2081, \u03c6\u2082)
        # [0.31.38] OPEN-17: which handler served the method, when a registry
        # dispatched it. NA when the method was served directly.
        .method_impl = NA_character_,
        .p_value   = NA_real_,
        .ci_lower  = NA_real_,
        .ci_upper  = NA_real_,
        .n_eff    = as.numeric(fields[[".n"]])
    )
    for (nm in names(defaults))
        if (is.null(fields[[nm]])) fields[[nm]] <- defaults[[nm]]

    structure(fields, class = "corr_diff")
}

#' @export
print.corr_diff <- function(x, digits = 3, ...) {
    mlab <- .measure_label(x$.measure, x$.estimand)
    cat(sprintf("Correlation difference: %s \u00b7 %s  [%s design, n = %d]\n\n",
                mlab, x$.method, x$.design, x$.n))
    cat(sprintf("  \u0394 Estimate : %.*f\n", digits, x$.estimate))
    if (!is.na(x$.ci_lower)) {
        pct <- round((1 - x$.alpha) * 100)
        cat(sprintf("  %d%% CI     : %s\n", pct,
                    .fmt_ci(x$.ci_lower, x$.ci_upper, digits)))
    }
    if (!is.na(x$.se))
        cat(sprintf("  SE         : %.*f\n", digits, x$.se))
    if (!is.na(x$.df %||% NA_real_))
        cat(sprintf("  t cutoff   : df = %.1f\n", x$.df))
    if (!is.na(x$.corr12))
        cat(sprintf("  \u03c1\u0302(\u03c6\u2081,\u03c6\u2082)   : %.*f\n", digits, x$.corr12))
    if (!is.na(x$.p_value))
        cat(sprintf("  p-value    : %s\n", .fmt_pval(x$.p_value, digits)))
    invisible(x)
}

#' @export
tidy.corr_diff <- function(x, ...) {
    data.frame(
        measure  = x$.measure  %||% NA_character_,
        estimand = x$.estimand %||% NA_character_,
        design   = x$.design   %||% NA_character_,
        method   = x$.method   %||% NA_character_,
        estimate = x$.estimate %||% NA_real_,
        se       = x$.se       %||% NA_real_,
        z_se     = x$.z_se     %||% NA_real_,
        corr12   = x$.corr12   %||% NA_real_,
        p_value  = x$.p_value  %||% NA_real_,
        ci_lower = x$.ci_lower %||% NA_real_,
        ci_upper = x$.ci_upper %||% NA_real_,
        n        = x$.n        %||% NA_integer_,
        alpha    = x$.alpha    %||% NA_real_,
        stringsAsFactors = FALSE
    )
}


## == #14  corr_compare class ===================================================

#' @export
print.corr_compare <- function(x, ...) {
    adj <- attr(x, "p_adjust") %||% "none"
    alp <- attr(x, "alpha")    %||% 0.05
    cat(sprintf("Pairwise comparison  (%s adjustment, \u03b1 = %g)\n\n", adj, alp))
    print(as.data.frame(x), row.names = FALSE, ...)
    invisible(x)
}


## == #15  corr_power / corr_size print methods ================================

#' @export
print.corr_power <- function(x, digits = 4, ...) {
    mlab <- .measure_label(x$measure, x$estimand)
    cat(sprintf("Power analysis: %s\n", mlab))
    cat(sprintf("  n = %d, r0 = %g, r1 = %g, \u03b1 = %g\n",
                x$n, x$r0, x$r1, x$alpha))
    cat(sprintf("  Power  : %.4f\n", x$power))
    invisible(x)
}

#' @export
print.corr_size <- function(x, digits = 0, ...) {
    mlab <- .measure_label(x$measure, x$estimand)
    cat(sprintf("Sample size: %s\n", mlab))
    cat(sprintf("  r0 = %g, r1 = %g, \u03b1 = %g, target power = %g\n",
                x$r0, x$r1, x$alpha, x$power))
    cat(sprintf("  Required n : %d\n", x$n))
    invisible(x)
}

#' @export
tidy.corr_power <- function(x, ...) {
    data.frame(measure=x$measure, estimand=x$estimand,
               n=x$n, r0=x$r0, r1=x$r1, alpha=x$alpha,
               power=x$power, stringsAsFactors=FALSE)
}

#' @export
tidy.corr_size <- function(x, ...) {
    data.frame(measure=x$measure, estimand=x$estimand,
               n=x$n, r0=x$r0, r1=x$r1, alpha=x$alpha,
               power=x$power, stringsAsFactors=FALSE)
}


## == #16  corr_test class ======================================================

#' @export
print.corr_test <- function(x, digits = 3, ...) {
    mlab <- .measure_label(x$measure, x$estimand)
    ha_sym <- switch(x$ha,
        "two-sided" = "\u2260", "greater" = ">", "less" = "<")
    cat(sprintf("Hypothesis test: %s\n", mlab))
    cat(sprintf("  H\u2080: \u03c6 = %g   H\u2081: \u03c6 %s %g\n",
                x$null, ha_sym, x$null))
    cat(sprintf("  Estimate  : %.*f\n", digits, x$estimate))
    if (length(x$df) == 2L)                                    # ICC
        cat(sprintf("  F (df %g, %.4g) : %.*f\n", x$df[1L], x$df[2L], digits, x$statistic))
    else if (identical(x$measure, "hoeffding_d") && is.na(x$se))
        cat(sprintf("  Test      : %s\n", x$scale))
    else
        cat(sprintf("  %s (%s) : %.*f\n",
                    if (is.null(x$df)) "z" else sprintf("t, df = %.1f", x$df),
                    x$scale, digits, x$statistic))
    cat(sprintf("  p-value   : %s\n", .fmt_pval(x$p_value, digits)))
    invisible(x)
}

#' @export
tidy.corr_test <- function(x, ...) {
    data.frame(
        measure   = x$measure   %||% NA_character_,
        estimand  = x$estimand  %||% NA_character_,
        estimate  = x$estimate  %||% NA_real_,
        null      = x$null      %||% NA_real_,
        statistic = x$statistic %||% NA_real_,
        p_value   = x$p_value   %||% NA_real_,
        ha        = x$ha        %||% NA_character_,
        stringsAsFactors = FALSE
    )
}


## == #17  Internal validators ==================================================


#' @noRd
.check_corr_fit <- function(x, caller = "this function") {
    if (!inherits(x, "corr_fit"))
        stop(caller, ": expected a corr_fit object; got ",
             class(x)[1L], ".", call. = FALSE)
    if (is.null(x$.estimate) || is.na(x$.estimate))
        stop(caller, ": corr_fit has no point estimate.", call. = FALSE)
    invisible(TRUE)
}

#' Validate a pair of corr_fit objects for comparison
#' @noRd
.validate_two_fits <- function(fit1, fit2, caller = "compare()") {
    .check_corr_fit(fit1, caller)
    .check_corr_fit(fit2, caller)
    if (fit1$.measure != fit2$.measure)
        message(caller, ": comparing different measures (",
                fit1$.measure, " vs ", fit2$.measure,
                ") \u2014 confirm this is intentional.")
    invisible(TRUE)
}

#' Auto-detect whether two fits used the same paired dataset
#'
#' Returns TRUE if both fits have matching data hashes and identical n.
#' Falls back to FALSE if either hash is NA (digest not installed, or
#' fit was constructed from a confusion matrix without per-observation data).
#' @noRd
.is_paired <- function(fit1, fit2) {
    if (is.na(fit1$.data_hash) || is.na(fit2$.data_hash)) return(FALSE)
    if (fit1$.n != fit2$.n)                                return(FALSE)
    identical(fit1$.data_hash, fit2$.data_hash)
}


## == End of corrInfer_core.R ===================================================

## == #18  Standalone tidy() generic (when broom not available) ================
# If broom is loaded, its tidy() generic takes precedence via S3 dispatch.
# If not, this local generic ensures tidy.corr_fit / tidy.corr_diff etc. work.
if (!isGeneric("tidy") && !existsFunction("tidy")) {
    tidy <- function(x, ...) UseMethod("tidy")
}


## == End of corrInfer_core.R (=========================================)
