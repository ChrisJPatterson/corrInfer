# corrInfer_multicompare.R
# Session: 1.6
# Author:  Chris Patterson, USC / Imaging Genomics Center
# ─────────────────────────────────────────────────────────────────────────────
# Multi-classifier and list-based comparison infrastructure.
#
# §1  vcov_profile()       Variance-covariance matrix across a fit list
# §2  compare_fit_list()   All pairwise comparisons for a named list of fits
# §3  print / tidy methods for corr_compare_list
# §4  compare_list()       Alias for compare_fit_list()
# §5  compare_mcc()        Backward-compatible MCC-specific wrapper
#
# Design:
#   compare_fit_list() calls compare() for every pair, applies multiplicity
#   correction (BH, Bonferroni, Holm, none), and returns a corr_compare_list
#   object containing the full pairwise result table.
#
#   vcov_profile() assembles the Hawkins covariance matrix across all K fits
#   sharing the same subjects — enables joint inference beyond pairwise tests.
# ─────────────────────────────────────────────────────────────────────────────

`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0) a else b


## ══ §1  vcov_profile() ═══════════════════════════════════════════════════════

#' Variance-covariance matrix for a list of paired corr_fit objects
#'
#' Uses the Hawkins h1 influence scores to compute the full K×K covariance
#' matrix across K classifiers measured on the same subjects.
#' Requires that all fits have stored .h1_A influence scores.
#'
#' @param fit_list  Named list of corr_fit objects (same subjects, same n)
#' @return K×K numeric matrix; rownames and colnames = names(fit_list).
#'         Returns NULL with a warning if influence scores are unavailable.
#' @export
vcov_profile <- function(fit_list) {
    K  <- length(fit_list)
    nm <- names(fit_list) %||% paste0("clf", seq_len(K))

    # Check all fits have h1_A
    has_h1 <- vapply(fit_list, function(f) {
        h <- f$.h1_A
        !is.null(h) && length(h) > 1L && all(is.finite(h))
    }, logical(1L))

    if (!all(has_h1)) {
        warning("vcov_profile: ", sum(!has_h1),
                " fit(s) lack .h1_A influence scores. ",
                "Returning NULL.", call. = FALSE)
        return(NULL)
    }

    # Check n consistency
    ns <- vapply(fit_list, function(f) f$.n_eff %||% f$.n %||% NA_real_,
                 numeric(1L))
    if (any(is.na(ns)) || diff(range(ns)) > 1L) {
        warning("vcov_profile: fits have inconsistent n (",
                paste(round(ns), collapse=", "), "). ",
                "Proceeding with first n.", call. = FALSE)
    }
    n <- ns[1L]

    # Assemble H matrix: n × K influence scores
    H <- matrix(NA_real_, nrow = n, ncol = K,
                dimnames = list(NULL, nm))
    for (k in seq_len(K))
        H[, k] <- fit_list[[k]]$.h1_A

    # Covariance: Cov(phi_i, phi_j) = (4/n) * cov(H[,i], H[,j]) * (n-1)/n
    # Using the unbiased sample covariance scaled to the population form
    VC <- (4 / n) * cov(H) * (n - 1L) / n
    VC
}


## ══ §2  compare_fit_list() ════════════════════════════════════════════════════

#' Compare all pairs in a named list of corr_fit objects
#'
#' Calls \code{compare()} for every (i, j) pair with i < j, applies
#' multiplicity correction, and returns a tidy result table.
#'
#' @param fit_list  Named list of \code{corr_fit} objects (length ≥ 2)
#' @param design    "paired" or "independent"
#' @param method    CI/inference method forwarded to \code{compare()}
#' @param p_adjust  Multiplicity correction: "BH","bonferroni","holm","none"
#' @param alpha     Significance level for individual comparisons
#' @param ha        Alternative hypothesis direction
#' @return A \code{corr_compare_list} object
#' @export
compare_fit_list <- function(fit_list,
                              design   = "paired",
                              method   = NULL,
                              p_adjust = c("BH","bonferroni","holm","none"),
                              alpha    = 0.05,
                              ha       = "two-sided") {
    p_adjust <- match.arg(p_adjust)
    ha       <- match.arg(ha, c("two-sided","greater","less"))

    if (!is.list(fit_list) || length(fit_list) < 2L)
        stop("fit_list must be a list of at least 2 corr_fit objects.",
             call. = FALSE)

    nm <- names(fit_list)
    if (is.null(nm)) {
        nm <- paste0("clf", seq_along(fit_list))
        names(fit_list) <- nm
    }

    K     <- length(fit_list)
    pairs <- utils::combn(K, 2L, simplify = FALSE)

    rows <- vector("list", length(pairs))

    for (idx in seq_along(pairs)) {
        i <- pairs[[idx]][1L]; j <- pairs[[idx]][2L]
        fi <- fit_list[[i]];   fj <- fit_list[[j]]

        cmp <- tryCatch(
            compare(fi, fj,
                    design = design,
                    method = method,
                    alpha  = alpha,
                    ha     = ha),
            error = function(e) {
                message(sprintf("  compare_fit_list: pair (%s, %s) failed: %s",
                                nm[i], nm[j], e$message))
                NULL
            }
        )

        if (is.null(cmp)) {
            rows[[idx]] <- data.frame(
                clf1       = nm[i],
                clf2       = nm[j],
                estimate1  = fi$.estimate,
                estimate2  = fj$.estimate,
                difference = NA_real_,
                se         = NA_real_,
                ci_lower   = NA_real_,
                ci_upper   = NA_real_,
                p_value    = NA_real_,
                method     = NA_character_,
                stringsAsFactors = FALSE
            )
        } else {
            rows[[idx]] <- data.frame(
                clf1       = nm[i],
                clf2       = nm[j],
                estimate1  = cmp$.estimate1  %||% fi$.estimate,
                estimate2  = cmp$.estimate2  %||% fj$.estimate,
                difference = cmp$.estimate,
                se         = cmp$.se         %||% NA_real_,
                ci_lower   = cmp$.ci_lower   %||% NA_real_,
                ci_upper   = cmp$.ci_upper   %||% NA_real_,
                p_value    = cmp$.p_value    %||% NA_real_,
                method     = cmp$.method     %||% NA_character_,
                stringsAsFactors = FALSE
            )
        }
    }

    tbl <- do.call(rbind, rows)

    # Multiplicity correction
    raw_p <- tbl$p_value
    adj_p <- switch(p_adjust,
        BH          = p.adjust(raw_p, method = "BH"),
        bonferroni  = p.adjust(raw_p, method = "bonferroni"),
        holm        = p.adjust(raw_p, method = "holm"),
        none        = raw_p
    )
    tbl$p_adj    <- adj_p
    tbl$p_adjust <- p_adjust
    tbl$alpha    <- alpha
    tbl$reject   <- !is.na(adj_p) & adj_p < alpha

    # Individual fit summary
    fit_summary <- data.frame(
        name     = nm,
        estimate = vapply(fit_list, function(f) f$.estimate %||% NA_real_,
                          numeric(1L)),
        se       = vapply(fit_list, function(f) f$.se %||% NA_real_,
                          numeric(1L)),
        ci_lower = vapply(fit_list, function(f) f$.ci_lower %||% NA_real_,
                          numeric(1L)),
        ci_upper = vapply(fit_list, function(f) f$.ci_upper %||% NA_real_,
                          numeric(1L)),
        stringsAsFactors = FALSE
    )

    structure(
        list(
            comparisons  = tbl,
            fit_summary  = fit_summary,
            fit_list     = fit_list,
            design       = design,
            p_adjust     = p_adjust,
            alpha        = alpha,
            ha           = ha,
            measure      = fit_list[[1L]]$.measure %||% "unknown",
            estimand     = fit_list[[1L]]$.estimand %||% "unknown",
            n_classifiers = K
        ),
        class = "corr_compare_list"
    )
}


## ══ §3  print / tidy / summary for corr_compare_list ════════════════════════

#' @export
print.corr_compare_list <- function(x, digits = 4, ...) {
    cat(sprintf("Multi-classifier comparison — %s (%s)\n",
                x$measure, x$estimand))
    cat(sprintf("  %d classifiers, %d pairwise tests  [%s]\n",
                x$n_classifiers,
                nrow(x$comparisons),
                x$design))
    cat(sprintf("  Multiplicity correction: %s  (alpha = %.4f)\n\n",
                x$p_adjust, x$alpha))

    cat("Individual estimates:\n")
    fs <- x$fit_summary
    for (k in seq_len(nrow(fs))) {
        cat(sprintf("  %-16s  est = %.*f  [%.*f, %.*f]\n",
                    fs$name[k], digits, fs$estimate[k],
                    digits, fs$ci_lower[k], digits, fs$ci_upper[k]))
    }

    cat("\nPairwise comparisons:\n")
    tbl <- x$comparisons
    for (k in seq_len(nrow(tbl))) {
        sig <- if (!is.na(tbl$reject[k]) && tbl$reject[k]) " *" else "  "
        cat(sprintf("  %-14s vs %-14s  diff = %.*f  p_adj = %.4f%s\n",
                    tbl$clf1[k], tbl$clf2[k],
                    digits, tbl$difference[k],
                    tbl$p_adj[k], sig))
    }

    n_sig <- sum(tbl$reject, na.rm = TRUE)
    cat(sprintf("\n  %d of %d pairs significant after %s correction.\n",
                n_sig, nrow(tbl), x$p_adjust))
    invisible(x)
}

#' @export
tidy.corr_compare_list <- function(x, ...) {
    x$comparisons
}

#' @export
summary.corr_compare_list <- function(object, ...) {
    print(object, ...)
}


## ══ §4  compare_list() alias ═════════════════════════════════════════════════

#' Alias for compare_fit_list()
#' @inheritParams compare_fit_list
#' @export
compare_list <- function(fit_list, ...) {
    compare_fit_list(fit_list, ...)
}


## ══ §5  compare_mcc() — backward-compatibility wrapper ═══════════════════════

#' Compare multiple MCC classifiers (backward-compatible wrapper)
#'
#' Fits each classifier via \code{corr_mcc()} and calls
#' \code{compare_fit_list()}.
#'
#' @param data       Data frame
#' @param truth      Column name of true class
#' @param pred_list  Named list of prediction column name strings (length ≥ 2)
#' @param alpha      Significance level (default 0.05)
#' @param method     Inference method: "Hawkins","Zou","MT","Fisher","simple"
#' @param estimand   MCC estimand: "miM_star","maM","miM"
#' @param ha         Alternative: "two-sided","greater","less"
#' @param p_adjust   Multiplicity correction: "BH","bonferroni","holm","none"
#' @param w          Observation weights (optional)
#' @return A \code{corr_compare_list} object
#' @export
compare_mcc <- function(data, truth, pred_list,
                         alpha    = 0.05,
                         method   = c("Hawkins","Zou","MT","Fisher","simple"),
                         estimand = c("miM_star","maM","miM"),
                         ha       = c("two-sided","greater","less"),
                         p_adjust = c("BH","bonferroni","holm","none"),
                         w        = NULL) {
    .Deprecated(
        new = "compare_fit_list()",
        msg = paste(
            "compare_mcc() is a backward-compatibility wrapper.",
            "Preferred: fit each classifier with corr_mcc() then call",
            "compare_fit_list(list(fit1, fit2, ...), names = ...).",
            sep = "\n  "
        )
    )
    method   <- match.arg(method)
    estimand <- match.arg(estimand)
    ha       <- match.arg(ha)
    p_adjust <- match.arg(p_adjust)

    if (!is.list(pred_list) || length(pred_list) < 2L)
        stop("pred_list must be a named list of >= 2 column names.",
             call. = FALSE)

    clf_names <- names(pred_list) %||% unlist(pred_list)

    fit_method <- switch(method,
        Hawkins = "Hawkins", MT = "Fisher", Zou = "Fisher",
        Fisher = "Fisher", simple = "simple", "Fisher")

    fits <- lapply(pred_list, function(pred_col) {
        corr_mcc(data = data, truth = truth, pred = pred_col,
                 method = fit_method, estimand = estimand,
                 alpha = alpha, ha = ha, w = w)
    })
    names(fits) <- clf_names

    compare_fit_list(fits,
                     design   = "paired",
                     method   = method,
                     p_adjust = p_adjust,
                     alpha    = alpha,
                     ha       = ha)
}

## ══ End of corrInfer_multicompare.R ══════════════════════════════════════════
