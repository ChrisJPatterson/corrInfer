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

#' Covariance matrix of several estimates made on the same subjects
#'
#' [0.32.21] B-127. The diagonal holds each fit's own squared standard error. Each
#' off-diagonal entry is the correlation that \code{compare(design = "paired")} uses
#' for that pair, times the two standard errors. So it works for every measure that
#' \code{compare()} can pair, and fits of different measures are refused, as there.
#'
#' Until 0.32.20 a second function of the same name replaced this one, and the
#' exported \code{vcov_profile()} returned \code{NA}.
#'
#' @param fit_list  List of \code{corr_fit} objects of one measure, same subjects
#' @return K\u00d7K matrix on the scale of the estimates, named after
#'   \code{fit_list}. A pair whose fits hold no subject-level values gets \code{NA},
#'   with a warning.
#' @export
vcov_profile <- function(fit_list) {
    if (inherits(fit_list, "corr_fit") || !is.list(fit_list) || length(fit_list) < 1L ||
        !all(vapply(fit_list, inherits, logical(1L), "corr_fit")))
        stop("vcov_profile(): supply a list of corr_fit objects.", call. = FALSE)
    K  <- length(fit_list)
    nm <- names(fit_list) %||% paste0("fit", seq_len(K))
    se <- vapply(fit_list, .z_se_to_raw, numeric(1L))
    R  <- diag(1, K)
    for (p in if (K > 1L) utils::combn(K, 2L, simplify = FALSE))
        R[p[1], p[2]] <- R[p[2], p[1]] <-
            .paired_corr(fit_list[[p[1]]], fit_list[[p[2]]])
    if (anyNA(R))
        warning("vcov_profile(): some fits hold no subject-level values, so their ",
                "covariances are NA.", call. = FALSE)
    structure(R * tcrossprod(se), dimnames = list(nm, nm))
}

#' Correlation of two paired estimates, as compare() sees it
#'
#' Some measures report it. For the rest it follows from the SE of the difference.
#' @return A number in [-1, 1], or NA when the subjects cannot be matched
#' @noRd
.paired_corr <- function(fit1, fit2) {
    unmatched <- FALSE
    d <- withCallingHandlers(
        compare(fit1, fit2, design = "paired"),
        message = function(m) {
            if (grepl("no subject-level values", conditionMessage(m), fixed = TRUE)) {
                unmatched <<- TRUE
                invokeRestart("muffleMessage")
            }
        })
    if (unmatched) return(NA_real_)
    r <- d$.corr12 %||% NA_real_
    if (is.na(r)) {
        s <- c(.z_se_to_raw(fit1), .z_se_to_raw(fit2))
        r <- (sum(s^2) - d$.se^2) / (2 * prod(s))
    }
    max(-1, min(1, r))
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
