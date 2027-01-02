# Title:  corrInfer \u2014 Profile Decomposition
# Session: 1.7 / 3.1 / 3.2 / 3.3
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-26  (3.1 additions)
# -----------------------------------------------------------------------------
# Session 1.7 (original):
#   Implements breakdown.corr_fit(type = "one_vs_all" | "threshold")
#   Implements compare.corr_profile()
#   Implements the corr_profile S3 class and its methods.
#   Provides corr_homogeneity() stub (implemented in session 3.3).
#
# Session 3.1 additions:
#   Extends breakdown.corr_fit(type = "threshold") to:
#     - Kendall's \u03c4_b  (corr_tau_b: binary x splits, h\u2081-based CI)
#     - Spearman's \u03c1   (corr_spearman: binary x splits, h\u2081-based CI)
#     - Polychoric r   (corr_polychoric: cumulative 2\u00d72 collapse \u2192 tetrachoric)
#   Adds plot.corr_profile(): step-function with CI bands (base R graphics).
#   Documents relationship to partial AUC.
#
# Session 3.2 additions:
#   Extends breakdown.corr_fit() with three continuous decomposition types:
#     type = "quantile": Q equal-probability bins along `along` axis
#     type = "window":   sliding window of h observations; refit per center
#     type = "kernel":   kernel-weighted local estimate at n_eval grid points
#   Novel: kernel type uses local Hawkins h\u2081 (observation weights applied to
#          global h\u2081 projections) for CI at each evaluation point \u2014 avoids
#          re-fitting at every grid point for Pearson; uses Kish n_eff for
#          weighted refits (Spearman, \u03c4_b).
#   Extends plot.corr_profile(): smooth curve + shaded CI ribbon for
#          window/kernel profiles; retains step rendering for threshold/quantile.
#   `along` argument: "x" (default) or "y" selects decomposition axis.
#
#   References:
#     Wand & Jones (1995) "Kernel Smoothing" \u2014 Epanechnikov/Gaussian kernels
#     Silverman (1986) "Density Estimation" \u2014 bandwidth rule
#     Bowman & Azzalini (1997) "Applied Smoothing Techniques"
#
# Session 3.3 additions:
#   Implements corr_homogeneity() \u2014 replaces the session 3.1 stub.
#   Tests whether a correlation profile is homogeneous (constant across strata).
#   Three test types:
#     "Q"   Cochran Q heterogeneity statistic \u2192 chi-squared(K-1) reference.
#           Default for discrete profiles (threshold, one_vs_all, quantile).
#     "F"   Same Q statistic, F(K-1, Inf) reference distribution.
#           Default for continuous profiles (window, kernel).
#     "ADF" Augmented Dickey-Fuller stationarity test (1-lag, no external pkg).
#           Available for all profiles; conservative p-value via t(T-2).
#   Returns: statistic, df, p-value, I\u00b2 (Higgins-Thompson 2002),
#            \u03c4\u00b2 (DerSimonian-Laird 1986), \u03b8 (weighted mean), K (strata used).
#   Novel for all non-Pearson correlation measures.
#   Adds print.corr_homogeneity() and tidy.corr_homogeneity().
#   Updates summary.corr_profile() to call corr_homogeneity() and print result.
#
#   References:
#     Cochran WG (1954). The combination of estimates from different experiments.
#     Higgins JPT, Thompson SG (2002). Stat Med 21:1539-1558.
#     DerSimonian R, Laird N (1986). Control Clin Trials 7:177-188.
#     MacKinnon JG (1996). J Appl Econom 11:601-618.
#
#   Companion patches (session 3.1):
#     corrInfer_tau.R      \u2014 stores .xv/.yv in corr_tau_b() fit
#     corrInfer_spearman.R \u2014 stores .xv/.yv in corr_spearman() fit
#
# -- Relationship to partial AUC -----------------------------------------------
#   For a binary outcome Y \u2208 {0,1} and ordinal predictor X with K categories,
#   the threshold profile traces binary \u03c4_b(X\u2264k, Y) for k = 1,...,K-1.
#   As k varies from 1 to K-1, this sequences from the top-score-only region
#   (small k, high threshold) to the full-range estimate. The profile curve
#   is the discrete analogue of the partial AUC integrand: a high, flat profile
#   indicates a discrimination measure that is stable across cut points, while
#   a sharply declining or inverted-U profile reveals non-monotone discrimination.
#   For a perfectly concordant classifier, the threshold profile equals the
#   maximum \u03c4_b achievable at each cut (1.0 for all strata when no ties).
#   The polychoric threshold profile traces the latent correlation \u03c1_k between
#   binary X\u2264k and binary Y\u2264k, analogous to scanning the ROC diagonal.
#
# Source order:
#   source("corrInfer_core.R")
#   source("corrInfer_mcc.R")
#   source("corrInfer_inference.R")
#   source("corrInfer_power.R")
#   source("corrInfer_compare.R")
#   source("corrInfer_multicompare.R")
#   source("corrInfer_tau.R")        # session 3.1: provides .xv/.yv storage
#   source("corrInfer_spearman.R")   # session 3.1: provides .xv/.yv storage
#   source("corrInfer_polychoric.R") # session 3.1: provides .tab storage
#   source("corrInfer_tetrachoric.R")# session 3.1: corr_tetrachoric() used
#   source("corrInfer_profile.R")    # this file
#
# -- Sections -----------------------------------------------------------------
#   #1   new_corr_profile()              S3 constructor
#   #2   print.corr_profile()           Formatted per-stratum table
#   #3   summary.corr_profile()         Aggregate + heterogeneity stub
#   #4   tidy.corr_profile()            Data-frame output
#   #5   vcov.corr_profile()            K\u00d7K covariance (delegates to vcov_profile)
#   #6   breakdown.corr_fit()             Dispatcher \u2014 MCC + ordinal measures
#   #7   .breakdown_one_vs_all()         One-vs-all decomposition
#   #8   .profile_threshold()           Ordinal threshold \u2014 MCC (session 1.7)
#   #9   .profile_threshold_tau_b()     Ordinal threshold \u2014 \u03c4_b   (session 3.1)
#   #10  .profile_threshold_spearman()  Ordinal threshold \u2014 \u03c1_s  (session 3.1)
#   #11  .profile_threshold_polychoric()Ordinal threshold \u2014 poly r (session 3.1)
#   #12  plot.corr_profile()            Step + smooth curve plot (3.1/3.2)
#   #13  compare.corr_profile()         Pairwise stratum diff
#   #14  corr_homogeneity()             Heterogeneity test \u2014 full (session 3.3)
#   #   #   #17  .get_xy_for_profile()          Raw data extractor (session 3.2)
#   #18  .local_pearson_kernel()        Fast kernel h\u2081 CI for Pearson (3.2 novel)
#   #19  .profile_quantile()            Equal-prob bin profile (session 3.2)
#   #20  .profile_window()              Sliding-window profile (session 3.2)
#   #21  .profile_kernel()              Kernel-weighted profile (session 3.2)
#   #22  .cochran_Q()                   Cochran Q helper (session 3.3)
#   #23  .adf_test_internal()           ADF helper (session 3.3)
#   #24  print.corr_homogeneity()       Print method (session 3.3)
#   #25  tidy.corr_homogeneity()        Tidy method (session 3.3)
# -----------------------------------------------------------------------------


## == #1  new_corr_profile() ====================================================

#' Construct a corr_profile object
#'
#' Returned by \code{breakdown.corr_fit()}.  A \code{corr_profile} is a
#' data frame (one row per stratum) with structured attributes for printing,
#' plotting, and downstream inference.
#'
#' @param rows       List of one-row data frames from per-stratum fits
#' @param parent_fit The \code{corr_fit} from which this profile was derived
#' @param type       Profile type: "one_vs_all" or "threshold"
#' @param labels     Character vector of stratum labels (length = nrow)
#' @param class_order Character vector of original class levels (for ordinal)
#' @param alpha      Significance level
#' @return S3 object of class \code{c("corr_profile","data.frame")}
new_corr_profile <- function(rows, parent_fit, type, labels,
                              class_order = NULL, alpha = 0.05) {
    out <- do.call(rbind, rows)
    out$label <- labels

    # Reorder columns: label first, then inference columns
    keep <- intersect(
        c("label","estimate","se","z_se","p_value",
          "ci_lower","ci_upper","n","n_eff","method","estimand"),
        names(out)
    )
    out <- out[, keep, drop = FALSE]
    row.names(out) <- NULL

    attr(out, "type")        <- type
    attr(out, "measure")     <- parent_fit$.measure
    attr(out, "estimand")    <- parent_fit$.estimand %||% NA_character_
    attr(out, "method")      <- parent_fit$.method
    attr(out, "alpha")       <- alpha
    attr(out, "n_strata")    <- nrow(out)
    attr(out, "class_order") <- class_order
    attr(out, "parent_fit")  <- parent_fit   # stored for vcov/homogeneity
    class(out) <- c("corr_profile", "data.frame")
    out
}


## == #2  print.corr_profile() ==================================================

#' @export
print.corr_profile <- function(x, digits = 3, ...) {
    mlab  <- .measure_label(attr(x, "measure"), attr(x, "estimand"))
    type  <- attr(x, "type")  %||% "unknown"
    meth  <- attr(x, "method") %||% "unknown"
    alp   <- attr(x, "alpha")  %||% 0.05
    pct   <- round((1 - alp) * 100)

    cat(sprintf("Correlation profile: %s\n  type = %s \u00b7 method = %s\n\n",
                mlab, type, meth))

    disp <- data.frame(
        stratum  = x$label,
        estimate = sprintf("%.*f", digits, x$estimate),
        stringsAsFactors = FALSE
    )

    has_ci <- "ci_lower" %in% names(x) && !all(is.na(x$ci_lower))
    if (has_ci)
        disp[[paste0(pct, "% CI")]] <- sprintf("[%.*f, %.*f]",
                                                digits, x$ci_lower,
                                                digits, x$ci_upper)

    has_se <- "se" %in% names(x) && !all(is.na(x$se))
    if (has_se)
        disp$SE <- sprintf("%.*f", digits, x$se)

    has_p <- "p_value" %in% names(x) && !all(is.na(x$p_value))
    if (has_p) {
        disp$p_value <- .fmt_pval(x$p_value, digits)
        disp$sig     <- ifelse(is.na(x$p_value), "",
                        ifelse(x$p_value < 0.001, "***",
                        ifelse(x$p_value < 0.01,  "**",
                        ifelse(x$p_value < 0.05,  "*",
                        ifelse(x$p_value < 0.10,  ".", "")))))
    }

    print(disp, row.names = FALSE, right = TRUE, ...)
    invisible(x)
}


## == #3  summary.corr_profile() ================================================

#' @export
summary.corr_profile <- function(object, digits = 3, test = NULL, ...) {
    print(object, digits = digits, ...)
    cat("\n")

    ests <- object$estimate
    cat(sprintf("  Estimate range : [%.*f, %.*f]\n",
                digits, min(ests, na.rm = TRUE),
                digits, max(ests, na.rm = TRUE)))
    cat(sprintf("  Estimate spread: %.*f (max - min)\n",
                digits, diff(range(ests, na.rm = TRUE))))

    # Heterogeneity test (session 3.3)
    hom <- tryCatch(
        corr_homogeneity(object, test = test, alpha = attr(object,"alpha") %||% 0.05),
        error = function(e) NULL
    )
    if (!is.null(hom)) {
        cat("\n")
        print(hom, digits = digits)
    } else {
        cat("\n  Homogeneity test: insufficient strata or SEs for test.\n")
    }
    invisible(object)
}


## == #4  tidy.corr_profile() ===================================================

#' @export
tidy.corr_profile <- function(x, ...) {
    df <- data.frame(
        measure   = attr(x, "measure")   %||% NA_character_,
        estimand  = attr(x, "estimand")  %||% NA_character_,
        type      = attr(x, "type")      %||% NA_character_,
        method    = attr(x, "method")    %||% NA_character_,
        label     = x$label,
        estimate  = x$estimate,
        se        = x$se        %||% NA_real_,
        z_se      = x$z_se      %||% NA_real_,
        p_value   = x$p_value   %||% NA_real_,
        ci_lower  = x$ci_lower  %||% NA_real_,
        ci_upper  = x$ci_upper  %||% NA_real_,
        n         = x$n         %||% NA_integer_,
        n_eff     = x$n_eff     %||% NA_real_,
        alpha     = attr(x, "alpha") %||% NA_real_,
        stringsAsFactors = FALSE
    )
    df
}


## == #5  vcov.corr_profile() ===================================================

#' Covariance matrix of the estimates in a profile
#'
#' [0.32.21] B-127. The strata of an MCC one-vs-all or threshold profile share every
#' subject, so their estimates are correlated. The correlations come from each
#' subject's influence on each estimate, and the diagonal is the squared \code{se} shown in the
#' profile. Quantile bins share no subjects, so their covariances are 0.
#'
#' @param object A \code{corr_profile} object
#' @param ...    Unused
#' @return Symmetric matrix with one row per stratum. Off-diagonal entries are
#'   \code{NA}, with a warning, for the other profile types, for an MCC fitted with
#'   weights, and for an MCC fitted from a confusion matrix.
#' @export
vcov.corr_profile <- function(object, ...) {
    K      <- nrow(object)
    type   <- attr(object, "type")
    parent <- attr(object, "parent_fit")
    tv     <- parent$.truth_vec;  pv <- parent$.pred_vec
    R      <- diag(1, K)
    if (identical(type, "quantile")) {
        # separate subjects: nothing to add
    } else if (identical(attr(object, "measure"), "mcc") && !is.null(tv) &&
               !is.null(pv) && type %in% c("one_vs_all", "threshold") &&
               isTRUE(all.equal(parent$.n_eff %||% parent$.n, parent$.n))) {
        code <- if (type == "one_vs_all") function(v, k) v == k else function(v, k) v <= k
        # A 2x2 MCC is the Pearson correlation of the two indicators, so each
        # subject's influence on it is zx*zy - r*(zx^2 + zy^2)/2.
        H <- vapply(seq_len(K), function(k) {
            x <- as.numeric(code(tv, k));  x <- x - mean(x);  x <- x / sqrt(mean(x^2))
            y <- as.numeric(code(pv, k));  y <- y - mean(y);  y <- y / sqrt(mean(y^2))
            x * y - mean(x * y) * (x^2 + y^2) / 2
        }, numeric(length(tv)))
        R <- stats::cor(H)
    } else {
        R[row(R) != col(R)] <- NA_real_
        warning("vcov(): covariances between strata are not available for this ",
                "profile; only the variances are given.", call. = FALSE)
    }
    structure(R * tcrossprod(object$se), dimnames = list(object$label, object$label))
}


## == #6  breakdown.corr_fit() (updated session 3.2) =============================

#' Decompose a fitted correlation into a correlation profile
#'
#' Supported decomposition types:
#' \itemize{
#'   \item \code{"one_vs_all"}  \u2014 K one-vs-all MCC binary estimates; measure = "mcc" only.
#'   \item \code{"threshold"}   \u2014 K-1 cumulative binary splits; measure = "mcc",
#'         "tau_b", "spearman", "polychoric" (session 3.1).
#'   \item \code{"quantile"}    \u2014 \code{n_bins} equal-probability bins along
#'         \code{along} axis; measure = "pearson", "spearman", "tau_b" (session 3.2).
#'   \item \code{"window"}      \u2014 Sliding window of \code{window} observations;
#'         same measures as quantile (session 3.2).
#'   \item \code{"kernel"}      \u2014 Kernel-weighted local estimate at \code{n_eval}
#'         grid points; same measures.  Uses local Hawkins h\u2081 CI for Pearson
#'         (novel); Kish n_eff CI for Spearman and \u03c4_b (session 3.2).
#' }
#'
#' @param x          A \code{corr_fit} object returned by \code{corr()}.
#' @param type       Decomposition type (see above).
#' @param along      Which variable drives the decomposition: \code{"x"} (default)
#'                   or \code{"y"}.  Ignored for \code{"one_vs_all"} and
#'                   \code{"threshold"}.
#' @param n_bins     Number of equal-probability bins (quantile profile; default 5).
#' @param window     Window width: integer number of observations, or fraction of n
#'                   if < 1 (window profile; default 0.25 of n).
#' @param n_grid     Number of window centres evaluated (window profile; default 20).
#' @param bandwidth  Kernel bandwidth in units of \code{along} variable.  If NULL
#'                   (default), uses Silverman's rule:
#'                   \eqn{h = 1.06 \cdot \hat\sigma \cdot n^{-1/5}}.
#' @param n_eval     Number of grid evaluation points (kernel profile; default 25).
#' @param kernel     Kernel function: \code{"epanechnikov"} (default) or
#'                   \code{"gaussian"}.
#' @param class_order Character vector of ordered class labels (MCC threshold only).
#' @param alpha      Significance level (default: from fit object).
#' @param method     Inference method (default: from fit object).
#' @param ...        Unused; for dispatch compatibility.
#' @return A \code{corr_profile} object.  Continuous profiles also carry
#'         attributes \code{"centers"} (numeric evaluation-point values) and
#'         \code{"along_name"} (\code{"x"} or \code{"y"}).
#' @export
breakdown.corr_fit <- function(x,
                              type        = c("one_vs_all","threshold",
                                              "quantile","window","kernel"),
                              along       = NULL,
                              n_bins      = 5L,
                              window      = NULL,
                              n_grid      = 20L,
                              bandwidth   = NULL,
                              n_eval      = 25L,
                              kernel      = c("epanechnikov","gaussian"),
                              class_order = NULL,
                              alpha       = NULL,
                              method      = NULL,
                              ...) {
    fitted <- x  # alias for internal use
    type   <- match.arg(type)
    kernel <- match.arg(kernel)

    # one_vs_all is MCC-only
    if (type == "one_vs_all" && !identical(fitted$.measure, "mcc"))
        stop("breakdown.corr_fit(): type = 'one_vs_all' requires measure = 'mcc'.",
             call. = FALSE)

    alpha_use  <- alpha  %||% fitted$.alpha  %||% 0.05
    method_use <- method %||% (if (isTRUE(fitted$.auto)) "auto") %||% fitted$.method %||%
        "delta_quad"
    msr        <- fitted$.measure

    # Normalize along argument
    along_use <- if (is.null(along)) "x" else {
        if (along %in% c("x","1",1L)) "x"
        else if (along %in% c("y","2",2L)) "y"
        else stop("breakdown.corr_fit(): along must be 'x' or 'y'.", call. = FALSE)
    }

    switch(type,
        one_vs_all = {
            if (is.null(fitted$.pi_vec) && is.null(fitted$.truth_vec))
                stop("breakdown.corr_fit(): requires .pi_vec or raw data in fit.\n",
                     "  Refit with method = 'Fisher', 'Hawkins', or 'simple'.",
                     call. = FALSE)
            .profile_one_vs_all(fitted, alpha_use, method_use)
        },
        threshold  = {
            switch(msr,
                mcc        = {
                    if (is.null(fitted$.pi_vec) && is.null(fitted$.truth_vec))
                        stop("breakdown.corr_fit(): requires .pi_vec for MCC threshold.",
                             call. = FALSE)
                    .profile_threshold(fitted, alpha_use, method_use, class_order)
                },
                tau_b      = .profile_threshold_tau_b(fitted, alpha_use, method_use),
                spearman   = .profile_threshold_spearman(fitted, alpha_use, method_use),
                polychoric = .profile_threshold_polychoric(fitted, alpha_use, method_use),
                stop("breakdown.corr_fit(): type = 'threshold' not implemented for '",
                     msr, "'.\n  Supported: mcc, tau_b, spearman, polychoric.",
                     call. = FALSE)
            )
        },
        quantile   = .profile_quantile(fitted, alpha_use, method_use,
                                        as.integer(n_bins), along_use),
        window     = .profile_window(fitted, alpha_use, method_use,
                                      window, as.integer(n_grid), along_use),
        kernel     = .profile_kernel(fitted, alpha_use, method_use,
                                      bandwidth, as.integer(n_eval),
                                      kernel, along_use)
    )
}


## == #7  .profile_one_vs_all() =================================================

#' One-vs-all binary MCC profile decomposition
#'
#' For each class k (k = 1, ..., K), collapses the K\u00d7K confusion matrix to a
#' 2\u00d72 binary table (class k vs rest) and fits a binary MCC.
#' Returns a corr_profile with K rows.
#'
#' @param fit        corr_fit with .pi_vec stored
#' @param alpha      Significance level
#' @param method     "Fisher", "simple", "Hawkins", or "bootstrap"
#' @return corr_profile
#' @noRd
.profile_one_vs_all <- function(fit, alpha, method) {
    pi_vec <- fit$.pi_vec
    if (is.null(pi_vec))
        stop(".profile_one_vs_all: .pi_vec not stored.", call. = FALSE)

    K2    <- length(pi_vec)
    K     <- as.integer(round(sqrt(K2)))
    prMat <- matrix(pi_vec, K, K, byrow = TRUE)
    N     <- fit$.n
    N_eff <- fit$.n_eff %||% N

    # Determine class labels
    clf_names <- if (!is.null(colnames(fit$.conf_mat)))
        rownames(fit$.conf_mat)
    else
        as.character(seq_len(K))

    rows <- vector("list", K)
    for (k in seq_len(K)) {

        # Collapse to 2\u00d72: row 1 = truth class k, row 2 = truth rest
        TP <- prMat[k, k]
        FP <- sum(prMat[-k, k, drop = FALSE])
        FN <- sum(prMat[k, -k, drop = FALSE])
        TN <- 1 - TP - FP - FN

        # Build 2\u00d72 proportion matrix (truth rows, pred cols)
        pm2 <- matrix(c(TP, FN, FP, TN), 2L, 2L, byrow = TRUE)
        pm2 <- pmax(pm2, 0)   # guard against tiny negatives from rounding

        # Fit binary MCC via corr_mcc()
        r <- tryCatch(
            corr_mcc(conf_mat = pm2, n = round(N_eff),
                     method = if (method %in% c("auto","delta","delta_quad","Hawkins","bootstrap")) method else "delta_quad",
                     estimand = "miM_star", alpha = alpha, warn = FALSE),
            error = function(e) NULL
        )

        rows[[k]] <- data.frame(
            estimate = if (!is.null(r)) r$.estimate else NA_real_,
            se       = if (!is.null(r) && !is.na(r$.se))   r$.se
                       else if (!is.null(r) && !is.na(r$.z_se)) r$.z_se
                       else NA_real_,
            z_se     = if (!is.null(r)) r$.z_se     else NA_real_,
            p_value  = if (!is.null(r)) r$.p_value  else NA_real_,
            ci_lower = if (!is.null(r)) r$.ci_lower else NA_real_,
            ci_upper = if (!is.null(r)) r$.ci_upper else NA_real_,
            n        = N,
            n_eff    = N_eff,
            method   = method,
            estimand = "biM_star",
            stringsAsFactors = FALSE
        )
    }

    new_corr_profile(
        rows        = rows,
        parent_fit  = fit,
        type        = "one_vs_all",
        labels      = clf_names,
        class_order = clf_names,
        alpha       = alpha
    )
}


## == #8  .profile_threshold() ==================================================

#' Ordinal threshold decomposition
#'
#' For ordered K-category variable, produces K-1 binary MCC estimates from
#' cumulative splits: {1,...,k} vs {k+1,...,K} for k = 1, ..., K-1.
#' Each split collapses the K\u00d7K confusion matrix to a 2\u00d72 table.
#'
#' @param fit         corr_fit with .pi_vec stored
#' @param alpha       Significance level
#' @param method      "Fisher" or "simple"
#' @param class_order Character vector of ordered class labels (length K)
#' @return corr_profile
#' @noRd
.profile_threshold <- function(fit, alpha, method, class_order) {
    pi_vec <- fit$.pi_vec
    if (is.null(pi_vec))
        stop(".profile_threshold: .pi_vec not stored.", call. = FALSE)

    K2    <- length(pi_vec)
    K     <- as.integer(round(sqrt(K2)))
    prMat <- matrix(pi_vec, K, K, byrow = TRUE)
    N     <- fit$.n
    N_eff <- fit$.n_eff %||% N

    if (K < 2L)
        stop(".profile_threshold: K must be >= 2.", call. = FALSE)

    # Determine labels
    clf_names <- class_order %||%
        (if (!is.null(rownames(fit$.conf_mat))) rownames(fit$.conf_mat)
         else as.character(seq_len(K)))
    if (length(clf_names) != K)
        stop(".profile_threshold: class_order length (", length(clf_names),
             ") != K (", K, ").", call. = FALSE)

    rows   <- vector("list", K - 1L)
    labels <- character(K - 1L)

    for (b in seq_len(K - 1L)) {
        # Split: {1,...,b} vs {b+1,...,K}
        # TP = sum of entries where both truth and pred are in {1,...,b}
        # or both in {b+1,...,K}
        lo <- seq_len(b);  hi <- seq(b + 1L, K)

        TP <- sum(prMat[lo, lo])   # truth low, pred low
        TN <- sum(prMat[hi, hi])   # truth high, pred high
        FP <- sum(prMat[hi, lo])   # truth high, pred low  (misclassified down)
        FN <- sum(prMat[lo, hi])   # truth low, pred high  (misclassified up)

        pm2 <- matrix(c(TP, FN, FP, TN), 2L, 2L, byrow = TRUE)
        pm2 <- pmax(pm2, 0)

        r <- tryCatch(
            corr_mcc(conf_mat = pm2, n = round(N_eff),
                     method = if (method %in% c("auto","delta","delta_quad","Hawkins","bootstrap")) method else "delta_quad",
                     estimand = "miM_star", alpha = alpha, warn = FALSE),
            error = function(e) NULL
        )

        rows[[b]] <- data.frame(
            estimate = if (!is.null(r)) r$.estimate else NA_real_,
            se       = if (!is.null(r) && !is.na(r$.se))   r$.se
                       else if (!is.null(r) && !is.na(r$.z_se)) r$.z_se
                       else NA_real_,
            z_se     = if (!is.null(r)) r$.z_se     else NA_real_,
            p_value  = if (!is.null(r)) r$.p_value  else NA_real_,
            ci_lower = if (!is.null(r)) r$.ci_lower else NA_real_,
            ci_upper = if (!is.null(r)) r$.ci_upper else NA_real_,
            n        = N,
            n_eff    = N_eff,
            method   = method,
            estimand = "biM_threshold",
            stringsAsFactors = FALSE
        )
        labels[b] <- paste0(clf_names[b], " | ", clf_names[b + 1L])
    }

    new_corr_profile(
        rows        = rows,
        parent_fit  = fit,
        type        = "threshold",
        labels      = labels,
        class_order = clf_names,
        alpha       = alpha
    )
}


## == #9  .profile_threshold_tau_b() ===========================================

#' Ordinal threshold profile for Kendall's \u03c4_b  (Session 3.1)
#'
#' For ordered X with K distinct categories, produces K-1 \u03c4_b estimates
#' from cumulative binary splits: \{x \u2264 cut_k\} vs \{x > cut_k\}.
#' At each split the FULL y vector is retained (not binarized), so the
#' statistic measures concordance between a binary X and the ordinal Y.
#'
#' CI method: re-fits \code{corr_tau_b()} on the binary-x data using the
#' same method as the parent fit, so Hawkins fits yield h\u2081-based CIs per
#' stratum.  Fisher and simple methods use the standard \u03c4_b Fisher-z CI.
#'
#' Relationship to partial AUC: as k varies from 1 to K-1, the profile
#' traces the conditional concordance at each decision threshold, analogous
#' to partial AUC segments of the ROC curve.
#'
#' @param fit      corr_fit with .xv and .yv stored (corr_tau_b, session 3.1+)
#' @param alpha    Significance level
#' @param method   "Hawkins" | "Fisher" | "simple" (passed to stratum fits)
#' @return corr_profile (K-1 rows, type = "threshold")
#' @noRd
.profile_threshold_tau_b <- function(fit, alpha, method) {
    xv <- fit$.xv
    yv <- fit$.yv
    if (is.null(xv) || is.null(yv))
        stop(".profile_threshold_tau_b: .xv/.yv not stored in fit.\n",
             "  Refit using corr_tau_b() from session 3.1 or later.", call. = FALSE)

    # Ordered unique values of x define the category boundaries
    levels_x <- sort(unique(xv))
    K <- length(levels_x)
    if (K < 2L)
        stop(".profile_threshold_tau_b: x must have at least 2 distinct values.",
             call. = FALSE)

    # Inference method for stratum fits
    eff_method <- switch(method,
        Hawkins   = "Hawkins",
        simple    = "delta_quad",  # retired alias
        bootstrap = "Hawkins",   # h\u2081 preferred at stratum level
        "Fisher"                 # default / Fisher / MT / Zou \u2192 Fisher
    )

    n <- length(xv)
    rows   <- vector("list", K - 1L)
    labels <- character(K - 1L)

    for (k in seq_len(K - 1L)) {
        cut_k   <- levels_x[k]
        x_bin   <- as.numeric(xv > cut_k)   # 0 = "\u2264 cut", 1 = "> cut"
        n_lo    <- sum(x_bin == 0)
        n_hi    <- sum(x_bin == 1)

        # Skip degenerate splits (one group empty)
        if (n_lo < 2L || n_hi < 2L) {
            rows[[k]] <- data.frame(estimate=NA_real_, se=NA_real_,
                                    z_se=NA_real_, p_value=NA_real_,
                                    ci_lower=NA_real_, ci_upper=NA_real_,
                                    n=n, n_eff=as.numeric(n),
                                    method=eff_method, estimand="tau_b_threshold",
                                    stringsAsFactors=FALSE)
            labels[k] <- sprintf("\u2264%s | >%s",
                                 format(cut_k), format(cut_k))
            next
        }

        r <- tryCatch(
            corr_tau_b(x=x_bin, y=yv, method=eff_method, alpha=alpha, ha="two-sided"),
            error = function(e) NULL
        )

        rows[[k]] <- data.frame(
            estimate = if (!is.null(r)) r$.estimate  else NA_real_,
            se       = if (!is.null(r) && !is.na(r$.se %||% NA_real_)) r$.se
                       else if (!is.null(r)) r$.z_se else NA_real_,
            z_se     = if (!is.null(r)) r$.z_se      else NA_real_,
            p_value  = if (!is.null(r)) r$.p_value   else NA_real_,
            ci_lower = if (!is.null(r)) r$.ci_lower  else NA_real_,
            ci_upper = if (!is.null(r)) r$.ci_upper  else NA_real_,
            n        = n,
            n_eff    = as.numeric(n),
            method   = eff_method,
            estimand = "tau_b_threshold",
            stringsAsFactors = FALSE
        )
        labels[k] <- sprintf("\u2264%s | >%s",
                             format(cut_k), format(cut_k))
    }

    new_corr_profile(
        rows        = rows,
        parent_fit  = fit,
        type        = "threshold",
        labels      = labels,
        class_order = as.character(levels_x),
        alpha       = alpha
    )
}


## == #10  .profile_threshold_spearman() =======================================

#' Ordinal threshold profile for Spearman's \u03c1  (Session 3.1)
#'
#' For ordered X with K distinct categories, produces K-1 Spearman \u03c1 estimates
#' from cumulative binary splits: \{x \u2264 cut_k\} vs \{x > cut_k\}.
#' At each split the binary X is correlated with the full ordinal Y.
#'
#' CI method: a parent fitted with the default lets each split choose its own.
#' If the parent fit asked for "Hawkins", stratum fits also use "Hawkins" so h\u2081
#' projections are stored per stratum.
#'
#' @param fit      corr_fit with .xv/.yv stored (corr_spearman, session 3.1+)
#' @param alpha    Significance level
#' @param method   "BW" | "Hawkins" | "Fisher" | "simple"
#' @return corr_profile (K-1 rows, type = "threshold")
#' @noRd
.profile_threshold_spearman <- function(fit, alpha, method) {
    xv <- fit$.xv
    yv <- fit$.yv
    if (is.null(xv) || is.null(yv))
        stop(".profile_threshold_spearman: .xv/.yv not stored in fit.\n",
             "  Refit using corr_spearman() from session 3.1 or later.", call. = FALSE)

    levels_x <- sort(unique(xv))
    K <- length(levels_x)
    if (K < 2L)
        stop(".profile_threshold_spearman: x must have at least 2 distinct values.",
             call. = FALSE)

    # Map parent method \u2192 stratum method
    eff_method <- switch(method,
        auto      = "auto",      # [0.32.19] each split chooses from its own data
        Hawkins   = "Hawkins",
        BW        = "BW",
        Fieller   = "BW",
        Fisher    = "delta_quad",  # retired alias
        bootstrap = "BW",        # BW default for stratum fits
        "BW"
    )

    n <- length(xv)
    rows   <- vector("list", K - 1L)
    labels <- character(K - 1L)

    for (k in seq_len(K - 1L)) {
        cut_k <- levels_x[k]
        x_bin <- as.numeric(xv > cut_k)
        n_lo  <- sum(x_bin == 0)
        n_hi  <- sum(x_bin == 1)

        if (n_lo < 2L || n_hi < 2L) {
            rows[[k]] <- data.frame(estimate=NA_real_, se=NA_real_,
                                    z_se=NA_real_, p_value=NA_real_,
                                    ci_lower=NA_real_, ci_upper=NA_real_,
                                    n=n, n_eff=as.numeric(n),
                                    method=eff_method, estimand="rho_threshold",
                                    stringsAsFactors=FALSE)
            labels[k] <- sprintf("\u2264%s | >%s", format(cut_k), format(cut_k))
            next
        }

        r <- tryCatch(
            corr_spearman(x=x_bin, y=yv, method=eff_method,
                          alpha=alpha, ha="two-sided"),
            error = function(e) NULL
        )

        rows[[k]] <- data.frame(
            estimate = if (!is.null(r)) r$.estimate  else NA_real_,
            se       = if (!is.null(r) && !is.na(r$.se %||% NA_real_)) r$.se
                       else if (!is.null(r)) r$.z_se else NA_real_,
            z_se     = if (!is.null(r)) r$.z_se      else NA_real_,
            p_value  = if (!is.null(r)) r$.p_value   else NA_real_,
            ci_lower = if (!is.null(r)) r$.ci_lower  else NA_real_,
            ci_upper = if (!is.null(r)) r$.ci_upper  else NA_real_,
            n        = n,
            n_eff    = as.numeric(n),
            method   = if (!is.null(r)) r$.method else eff_method,
            estimand = "rho_threshold",
            stringsAsFactors = FALSE
        )
        labels[k] <- sprintf("\u2264%s | >%s", format(cut_k), format(cut_k))
    }

    new_corr_profile(
        rows        = rows,
        parent_fit  = fit,
        type        = "threshold",
        labels      = labels,
        class_order = as.character(levels_x),
        alpha       = alpha
    )
}


## == #11  .profile_threshold_polychoric() ====================================

#' Ordinal threshold profile for Polychoric r  (Session 3.1)
#'
#' For an r\u00d7s frequency table of two ordinal variables X (rows) and Y (cols),
#' produces \code{min(r,s)-1} tetrachoric r estimates.  At each threshold
#' k = 1,...,min(r,s)-1 the table is collapsed to 2\u00d72 by:
#' \itemize{
#'   \item Row split at k: rows 1:k (X\u2264k) vs rows (k+1):r (X>k)
#'   \item Column split at k: cols 1:k (Y\u2264k) vs cols (k+1):s (Y>k)
#' }
#' The resulting 2\u00d72 table is fit by \code{corr_tetrachoric()}.  This traces
#' the latent bivariate normal correlation \u03c1_k at each cumulative cut, which
#' is the polychoric analogue of partial AUC: a flat profile close to \u03c1_full
#' indicates a stable latent correlation across all category boundaries, while
#' variation signals heterogeneity in the underlying latent structure.
#'
#' @param fit      corr_fit from corr_polychoric() \u2014 must have .tab stored
#' @param alpha    Significance level
#' @param method   "ML" (Hessian SE) or "bootstrap" (rarely needed)
#' @return corr_profile with min(r,s)-1 rows, type = "threshold"
#' @noRd
.profile_threshold_polychoric <- function(fit, alpha, method) {
    tab <- fit$.tab
    if (is.null(tab))
        stop(".profile_threshold_polychoric: .tab not stored in fit.\n",
             "  Refit using corr_polychoric().", call. = FALSE)

    # tab is a frequency matrix (integer counts)
    r_tab <- nrow(tab);  s_tab <- ncol(tab)
    K     <- min(r_tab, s_tab)
    if (K < 2L)
        stop(".profile_threshold_polychoric: need at least 2 categories on each axis.",
             call. = FALSE)

    n_total <- sum(tab)

    # Row/col labels for naming
    rn <- rownames(tab) %||% as.character(seq_len(r_tab))
    cn <- colnames(tab) %||% as.character(seq_len(s_tab))

    # Inference method for stratum tetrachoric fits
    eff_method <- if (method %in% c("ML","bootstrap")) method else "ML"

    rows   <- vector("list", K - 1L)
    labels <- character(K - 1L)

    for (k in seq_len(K - 1L)) {
        lo_r <- seq_len(k)
        hi_r <- seq(k + 1L, r_tab)
        lo_c <- seq_len(k)
        hi_c <- seq(k + 1L, s_tab)

        a <- sum(tab[lo_r, lo_c])   # X\u2264k, Y\u2264k
        b <- sum(tab[lo_r, hi_c])   # X\u2264k, Y>k
        cc <- sum(tab[hi_r, lo_c])  # X>k, Y\u2264k
        d  <- sum(tab[hi_r, hi_c])  # X>k, Y>k

        tab2x2 <- matrix(c(a, b, cc, d), 2L, 2L, byrow = TRUE)

        r <- tryCatch(
            corr_tetrachoric(tab = tab2x2, n = n_total, alpha = alpha,
                             method = eff_method, ha = "two-sided"),
            error = function(e) NULL
        )

        rows[[k]] <- data.frame(
            estimate = if (!is.null(r)) r$.estimate  else NA_real_,
            se       = if (!is.null(r) && !is.na(r$.se %||% NA_real_)) r$.se
                       else if (!is.null(r)) r$.z_se else NA_real_,
            z_se     = if (!is.null(r)) r$.z_se      else NA_real_,
            p_value  = if (!is.null(r)) r$.p_value   else NA_real_,
            ci_lower = if (!is.null(r)) r$.ci_lower  else NA_real_,
            ci_upper = if (!is.null(r)) r$.ci_upper  else NA_real_,
            n        = n_total,
            n_eff    = as.numeric(n_total),
            method   = eff_method,
            estimand = "tetrachoric_rho",
            stringsAsFactors = FALSE
        )
        labels[k] <- sprintf("X\u2264%s \u00b7 Y\u2264%s | rest",
                             rn[k], cn[k])
    }

    new_corr_profile(
        rows        = rows,
        parent_fit  = fit,
        type        = "threshold",
        labels      = labels,
        class_order = rn,
        alpha       = alpha
    )
}


## == #12  plot.corr_profile() =================================================

#' Plot a corr_profile \u2014 step function or smooth curve with CI  (Sessions 3.1/3.2)
#'
#' Automatically selects rendering style:
#' \itemize{
#'   \item \code{type \%in\% c("threshold","one_vs_all","quantile")}: step
#'         function with per-stratum CI error bars (session 3.1 style).
#'   \item \code{type \%in\% c("window","kernel")}: smooth curve with shaded
#'         CI ribbon along the \code{along} axis (session 3.2 style).
#' }
#'
#' @param x       A \code{corr_profile} object.
#' @param col     Line/point colour (default: "steelblue").
#' @param ci_col  CI band fill (default: semi-transparent col).
#' @param lwd     Line width (default: 2).
#' @param pch     Point character for step plots (default: 19).
#' @param add     If TRUE, overlay on existing plot.
#' @param ref     If TRUE, draw reference line at y = 0.
#' @param xlab    x-axis label (default: auto).
#' @param ylab    y-axis label (default: auto).
#' @param main    Title (default: auto).
#' @param ylim    y-axis limits (default: auto).
#' @param ...     Passed to \code{plot()}.
#' @return Invisible \code{x}.
#' @export
plot.corr_profile <- function(x,
                               col    = "steelblue",
                               ci_col = NULL,
                               lwd    = 2,
                               pch    = 19,
                               add    = FALSE,
                               ref    = TRUE,
                               xlab   = NULL,
                               ylab   = NULL,
                               main   = NULL,
                               ylim   = NULL,
                               ...) {
    K     <- nrow(x)
    ests  <- x$estimate
    ci_lo <- x$ci_lower %||% rep(NA_real_, K)
    ci_hi <- x$ci_upper %||% rep(NA_real_, K)

    msr      <- attr(x, "measure")    %||% "?"
    est_l    <- attr(x, "estimand")   %||% ""
    typ      <- attr(x, "type")       %||% "threshold"
    alp      <- attr(x, "alpha")      %||% 0.05
    pct      <- round((1 - alp) * 100)
    centers  <- attr(x, "centers")                        # NULL for discrete types
    aln_name <- attr(x, "along_name") %||% "x"

    if (is.null(ci_col))
        ci_col <- adjustcolor(col, alpha.f = 0.20)
    if (is.null(ylab))
        ylab <- .measure_label(msr, est_l)

    # y-axis range
    all_y <- c(ests, ci_lo, ci_hi, if (ref) 0 else NULL)
    all_y <- all_y[is.finite(all_y)]
    if (is.null(ylim)) {
        if (length(all_y) == 0L) all_y <- c(-1, 1)
        pad  <- diff(range(all_y)) * 0.10
        if (pad == 0) pad <- 0.05
        ylim <- range(all_y) + c(-pad, pad)
    }

    # -- Smooth curve mode (window / kernel) ----------------------------------
    if (typ %in% c("window", "kernel") && !is.null(centers)) {

        if (is.null(main))
            main <- sprintf("%s Profile (%s along %s)",
                            .measure_label(msr, est_l), typ, aln_name)
        if (is.null(xlab))
            xlab <- aln_name

        xrng <- range(centers, na.rm = TRUE)
        pad_x <- diff(xrng) * 0.04
        if (pad_x == 0) pad_x <- 0.05

        if (!add) {
            plot(centers, ests,
                 type = "n",
                 xlim = xrng + c(-pad_x, pad_x),
                 ylim = ylim,
                 xlab = xlab,
                 ylab = ylab,
                 main = main,
                 ...)
        }

        # CI ribbon
        ok <- which(!is.na(ci_lo) & !is.na(ci_hi) & !is.na(ests))
        if (length(ok) >= 2L) {
            xp <- c(centers[ok], rev(centers[ok]))
            yp <- c(ci_lo[ok],   rev(ci_hi[ok]))
            polygon(xp, yp, col = ci_col, border = NA)
        }

        # Smooth estimate curve
        ok_e <- is.finite(ests)
        if (any(ok_e))
            lines(centers[ok_e], ests[ok_e], col = col, lwd = lwd, lend = "round")

        # Rug on x-axis to show data density
        if (!is.null(attr(x, "along_vals"))) {
            suppressWarnings(
                rug(attr(x, "along_vals"), col = adjustcolor(col, 0.25),
                    ticksize = 0.02, quiet = TRUE)
            )
        }

        if (ref && ylim[1] <= 0 && ylim[2] >= 0)
            abline(h = 0, lty = 3, col = "grey50", lwd = 1)

        if (any(!is.na(ci_lo)))
            mtext(sprintf("%d%% CI ribbon shown", pct),
                  side = 1, line = 2.8, adj = 1, cex = 0.72, col = "grey40")

        return(invisible(x))
    }

    # -- Step function mode (threshold / one_vs_all / quantile) ---------------
    # Use either centers (quantile has them) or integer indices
    xs <- if (!is.null(centers)) centers else seq_len(K)

    if (is.null(main))
        main <- sprintf("%s Profile (%s)", .measure_label(msr, est_l), typ)
    if (is.null(xlab))
        xlab <- if (!is.null(centers)) (attr(x, "along_name") %||% "x") else "Stratum"

    x_range <- range(xs)
    x_pad   <- diff(x_range) * 0.1
    if (x_pad == 0 || !is.finite(x_pad)) x_pad <- 0.5

    if (!add) {
        plot(xs, ests,
             type = "n",
             xlim = x_range + c(-x_pad, x_pad),
             ylim = ylim,
             xaxt = if (!is.null(centers) && K > 5) "s" else "n",
             xlab = xlab,
             ylab = ylab,
             main = main,
             ...)
        if (is.null(centers) || K <= 5)
            axis(1, at = xs, labels = x$label,
                 las = if (K > 4) 2 else 1,
                 cex.axis = if (K > 6) 0.7 else 0.85)
    }

    has_ci <- any(!is.na(ci_lo)) && any(!is.na(ci_hi))

    # CI band polygon
    if (has_ci) {
        ok <- which(!is.na(ci_lo) & !is.na(ci_hi) & !is.na(ests))
        if (length(ok) >= 2L) {
            polygon(c(xs[ok], rev(xs[ok])),
                    c(ci_lo[ok], rev(ci_hi[ok])),
                    col = ci_col, border = NA)
        }
    }

    # Step lines between adjacent strata
    step_w <- if (K > 1L) min(diff(sort(xs))) / 2 else x_pad * 0.8
    if (K > 1L) {
        for (i in seq_len(K - 1L)) {
            if (is.finite(ests[i]) && is.finite(ests[i + 1L])) {
                mid <- (xs[i] + xs[i + 1L]) / 2
                segments(xs[i] - step_w * 0.8, ests[i], mid,       ests[i],
                         col = col, lwd = lwd, lend = "butt")
                segments(mid, ests[i], mid, ests[i + 1L],
                         col = col, lwd = lwd, lend = "butt")
                segments(mid, ests[i + 1L], xs[i + 1L] + step_w * 0.8, ests[i + 1L],
                         col = col, lwd = lwd, lend = "butt")
            }
        }
    }
    if (is.finite(ests[1L]))
        segments(xs[1L] - step_w * 0.8, ests[1L], xs[1L], ests[1L],
                 col = col, lwd = lwd)
    if (is.finite(ests[K]))
        segments(xs[K], ests[K], xs[K] + step_w * 0.8, ests[K],
                 col = col, lwd = lwd)

    # Per-stratum CI error bars
    if (has_ci) {
        t_w <- step_w * 0.25
        for (i in seq_len(K)) {
            if (!is.na(ci_lo[i]) && !is.na(ci_hi[i])) {
                segments(xs[i], ci_lo[i], xs[i], ci_hi[i],
                         col = col, lwd = lwd * 0.7)
                segments(xs[i]-t_w, ci_lo[i], xs[i]+t_w, ci_lo[i],
                         col = col, lwd = lwd * 0.7)
                segments(xs[i]-t_w, ci_hi[i], xs[i]+t_w, ci_hi[i],
                         col = col, lwd = lwd * 0.7)
            }
        }
    }

    ok_pts <- is.finite(ests)
    if (any(ok_pts))
        points(xs[ok_pts], ests[ok_pts], pch = pch, col = col, cex = 1.1)

    if (ref && ylim[1] <= 0 && ylim[2] >= 0)
        abline(h = 0, lty = 3, col = "grey50", lwd = 1)

    if (has_ci)
        mtext(sprintf("%d%% CI shown", pct),
              side = 1, line = if (K > 4) 4 else 2.8,
              adj = 1, cex = 0.72, col = "grey40")

    invisible(x)
}


## == #13  compare.corr_profile() ===============================================

#' Compare two corr_profile objects stratum by stratum
#'
#' Applies \code{compare()} to each matched pair of per-stratum \code{corr_fit}
#' objects stored as the \code{parent_fit} of each profile. Returns a
#' \code{corr_compare} with one row per stratum.
#'
#' @param fit1     A \code{corr_profile} from classifier 1
#' @param fit2     A \code{corr_profile} from classifier 2, same strata
#' @param ...      Additional arguments (unused; for S3 dispatch compatibility)
#' @param design   Comparison design: \code{"auto"} (default), \code{"paired"},
#'   or \code{"independent"}
#' @param method   Comparison method (see \code{\link{compare}} for choices)
#' @param transform Variance-stabilising transform (see \code{\link{corr}})
#' @param alpha    Significance level (default: from profile fits)
#' @param ha       Alternative hypothesis direction
#' @param p_adjust Multiplicity correction (default \code{"BH"})
#' @return A \code{corr_profile_diff} data frame: one row per stratum
#' @export
compare.corr_profile <- function(fit1, fit2 = NULL, ...,
                                  design   = c("auto","paired","independent"),
                                  method    = c("auto","Hawkins","delta","Zou"),
                                  transform = c("auto","atanh","MT","logit","none"),
                                  alpha    = NULL,
                                  ha       = c("two-sided","greater","less"),
                                  p_adjust = "BH") {
    # prof1/prof2 aliases for readability within this function
    prof1 <- fit1;  prof2 <- fit2
    design <- match.arg(design)
    method <- match.arg(method)
    transform   <- match.arg(transform, c("auto","atanh","MT","logit","none"))
    .check_retired_method(method, "corr_profile()")
    ha     <- match.arg(ha)

    if (!inherits(prof1, "corr_profile") || !inherits(prof2, "corr_profile"))
        stop("compare.corr_profile: both arguments must be corr_profile objects.",
             call. = FALSE)
    if (nrow(prof1) != nrow(prof2))
        stop("compare.corr_profile: profiles have different numbers of strata (",
             nrow(prof1), " vs ", nrow(prof2), ").", call. = FALSE)

    K     <- nrow(prof1)
    alpha_use <- alpha %||% attr(prof1, "alpha") %||% 0.05

    # Rebuild per-stratum corr_fit objects from stored parent and pi_vec
    # We run fresh per-stratum fits using the collapsed 2\u00d72 matrices implied
    # by the profile (more correct than trying to extract from parent_fit).
    parent1 <- attr(prof1, "parent_fit")
    parent2 <- attr(prof2, "parent_fit")
    type1   <- attr(prof1, "type")

    if (is.null(parent1) || is.null(parent2))
        stop("compare.corr_profile: parent_fit not stored in profiles.\n",
             "  Refit the parent classifiers and rerun profile().", call. = FALSE)

    # Rebuild per-stratum fits using the same pi_vec collapse logic
    pi1 <- parent1$.pi_vec;  pi2 <- parent2$.pi_vec
    K2  <- length(pi1)
    Kp  <- as.integer(round(sqrt(K2)))
    pm1 <- matrix(pi1, Kp, Kp, byrow = TRUE)
    pm2 <- matrix(pi2, Kp, Kp, byrow = TRUE)
    N1  <- parent1$.n;  N2  <- parent2$.n
    # CM-derived stratum fits always use Fisher (no h1 projections available)
    fit_method <- "delta"

    .collapse_stratum <- function(pm, N, k, type) {
        if (type == "one_vs_all") {
            TP <- pm[k, k]; FP <- sum(pm[-k, k]); FN <- sum(pm[k, -k])
            TN <- 1 - TP - FP - FN
        } else {
            lo <- seq_len(k);  hi <- seq(k + 1L, Kp)
            TP <- sum(pm[lo, lo]); TN <- sum(pm[hi, hi])
            FP <- sum(pm[hi, lo]); FN <- sum(pm[lo, hi])
        }
        corr_mcc(conf_mat = pmax(matrix(c(TP,FN,FP,TN),2L,2L,byrow=TRUE), 0),
                 n = round(N), method = fit_method,
                 estimand = "miM_star", alpha = alpha_use, warn = FALSE)
    }

    # Stratum fits are built from CM inputs (no data hash / Hawkins h1).
    # For paired parent fits use Fisher independent (z in quadrature on
    # the two collapsed proportions).  Explicit design override is respected.
    eff_design <- if (design != "auto") design else "independent"
    # Map method to something compatible with CM-derived fits
    eff_method <- switch(method,
        auto    = "delta_quad",
        Hawkins = "Fisher",   # no h1 in CM fits; Fisher on z SE
        MT      = "delta_quad",
        Zou     = "Zou",
        Fisher  = "delta_quad",  # retired alias
        simple  = "delta_quad",  # retired alias
        "Fisher"
    )

    rows <- vector("list", K)
    for (k in seq_len(K)) {
        s1 <- tryCatch(.collapse_stratum(pm1, N1, k, type1), error = function(e) NULL)
        s2 <- tryCatch(.collapse_stratum(pm2, N2, k, type1), error = function(e) NULL)
        if (is.null(s1) || is.null(s2)) {
            rows[[k]] <- data.frame(label = prof1$label[k],
                                    estimate = NA_real_, se = NA_real_,
                                    p_value = NA_real_, ci_lower = NA_real_,
                                    ci_upper = NA_real_, stringsAsFactors = FALSE)
            next
        }
        d <- tryCatch(
            .compare_two(s1, s2, design = eff_design, method = eff_method,
                         alpha = alpha_use, ha = ha),
            error = function(e) NULL
        )
        row_df <- if (!is.null(d)) tidy(d) else data.frame(estimate = NA_real_)
        row_df$label <- prof1$label[k]
        rows[[k]] <- row_df
    }

    out <- do.call(rbind, rows)
    attr(out, "type")    <- type1
    attr(out, "measure") <- attr(prof1, "measure")
    attr(out, "alpha")   <- alpha_use
    class(out) <- c("corr_profile_diff", "data.frame")
    out
}

#' @export
print.corr_profile_diff <- function(x, digits = 3, ...) {
    mlab <- .measure_label(attr(x, "measure"), NA)
    type <- attr(x, "type") %||% "unknown"
    alp  <- attr(x, "alpha") %||% 0.05
    pct  <- round((1 - alp) * 100)
    cat(sprintf("Profile difference: %s (%s)\n\n", mlab, type))

    disp <- data.frame(stratum = x$label,
                       delta   = sprintf("%+.*f", digits, x$estimate),
                       stringsAsFactors = FALSE)
    if ("ci_lower" %in% names(x) && !all(is.na(x$ci_lower)))
        disp[[paste0(pct,"% CI")]] <- sprintf("[%.*f, %.*f]",
                                               digits, x$ci_lower, digits, x$ci_upper)
    if ("p_value" %in% names(x))
        disp$p <- .fmt_pval(x$p_value, digits)
    print(disp, row.names = FALSE, right = TRUE, ...)
    invisible(x)
}


## == #14  corr_homogeneity() \u2014 session 3.3 ====================================

#' Test whether a correlation profile is homogeneous (constant across strata)
#'
#' Replaces the session 3.1 stub.  Implements the Cochran Q heterogeneity
#' statistic (Cochran 1954; Higgins & Thompson 2002) for all profile types,
#' plus an F-test variant and an optional augmented Dickey-Fuller stationarity
#' test for continuous profiles (window, kernel).
#'
#' This is novel for all non-Pearson correlation measures.  Existing software
#' tests heterogeneity only for (meta-analytic) pooled Pearson / Cohen's d
#' estimates.  Extending Q / ADF to \u03c4_b, Spearman \u03c1, MCC, polychoric r and
#' any other \code{corr_fit} measure is new.
#'
#' # Tests
#' \subsection{Cochran Q (default for discrete profiles)}{
#'   \deqn{Q = \sum_k w_k (\hat\theta_k - \bar\theta_w)^2, \quad
#'         w_k = 1/\hat\sigma_k^2, \quad
#'         \bar\theta_w = \sum w_k \hat\theta_k / \sum w_k}
#'   Under H\u2080 (homogeneity): Q \u223c \u03c7\u00b2(K-1). \cr
#'   I\u00b2 = max(0, (Q-(K-1))/Q) \u00d7 100\% (Higgins & Thompson 2002). \cr
#'   \u03c4\u00b2 via DerSimonian-Laird (1986).
#' }
#' \subsection{F-test (default for continuous profiles)}{
#'   F = Q/(K-1) \u223c F(K-1, \u221e) \u2014 asymptotically equivalent to the Q test but
#'   framed as a variance ratio for locally correlated continuous profiles.
#' }
#' \subsection{ADF (augmented Dickey-Fuller; optional)}{
#'   1-lag regression: \u0394\u03b8_t = \u03b1 + \u03c1 \u03b8_{t-1} + \u03b5_t. \cr
#'   H\u2080: \u03c1 = 0 (random walk; non-stationary). \cr
#'   H\u2081: \u03c1 < 0 (mean-reverting; stationary). \cr
#'   p-value uses t(T-2) as a conservative approximation (no external packages).
#'   MacKinnon (1996) critical values are returned for reference.
#' }
#'
#' @param profile   A \code{corr_profile} object.
#' @param test      \code{"Q"} (Cochran Q), \code{"F"} (F-test), or
#'                  \code{"ADF"} (Dickey-Fuller). Default: \code{"Q"} for
#'                  discrete profiles; \code{"F"} for window/kernel.
#' @param alpha     Significance level (default: from profile object, or 0.05).
#' @param n_lags    Lag order for ADF augmentation (default 1).
#' @param se_source SE column to use: \code{"se"} (default) or \code{"z_se"}.
#' @param ...       Unused.
#' @return An S3 object of class \code{"corr_homogeneity"}.
#' @references
#'   Cochran WG (1954). Biometrics 10:101-129.
#'   Higgins JPT, Thompson SG (2002). Stat Med 21:1539-1558.
#'   DerSimonian R, Laird N (1986). Control Clin Trials 7:177-188.
#'   MacKinnon JG (1996). J Appl Econom 11:601-618.
#'   Itaya Y et al. (2025). Stat Med 44(1-2):e10303.
#' @export
corr_homogeneity <- function(profile,
                              test      = NULL,
                              alpha     = NULL,
                              n_lags    = 1L,
                              se_source = c("se", "z_se"),
                              ...) {
    if (!inherits(profile, "corr_profile"))
        stop("corr_homogeneity: expected a corr_profile object.", call. = FALSE)

    se_source  <- match.arg(se_source)
    alpha_use  <- alpha %||% attr(profile, "alpha") %||% 0.05
    prof_type  <- attr(profile, "type") %||% "threshold"
    msr        <- attr(profile, "measure") %||% "?"

    is_cont <- prof_type %in% c("window", "kernel")
    if (is.null(test)) test <- if (is_cont) "F" else "Q"
    test <- match.arg(test, c("Q", "F", "ADF"))

    if (test == "ADF" && !is_cont)
        warning("corr_homogeneity: ADF is designed for continuous profiles.\n",
                "  For discrete profiles use test = 'Q'.", call. = FALSE)

    # Resolve SE column
    est <- profile$estimate
    se  <- if (se_source == "z_se" && "z_se" %in% names(profile) &&
                !all(is.na(profile$z_se))) {
        profile$z_se
    } else {
        profile$se %||% rep(NA_real_, nrow(profile))
    }
    if (all(is.na(se)) && "z_se" %in% names(profile))
        se <- profile$z_se

    K_ok <- sum(is.finite(est) & is.finite(se) & se > 0)
    if (K_ok < 2L)
        stop("corr_homogeneity: need \u2265 2 strata with finite estimates and SEs.",
             call. = FALSE)

    if (test %in% c("Q", "F")) {
        res <- .cochran_Q(est, se)
        if (is.null(res))
            stop("corr_homogeneity: .cochran_Q returned NULL.", call. = FALSE)

        if (test == "Q") {
            stat_val  <- res$Q
            stat_name <- "Q"
            df_val    <- res$df
            p_val     <- res$p_value
            meth_desc <- sprintf(
                "Cochran Q heterogeneity test (chi-squared, df = %d)", res$df)
        } else {
            F_stat    <- res$Q / res$df
            stat_val  <- F_stat
            stat_name <- "F"
            df_val    <- res$df
            p_val     <- pf(F_stat, df1 = res$df, df2 = Inf, lower.tail = FALSE)
            meth_desc <- sprintf(
                "F-test for stationarity (F(%d, Inf))", res$df)
        }

        structure(
            list(
                statistic       = setNames(stat_val, stat_name),
                parameter       = setNames(df_val,   "df"),
                p_value         = p_val,
                I2              = res$I2,
                tau2            = res$tau2,
                theta_bar       = res$theta_bar,
                K               = res$K,
                method          = meth_desc,
                test            = test,
                alpha           = alpha_use,
                critical_values = NULL,
                profile_type    = prof_type,
                measure         = msr,
                se_source       = se_source
            ),
            class = "corr_homogeneity"
        )

    } else {   # ADF
        adf <- .adf_test_internal(est[is.finite(est)], n_lags = n_lags)
        if (is.null(adf))
            stop("corr_homogeneity: ADF requires \u2265 5 finite stratum estimates.",
                 call. = FALSE)
        q_res <- .cochran_Q(est, se)

        structure(
            list(
                statistic       = setNames(adf$statistic, "ADF_t"),
                parameter       = setNames(adf$df,         "df_residual"),
                p_value         = adf$p_value,
                I2              = if (!is.null(q_res)) q_res$I2 else NA_real_,
                tau2            = if (!is.null(q_res)) q_res$tau2 else NA_real_,
                theta_bar       = if (!is.null(q_res)) q_res$theta_bar
                                  else mean(est, na.rm = TRUE),
                K               = sum(is.finite(est)),
                method          = sprintf(
                    "ADF stationarity test (%d-lag; t approx, df = %d)",
                    adf$n_lags, adf$df),
                test            = "ADF",
                alpha           = alpha_use,
                critical_values = adf$critical_values,
                rho_hat         = adf$rho_hat,
                profile_type    = prof_type,
                measure         = msr,
                se_source       = se_source
            ),
            class = "corr_homogeneity"
        )
    }
}


## == #17  .get_xy_for_profile() ===============================================

#' Extract raw x/y vectors from a corr_fit for continuous profile decomposition
#'
#' Returns a named list with \code{xv}, \code{yv}, \code{measure}, and
#' (for Pearson) \code{h1} (global h\u2081 influence scores).
#'
#' Supported measures: "pearson" (uses \code{.x}/.y),
#' "spearman" (uses \code{.xv}/.yv, session 3.1+),
#' "tau_b"    (uses \code{.xv}/.yv, session 3.1+).
#'
#' @param fit  A \code{corr_fit} object.
#' @return Named list.
#' @noRd
.get_xy_for_profile <- function(fit) {
    msr <- fit$.measure
    if (msr == "pearson") {
        if (is.null(fit$.x) || is.null(fit$.y))
            stop("profile (continuous): .x/.y not stored in pearson fit.\n",
                 "  Refit using corr_pearson().", call. = FALSE)
        list(xv = fit$.x, yv = fit$.y, measure = "pearson", h1 = fit$.h1_A)
    } else if (msr %in% c("spearman", "tau_b")) {
        if (is.null(fit$.xv) || is.null(fit$.yv))
            stop("profile (continuous): .xv/.yv not stored in ", msr, " fit.\n",
                 "  Refit using corr_spearman()/corr_tau_b() from session 3.1+.",
                 call. = FALSE)
        list(xv = fit$.xv, yv = fit$.yv, measure = msr, h1 = fit$.h1_A)
    } else {
        stop("breakdown.corr_fit(): continuous types (quantile/window/kernel) are\n",
             "  implemented for measure = 'pearson', 'spearman', 'tau_b'.\n",
             "  Got: '", msr, "'.", call. = FALSE)
    }
}


## == #18  .local_pearson_kernel() ==============================================

#' Fast kernel-weighted local Pearson r with h\u2081-based CI  (Session 3.2 \u2014 novel)
#'
#' Computes the kernel-weighted Pearson r at evaluation point \code{t} using
#' the global Hoeffding\u2013Hajek h\u2081 influence scores for the SE, avoiding a full
#' refit at each grid point.  This is the novel contribution of session 3.2:
#' "observation weights applied to h\u2081 projections."
#'
#' Algorithm:
#' \enumerate{
#'   \item Kernel weights: \eqn{w_i = K_h((x_i - t)/h)}, normalized.
#'   \item Kernel-weighted r(t): weighted covariance / weighted SDs.
#'   \item Kish n_eff(t): \eqn{(\sum w_i)^2 / \sum w_i^2}.
#'   \item Weighted h\u2081 variance: \eqn{V_w = \sum \tilde w_i (h_{1i} - \bar h_1)^2}.
#'   \item SE(r(t)) = \eqn{\sqrt{V_w / n_{eff}(t)}}.
#'   \item Fisher z CI: \eqn{\tanh(\text{atanh}(r) \pm z_{\alpha/2} \cdot SE / (1-r^2))}.
#' }
#'
#' Kernel choices:
#' \itemize{
#'   \item Epanechnikov: \eqn{K(u) = 0.75(1-u^2)_+} \u2014 compact support.
#'   \item Gaussian:     \eqn{K(u) = \phi(u)} \u2014 infinite support.
#' }
#'
#' @param xv          x vector (length n).
#' @param yv          y vector (length n).
#' @param h1          Global h\u2081 scores (length n); NULL \u2192 fall back to Fisher z.
#' @param t           Evaluation point (scalar).
#' @param h           Bandwidth (same units as xv).
#' @param alpha       Significance level.
#' @param kernel_type "epanechnikov" or "gaussian".
#' @param min_neff    Minimum Kish n_eff to return an estimate (default 4).
#' @return One-row data frame, or NULL if insufficient local data.
#' @noRd
.local_pearson_kernel <- function(xv, yv, h1, t, h, alpha,
                                   kernel_type = "epanechnikov",
                                   min_neff = 4) {
    eps <- .Machine$double.eps

    # Kernel weights
    u <- (xv - t) / h
    w <- if (kernel_type == "gaussian") {
        dnorm(u)
    } else {
        # Epanechnikov: 0.75(1-u\u00b2)\u208a
        pmax(0.75 * (1 - u^2), 0)
    }

    w_sum <- sum(w)
    if (w_sum < eps) return(NULL)

    n_eff <- w_sum^2 / sum(w^2)
    if (n_eff < min_neff) return(NULL)

    # Kernel-weighted Pearson r
    w_n    <- w / w_sum          # normalized weights
    mu_x   <- sum(w_n * xv)
    mu_y   <- sum(w_n * yv)
    var_x  <- sum(w_n * (xv - mu_x)^2)
    var_y  <- sum(w_n * (yv - mu_y)^2)
    cov_xy <- sum(w_n * (xv - mu_x) * (yv - mu_y))

    if (var_x < eps || var_y < eps) return(NULL)
    r_hat <- cov_xy / sqrt(var_x * var_y)
    r_hat <- max(-1 + eps, min(1 - eps, r_hat))

    # -- SE from local h\u2081 (novel) or fall back to Fisher z --------------------
    se <- NA_real_;  z_se <- NA_real_
    if (!is.null(h1) && length(h1) == length(xv)) {
        h1_bar  <- sum(w_n * h1)
        var_h1  <- sum(w_n * (h1 - h1_bar)^2)
        se      <- sqrt(pmax(0, var_h1 / n_eff))
        z_se    <- if (se > eps && abs(r_hat) < 1 - eps) se / (1 - r_hat^2)
                   else NA_real_
    }
    # Fisher z fallback when h\u2081 not available or gives z_se = NA
    if (is.na(z_se) && n_eff > 3) {
        z_se <- 1 / sqrt(n_eff - 3)
        se   <- z_se * (1 - r_hat^2)
    }

    ci_lo <- ci_hi <- pval <- NA_real_
    if (!is.na(z_se) && z_se > eps) {
        za2   <- qnorm(1 - alpha / 2)
        zr    <- atanh(r_hat)
        ci_lo <- tanh(zr - za2 * z_se)
        ci_hi <- tanh(zr + za2 * z_se)
        pval  <- 2 * pnorm(-abs(zr) / z_se)
    }

    n_loc <- sum(w > eps)
    data.frame(estimate = r_hat, se = se, z_se = z_se, p_value = pval,
               ci_lower = ci_lo, ci_upper = ci_hi,
               n = n_loc, n_eff = n_eff,
               method = if (!is.null(h1)) "h1_kernel" else "Fisher_kernel",
               estimand = "r",
               stringsAsFactors = FALSE)
}


## == #19  .profile_quantile() ==================================================

#' Equal-probability bin profile  (Session 3.2)
#'
#' Divides the \code{along} axis into \code{n_bins} equal-probability bins
#' (quantile bins) and refits the correlation measure within each bin.
#' Supported measures: "pearson", "spearman", "tau_b".
#'
#' The estimate at each bin is the within-bin correlation \u2014 a local measure
#' of dependence restricted to that score range.  This is useful for detecting
#' non-linear or heteroscedastic relationships.
#'
#' @param fit      corr_fit with raw data stored.
#' @param alpha    Significance level.
#' @param method   Passed to stratum refit (e.g., "Fisher_z" for pearson;
#'                 "BW" or "Hawkins" for spearman; "Fisher" for tau_b).
#' @param n_bins   Number of equal-count bins (default 5).
#' @param along    "x" or "y".
#' @return corr_profile with n_bins rows, type = "quantile".
#' @noRd
.profile_quantile <- function(fit, alpha, method, n_bins, along) {
    xy  <- .get_xy_for_profile(fit)
    xv  <- xy$xv;  yv <- xy$yv;  msr <- xy$measure
    n   <- length(xv)

    # Along variable
    along_vec  <- if (along == "x") xv else yv
    other_vec  <- if (along == "x") yv else xv
    along_name <- along

    if (n_bins < 2L || n_bins > n)
        stop(".profile_quantile: n_bins must be in [2, n].", call. = FALSE)

    # Cut-points for equal-count bins
    probs    <- seq(0, 1, length.out = n_bins + 1L)
    cuts     <- quantile(along_vec, probs = probs, type = 7, na.rm = TRUE)
    cuts[1L] <- cuts[1L] - .Machine$double.eps  # include minimum

    rows    <- vector("list", n_bins)
    labels  <- character(n_bins)
    centers <- numeric(n_bins)

    for (b in seq_len(n_bins)) {
        idx <- which(along_vec > cuts[b] & along_vec <= cuts[b + 1L])
        n_b <- length(idx)
        lbl <- sprintf("[%.3g, %.3g]", cuts[b], cuts[b + 1L])
        labels[b]  <- lbl
        centers[b] <- (cuts[b] + cuts[b + 1L]) / 2

        if (n_b < 4L) {
            rows[[b]] <- data.frame(estimate=NA_real_, se=NA_real_,
                                    z_se=NA_real_, p_value=NA_real_,
                                    ci_lower=NA_real_, ci_upper=NA_real_,
                                    n=n_b, n_eff=as.numeric(n_b),
                                    method=method, estimand=NA_character_,
                                    stringsAsFactors=FALSE)
            next
        }

        xsub <- xv[idx];  ysub <- yv[idx]

        r <- tryCatch({
            switch(msr,
                pearson  = corr_pearson(x=xsub, y=ysub, alpha=alpha),
                spearman = corr_spearman(x=xsub, y=ysub,
                               method = if (method %in% c("auto","BW","Fieller","Hawkins","bootstrap")) method else "BW",
                               alpha  = alpha),
                tau_b    = corr_tau_b(x=xsub, y=ysub,
                               method = if (method %in% c("Hawkins","delta","delta_quad","bootstrap")) method else "delta_quad",
                               alpha  = alpha)
            )
        }, error = function(e) NULL)

        rows[[b]] <- data.frame(
            estimate = if (!is.null(r)) r$.estimate  else NA_real_,
            se       = if (!is.null(r)) r$.se %||% NA_real_ else NA_real_,
            z_se     = if (!is.null(r)) r$.z_se %||% NA_real_ else NA_real_,
            p_value  = if (!is.null(r)) r$.p_value %||% NA_real_ else NA_real_,
            ci_lower = if (!is.null(r)) r$.ci_lower %||% NA_real_ else NA_real_,
            ci_upper = if (!is.null(r)) r$.ci_upper %||% NA_real_ else NA_real_,
            n        = n_b,
            n_eff    = if (!is.null(r)) r$.n_eff %||% as.numeric(n_b) else as.numeric(n_b),
            method   = method,
            estimand = if (!is.null(r)) r$.estimand %||% NA_character_ else NA_character_,
            stringsAsFactors = FALSE
        )
    }

    prof <- new_corr_profile(
        rows        = rows,
        parent_fit  = fit,
        type        = "quantile",
        labels      = labels,
        class_order = NULL,
        alpha       = alpha
    )
    attr(prof, "centers")    <- centers
    attr(prof, "along_name") <- along_name
    attr(prof, "along_vals") <- along_vec
    attr(prof, "cuts")       <- cuts
    prof
}


## == #20  .profile_window() ====================================================

#' Sliding-window profile  (Session 3.2)
#'
#' At each of \code{n_grid} equally-spaced centres along the sorted
#' \code{along} axis, takes the \code{window_n} nearest observations and
#' refits the correlation measure.  Returns a smooth profile across the
#' covariate range.
#'
#' The window is defined by observation count (not bandwidth), so each centre
#' has the same effective sample size.  This makes the SE comparable across
#' evaluation points and avoids the sparsity problem at the tails.
#'
#' For Pearson: uses \code{corr_pearson()} on the subset \u2014 the h\u2081 scores from
#' the subset fit are the correct local h\u2081 projections (not the global ones).
#' For Spearman/\u03c4_b: uses \code{corr_spearman()}/\code{corr_tau_b()} on subset.
#'
#' @param fit       corr_fit with raw data stored.
#' @param alpha     Significance level.
#' @param method    Inference method for stratum refits.
#' @param window    Window width: integer obs count, or fraction of n (< 1).
#'                  Default NULL \u2192 0.25 of n.
#' @param n_grid    Number of evaluation centres (default 20).
#' @param along     "x" or "y".
#' @return corr_profile with n_grid rows, type = "window".
#' @noRd
.profile_window <- function(fit, alpha, method, window, n_grid, along) {
    xy  <- .get_xy_for_profile(fit)
    xv  <- xy$xv;  yv <- xy$yv;  msr <- xy$measure
    n   <- length(xv)

    along_vec  <- if (along == "x") xv else yv
    along_name <- along

    # Resolve window width
    if (is.null(window)) window <- 0.25
    window_n <- if (window < 1) max(4L, round(window * n)) else as.integer(window)
    window_n <- min(window_n, n)
    if (window_n < 4L)
        stop(".profile_window: window too small (< 4 obs).", call. = FALSE)

    # Sort order along the along variable
    ord <- order(along_vec)
    xv_s  <- xv[ord];  yv_s <- yv[ord];  av_s <- along_vec[ord]

    # Grid centres: n_grid equally spaced in the sorted along range
    n_grid  <- min(n_grid, n - window_n + 1L)
    n_grid  <- max(n_grid, 2L)
    # Centre indices in sorted order
    half    <- window_n %/% 2L
    ctr_idx <- round(seq(half + 1L, n - half, length.out = n_grid))
    ctr_idx <- pmax(half + 1L, pmin(n - half, ctr_idx))
    ctr_idx <- unique(ctr_idx)
    n_grid  <- length(ctr_idx)

    rows    <- vector("list", n_grid)
    labels  <- character(n_grid)
    centers <- numeric(n_grid)

    for (g in seq_len(n_grid)) {
        ci <- ctr_idx[g]
        lo <- max(1L, ci - half)
        hi <- min(n,  lo + window_n - 1L)
        lo <- max(1L, hi - window_n + 1L)   # readjust lo if hi was clamped

        idx <- seq(lo, hi)
        n_w <- length(idx)
        c_val <- av_s[ci]
        centers[g] <- c_val
        labels[g]  <- sprintf("%.3g", c_val)

        xsub <- xv_s[idx];  ysub <- yv_s[idx]

        r <- tryCatch({
            switch(msr,
                pearson  = corr_pearson(x=xsub, y=ysub, alpha=alpha),
                spearman = corr_spearman(x=xsub, y=ysub,
                               method = if (method %in% c("auto","BW","Fieller","Hawkins","bootstrap")) method else "BW",
                               alpha  = alpha),
                tau_b    = corr_tau_b(x=xsub, y=ysub,
                               method = if (method %in% c("Hawkins","delta","delta_quad","bootstrap")) method else "delta_quad",
                               alpha  = alpha)
            )
        }, error = function(e) NULL)

        rows[[g]] <- data.frame(
            estimate = if (!is.null(r)) r$.estimate  else NA_real_,
            se       = if (!is.null(r)) r$.se %||% NA_real_ else NA_real_,
            z_se     = if (!is.null(r)) r$.z_se %||% NA_real_ else NA_real_,
            p_value  = if (!is.null(r)) r$.p_value %||% NA_real_ else NA_real_,
            ci_lower = if (!is.null(r)) r$.ci_lower %||% NA_real_ else NA_real_,
            ci_upper = if (!is.null(r)) r$.ci_upper %||% NA_real_ else NA_real_,
            n        = n_w,
            n_eff    = if (!is.null(r)) r$.n_eff %||% as.numeric(n_w) else as.numeric(n_w),
            method   = method,
            estimand = if (!is.null(r)) r$.estimand %||% NA_character_ else NA_character_,
            stringsAsFactors = FALSE
        )
    }

    prof <- new_corr_profile(
        rows        = rows,
        parent_fit  = fit,
        type        = "window",
        labels      = labels,
        class_order = NULL,
        alpha       = alpha
    )
    attr(prof, "centers")    <- centers
    attr(prof, "along_name") <- along_name
    attr(prof, "along_vals") <- along_vec
    attr(prof, "window_n")   <- window_n
    prof
}


## == #21  .profile_kernel() ====================================================

#' Kernel-weighted local profile  (Session 3.2)
#'
#' Evaluates the correlation at \code{n_eval} equally-spaced grid points
#' using kernel-weighted observations.  Two SE paths:
#'
#' \strong{Pearson (novel h\u2081 path):}
#' The local SE at grid point t uses the global Hoeffding\u2013Hajek h\u2081 influence
#' scores weighted by the kernel:
#' \deqn{SE(t) = \sqrt{\text{Var}_w(h_1) / n_{eff}(t)}}
#' where \eqn{\text{Var}_w} is the kernel-weighted variance and
#' \eqn{n_{eff}(t) = (\sum w_i)^2/\sum w_i^2}.
#' The local r(t) is computed from kernel-weighted moments without refitting.
#' Both the estimate and SE are O(n) per evaluation point \u2014 no optimisation.
#'
#' \strong{Spearman / \u03c4_b (weighted refit path):}
#' For rank-based measures, kernel weights are converted to observation counts
#' (effective window): observations with \eqn{w_i > w_{max}/5} are included;
#' the measure is refit on this subset.  SE is from the refit's Fisher z or
#' Hawkins SE.  This is equivalent to a local bandwidth window with Epanechnikov
#' truncation.
#'
#' \strong{Bandwidth defaults:}
#' Silverman's rule: \eqn{h = 1.06 \cdot \hat\sigma \cdot n^{-1/5}} where
#' \eqn{\hat\sigma = \min(SD, IQR/1.34)} (robust scale estimate).
#'
#' @param fit         corr_fit with raw data stored.
#' @param alpha       Significance level.
#' @param method      Inference method (used for Spearman/\u03c4_b refit SE).
#' @param bandwidth   Bandwidth h; NULL \u2192 Silverman's rule.
#' @param n_eval      Number of grid evaluation points (default 25).
#' @param kernel_type "epanechnikov" (default) or "gaussian".
#' @param along       "x" or "y".
#' @return corr_profile with up to n_eval rows, type = "kernel".
#' @noRd
.profile_kernel <- function(fit, alpha, method, bandwidth, n_eval,
                             kernel_type, along) {
    xy  <- .get_xy_for_profile(fit)
    xv  <- xy$xv;  yv <- xy$yv;  msr <- xy$measure;  h1 <- xy$h1
    n   <- length(xv)

    along_vec  <- if (along == "x") xv else yv
    along_name <- along

    # -- Bandwidth -------------------------------------------------------------
    if (is.null(bandwidth)) {
        sigma_hat <- min(sd(along_vec, na.rm=TRUE),
                         IQR(along_vec, na.rm=TRUE) / 1.34)
        if (sigma_hat < .Machine$double.eps) sigma_hat <- sd(along_vec, na.rm=TRUE)
        bandwidth <- 1.06 * sigma_hat * n^(-0.2)
    }
    if (!is.finite(bandwidth) || bandwidth <= 0)
        stop(".profile_kernel: bandwidth must be a positive finite number.", call. = FALSE)

    # -- Grid points -----------------------------------------------------------
    a_rng  <- range(along_vec, na.rm=TRUE)
    grid_t <- seq(a_rng[1L] + bandwidth * 0.1,
                  a_rng[2L] - bandwidth * 0.1,
                  length.out = n_eval)

    rows    <- vector("list", n_eval)
    labels  <- character(n_eval)
    centers <- numeric(n_eval)
    eps     <- .Machine$double.eps

    for (g in seq_len(n_eval)) {
        t <- grid_t[g]
        centers[g] <- t
        labels[g]  <- sprintf("%.3g", t)

        if (msr == "pearson") {
            # Novel fast h\u2081 path
            row_g <- .local_pearson_kernel(xv, yv, h1, t,
                                            bandwidth, alpha, kernel_type)
        } else {
            # Rank-based: subset on effective kernel support
            u <- abs(along_vec - t) / bandwidth
            if (kernel_type == "epanechnikov") {
                in_support <- u < 1
            } else {
                w_raw      <- dnorm(u)
                in_support <- w_raw > max(w_raw) / 5
            }
            idx <- which(in_support)

            if (length(idx) < 4L) {
                row_g <- NULL
            } else {
                xsub <- xv[idx];  ysub <- yv[idx]
                r <- tryCatch({
                    switch(msr,
                        spearman = corr_spearman(x=xsub, y=ysub,
                                       method = if (method %in% c("auto","BW","Fieller","Hawkins","bootstrap")) method else "BW",
                                       alpha  = alpha),
                        tau_b    = corr_tau_b(x=xsub, y=ysub,
                                       method = if (method %in% c("Hawkins","delta","delta_quad","bootstrap")) method else "delta_quad",
                                       alpha  = alpha)
                    )
                }, error = function(e) NULL)

                row_g <- if (!is.null(r)) data.frame(
                    estimate = r$.estimate %||% NA_real_,
                    se       = r$.se %||% NA_real_,
                    z_se     = r$.z_se %||% NA_real_,
                    p_value  = r$.p_value %||% NA_real_,
                    ci_lower = r$.ci_lower %||% NA_real_,
                    ci_upper = r$.ci_upper %||% NA_real_,
                    n        = r$.n,
                    n_eff    = r$.n_eff %||% as.numeric(length(idx)),
                    method   = method,
                    estimand = r$.estimand %||% NA_character_,
                    stringsAsFactors = FALSE
                ) else NULL
            }
        }

        rows[[g]] <- row_g %||% data.frame(
            estimate=NA_real_, se=NA_real_, z_se=NA_real_,
            p_value=NA_real_, ci_lower=NA_real_, ci_upper=NA_real_,
            n=0L, n_eff=NA_real_,
            method   = if (msr == "pearson") "h1_kernel" else method,
            estimand = NA_character_,
            stringsAsFactors=FALSE
        )
    }

    prof <- new_corr_profile(
        rows        = rows,
        parent_fit  = fit,
        type        = "kernel",
        labels      = labels,
        class_order = NULL,
        alpha       = alpha
    )
    attr(prof, "centers")     <- centers
    attr(prof, "along_name")  <- along_name
    attr(prof, "along_vals")  <- along_vec
    attr(prof, "bandwidth")   <- bandwidth
    attr(prof, "kernel_type") <- kernel_type
    prof
}


## == #22  .cochran_Q() ========================================================

#' Cochran Q heterogeneity statistic with DerSimonian-Laird \u03c4\u00b2  (Session 3.3)
#'
#' @param est  Numeric vector of stratum estimates (length K).
#' @param se   Numeric vector of per-stratum SEs (same length).
#' @return Named list or NULL if < 2 valid strata.
#' @noRd
.cochran_Q <- function(est, se) {
    ok    <- is.finite(est) & is.finite(se) & se > 0
    est_k <- est[ok];  se_k <- se[ok]
    K     <- length(est_k)
    if (K < 2L) return(NULL)

    w_k       <- 1 / se_k^2
    W         <- sum(w_k)
    theta_bar <- sum(w_k * est_k) / W
    Q         <- sum(w_k * (est_k - theta_bar)^2)
    df        <- K - 1L
    p_Q       <- pchisq(Q, df = df, lower.tail = FALSE)
    I2        <- max(0, (Q - df) / Q)

    # DerSimonian-Laird \u03c4\u00b2 (between-strata variance)
    c_val <- W - sum(w_k^2) / W
    tau2  <- max(0, (Q - df) / c_val)

    list(Q         = Q,
         df        = df,
         p_value   = p_Q,
         I2        = I2,
         tau2      = tau2,
         theta_bar = theta_bar,
         K         = K,
         est_used  = est_k,
         se_used   = se_k)
}


## == #23  .adf_test_internal() ================================================

#' Minimal 1-lag ADF without external packages  (Session 3.3)
#'
#' Model: \u0394y_t = \u03b1 + \u03c1\u00b7y_{t-1} + \u03a3_j \u03b4_j \u0394y_{t-j} + \u03b5_t \cr
#' H\u2080: \u03c1 = 0 (unit root); H\u2081: \u03c1 < 0 (stationary). \cr
#' p-value is one-sided from t(df_residual) \u2014 conservative approximation.
#' MacKinnon (1996) critical values (with constant, T\u2192\u221e):
#' 1% = \u22123.43, 5% = \u22122.86, 10% = \u22122.57.
#'
#' @param y       Numeric vector of stratum estimates (may contain NAs \u2014 excluded).
#' @param n_lags  Lag order for augmentation (default 1; \u2265 1 removes lag of \u0394y).
#' @return Named list or NULL if < 5 finite observations.
#' @noRd
.adf_test_internal <- function(y, n_lags = 1L) {
    y_ok <- y[is.finite(y)]
    T    <- length(y_ok)
    if (T < 5L) return(NULL)

    dy   <- diff(y_ok)      # T-1 differences
    lag1 <- y_ok[-T]        # T-1 lagged levels

    n_lags <- max(0L, min(as.integer(n_lags), T - 4L))

    if (n_lags == 0L) {
        fit <- lm(dy ~ lag1)
    } else {
        n_u     <- length(dy) - n_lags
        dy_t    <- dy[(n_lags + 1L):length(dy)]
        lag1_t  <- lag1[(n_lags + 1L):length(lag1)]
        lag_mat <- matrix(NA_real_, nrow = n_u, ncol = n_lags)
        for (j in seq_len(n_lags))
            lag_mat[, j] <- dy[(n_lags + 1L - j):(length(dy) - j)]
        colnames(lag_mat) <- paste0("dlag", seq_len(n_lags))
        df_fit <- data.frame(dy = dy_t, lag1 = lag1_t, lag_mat)
        fit    <- lm(dy ~ ., data = df_fit)
    }

    cs <- tryCatch(coef(summary(fit)), error = function(e) NULL)
    if (is.null(cs) || !"lag1" %in% rownames(cs)) return(NULL)

    t_stat  <- cs["lag1", "t value"]
    rho_hat <- cs["lag1", "Estimate"]
    df_res  <- fit$df.residual

    list(
        statistic       = t_stat,
        rho_hat         = rho_hat,
        df              = df_res,
        p_value         = pt(t_stat, df = df_res, lower.tail = TRUE),  # one-sided H\u2081: \u03c1 < 0
        critical_values = c("1%" = -3.43, "5%" = -2.86, "10%" = -2.57),
        T_used          = T,
        n_lags          = n_lags
    )
}


## == #24  print.corr_homogeneity() ============================================

#' @export
print.corr_homogeneity <- function(x, digits = 4, ...) {
    alp  <- x$alpha %||% 0.05
    pct  <- round((1 - alp) * 100)
    msr  <- x$measure %||% "?"
    typ  <- x$profile_type %||% "?"

    stat_nm  <- names(x$statistic)
    stat_val <- x$statistic[[1L]]
    df_nm    <- names(x$parameter)
    df_val   <- x$parameter[[1L]]

    cat(sprintf("Heterogeneity test: %s\n", x$method))
    cat(sprintf("  Profile type: %s  \u00b7  Measure: %s  \u00b7  K = %d strata\n",
                typ, msr, x$K))
    cat(sprintf("  %s = %.*f", stat_nm, digits, stat_val))
    cat(sprintf(",  %s = %d", df_nm, df_val))

    p <- x$p_value
    p_str <- if (!is.na(p)) {
        if (p < 0.001) "< 0.001" else sprintf("%.*f", digits, p)
    } else "NA"
    cat(sprintf(",  p-value = %s", p_str))

    sig <- if (!is.na(p)) {
        if (p < 0.001) " ***" else if (p < 0.01) " **"
        else if (p < 0.05) " *" else if (p < 0.10) " ." else ""
    } else ""
    cat(sig, "\n", sep = "")

    # I\u00b2 and tau\u00b2
    if (!is.na(x$I2)) {
        i2_lab <- if (x$I2 < 0.25) "low" else if (x$I2 < 0.75) "moderate" else "high"
        cat(sprintf("  I\u00b2 = %.1f%%  (%s heterogeneity)",
                    x$I2 * 100, i2_lab))
        if (!is.na(x$tau2))
            cat(sprintf(",  \u03c4\u00b2 = %.*f", digits, x$tau2))
        cat("\n")
    }

    # theta_bar
    if (!is.na(x$theta_bar))
        cat(sprintf("  Weighted mean \u03b8\u0304 = %.*f\n", digits, x$theta_bar))

    # ADF-specific
    if (x$test == "ADF") {
        if (!is.null(x$rho_hat))
            cat(sprintf("  \u03c1\u0302 (lag-1 coefficient) = %.*f\n", digits, x$rho_hat))
        if (!is.null(x$critical_values)) {
            cv <- x$critical_values
            cat(sprintf("  MacKinnon critical values: 1%% = %.2f, 5%% = %.2f, 10%% = %.2f\n",
                        cv["1%"], cv["5%"], cv["10%"]))
            cat("  (p-value uses conservative t approximation)\n")
        }
    }

    # Conclusion
    cat(sprintf("  Conclusion: %s\n",
        if (!is.na(p) && p < alp)
            sprintf("Reject H\u2080 (heterogeneous at %d%% level)", pct)
        else if (!is.na(p))
            sprintf("Fail to reject H\u2080 (homogeneous at %d%% level)", pct)
        else "Inconclusive (p-value NA)"))

    invisible(x)
}


## == #25  tidy.corr_homogeneity() ============================================

#' @export
tidy.corr_homogeneity <- function(x, ...) {
    data.frame(
        test         = x$test,
        measure      = x$measure %||% NA_character_,
        profile_type = x$profile_type %||% NA_character_,
        K            = x$K,
        statistic    = x$statistic[[1L]],
        statistic_name = names(x$statistic),
        df           = x$parameter[[1L]],
        p_value      = x$p_value,
        I2           = x$I2,
        tau2         = x$tau2,
        theta_bar    = x$theta_bar,
        alpha        = x$alpha %||% NA_real_,
        method       = x$method,
        stringsAsFactors = FALSE
    )
}


## == End of corrInfer_profile.R (======================================)
