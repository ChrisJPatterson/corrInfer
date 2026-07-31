# Title:  corrInfer — Failure diagnosis
# Session: 0.25.7
# Author: Chris Patterson, USC / Imaging Genomics Center
# Load order: 01b — after corrInfer_core (new_corr_fit), before all measures
# ── Failure reason diagnosis ───────────────────────────────────────────────────
#
# .diagnose_failure() inspects a corr_fit object and returns a short coded
# string explaining why the CI is NA. Returns NULL when CI is valid.
#
# Taxonomy:
#   A_estimate_na         point estimate is NA
#   B1_boundary_estimate  |estimate| = 1 exactly → SE = 0
#   B2_degenerate_gradient dphi = 0 → SE = 0
#   C1_lambda_degenerate  lambda = 0 (no modal-prediction variation)
#   C2_hawkins_rank_def   Hawkins covariance matrix singular → SE = NA
#   D1_atanh_boundary     atanh(±1) = ±Inf → CI undefined
#   D2_logit_boundary     logit(0 or 1) = ±Inf → CI undefined
#   E_bootstrap_insuf     <50 % of bootstrap resamples returned valid CI
#   F_convergence         ML/two-step optimiser did not converge
#   G_all_ties            only one realized value → rank-based SE = 0
#   H_unknown             none of the above matched
#
# @noRd
.diagnose_failure <- function(fit) {
    if (is.null(fit)) return("H_unknown")

    est  <- fit$.estimate
    se   <- fit$.se
    z_se <- fit$.z_se
    dphi <- fit$.dphi
    meth <- fit$.method   %||% ""
    tr   <- fit$.z_transform %||% ""
    meas <- fit$.measure  %||% ""

    # A — point estimate is NA
    if (is.na(est)) return("A_estimate_na")

    # D1 — atanh at boundary
    if (tr == "atanh" && !is.na(est) && abs(est) >= 1 - 1e-9)
        return("D1_atanh_boundary")

    # D2 — logit at boundary
    if (tr == "logit" && !is.na(est) && (est <= 1e-9 || est >= 1 - 1e-9))
        return("D2_logit_boundary")

    # B1 — boundary estimate (se=0, not from transform)
    if (!is.null(se) && !is.na(se) && se == 0) {
        if (!is.null(z_se) && !is.na(z_se) && z_se == 0)
            return("B1_boundary_estimate")
        if (is.null(z_se) || is.na(z_se))
            return("B1_boundary_estimate")
    }

    # B2 — degenerate gradient
    if (!is.null(dphi) && is.numeric(dphi) && length(dphi) > 0 &&
        all(dphi == 0, na.rm = TRUE))
        return("B2_degenerate_gradient")

    # B2 (broadened, 0.31.11) — near-null-space gradient: dphi is nonzero
    # entrywise but the quadratic form dphi'Sigma*dphi still collapsed to a
    # non-positive/NA value (se is NA) for a delta-method fit. This catches
    # the same underlying degeneracy as the strict all-zero check above
    # (e.g. a near-uniform small table producing a near-constant gradient
    # that lies in Sigma's null space) without requiring every entry to be
    # exactly zero. Previously fell through to H_unknown, obscuring cases
    # that share the same root cause as B2_degenerate_gradient.
    if (!is.null(dphi) && is.numeric(dphi) && length(dphi) > 0 &&
        grepl("delta", meth, ignore.case = TRUE) &&
        (is.null(se) || is.na(se) || se <= 0))
        return("B2_degenerate_gradient")

    # C1 — lambda degenerate at 0
    if (grepl("lambda|gk_lambda", meas, ignore.case = TRUE) &&
        !is.na(est) && abs(est) < 1e-12 &&
        (is.null(se) || is.na(se) || se == 0))
        return("C1_lambda_degenerate")

    # G — all ties in rank-based measures
    if (grepl("tau|spearman|somers|gamma|concordance", meas, ignore.case = TRUE) &&
        !is.null(se) && !is.na(se) && se == 0)
        return("G_all_ties")

    # C2 — Hawkins rank deficient
    if (grepl("Hawkins", meth, ignore.case = FALSE) &&
        (is.null(se) || is.na(se)) && (is.null(z_se) || is.na(z_se)))
        return("C2_hawkins_rank_def")

    # E — bootstrap insufficient
    nb_valid <- fit$.n_boot_valid
    nb_total <- fit$.n_boot
    if (grepl("bootstrap", meth, ignore.case = TRUE) &&
        !is.null(nb_valid) && !is.null(nb_total) &&
        !is.na(nb_valid) && !is.na(nb_total) &&
        nb_total > 0L && nb_valid < nb_total * 0.5)
        return("E_bootstrap_insuf")

    # F — convergence failure (polychoric, polyserial)
    if (grepl("polychoric|polyserial", meas, ignore.case = TRUE) &&
        (is.null(se) || is.na(se)))
        return("F_convergence")

    "H_unknown"
}


#' @title Format a failure tally into a compact summary string
#' @param tally Character vector of failure codes from run_until_B iterations
#' @return Named list: top (most common code), summary (e.g. "B1:12 H:3")
#' @noRd
.summarise_failures <- function(tally) {
    if (length(tally) == 0L)
        return(list(top = NA_character_, summary = ""))
    tbl  <- sort(table(tally), decreasing = TRUE)
    list(
        top     = names(tbl)[1L],
        summary = paste(paste0(names(tbl), ":", as.integer(tbl)),
                        collapse = " ")
    )
}


#' Apply post-processing to a corr_fit object
#' Sets $.failure_reason if CI is NA; calls check_assumptions() if requested.
#' Called at the end of every corr_xxx() before returning.
#' @noRd
.post_process_fit <- function(fit, test_assumptions_arg = FALSE,
                               raw_data = NULL, alpha_asm = 0.05) {
    # 1. Failure reason
    if (!is.null(fit) &&
        (is.null(fit$.ci_lower) || is.na(fit$.ci_lower) ||
         is.null(fit$.ci_upper) || is.na(fit$.ci_upper))) {
        fit$.failure_reason <- .diagnose_failure(fit)
    } else {
        fit$.failure_reason <- NULL
    }

    # 2. Assumption tests (only if requested and raw data provided)
    if (!isFALSE(test_assumptions_arg) && !is.null(raw_data)) {
        tests_to_run <- if (isTRUE(test_assumptions_arg)) "auto"
                        else test_assumptions_arg
        fit$tests <- tryCatch(
            check_assumptions(fit, data = raw_data,
                              tests = tests_to_run, alpha = alpha_asm),
            error = function(e) NULL
        )
    }

    fit
}
