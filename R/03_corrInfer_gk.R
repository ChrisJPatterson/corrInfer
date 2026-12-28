# Title:  corrInfer \u2014 Goodman-Kruskal \u03bb, \u03c4 (nominal), and Theil's U
# Session: 2.3
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-19
# -----------------------------------------------------------------------------
# Three nominal \u00d7 nominal association measures sharing a common PRE
# (proportional reduction in error) or information-theoretic interpretation.
# All are bounded [0, 1]; CI uses the logit transform (session 2.1 convention).
#
# Measures:
#   Goodman-Kruskal \u03bb  \u2014 asymmetric/symmetric modal prediction PRE
#   Goodman-Kruskal \u03c4  \u2014 asymmetric expected-value PRE (NOT Kendall's \u03c4)
#   Theil's U          \u2014 asymmetric entropy-based uncertainty coefficient
#
# Estimands:
#   direction = "row"  \u2014 knowing X (rows) reduces error in Y (cols): \u03bb(Y|X)
#   direction = "col"  \u2014 knowing Y (cols) reduces error in X (rows): \u03bb(X|Y)
#   direction = "sym"  \u2014 symmetric average
#
# Inference:
#   \u03bb  \u2014 delta method (piecewise; non-smooth at ties \u2192 bootstrap fallback)
#   \u03c4  \u2014 delta method (smooth; closed-form gradient)
#   U  \u2014 bootstrap (entropy SE has no simple closed form in finite samples)
#        with delta-method as a secondary option
#
# Source order:
#   source("corrInfer_core.R")         # #1.1
#   ...  (all previous sessions)
#   source("corrInfer_kappa.R")        # #2.2
#   source("corrInfer_gk.R")           # this file
#
# -- Sections -----------------------------------------------------------------
#   #1  Internal utilities   .parse_nominal_input, .logit_ci_from_se
#   #2  Goodman-Kruskal \u03bb    .gk_lambda, corr_gk_lambda()
#   #3  Goodman-Kruskal \u03c4    .gk_tau_nominal, corr_gk_tau()
#   #4  Theil's U            .theil_u, corr_theil_u()
#   #5  corr() extension
# -----------------------------------------------------------------------------


## == #1  Internal utilities ====================================================

#' Parse a nominal data frame or contingency table into canonical form
#'
#' @param data     Data frame (Format A) or NULL
#' @param row_var  Column name for row variable (X)
#' @param col_var  Column name for column variable (Y)
#' @param tab      r\u00d7c contingency table (Format B) or NULL
#' @param n        Sample size (only needed when tab contains proportions)
#' @param w        Observation weights (Format A only)
#' @return List: prMat (r\u00d7c proportion matrix), countMat, N, N_eff,
#'               weighted, data_hash, has_df, r, C, row_levels, col_levels
#' @noRd
.parse_nominal_input <- function(data, row_var, col_var, tab, n, w) {
    has_df  <- !is.null(data)
    has_tab <- !is.null(tab)

    if (!has_df && !has_tab)
        stop("Supply 'data' or 'tab'.", call. = FALSE)
    if (has_df && has_tab)
        stop("Supply 'data' or 'tab', not both.", call. = FALSE)

    if (has_df) {
        if (is.null(row_var) || is.null(col_var))
            stop("'row_var' and 'col_var' required for data frame input.",
                 call. = FALSE)
        rv <- data[[row_var]];  cv <- data[[col_var]]
        if (is.null(rv)) stop("Column '", row_var, "' not found.", call. = FALSE)
        if (is.null(cv)) stop("Column '", col_var, "' not found.", call. = FALSE)

        w_use    <- w %||% rep(1, nrow(data))
        N        <- nrow(data)
        W_sum    <- sum(w_use)
        weighted <- !isTRUE(all.equal(as.numeric(w_use), rep(1, N)))
        N_eff    <- if (weighted) W_sum^2 / sum(w_use^2) else as.numeric(N)

        row_lev  <- if (is.factor(rv)) levels(rv) else
                    sort(unique(as.character(rv)))
        col_lev  <- if (is.factor(cv)) levels(cv) else
                    sort(unique(as.character(cv)))
        r  <- length(row_lev);  C <- length(col_lev)

        countMat <- matrix(0, r, C,
                           dimnames = list(row_lev, col_lev))
        ri <- match(as.character(rv), row_lev)
        ci <- match(as.character(cv), col_lev)
        for (i in seq_len(N))
            countMat[ri[i], ci[i]] <- countMat[ri[i], ci[i]] + w_use[i]

        data_hash <- .data_hash(N, ri)

    } else {
        countMat  <- as.matrix(tab)
        if (any(countMat < 0))
            stop("'tab' must have non-negative entries.", call. = FALSE)
        r    <- nrow(countMat);  C <- ncol(countMat)
        N    <- if (!is.null(n)) as.integer(n) else
                as.integer(round(sum(countMat)))
        N_eff <- as.numeric(N)
        weighted <- FALSE;  w_use <- rep(1, N)
        row_lev  <- rownames(countMat) %||% as.character(seq_len(r))
        col_lev  <- colnames(countMat) %||% as.character(seq_len(C))
        data_hash <- NA_character_
    }

    prMat <- countMat / sum(countMat)
    list(prMat = prMat, countMat = countMat, N = N, N_eff = N_eff,
         weighted = weighted, data_hash = data_hash,
         has_df = has_df, r = r, C = C,
         ri = if (has_df) ri, ci = if (has_df) ci, w = w_use,
         row_levels = row_lev, col_levels = col_lev)
}

#' Build CI from a (0, 1)-bounded estimate and its logit SE
#'
#' Shared by \u03bb, \u03c4, and U. Uses the logit convention from session 2.1.
#' Falls back to clipped simple CI when estimate is at the boundary.
#'
#' @return Named vector c(lower, upper) in (0, 1)
#' @noRd
.logit_ci_from_se <- function(est, se, alpha) {
    if (is.na(est) || is.na(se) || se < 0)
        return(c(lower = NA_real_, upper = NA_real_))
    # [0.31.11] FIX: se == 0 was previously treated identically to se
    # being NA/invalid, discarding a genuinely correct answer. Traced via a
    # dedicated troubleshooting script (troubleshoot_gk_lambda_se.R) to
    # gk_lambda cells at large n under strong marginal skew with truth=0:
    # the modal column never changes across resamples at that n, so both
    # the delta-method variance and the bootstrap SE are exactly, correctly
    # 0 -- there is genuinely no sampling variability in this realized
    # sample, not a computation failure. A zero-width CI at the point
    # estimate is the correct answer here (and, when the estimate equals
    # the true value, correctly "covers" it), not a discarded NA.
    if (!is.na(se) && se == 0)
        return(c(lower = est, upper = est))
    za2 <- qnorm(1 - alpha / 2)
    eps <- .Machine$double.eps^0.5
    if (est > eps && est < 1 - eps) {
        logit_se <- se / (est * (1 - est))
        logit_e  <- log(est / (1 - est))
        return(c(lower = 1 / (1 + exp(-(logit_e - za2 * logit_se))),
                 upper = 1 / (1 + exp(-(logit_e + za2 * logit_se)))))
    }
    # Boundary fallback
    c(lower = max(0, est - za2 * se),
      upper = min(1, est + za2 * se))
}


## == #2  Goodman-Kruskal \u03bb ====================================================

#' Compute GK \u03bb and its delta-method gradient
#'
#' \u03bb(Y|X): knowing row (X) reduces modal prediction error in column (Y).
#' \u03bb(X|Y): knowing column (Y) reduces modal prediction error in row (X).
#' \u03bb_sym: (\u03a3_i max_j n_{ij} + \u03a3_j max_i n_{ij} \u2212 max_i n_{i+} \u2212 max_j n_{+j})
#'         / (2n \u2212 max_i n_{i+} \u2212 max_j n_{+j})
#'
#' SE note: \u03bb has non-smooth dependence on \u03c0 (modal category can change)
#' making the delta method only approximate when there are ties for the mode.
#' The gradient derived here assumes the mode is unique; a bootstrap fallback
#' is provided in corr_gk_lambda() when ties are detected.
#'
#' @param prMat  r\u00d7c proportion matrix
#' @param direction "row", "col", or "sym"
#' @return Named list: lambda, dphi (K\u00b2-gradient), mode_ties (logical),
#'         row_modal, col_modal, modal_row, modal_col
#' @noRd
.gk_lambda <- function(prMat, direction = "row") {
    r  <- nrow(prMat);  C <- ncol(prMat)
    K2 <- r * C
    t_vec <- rowSums(prMat)   # row marginals
    p_vec <- colSums(prMat)   # col marginals

    # Per-row column modes and their values
    row_max   <- apply(prMat, 1, max)        # r-vector: max of each row
    row_modes <- apply(prMat, 1, which.max)  # r-vector: argmax col per row
    row_tie   <- sapply(seq_len(r), function(i)
                    sum(prMat[i, ] == row_max[i]) > 1)

    # Per-column row modes
    col_max   <- apply(prMat, 2, max)        # C-vector: max of each col
    col_modes <- apply(prMat, 2, which.max)  # C-vector: argmax row per col
    col_tie   <- sapply(seq_len(C), function(j)
                    sum(prMat[, j] == col_max[j]) > 1)

    # Overall modes
    modal_col <- which.max(p_vec)   # argmax of marginal col distribution
    modal_row <- which.max(t_vec)   # argmax of marginal row distribution
    overall_col_tie <- sum(p_vec == p_vec[modal_col]) > 1
    overall_row_tie <- sum(t_vec == t_vec[modal_row]) > 1

    mode_ties <- any(row_tie) || any(col_tie) ||
                 overall_col_tie || overall_row_tie

    # -- \u03bb(Y|X) ----------------------------------------------------------------
    # numerator = \u03a3_i max_j \u03c0_{ij} \u2212 max_j \u03c0_{+j}
    # denominator = 1 \u2212 max_j \u03c0_{+j}
    numer_row <- sum(row_max) - max(p_vec)
    denom_row <- 1 - max(p_vec)
    lambda_row <- if (abs(denom_row) < .Machine$double.eps) NA_real_
                  else numer_row / denom_row

    # -- \u03bb(X|Y) ----------------------------------------------------------------
    numer_col <- sum(col_max) - max(t_vec)
    denom_col <- 1 - max(t_vec)
    lambda_col <- if (abs(denom_col) < .Machine$double.eps) NA_real_
                  else numer_col / denom_col

    # -- \u03bb_sym -----------------------------------------------------------------
    numer_sym <- sum(row_max) + sum(col_max) - max(p_vec) - max(t_vec)
    denom_sym <- 2 - max(p_vec) - max(t_vec)
    lambda_sym <- if (abs(denom_sym) < .Machine$double.eps) NA_real_
                  else numer_sym / denom_sym

    lambda <- switch(direction,
        row = lambda_row, col = lambda_col, sym = lambda_sym)

    # -- Gradient (mode assumed unique; ties \u2192 NAs handled upstream) -----------
    dphi <- rep(NA_real_, K2)
    if (!mode_ties && !is.na(lambda)) {
        dphi <- numeric(K2)
        if (direction == "row") {
            # \u2202\u03bb/\u2202\u03c0_{ij}: non-zero for cells in the modal column per row,
            # and for cells in the overall modal column
            mc <- modal_col   # index of max p_vec
            for (i in seq_len(r)) {
                m <- row_modes[i]
                # d(row_max[i])/d(\u03c0_{im}) = 1; d(row_max[i])/d(\u03c0_{ij\u2260m}) = 0
                idx_m  <- (i - 1L) * C + m
                # d(lambda)/d(pi_{im}) = 1/denom_row
                dphi[idx_m]  <- dphi[idx_m]  + 1 / denom_row
            }
            # Modal column: d(lambda)/d(max(p_vec)) = -(1 - lambda)/denom_row.
            # [0.32.4] B-119. lambda/denom was subtracted twice until 0.32.3.
            for (i in seq_len(r)) {
                idx_mc <- (i - 1L) * C + mc
                dphi[idx_mc] <- dphi[idx_mc] -
                    1 / denom_row + lambda_row / denom_row
            }
        } else if (direction == "col") {
            mr <- modal_row
            for (j in seq_len(C)) {
                m <- col_modes[j]
                idx_m  <- (m - 1L) * C + j
                dphi[idx_m]  <- dphi[idx_m]  + 1 / denom_col
            }
            for (j in seq_len(C)) {
                idx_mr <- (mr - 1L) * C + j
                dphi[idx_mr] <- dphi[idx_mr] -
                    1 / denom_col + lambda_col / denom_col
            }
        } else {
            # [0.32.5] B-123. Symmetric lambda had no gradient, so its SE came out
            # as exactly 0 and its interval had zero width whenever the modes
            # were unique.
            G <- matrix(0, r, C)
            G[cbind(seq_len(r), row_modes)] <- 1
            G[cbind(col_modes, seq_len(C))] <- G[cbind(col_modes, seq_len(C))] + 1
            G[, modal_col] <- G[, modal_col] - (1 - lambda_sym)
            G[modal_row, ] <- G[modal_row, ] - (1 - lambda_sym)
            dphi <- c(t(G)) / denom_sym
        }
    }

    list(lambda = lambda, dphi = dphi, mode_ties = mode_ties,
         lambda_row = lambda_row, lambda_col = lambda_col,
         lambda_sym = lambda_sym,
         row_modes = row_modes, col_modes = col_modes,
         modal_row = modal_row, modal_col = modal_col)
}

#' Fit a Goodman-Kruskal \u03bb inference object
#'
#' @param data      Data frame (Format A) or NULL
#' @param row_var   Column name for X (row variable)
#' @param col_var   Column name for Y (column variable)
#' @param tab       r\u00d7c contingency table (Format B) or NULL
#' @param n         Sample size (for proportion tab input)
#' @param alpha     Significance level (default 0.05)
#' @param method    "simple" | "bootstrap"
#' @param transform Variance-stabilising transform for CI construction.
#'   \code{"auto"} (default) selects \code{"atanh"} for measures bounded on
#'   minus-1 to 1 and \code{"logit"} for measures bounded on 0 to 1.
#'   \code{"none"} produces raw-scale symmetric CIs.
#' @param direction "row" (\u03bb(Y|X)) | "col" (\u03bb(X|Y)) | "sym" (symmetric)
#' @param ha        Alternative hypothesis direction
#' @param w         Observation weights (Format A only)
#' @param n_boot    Bootstrap resamples (default 2000)
#' @return A \code{corr_fit} object with measure = "gk_lambda"
#' @export
corr_gk_lambda <- function(data      = NULL,
                            row_var   = NULL,
                            col_var   = NULL,
                            tab       = NULL,
                            n         = NULL,
                            alpha     = 0.05,
                            method    = c("auto","delta","bootstrap"),
                            transform   = c("auto","atanh","logit","none"),
                            direction = c("row","col","sym"),
                            ha        = c("two-sided","greater","less"),
                            w         = NULL,
                            n_boot    = 500L,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    .check_retired_method(method, "corr_gk()")
    method    <- match.arg(method)
    # [0.31.31] OPEN-12: "auto" was declared and never resolved, leaving .method = "auto" and .se = NA.
    # delta is the analytic default, with an internal bootstrap fallback when the closed form degenerates (reported as delta_boot_fallback).
    if (identical(method, "auto")) method <- "delta"
    transform   <- match.arg(transform)
    direction <- match.arg(direction)
    ha        <- match.arg(ha)

    inp <- .parse_nominal_input(data, row_var, col_var, tab, n, w)
    prMat <- inp$prMat;  prVec <- c(t(prMat))
    N_eff <- inp$N_eff;  N <- inp$N

    lres   <- .gk_lambda(prMat, direction)
    lambda <- lres$lambda
    sigma  <- varMat(prVec)

    # -- SE --------------------------------------------------------------------
    se <- NA_real_
    if (method == "delta" && !lres$mode_ties && !is.null(lres$dphi) &&
        !any(is.na(lres$dphi))) {
        V_simple <- as.vector(t(lres$dphi) %*% sigma %*% lres$dphi) / N_eff
        # [0.31.11] FIX: V_simple==0 is a genuine result (confirmed via
        # troubleshoot_gk_lambda_se.R against real DGP tables: strong
        # marginal skew + truth=0 makes the modal column never flip across
        # resamples at these n, so the delta-method variance really is 0),
        # not a computation failure -- previously collapsed to NA here,
        # discarding a correct answer before it ever reached the CI step.
        se <- if (V_simple >= 0) sqrt(V_simple) else NA_real_
    }

    if (method == "bootstrap" || (method == "delta" && is.na(se))) {
        # Bootstrap fallback: used when mode_ties or gradient unavailable.
        # Supports both raw data (Format A) and table input (Format B).
        if (inp$has_df) {
            rv <- data[[row_var]];  cv <- data[[col_var]]
            # Use at least 500 resamples; delta-method callers pass n_boot=0
        n_boot_eff <- max(as.integer(n_boot), 500L)
        boot_est <- replicate(n_boot_eff, {
                idx <- sample(N, replace = TRUE)
                tryCatch({
                    pm <- table(as.character(rv[idx]),
                                as.character(cv[idx]))
                    pm <- as.matrix(pm) / sum(pm)
                    .gk_lambda(pm, direction)$lambda
                }, error = function(e) NA_real_)
            })
        } else {
            # Tab input: multinomial resampling (same pattern as corr_cramers_v)
            tab_counts <- round(prMat * N)
            pi_hat     <- as.vector(tab_counts) / sum(tab_counts)
            r_tab <- nrow(prMat);  c_tab <- ncol(prMat)
            # Use at least 500 resamples; delta-method callers pass n_boot=0
        n_boot_eff <- max(as.integer(n_boot), 500L)
        boot_est <- replicate(n_boot_eff, {
                new_counts <- as.integer(rmultinom(1L, N, pi_hat))
                new_tab    <- matrix(new_counts, r_tab, c_tab)
                tryCatch({
                    pm <- new_tab / sum(new_tab)
                    .gk_lambda(pm, direction)$lambda
                }, error = function(e) NA_real_)
            })
        }
        valid <- boot_est[!is.na(boot_est)]
        se    <- if (length(valid) > 1L) sd(valid) else NA_real_
        method <- if (method == "delta") "delta_boot_fallback" else "bootstrap"
        # [0.31.11] instrumentation for E_bootstrap_insuf classification
        n_boot_valid <- length(valid)
        n_boot_total <- length(boot_est)
    }

    # -- CI and p-value ---------------------------------------------------------
    # [0.31.11] FIX: `transform` was accepted and validated above but never
    # actually used here -- ci_bounds/.z_se/.z_transform were hardcoded to the
    # logit convention regardless of what the caller requested, so
    # transform="none" was silently a no-op (identical behavior to "logit").
    # This is exactly why the "prefer transform='none' near independence"
    # warning added earlier in this same version couldn't have worked in
    # practice. Now genuinely branches.
    use_logit <- transform != "none"
    if (use_logit) {
        ci_bounds <- .logit_ci_from_se(lambda, se, alpha)
        z_se <- if (!is.na(se) && !is.na(lambda) &&
                    lambda > .Machine$double.eps &&
                    lambda < 1 - .Machine$double.eps)
            se / (lambda * (1 - lambda)) else NA_real_
        z_transform_used <- "logit"
    } else {
        # Unconstrained Wald CI on the raw [0,1] scale, clipped to the support.
        # No transform is applied, so the "z_se" field (SE on the transformed
        # scale) is just se itself. [0.31.11] se==0 is a valid zero-width CI
        # at the point estimate (see .logit_ci_from_se fix above for why),
        # not a reason to discard the result as NA.
        ci_bounds <- if (!is.na(lambda) && !is.na(se) && se >= 0) {
            za2 <- qnorm(1 - alpha / 2)
            c(lower = max(0, lambda - za2 * se), upper = min(1, lambda + za2 * se))
        } else {
            c(lower = NA_real_, upper = NA_real_)
        }
        z_se <- se
        z_transform_used <- "none"
    }
    p_value   <- if (!is.na(lambda) && !is.na(se) && se > 0) {
        z <- lambda / se
        switch(ha,
            "two-sided" = 2 * pnorm(-abs(z)),
            "greater"   = pnorm(z, lower.tail = FALSE),
            "less"      = pnorm(z, lower.tail = TRUE))
    } else NA_real_

    # C1: lambda degenerate at 0 (always warn, direction-specific)
    if (!is.na(lambda) && abs(lambda) < 1e-12 && (is.null(se) || is.na(se) || se == 0))
        warning("GK lambda = 0 for direction = '", direction, "': ",
                "the modal prediction is identical across all conditioning ",
                "categories. CI is undefined (C1_lambda_degenerate).", call. = FALSE)

    # [0.31.11] G1 follow-up: logit's strictly-open (0,1) range can never
    # cover a point mass at exactly 0, and this measure's point estimate
    # concentrates tightly on 0 (rather than moving away from it) as n
    # grows whenever the true lambda is 0 -- so this is worse at large n,
    # not better. Same family as the gk_tau/theil_u logit-boundary finding;
    # extending the same "prefer transform='none' near independence"
    # guidance here explicitly, since it was previously only flagged for
    # gk_tau/theil_u. (Now that transform='none' is actually wired in above,
    # this warning's advice is genuinely actionable.)
    if (use_logit && !is.na(lambda) && lambda < 1e-8)
        warning("corr_gk_lambda: estimate is at or extremely near 0 under ",
                "transform='logit'. The logit CI cannot cover a point mass ",
                "at exactly 0 (this gets worse, not better, as n grows). ",
                "Consider transform='none' when the true association may ",
                "be at or near independence.", call. = FALSE)

    fit <- new_corr_fit(
        .estimate  = lambda,
        .measure   = "gk_lambda",
        .estimand  = direction,
        .method    = method,
        .n         = N,
        .n_eff     = N_eff,
        .alpha     = alpha,
        .se        = se,
        .z_se      = z_se,
        .z_transform  = z_transform_used,
        .p_value   = p_value,
        .ci_lower  = ci_bounds['lower'],
        .ci_upper  = ci_bounds['upper'],
        .pi_vec    = prVec,
        .sigma     = sigma,
        .if_obs    = .if_table(lres$dphi, inp$ri, inp$ci, inp$C, inp$w),
        .dphi      = if (!is.null(lres$dphi) && !any(is.na(lres$dphi)))
                         lres$dphi else NULL,
        .data_hash = inp$data_hash,
        .conf_mat  = inp$countMat
    )
    fit$.mode_ties    <- lres$mode_ties
    fit$.lambda_row   <- lres$lambda_row
    fit$.lambda_col   <- lres$lambda_col
    fit$.lambda_sym   <- lres$lambda_sym
    fit$.input_format <- if (inp$has_df) "A" else "B"
    # [0.31.11] G1 follow-up: expose bootstrap resample yield so
    # .diagnose_failure()'s E_bootstrap_insuf check can actually fire
    if (exists("n_boot_valid")) fit$.n_boot_valid <- n_boot_valid
    if (exists("n_boot_total")) fit$.n_boot       <- n_boot_total
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = NULL,
                           alpha_asm  = alpha_assumptions)
}


## == #3  Goodman-Kruskal \u03c4 (nominal) ==========================================

#' Compute GK \u03c4 and its delta-method gradient
#'
#' \u03c4(Y|X) = (P_e_marginal \u2212 P_e_conditional) / P_e_marginal
#' where P_e_marginal = 1 \u2212 \u03a3_j p_{+j}\u00b2  (error rate of marginal prediction)
#'       P_e_conditional = 1 \u2212 \u03a3_{ij} \u03c0_{ij}\u00b2/\u03c0_{i+}  (conditional error rate)
#'
#' IMPORTANT: This is Goodman-Kruskal \u03c4 for nominal (contingency table) data,
#' NOT Kendall's \u03c4 for ordinal data. They are entirely different measures.
#'
#' @param prMat     r\u00d7c proportion matrix
#' @param direction "row" (\u03c4(Y|X)) | "col" (\u03c4(X|Y))
#' @return Named list: tau, dphi (K\u00b2-gradient)
#' @noRd
.gk_tau_nominal <- function(prMat, direction = "row") {
    r  <- nrow(prMat);  C <- ncol(prMat)
    K2 <- r * C
    t_vec <- rowSums(prMat)
    p_vec <- colSums(prMat)

    if (direction == "col") {
        # \u03c4(X|Y): transpose roles
        res <- .gk_tau_nominal(t(prMat), "row")
        # [0.32.5] B-124. res$dphi is row-major over the C x r transpose, so it is
        # column-major over the r x C table. Until 0.32.4 it was reshaped as C x r,
        # which put the values in the wrong cells.
        if (!is.null(res$dphi)) res$dphi <- c(t(matrix(res$dphi, r, C)))
        return(res)
    }

    # -- \u03c4(Y|X) ----------------------------------------------------------------
    # P_e_marg = 1 \u2212 \u03a3_j p_{+j}\u00b2
    P_e_marg <- 1 - sum(p_vec^2)

    # P_e_cond = \u03a3_i [1 \u2212 \u03a3_j (\u03c0_{ij}/\u03c0_{i+})\u00b2] \u00b7 \u03c0_{i+}
    #          = \u03a3_i \u03c0_{i+} \u2212 \u03a3_{ij} \u03c0_{ij}\u00b2/\u03c0_{i+}
    #          = 1 \u2212 \u03a3_{ij} \u03c0_{ij}\u00b2/\u03c0_{i+}
    eps <- .Machine$double.eps
    P_e_cond <- 1 - sum(ifelse(t_vec < eps, 0,
                               rowSums(prMat^2) / t_vec))

    if (abs(P_e_marg) < eps) {
        return(list(tau = NA_real_, dphi = NULL))
    }

    tau <- (P_e_marg - P_e_cond) / P_e_marg

    # -- Gradient \u2202\u03c4/\u2202\u03c0_{kl} --------------------------------------------------
    # \u03c4 = (\u03a3_{ij} \u03c0_{ij}\u00b2/\u03c0_{i+} \u2212 \u03a3_j p_{+j}\u00b2) / P_e_marg
    # Let F = \u03a3_{ij} \u03c0_{ij}\u00b2/\u03c0_{i+} \u2212 \u03a3_j p_{+j}\u00b2,  G = P_e_marg = 1 \u2212 \u03a3 p_{+j}\u00b2
    # \u03c4 = F / G
    # \u2202F/\u2202\u03c0_{kl} = 2\u03c0_{kl}/\u03c0_{k+} \u2212 (\u03c0_{kl}/\u03c0_{k+})\u00b2 \u00b7 ... chain rule on \u03c0_{k+}
    #            + (\u03a3_j \u03c0_{kj}\u00b2/\u03c0_{k+}\u00b2) \u00b7 (\u22121)  [from \u2202\u03c0_{k+}/\u2202\u03c0_{kl} = 1]
    #            \u2212 2p_{+l}  [from \u2202(\u03a3 p_{+j}\u00b2)/\u2202\u03c0_{kl} = 2p_{+l}]
    # Simplified: \u2202F/\u2202\u03c0_{kl} = 2\u03c0_{kl}/\u03c0_{k+} \u2212 (\u03a3_j \u03c0_{kj}\u00b2/\u03c0_{k+}\u00b2) \u2212 2p_{+l}
    # \u2202G/\u2202\u03c0_{kl} = \u22122p_{+l}
    # \u2202\u03c4/\u2202\u03c0_{kl} = [\u2202F/\u2202\u03c0_{kl}\u00b7G \u2212 F\u00b7\u2202G/\u2202\u03c0_{kl}] / G\u00b2
    #            = [\u2202F/\u2202\u03c0_{kl} + 2p_{+l}\u00b7\u03c4] / G

    F_val <- sum(ifelse(t_vec < eps, 0, rowSums(prMat^2)/t_vec)) - sum(p_vec^2)
    G_val <- P_e_marg

    dphi <- numeric(K2)
    for (k in seq_len(r)) {
        if (t_vec[k] < eps) next
        row_sq_sum <- sum(prMat[k, ]^2)
        for (l in seq_len(C)) {
            dF_dkl <- 2 * prMat[k, l] / t_vec[k] -
                      row_sq_sum / t_vec[k]^2 -
                      2 * p_vec[l]
            dphi[(k - 1L) * C + l] <- (dF_dkl + 2 * p_vec[l] * tau) / G_val
        }
    }

    list(tau = tau, dphi = dphi)
}

#' Fit a Goodman-Kruskal \u03c4 (nominal) inference object
#'
#' @param data      Data frame (Format A) or NULL
#' @param row_var   Column name for X (row variable)
#' @param col_var   Column name for Y (column variable)
#' @param tab       r\u00d7c contingency table or NULL
#' @param n         Sample size (for proportion tab)
#' @param alpha     Significance level (default 0.05)
#' @param method    "simple" | "bootstrap"
#' @param direction "row" (\u03c4(Y|X)) | "col" (\u03c4(X|Y))
#' @param ha        Alternative hypothesis direction
#' @param w         Observation weights (Format A only)
#' @param n_boot    Bootstrap resamples (default 2000)
#' @return A \code{corr_fit} object with measure = "gk_tau"
#' @export
corr_gk_tau <- function(data      = NULL,
                         row_var   = NULL,
                         col_var   = NULL,
                         tab       = NULL,
                         n         = NULL,
                         alpha     = 0.05,
                         method    = c("auto","delta","bootstrap"),
                         transform = c("auto","atanh","logit","none"),
                         direction = c("row","col"),
                         ha        = c("two-sided","greater","less"),
                         w         = NULL,
                         n_boot    = 500L,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    method    <- match.arg(method)
    # [0.31.31] OPEN-12: "auto" was declared and never resolved, leaving .method = "auto" and .se = NA.
    # delta is the analytic default.
    if (identical(method, "auto")) method <- "delta"
    # [0.31.11] BUGFIX: this function never had a `transform` parameter at
    # all (unlike corr_gk_lambda, which does). The transform=="none" branch
    # added earlier this session referenced a bare `transform` name that
    # resolved to base R's transform() function instead of a real local
    # variable, throwing "comparison (!=) is possible only for atomic and
    # list types" on every single call. Caught via off-cluster testing
    # against the actual function (not a synthetic re-implementation) --
    # adding the parameter here, matching gk_lambda's pattern, is the fix.
    transform <- match.arg(transform)
    direction <- match.arg(direction)
    ha        <- match.arg(ha)

    inp <- .parse_nominal_input(data, row_var, col_var, tab, n, w)
    prMat <- inp$prMat;  prVec <- c(t(prMat))
    N_eff <- inp$N_eff;  N <- inp$N

    tres <- .gk_tau_nominal(prMat, direction)
    tau  <- tres$tau
    sigma <- varMat(prVec)

    se <- NA_real_
    if (method == "delta" && !is.null(tres$dphi)) {
        V_s <- as.vector(t(tres$dphi) %*% sigma %*% tres$dphi) / N_eff
        # [0.31.11] FIX: same as gk_lambda above -- V_s==0 is a genuine
        # zero-variance result, not a failure; don't collapse it to NA.
        se  <- if (V_s >= 0) sqrt(V_s) else NA_real_
    } else if (method == "bootstrap") {
        # [0.31.12] FIX: previously this branch only warned and left se=NA
        # for tab input, unlike gk_lambda (which has real multinomial
        # resampling for tab input) or theil_u (which silently redirects to
        # delta method). This meant EVERY bootstrap-method gk_tau cell in
        # the simulation harness -- which always calls with tab input, never
        # raw data -- had invalid_rate=1 deterministically. Traced directly
        # (not guessed) via the persistent H_unknown/invalid_rate=1 pattern
        # surviving multiple rounds of the ci.corr_fit()/recompute_ci()
        # fixes, which correctly stopped it from crashing but could never
        # have fixed it, since the real problem was upstream of those paths
        # entirely -- se was never being computed in the first place.
        # Ported gk_lambda's tab-input multinomial resampling here.
        if (inp$has_df) {
            rv <- data[[row_var]];  cv <- data[[col_var]]
            n_boot_eff <- max(as.integer(n_boot), 500L)
            boot_est <- replicate(n_boot_eff, {
                idx <- sample(N, replace = TRUE)
                tryCatch({
                    pm <- table(as.character(rv[idx]),
                                as.character(cv[idx]))
                    .gk_tau_nominal(as.matrix(pm)/sum(pm), direction)$tau
                }, error = function(e) NA_real_)
            })
        } else {
            # Tab input: multinomial resampling (same pattern as gk_lambda/cramers_v)
            tab_counts <- round(prMat * N)
            pi_hat     <- as.vector(tab_counts) / sum(tab_counts)
            r_tab <- nrow(prMat);  c_tab <- ncol(prMat)
            n_boot_eff <- max(as.integer(n_boot), 500L)
            boot_est <- replicate(n_boot_eff, {
                new_counts <- as.integer(rmultinom(1L, N, pi_hat))
                new_tab    <- matrix(new_counts, r_tab, c_tab)
                tryCatch({
                    pm <- new_tab / sum(new_tab)
                    .gk_tau_nominal(pm, direction)$tau
                }, error = function(e) NA_real_)
            })
        }
        valid <- boot_est[!is.na(boot_est)]
        se    <- sd(valid)
        # [0.31.11] instrumentation for E_bootstrap_insuf classification
        n_boot_valid <- length(valid)
        n_boot_total <- length(boot_est)
    }

    # [0.31.11] FIX: same fix as gk_lambda above -- transform was validated
    # but never actually used; ci_bounds/.z_se/.z_transform were hardcoded to
    # the logit convention regardless of the caller's request.
    use_logit <- transform != "none"
    if (use_logit) {
        ci_bounds <- .logit_ci_from_se(tau, se, alpha)
        z_se <- if (!is.na(se) && !is.na(tau) &&
                    tau > .Machine$double.eps && tau < 1-.Machine$double.eps)
            se / (tau*(1-tau)) else NA_real_
        z_transform_used <- "logit"
    } else {
        ci_bounds <- if (!is.na(tau) && !is.na(se) && se >= 0) {
            za2 <- qnorm(1 - alpha / 2)
            c(lower = max(0, tau - za2 * se), upper = min(1, tau + za2 * se))
        } else {
            c(lower = NA_real_, upper = NA_real_)
        }
        z_se <- se
        z_transform_used <- "none"
    }
    p_value   <- if (!is.na(tau) && !is.na(se) && se > 0) {
        z <- tau / se
        switch(ha,
            "two-sided" = 2*pnorm(-abs(z)),
            "greater"   = pnorm(z, lower.tail=FALSE),
            "less"      = pnorm(z, lower.tail=TRUE))
    } else NA_real_

    fit <- new_corr_fit(
        .estimate  = tau,
        .measure   = "gk_tau",
        .estimand  = direction,
        .method    = method,
        .n         = N,
        .n_eff     = N_eff,
        .alpha     = alpha,
        .se        = se,
        .z_se      = z_se,
        .z_transform  = z_transform_used,
        .p_value   = p_value,
        .ci_lower  = ci_bounds['lower'],
        .ci_upper  = ci_bounds['upper'],
        .pi_vec    = prVec,
        .sigma     = sigma,
        .if_obs    = .if_table(tres$dphi, inp$ri, inp$ci, inp$C, inp$w),
        .dphi      = tres$dphi,
        .data_hash = inp$data_hash,
        .conf_mat  = inp$countMat
    )
    fit$.input_format <- if (inp$has_df) "A" else "B"
    # [0.31.11] G1 follow-up: expose bootstrap resample yield so
    # .diagnose_failure()'s E_bootstrap_insuf check can actually fire
    if (exists("n_boot_valid")) fit$.n_boot_valid <- n_boot_valid
    if (exists("n_boot_total")) fit$.n_boot       <- n_boot_total
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = NULL,
                           alpha_asm  = alpha_assumptions)
}


## == #4  Theil's U (uncertainty coefficient) ==================================

#' Compute Theil's U and its information-theoretic components
#'
#' U(Y|X) = I(X;Y) / H(Y)     [how much knowing X reduces uncertainty in Y]
#' U(X|Y) = I(X;Y) / H(X)     [how much knowing Y reduces uncertainty in X]
#' I(X;Y) = H(Y) \u2212 H(Y|X) = \u03a3_{ij} \u03c0_{ij} log(\u03c0_{ij}/(\u03c0_{i+}\u00b7\u03c0_{+j}))
#'
#' Note: 0/0 terms in the sum are defined as 0 (limit convention).
#'
#' @param prMat     r\u00d7c proportion matrix
#' @param direction "row" (U(Y|X)) | "col" (U(X|Y))
#' @return Named list: U, MI (mutual information), H_row, H_col, H_cond
#' @noRd
.theil_u <- function(prMat, direction = "row") {
    r  <- nrow(prMat);  C <- ncol(prMat)
    t_vec <- rowSums(prMat)
    p_vec <- colSums(prMat)
    eps   <- .Machine$double.eps

    # H(X), H(Y): marginal entropies
    H_row <- -sum(ifelse(t_vec < eps, 0, t_vec * log(t_vec)))
    H_col <- -sum(ifelse(p_vec < eps, 0, p_vec * log(p_vec)))

    # H(Y|X): conditional entropy
    H_cond_col_given_row <- -sum(
        ifelse(prMat < eps | outer(t_vec, rep(1,C)) < eps, 0,
               prMat * log(prMat / outer(t_vec, rep(1,C)))))

    # I(X;Y) = H(Y) \u2212 H(Y|X)
    MI <- H_col - H_cond_col_given_row

    U_row <- if (H_col < eps) NA_real_ else MI / H_col   # U(Y|X)

    # U(X|Y) by symmetry
    H_cond_row_given_col <- -sum(
        ifelse(prMat < eps | outer(rep(1,r), p_vec) < eps, 0,
               prMat * log(prMat / outer(rep(1,r), p_vec))))
    MI_sym <- H_row - H_cond_row_given_col   # should equal MI
    U_col  <- if (H_row < eps) NA_real_ else MI_sym / H_row   # U(X|Y)

    U <- switch(direction, row = U_row, col = U_col)
    list(U = U, U_row = U_row, U_col = U_col,
         MI = MI, H_row = H_row, H_col = H_col,
         H_cond = H_cond_col_given_row)
}

#' Fit a Theil's U inference object
#'
#' Theil's U has no simple closed-form delta-method SE because the entropy
#' gradient involves log ratios that can be numerically unstable near zero
#' cells. Bootstrap is the primary inference method; a delta-method option
#' is provided for large samples as a fast alternative.
#'
#' @param data      Data frame (Format A) or NULL
#' @param row_var   Column name for X (row variable)
#' @param col_var   Column name for Y (column variable)
#' @param tab       r\u00d7c contingency table or NULL
#' @param n         Sample size (for proportion tab)
#' @param alpha     Significance level (default 0.05)
#' @param method    "bootstrap" | "simple" (delta method, use with caution)
#' @param direction "row" (U(Y|X)) | "col" (U(X|Y))
#' @param ha        Alternative hypothesis direction
#' @param w         Observation weights (Format A only)
#' @param n_boot    Bootstrap resamples (default 2000)
#' @return A \code{corr_fit} object with measure = "theil_u"
#' @export
corr_theil_u <- function(data      = NULL,
                          row_var   = NULL,
                          col_var   = NULL,
                          tab       = NULL,
                          n         = NULL,
                          alpha     = 0.05,
                          method    = c("auto","delta","bootstrap"),
                          transform = c("auto","atanh","logit","none"),
                          direction = c("row","col"),
                          ha        = c("two-sided","greater","less"),
                          w         = NULL,
                          n_boot    = 500L,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    # [0.31.11] BUGFIX: same issue as corr_gk_tau above -- this function
    # never had a `transform` parameter; the earlier transform=="none"
    # branch referenced base R's transform() function instead of a real
    # variable, crashing every call with "comparison (!=) is possible only
    # for atomic and list types". This was the actual, full explanation for
    # theil_u's near-total H_error rate after resubmission -- not an
    # NFS/node issue for this measure specifically.
    transform <- match.arg(transform)
    method    <- match.arg(method)
    # [0.31.31] OPEN-12: "auto" was declared and never resolved, leaving .method = "auto" and .se = NA.
    # delta is the analytic default; bootstrap requires raw data and falls back to delta for tab input.
    if (identical(method, "auto")) method <- "delta"
    direction <- match.arg(direction)
    ha        <- match.arg(ha)

    inp <- .parse_nominal_input(data, row_var, col_var, tab, n, w)
    prMat <- inp$prMat;  prVec <- c(t(prMat))
    N_eff <- inp$N_eff;  N <- inp$N

    ures <- .theil_u(prMat, direction)
    U    <- ures$U
    sigma <- varMat(prVec)

    se <- NA_real_
    if (method == "bootstrap") {
        if (!inp$has_df) {
            warning("corr_theil_u: bootstrap not available for tab input; ",
                    "falling back to delta method.", call. = FALSE)
            method <- "delta"
        } else {
            rv <- data[[row_var]];  cv <- data[[col_var]]
            # Use at least 500 resamples; delta-method callers pass n_boot=0
        n_boot_eff <- max(as.integer(n_boot), 500L)
        boot_est <- replicate(n_boot_eff, {
                idx <- sample(N, replace = TRUE)
                tryCatch({
                    pm <- table(as.character(rv[idx]),
                                as.character(cv[idx]))
                    .theil_u(as.matrix(pm)/sum(pm), direction)$U
                }, error = function(e) NA_real_)
            })
            valid <- boot_est[!is.na(boot_est)]
            se    <- sd(valid)
            # [0.31.11] instrumentation for E_bootstrap_insuf classification
            n_boot_valid <- length(valid)
            n_boot_total <- length(boot_est)
        }
    }

    if (method == "delta") {
        # Delta-method gradient for U(Y|X) = MI / H(Y)
        # \u2202U/\u2202\u03c0_{kl}: derived from \u2202MI/\u2202\u03c0_{kl} and \u2202H(Y)/\u2202\u03c0_{kl}
        # \u2202H(Y)/\u2202\u03c0_{kl} = \u2212(log(p_{+l}) + 1)  [via \u2202p_{+l}/\u2202\u03c0_{kl} = 1]
        # \u2202MI/\u2202\u03c0_{kl}  = log(\u03c0_{kl}/(\u03c0_{k+}\u00b7\u03c0_{+l})) + 1
        #               \u2212 \u03a3_j (\u03c0_{kj}/\u03c0_{k+}) \u00b7 log(\u03c0_{kj}/\u03c0_{k+})  [via chain rule]
        #    simplified: = log(\u03c0_{kl}) \u2212 log(\u03c0_{k+}) \u2212 log(\u03c0_{+l}) + H(Y|X=k)/1
        # \u2202U/\u2202\u03c0_{kl}   = [\u2202MI\u00b7H(Y) \u2212 MI\u00b7\u2202H(Y)] / H(Y)\u00b2
        eps2 <- .Machine$double.eps
        t_v  <- rowSums(prMat);  p_v <- colSums(prMat)
        H_Y  <- ures$H_col;  MI  <- ures$MI
        r2   <- nrow(prMat);  C2 <- ncol(prMat)
        dphi <- numeric(r2 * C2)
        for (k in seq_len(r2)) {
            for (l in seq_len(C2)) {
                pi_kl  <- prMat[k, l]
                pi_kp  <- t_v[k];  pi_pl <- p_v[l]
                if (pi_kl < eps2 || pi_kp < eps2) next
                dMI <- log(pi_kl) - log(pi_kp) - log(max(pi_pl, eps2))
                dHY <- -(log(max(pi_pl, eps2)) + 1)
                if (direction == "row" && H_Y > eps2)
                    dphi[(k-1L)*C2 + l] <- (dMI * H_Y - MI * dHY) / H_Y^2
                else if (direction == "col") {
                    H_X <- ures$H_row
                    dMI_col <- log(pi_kl) - log(max(pi_pl, eps2)) - log(pi_kp)
                    dHX <- -(log(max(pi_kp, eps2)) + 1)
                    if (H_X > eps2)
                        dphi[(k-1L)*C2 + l] <- (dMI_col*H_X - MI*dHX) / H_X^2
                }
            }
        }
        V_s <- as.vector(t(dphi) %*% sigma %*% dphi) / N_eff
        # [0.31.11] FIX: same as gk_lambda/gk_tau above -- V_s==0 is a
        # genuine zero-variance result, not a failure; don't collapse it to NA.
        se  <- if (V_s >= 0) sqrt(V_s) else NA_real_
    } else {
        dphi <- NULL
    }

    # [0.31.11] FIX: same fix as gk_lambda/gk_tau above -- transform was
    # validated but never actually used; ci_bounds/.z_se/.z_transform were
    # hardcoded to the logit convention regardless of the caller's request.
    use_logit <- transform != "none"
    if (use_logit) {
        ci_bounds <- .logit_ci_from_se(U, se, alpha)
        z_se <- if (!is.na(se) && !is.na(U) &&
                    U > .Machine$double.eps && U < 1-.Machine$double.eps)
            se / (U*(1-U)) else NA_real_
        z_transform_used <- "logit"
    } else {
        ci_bounds <- if (!is.na(U) && !is.na(se) && se >= 0) {
            za2 <- qnorm(1 - alpha / 2)
            c(lower = max(0, U - za2 * se), upper = min(1, U + za2 * se))
        } else {
            c(lower = NA_real_, upper = NA_real_)
        }
        z_se <- se
        z_transform_used <- "none"
    }
    p_value   <- if (!is.na(U) && !is.na(se) && se > 0) {
        z <- U / se
        switch(ha,
            "two-sided" = 2*pnorm(-abs(z)),
            "greater"   = pnorm(z, lower.tail=FALSE),
            "less"      = pnorm(z, lower.tail=TRUE))
    } else NA_real_

    fit <- new_corr_fit(
        .estimate  = U,
        .measure   = "theil_u",
        .estimand  = direction,
        .method    = method,
        .n         = N,
        .n_eff     = N_eff,
        .alpha     = alpha,
        .se        = se,
        .z_se      = z_se,
        .z_transform  = z_transform_used,
        .p_value   = p_value,
        .ci_lower  = ci_bounds['lower'],
        .ci_upper  = ci_bounds['upper'],
        .pi_vec    = prVec,
        .sigma     = sigma,
        .if_obs    = if (exists("dphi"))
                         .if_table(dphi, inp$ri, inp$ci, inp$C, inp$w) else NULL,
        .dphi      = if (exists("dphi") && !is.null(dphi)) dphi else NULL,
        .data_hash = inp$data_hash,
        .conf_mat  = inp$countMat
    )
    fit$.MI           <- ures$MI
    fit$.H_row        <- ures$H_row
    fit$.H_col        <- ures$H_col
    fit$.U_row        <- ures$U_row
    fit$.U_col        <- ures$U_col
    fit$.input_format <- if (inp$has_df) "A" else "B"
    # [0.31.11] G1 follow-up: expose bootstrap resample yield so
    # .diagnose_failure()'s E_bootstrap_insuf check can actually fire
    if (exists("n_boot_valid")) fit$.n_boot_valid <- n_boot_valid
    if (exists("n_boot_total")) fit$.n_boot       <- n_boot_total
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = NULL,
                           alpha_asm  = alpha_assumptions)
}


## == End of corrInfer_gk.R (===========================================)
