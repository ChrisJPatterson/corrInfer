# Title:  corrInfer \u2014 Cram\u00e9r's V (nominal \u00d7 nominal)
# Session: 2.1
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-19
# -----------------------------------------------------------------------------
# Implements corr() dispatch for measure = "cramers_v".
#
# Estimands:
#   "V"         \u2014 standard Cram\u00e9r's V  =  sqrt(chi\u00b2 / (n \u00b7 min(r-1,c-1)))
#   "V_bc"      \u2014 bias-corrected V (Bergsma 2013 / Cram\u00e9r correction)
#
# Inference methods:
#   "simple"    \u2014 delta method on \u03c7\u00b2 cell probabilities; symmetric CI on V scale
#   "ncp"       \u2014 noncentrality parameter CI via pchisq/qchisq inversion
#                 (more accurate for small n and V near 0)
#   "bootstrap" \u2014 percentile bootstrap (requires raw data input)
#
# Key differences from MCC / Pearson r:
#   \u2022 V \u2208 [0, 1]; Fisher z (arctanh) does NOT apply
#   \u2022 V = 0 only when truly independent; one-sided testing is natural
#   \u2022 Bias-corrected V can be negative (Bergsma correction) \u2014 handled
#   \u2022 compare() on V uses delta method; no Zou (no Fisher z CI to combine)
#
# Source order:
#   source("corrInfer_core.R")
#   source("corrInfer_mcc.R")           # defines corr() \u2014 we override it here
#   source("corrInfer_inference.R")
#   source("corrInfer_power.R")
#   source("corrInfer_compare.R")
#   source("corrInfer_multicompare.R")
#   source("corrInfer_profile.R")
#   source("corrInfer_cramers_v.R")     # this file
#
# -- Sections -----------------------------------------------------------------
#   #1  Internal helpers      .cramers_v_from_tab, .cramers_v_bc, .cramers_v_grad
#   #2  Primary fitting       corr_cramers_v()
#   #3  Inference overrides   power.corr_fit (cramers_v), size.corr_fit
#   #4  ci.corr_fit override  ncp path for cramers_v
#   #5  corr() extension      updated dispatch
#   #6  Backward compat       cramer_v() alias
# -----------------------------------------------------------------------------


## == #1  Internal helpers ======================================================

#' Compute Cram\u00e9r's V and its components from a proportion matrix
#'
#' @param prMat  r\u00d7c proportion matrix (sums to 1)
#' @return Named list: V, phi2 (raw phi\u00b2), chi2_pop (population chi\u00b2),
#'         r, c, min_dim (min(r-1,c-1)), t_vec (row marginals), p_vec (col marginals)
#' @noRd
.cramers_v_from_tab <- function(prMat) {
    r    <- nrow(prMat);  C <- ncol(prMat)
    t_vec <- rowSums(prMat);  p_vec <- colSums(prMat)
    # Population chi\u00b2 = n\u00b7phi\u00b2 = \u03a3 (p_ij - t_i\u00b7p_j)\u00b2 / (t_i\u00b7p_j)
    # For proportions: chi2_pop = \u03a3 (\u03c0_ij - \u03c0_i+\u00b7\u03c0_+j)\u00b2 / (\u03c0_i+\u00b7\u03c0_+j)
    outer_tp <- outer(t_vec, p_vec)
    zero_mask <- outer_tp < .Machine$double.eps
    chi2_pop  <- sum(ifelse(zero_mask, 0,
                            (prMat - outer_tp)^2 / outer_tp))
    min_dim <- min(r - 1L, C - 1L)
    phi2    <- chi2_pop            # phi\u00b2 = chi2_pop (in proportion space)
    V       <- if (min_dim > 0) sqrt(phi2 / min_dim) else NA_real_
    list(V = V, phi2 = phi2, chi2_pop = chi2_pop,
         r = r, C = C, min_dim = min_dim,
         t_vec = t_vec, p_vec = p_vec)
}

#' Bias-corrected Cram\u00e9r's V (Bergsma 2013 / Cram\u00e9r correction)
#'
#' V_bc = sqrt(max(0, phi\u00b2_bc / min_bc))
#' where phi\u00b2_bc = phi\u00b2 - (df_phi \u00b7 (1/(n-1)))
#'       min_bc  = min_dim - df_phi / (n-1)
#'       df_phi  = (r-1)(c-1)
#'
#' V_bc can be slightly negative before the max(0,...) floor \u2014 this is
#' expected and the floor is applied before returning.
#'
#' @param phi2    phi\u00b2 statistic (population chi\u00b2)
#' @param r, C   Dimensions of the table
#' @param n       Sample size
#' @return Scalar V_bc \u2208 (0, 1) (or NA if degenerate)
#' @noRd
.cramers_v_bc <- function(phi2, r, C, n) {
    if (n <= 1L) return(NA_real_)
    min_dim <- min(r - 1L, C - 1L)
    df      <- (r - 1L) * (C - 1L)
    phi2_bc <- phi2   - df / (n - 1)
    min_bc  <- min_dim - df / (n - 1)   # = min_dim \u00b7 (1 - (r-1)(c-1)/(n-1)/min_dim)
    if (min_bc <= 0) return(NA_real_)
    sqrt(max(0, phi2_bc / min_bc))
}

#' Delta-method gradient of Cram\u00e9r's V w.r.t. the K\u00b2-cell probability vector
#'
#' V = sqrt(phi\u00b2 / min_dim)
#' phi\u00b2 = \u03a3_{ij} (\u03c0_{ij} - \u03c0_{i+}\u00b7\u03c0_{+j})\u00b2 / (\u03c0_{i+}\u00b7\u03c0_{+j})
#'
#' Gradient via Pearce's expansion of d(chi^2/n)/d(pi_kl);
#' see source code for the full expression.
#'
#' @param prMat   r\u00d7c proportion matrix
#' @param vres    Output of .cramers_v_from_tab()
#' @return rc-vector (row-major, c(t(prMat)) order) of partial derivatives
#' @noRd
.cramers_v_grad <- function(prMat, vres) {
    r     <- vres$r;    C     <- vres$C
    t_vec <- vres$t_vec;  p_vec <- vres$p_vec
    V     <- vres$V;    min_dim <- vres$min_dim

    rc <- r * C
    if (is.na(V) || V < .Machine$double.eps || min_dim == 0)
        return(rep(0, rc))

    outer_tp <- outer(t_vec, p_vec)
    resid    <- prMat - outer_tp      # r\u00d7c: \u03c0_{ij} - t_i\u00b7p_j
    # Pearce's chi\u00b2 gradient: d(phi\u00b2)/d(\u03c0_{kl})
    # = 2\u00b7resid_{kl}/outer_tp_{kl}
    # - sum_j resid_{kj}\u00b2/outer_tp_{kj}\u00b2 \u00b7 p_l   (col-marginal correction)
    # - sum_i resid_{il}\u00b2/outer_tp_{il}\u00b2 \u00b7 t_k   (row-marginal correction)
    quotient  <- ifelse(outer_tp < .Machine$double.eps, 0,
                        resid / outer_tp)           # r\u00d7c
    quotient2 <- ifelse(outer_tp < .Machine$double.eps, 0,
                        resid^2 / outer_tp^2)       # r\u00d7c

    # row_correction[k]: sum_j quotient2[k,j] * p_j  for each k
    row_corr <- quotient2 %*% p_vec      # r\u00d71

    # col_correction[l]: sum_i quotient2[i,l] * t_i  for each l
    col_corr <- t(quotient2) %*% t_vec   # C\u00d71

    dphi2 <- matrix(0, r, C)
    for (k in seq_len(r)) {
        for (l in seq_len(C)) {
            dphi2[k, l] <- 2 * quotient[k, l] -
                           row_corr[k] * p_vec[l] -
                           col_corr[l] * t_vec[k]
        }
    }

    # Chain rule: dV/dpi = dphi2/dpi / (2\u00b7V\u00b7min_dim)
    dV <- dphi2 / (2 * V * min_dim)
    c(t(dV))   # row-major vector: cell (k,l) \u2192 index (k-1)*C + l
}


## == #2  Primary fitting function ==============================================

#' Fit a Cram\u00e9r's V inference object
#'
#' Estimates Cram\u00e9r's V (standard and/or bias-corrected) from a contingency
#' table, computes SE via the delta method or noncentrality parameter CI,
#' and stores sufficient statistics for downstream inference.
#'
#' @param data       Data frame with row and column variables (Format A)
#' @param row_var    Column name of the row (X) variable
#' @param col_var    Column name of the column (Y) variable
#' @param tab        Integer r\u00d7c contingency table (Format B)
#' @param n          Sample size; required if tab contains proportions
#' @param alpha      Significance level (default 0.05)
#' @param method     "auto" (default), "delta", "ncp", or "bootstrap""ncp" (noncentrality CI) |
#'                   "bootstrap" (raw data only)
#' @param transform Variance-stabilising transform for CI construction.
#'   \code{"auto"} (default) selects \code{"atanh"} for measures bounded on
#'   minus-1 to 1 and \code{"logit"} for measures bounded on 0 to 1.
#'   \code{"none"} produces raw-scale symmetric CIs.
#' @param estimand   "V" (standard) | "V_bc" (bias-corrected)
#' @param ha         Alternative: "two-sided" | "greater" | "less"
#' @param w          Observation weights (Format A only)
#' @param n_boot     Bootstrap resamples when method = "bootstrap"
#' @return A \code{corr_fit} object with measure = "cramers_v"
#' @export
#' Bootstrap CI for corr_cramers_v via multinomial resampling from a table
#' @noRd
.bootstrap_cramers_v_tab <- function(tab, N, estimand, n_boot,
                                      transform_eff = "none") {
    pi_hat <- as.vector(tab) / N
    r      <- nrow(tab); cc <- ncol(tab)
    minrc  <- min(r - 1L, cc - 1L)

    boot_est <- replicate(as.integer(n_boot), {
        new_counts <- as.integer(rmultinom(1L, N, pi_hat))
        new_tab    <- matrix(new_counts, r, cc)
        n_new      <- sum(new_tab)
        if (n_new == 0L) return(NA_real_)
        tryCatch({
            chi2 <- suppressWarnings(chisq.test(new_tab, correct = FALSE)$statistic)
            # [0.31.13] FIX: previously computed V_hat = sqrt(chi2/(n_new*minrc))
            # FIRST, then for V_bc did
            # sqrt(max(0, V_hat^2 - df/(n_new-1)) / minrc) -- this subtracts the
            # bias term from V_hat^2 = phi2/minrc (already divided by minrc
            # once), then divides by minrc AGAIN. Confirmed via direct
            # comparison against .cramers_v_bc() (the correct implementation,
            # used elsewhere in this file for the delta method): on identical
            # inputs (phi2=0.15, r=cc=3, n=500), the old formula gave 0.183
            # vs the correct 0.267 -- a systematic ~31% underestimate baked
            # into every single bootstrap resample, which is exactly why this
            # never improved with more n or more resamples: the same wrong
            # formula was applied identically every time. Now calls the
            # already-correct function directly instead of reimplementing it.
            phi2 <- chi2 / n_new
            V_hat <- sqrt(phi2 / minrc)
            if (estimand == "V_bc") {
                V_hat <- .cramers_v_bc(phi2, r, cc, n_new) %||% NA_real_
            }
            unname(V_hat)
        }, error = function(e) NA_real_)
    })

    valid <- boot_est[!is.na(boot_est)]
    if (length(valid) < n_boot * 0.5)
        warning("Bootstrap (tab): ", as.integer(n_boot) - length(valid),
                " of ", n_boot, " resamples returned NA.", call. = FALSE)

    eps <- .Machine$double.eps^0.5
    ci  <- if (length(valid) < 2L) {
        list(lower = NA_real_, upper = NA_real_)
    } else if (transform_eff == "atanh") {
        zv <- atanh(pmin(pmax(valid, eps), 1 - eps))
        list(lower = tanh(quantile(zv, 0.025, names = FALSE)),
             upper = tanh(quantile(zv, 0.975, names = FALSE)))
    } else if (transform_eff == "logit") {
        lv <- log(pmax(valid, eps) / pmax(1 - pmax(valid, eps), eps))
        list(lower = 1/(1 + exp(-quantile(lv, 0.025, names = FALSE))),
             upper = 1/(1 + exp(-quantile(lv, 0.975, names = FALSE))))
    } else {
        list(lower = quantile(valid, 0.025, names = FALSE),
             upper = quantile(valid, 0.975, names = FALSE))
    }
    list(SE = if (length(valid)>1L) sd(valid) else NA_real_,
         ci_lower = unname(ci$lower), ci_upper = unname(ci$upper),
         n_boot_valid = length(valid))
}

corr_cramers_v <- function(data     = NULL,
                            row_var  = NULL,
                            col_var  = NULL,
                            tab      = NULL,
                            n        = NULL,
                            alpha    = 0.05,
                            method   = c("auto","delta","ncp","bootstrap"),
                            transform   = c("auto","atanh","logit","none"),
                            estimand = c("V","V_bc"),
                            ha       = c("two-sided","greater","less"),
                            w        = NULL,
                            n_boot   = 2000L,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    .check_retired_method(method, "corr_cramers_v()")
    method   <- match.arg(method)
    # [0.31.31] OPEN-12: "auto" was declared and never resolved, leaving .method = "auto" and .se = NA.
    # delta is the analytic default; ncp inverts the noncentral chi-square for the interval and bootstrap resamples.
    if (identical(method, "auto")) method <- "delta"
    transform   <- match.arg(transform)
    estimand <- match.arg(estimand)
    ha       <- match.arg(ha)

    # -- Input parsing ---------------------------------------------------------
    has_df  <- !is.null(data)
    has_tab <- !is.null(tab)

    if (!has_df && !has_tab)
        stop("Supply 'data' (data frame) or 'tab' (contingency table).",
             call. = FALSE)
    if (has_df && has_tab)
        stop("Supply 'data' or 'tab', not both.", call. = FALSE)
    # Bootstrap with tab= input: route to multinomial resampler
    if (method == "bootstrap" && !has_df) {
        N             <- sum(tab)
        transform_eff <- if (transform == "atanh") "atanh"
                         else if (transform == "logit") "logit"
                         else "none"

        # Fix 0.25.7: compute point estimate from original tab before bootstrap
        .tab_mat  <- as.matrix(tab)
        .prMat_bt <- .tab_mat / sum(.tab_mat)
        .r_bt     <- nrow(.tab_mat); .C_bt <- ncol(.tab_mat)
        .vres_bt  <- .cramers_v_from_tab(.prMat_bt)
        .V_est_bt <- if (estimand == "V_bc")
            .cramers_v_bc(.vres_bt$phi2, .r_bt, .C_bt, round(N)) %||% NA_real_
        else
            .vres_bt$V

        fit <- new_corr_fit(.estimate = .V_est_bt, .measure = "cramers_v",
                            .estimand = estimand, .method = method,
                            .n = N, .alpha = alpha)
        bt <- .bootstrap_cramers_v_tab(
            tab           = tab,
            N             = N,
            estimand      = estimand,
            n_boot        = n_boot,
            transform_eff = transform_eff)
        fit$.se          <- bt$SE
        fit$.ci_lower    <- bt$ci_lower
        fit$.ci_upper    <- bt$ci_upper
        fit$.n_boot_valid <- as.integer(bt$n_boot_valid)
        # [0.31.19] OPEN-15. This early tab-input branch assembles its own
        # corr_fit and returns before the main assembly at the end of the
        # function, which is the only place .z_se/.z_transform were ever set.
        # A tab-input bootstrap fit therefore carried .z_se = NA AND
        # .z_transform = NA.
        #
        # Consequence: ci(scale = "logit") had nothing to re-derive from, and
        # .ci_with_transform() deliberately does not extend its missing-.z_se
        # fallback to "logit". So bootstrap/none and bootstrap/logit returned
        # identical intervals and the manifest enumerated one computation as
        # two strata -- the only transform-axis collision across all P.1-P.4.
        #
        # "logit" is hardcoded to match the main assembly below, which does
        # the same, so ci(scale=) behaves identically for delta and bootstrap.
        fit$.z_transform <- "logit"
        fit$.z_se        <- .se_to_z_se(bt$SE, .V_est_bt, "logit")
        return(.post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = NULL,
                           alpha_asm  = alpha_assumptions))
    }

    if (has_df) {
        if (is.null(row_var) || is.null(col_var))
            stop("'row_var' and 'col_var' column names required for data frame input.",
                 call. = FALSE)
        rv <- data[[row_var]];  cv <- data[[col_var]]
        if (is.null(rv)) stop("Column '", row_var, "' not found.", call. = FALSE)
        if (is.null(cv)) stop("Column '", col_var, "' not found.", call. = FALSE)
        w_use    <- w %||% rep(1, nrow(data))
        N        <- nrow(data)
        W        <- sum(w_use)
        weighted <- !isTRUE(all.equal(as.numeric(w_use), rep(1, N)))
        N_eff    <- if (weighted) W^2 / sum(w_use^2) else as.numeric(N)
        raw_tab  <- table(rv, cv)
        r        <- nrow(raw_tab);  C <- ncol(raw_tab)
        # Weighted contingency table
        if (weighted) {
            wt <- matrix(0, r, C,
                         dimnames = list(rownames(raw_tab), colnames(raw_tab)))
            rv_idx <- as.integer(factor(rv, levels = rownames(raw_tab)))
            cv_idx <- as.integer(factor(cv, levels = colnames(raw_tab)))
            for (i in seq_len(N)) wt[rv_idx[i], cv_idx[i]] <-
                wt[rv_idx[i], cv_idx[i]] + w_use[i]
            count_tab <- wt
        } else {
            count_tab <- as.matrix(raw_tab)
        }
        storage <- list(row_vec = as.integer(rv), col_vec = as.integer(cv),
                        w = w_use)
    } else {
        # Format B: count table
        if (!is.matrix(tab) && !is.table(tab))
            stop("'tab' must be a matrix or table.", call. = FALSE)
        count_tab <- as.matrix(tab)
        if (any(count_tab < 0))
            stop("'tab' must have non-negative entries.", call. = FALSE)
        N      <- if (!is.null(n)) as.integer(n) else as.integer(round(sum(count_tab)))
        N_eff  <- as.numeric(N)
        W      <- N_eff
        weighted <- FALSE
        r      <- nrow(count_tab);  C <- ncol(count_tab)
        storage <- list()
    }

    prMat <- count_tab / sum(count_tab)
    prVec <- c(t(prMat))    # row-major K\u00b2-vector

    # -- Point estimate ---------------------------------------------------------
    vres <- .cramers_v_from_tab(prMat)
    V_raw  <- vres$V
    V_bc   <- .cramers_v_bc(vres$phi2, r, C, round(N_eff))
    V_est  <- if (estimand == "V") V_raw else (V_bc %||% NA_real_)

    # -- Gradient (delta method) ------------------------------------------------
    dphi <- .cramers_v_grad(prMat, vres)   # rc-vector, \u2207V w.r.t. \u03c0

    # -- Multinomial covariance -------------------------------------------------
    sigma <- varMat(prVec)

    # -- Delta-method variance -------------------------------------------------
    scale_f   <- 1 / N_eff
    var_V     <- as.vector(t(dphi) %*% sigma %*% dphi) * scale_f
    se_simple <- if (var_V > 0) sqrt(var_V) else NA_real_

    # -- Logit-scale SE (primary CI path for [0,1]-bounded V) -----------------
    # logit(V) = log(V/(1-V)); by delta method: SE_logit = SE_V / (V*(1-V))
    # Back-transform via expit() = 1/(1+exp(-x)) keeps CI strictly in (0,1).
    # Undefined at V = 0 or V = 1 (boundary); falls back to simple SE.
    logit_se <- if (!is.na(se_simple) && !is.null(V_est) && !is.na(V_est) &&
                    V_est > .Machine$double.eps &&
                    V_est < 1 - .Machine$double.eps)
        se_simple / (V_est * (1 - V_est))
    else
        NA_real_

    # -- Initialise result fields -----------------------------------------------
    se       <- NA_real_;  z_se    <- NA_real_
    ci_lower <- NA_real_;  ci_upper <- NA_real_
    p_value  <- NA_real_
    data_hash <- NA_character_

    if (has_df) {
        data_hash <- .data_hash(N, as.integer(factor(as.character(rv))))
    }

    # -- Method branches --------------------------------------------------------
    if (!is.na(V_est)) {
        chi2_obs <- vres$chi2_pop * N_eff   # sample chi\u00b2 statistic
        df_chi   <- (r - 1L) * (C - 1L)

        if (method == "delta") {
            se <- se_simple
            if (!is.na(se) && se > 0) {
                za2 <- qnorm(1 - alpha / 2)
                # Prefer logit CI: maps to (-Inf, Inf), back-transforms to (0,1)
                # analytically. Avoids boundary clipping distortion.
                if (!is.na(logit_se) && logit_se > 0) {
                    logit_V  <- log(V_est / (1 - V_est))
                    ci_lower <- 1 / (1 + exp(-(logit_V - za2 * logit_se)))
                    ci_upper <- 1 / (1 + exp(-(logit_V + za2 * logit_se)))
                } else {
                    # Boundary fallback (V \u2248 0 or 1): symmetric clip
                    ci_lower <- max(0, V_est - za2 * se)
                    ci_upper <- min(1, V_est + za2 * se)
                }
                p_value  <- switch(ha,
                    # Test H0: V = 0 equivalent to chi\u00b2 test
                    "two-sided" = pchisq(chi2_obs, df_chi, lower.tail = FALSE),
                    "greater"   = pchisq(chi2_obs, df_chi, lower.tail = FALSE),
                    "less"      = pchisq(chi2_obs, df_chi, lower.tail = TRUE)
                )
            }

        } else if (method == "ncp") {
            # Noncentrality parameter CI:
            # For each chi2_obs and df, invert P(chi\u00b2(df, ncp) <= chi2_obs) = alpha
            # Upper bound for ncp: the value such that the chi\u00b2 would give p = alpha/2
            # Lower bound: the value such that p = 1 - alpha/2
            # We then convert ncp \u2192 V via V = sqrt(ncp / (n \u00b7 min_dim))
            se <- se_simple   # delta method SE stored regardless

            if (df_chi > 0 && N_eff > df_chi) {
                chi2_obs_val <- vres$chi2_pop * N_eff
                # ncp_lo: smallest ncp such that P(chi2 >= chi2_obs) = 1-alpha/2
                # \u2192 lower V bound. If chi2_obs is very small, ncp_lo = 0.
                f_lo <- function(ncp)
                    pchisq(chi2_obs_val, df_chi, ncp=ncp,
                           lower.tail=FALSE) - (1 - alpha/2)
                f_hi <- function(ncp)
                    pchisq(chi2_obs_val, df_chi, ncp=ncp,
                           lower.tail=FALSE) - alpha/2

                ncp_lo <- if (f_lo(0) >= 0) {
                    tryCatch(
                        uniroot(f_lo,
                                interval=c(0, chi2_obs_val*3 + 50),
                                tol=1e-8)$root,
                        error=function(e) 0)
                } else 0

                ncp_hi_upper <- max(chi2_obs_val * 10 + 500, 100)
                ncp_hi <- if (f_hi(0) >= 0) {
                    tryCatch(
                        uniroot(f_hi,
                                interval=c(0, ncp_hi_upper),
                                tol=1e-8)$root,
                        error=function(e) chi2_obs_val * 3)
                } else {
                    # chi2_obs is so extreme that even ncp=0 gives p < alpha/2
                    chi2_obs_val * 3
                }

                ci_lower <- max(0, sqrt(ncp_lo / (N_eff * vres$min_dim)))
                ci_upper <- min(1, sqrt(ncp_hi / (N_eff * vres$min_dim)))
            }
            p_value <- pchisq(chi2_obs, df_chi, lower.tail = FALSE)

        } else if (method == "bootstrap") {
            # Percentile bootstrap (raw data only)
            boot_est <- replicate(as.integer(n_boot), {
                idx <- sample(N, replace = TRUE)
                tryCatch({
                    prB <- table(rv[idx], cv[idx])
                    prB <- as.matrix(prB) / sum(prB)
                    v   <- .cramers_v_from_tab(prB)
                    if (estimand == "V") v$V
                    else .cramers_v_bc(v$phi2, r, C, N)
                }, error = function(e) NA_real_)
            })
            valid    <- boot_est[!is.na(boot_est)]
            se       <- sd(valid)
            ci_lower <- max(0, unname(quantile(valid, alpha / 2)))
            ci_upper <- min(1, unname(quantile(valid, 1 - alpha / 2)))
            p_value  <- pchisq(vres$chi2_pop * N_eff, (r-1L)*(C-1L),
                                lower.tail = FALSE)
        }
    }

    # -- Assemble corr_fit -----------------------------------------------------
    extra <- list(
        .chi2_pop    = vres$chi2_pop,   # phi\u00b2 (population chi\u00b2)
        .df_chi      = (r - 1L) * (C - 1L),
        .V_raw       = V_raw,           # standard V (always stored)
        .V_bc        = V_bc,            # bias-corrected V (always stored)
        .r_dim       = r,               # number of rows
        .c_dim       = C,               # number of columns
        .min_dim     = vres$min_dim,
        .input_format = if (has_df) "A" else "B"
    )

    fit <- new_corr_fit(
        .estimate   = V_est,
        .measure    = "cramers_v",
        .estimand   = estimand,
        .method     = method,
        .n          = N,
        .n_eff      = N_eff,
        .n_class    = NA_integer_,
        .alpha      = alpha,
        .se         = se,
        .z_se       = logit_se,
        .z_transform  = "logit",         # logit SE: SE_V / (V\u00b7(1-V)); role of z_se
        .p_value    = p_value,
        .ci_lower   = ci_lower,
        .ci_upper   = ci_upper,
        .pi_vec     = prVec,
        .sigma      = sigma,
        .dphi       = dphi,             # \u2207V w.r.t. \u03c0 (same name, different measure)
        .data_hash  = data_hash,
        .conf_mat   = count_tab
    )
    # Store extras
    for (nm in names(extra)) fit[[nm]] <- extra[[nm]]
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = NULL,
                           alpha_asm  = alpha_assumptions)
}


## == #3  Inference overrides ====================================================

#' Power for a Cram\u00e9r's V test (chi\u00b2 approximation)
#'
#' Uses the noncentral chi\u00b2 approximation:
#'   ncp = n \u00b7 phi\u00b2 = n \u00b7 V\u00b2 \u00b7 min_dim
#'   power = P(chi\u00b2(df, ncp) > chi\u00b2_{1-alpha, df})
#'
#' @noRd
power.corr_fit <- function(x, n = NULL, r0 = 0, r1 = NULL, alpha = NULL,
                            scale = NULL,
                            ha    = c("two-sided","greater","less"),
                            method_pwr = c("auto","delta","Hawkins","bootstrap"),
                            ...) {
    method_pwr <- match.arg(method_pwr)
    ha        <- match.arg(ha)
    alpha_use <- alpha %||% x$.alpha %||% 0.05
    r1_use    <- r1    %||% x$.estimate
    n_use     <- n     %||% x$.n

    # -- Cram\u00e9r's V: chi\u00b2 power ------------------------------------------------
    if (identical(x$.measure, "cramers_v")) {
        if (is.null(r1_use) || is.na(r1_use))
            stop("power(): provide r1 or a corr_fit with a valid V estimate.",
                 call. = FALSE)
        if (r1_use < 0 || r1_use > 1)
            stop("power(): V must be in [0, 1].", call. = FALSE)
        df   <- x$.df_chi %||% 1L
        ncp  <- n_use * r1_use^2 * (x$.min_dim %||% 1L)
        crit <- qchisq(1 - alpha_use, df)
        pwr  <- pchisq(crit, df, ncp = ncp, lower.tail = FALSE)
        return(structure(list(
            power = pwr, n = n_use, r0 = 0, r1 = r1_use,
            alpha = alpha_use, scale = "chi2_ncp", ha = ha,
            measure = "cramers_v", estimand = x$.estimand,
            variance_src = "chi2_ncp", df = df
        ), class = "corr_power"))
    }

    # -- Fallback: delegate to MCC / generic Fisher z path ---------------------
    # Need to call the original corr_power_base (pre-override) for other measures.
    # We use the stored generic implementation.
    if (!identical(x$.measure, "cramers_v")) {
        alpha_use <- alpha %||% x$.alpha %||% 0.05
        r1_use    <- r1    %||% x$.estimate
        n_use     <- n     %||% x$.n
        if (is.null(r1_use) || is.na(r1_use))
            stop("power(): provide r1 or a corr_fit with a valid estimate.", call.=FALSE)

        # MCC exact path
        if (identical(x$.measure, "mcc") && !is.null(x$.dphi)) {
            vv  <- .mcc_var_from_fit(x)
            pwr <- .compute_power_exact(r1_use, r0, n_use,
                                        vv$V_simple, vv$V_Fisher,
                                        alpha_use, scale, ha)
            if (is.na(pwr)) {
                za2 <- qnorm(1 - alpha_use / if(ha=="two-sided") 2 else 1)
                d   <- abs(atanh(r1_use)-atanh(r0))*sqrt(pmax(n_use-3,1))
                pwr <- switch(ha, "two-sided"=pnorm(d-za2)+pnorm(-d-za2),
                              pnorm(d-za2))
            }
            return(structure(list(power=pwr,n=n_use,r0=r0,r1=r1_use,
                                  alpha=alpha_use,scale=scale,ha=ha,
                                  measure=x$.measure,estimand=x$.estimand,
                                  variance_src=if(!is.null(x$.dphi))"exact"
                                              else"Fisher_z_approx"),
                             class="corr_power"))
        }
        # Generic Fisher z
        za2   <- qnorm(1 - alpha_use / if(ha=="two-sided") 2 else 1)
        delta <- abs(atanh(r1_use)-atanh(r0))*sqrt(pmax(n_use-3,1))
        pwr   <- switch(ha,"two-sided"=pnorm(delta-za2)+pnorm(-delta-za2),
                        pnorm(delta-za2))
        return(structure(list(power=pwr,n=n_use,r0=r0,r1=r1_use,
                              alpha=alpha_use,scale=scale,ha=ha,
                              measure=x$.measure,estimand=x$.estimand,
                              variance_src="Fisher_z_approx"),
                         class="corr_power"))
    }
}

#' Required n for a Cram\u00e9r's V test
#'
#' Binary search using noncentral chi\u00b2 power.
#' @noRd
size.corr_fit <- function(x, power = 0.80, r0 = 0, r1 = NULL, alpha = NULL,
                           scale = NULL,
                            method_pwr = c("auto","delta","Hawkins","bootstrap"),
                           ha    = c("two-sided","greater","less"),
                           ...) {
    scale     <- match.arg(scale)
    ha        <- match.arg(ha)
    alpha_use <- alpha %||% x$.alpha %||% 0.05
    r1_use    <- r1    %||% x$.estimate

    # -- Cram\u00e9r's V: binary search ---------------------------------------------
    if (identical(x$.measure, "cramers_v")) {
        if (is.null(r1_use) || is.na(r1_use))
            stop("size(): provide r1 or a corr_fit with a valid V estimate.",
                 call. = FALSE)
        df  <- x$.df_chi  %||% 1L
        md  <- x$.min_dim %||% 1L
        pf  <- function(n_try) {
            ncp  <- n_try * r1_use^2 * md
            crit <- qchisq(1 - alpha_use, df)
            pchisq(crit, df, ncp = ncp, lower.tail = FALSE)
        }
        n_lo <- 2L;  n_hi <- 10L
        for (iter in seq_len(30)) {
            if (isTRUE(pf(n_hi) >= power)) break
            n_hi <- n_hi * 2L
        }
        for (iter in seq_len(60)) {
            n_mid <- as.integer((n_lo + n_hi) / 2)
            if (isTRUE(pf(n_mid) < power)) n_lo <- n_mid else n_hi <- n_mid
            if (n_hi - n_lo <= 1L) break
        }
        n_req <- n_hi
        return(structure(list(
            n = n_req, power = power, power_achieved = pf(n_req),
            r0 = 0, r1 = r1_use, alpha = alpha_use,
            scale = "chi2_ncp", ha = ha,
            measure = "cramers_v", estimand = x$.estimand,
            variance_src = "chi2_ncp", df = df
        ), class = "corr_size"))
    }

    # -- Fallback: MCC exact or generic Fisher z -------------------------------
    if (identical(x$.measure, "mcc") && !is.null(x$.dphi)) {
        vv <- .mcc_var_from_fit(x)
        pf <- function(n_try) .compute_power_exact(r1_use, r0, n_try,
                                vv$V_simple, vv$V_Fisher, alpha_use, scale, ha)
        n_lo <- 2L;  n_hi <- 10L
        for (iter in seq_len(30)) {
            if (isTRUE(pf(n_hi) >= power)) break
            n_hi <- n_hi * 2L
        }
        for (iter in seq_len(60)) {
            n_mid <- as.integer((n_lo + n_hi) / 2)
            if (isTRUE(pf(n_mid) < power)) n_lo <- n_mid else n_hi <- n_mid
            if (n_hi - n_lo <= 1L) break
        }
        n_req <- n_hi
        return(structure(list(n=n_req, power=power,
                              power_achieved=pf(n_req),
                              r0=r0, r1=r1_use, alpha=alpha_use,
                              scale=scale, ha=ha,
                              measure=x$.measure, estimand=x$.estimand,
                              variance_src="exact"),
                         class="corr_size"))
    }
    # Generic Fisher z closed-form
    za2   <- qnorm(1 - alpha_use / if(ha=="two-sided") 2 else 1)
    zb    <- qnorm(power)
    zdiff <- abs(atanh(r1_use) - atanh(r0))
    n_req <- ceiling(((za2 + zb) / zdiff)^2 + 3)
    structure(list(n=n_req, power=power, power_achieved=power,
                   r0=r0, r1=r1_use, alpha=alpha_use,
                   scale=scale, ha=ha,
                   measure=x$.measure, estimand=x$.estimand,
                   variance_src="Fisher_z_approx"),
              class="corr_size")
}


## == #4b  test.corr_fit override for cramers_v ================================

#' Hypothesis test for Cram\u00e9r's V
#'
#' For V fits, the chi\u00b2 test is the canonical H\u2080: V = 0 test. A Wald test
#' on the logit scale is also available for H\u2080: V = V\u2080 with V\u2080 > 0.
#'
#' @export
test.corr_fit <- function(x, null = 0,
                           ha = c("two-sided","greater","less"), ...) {
    ha <- match.arg(ha)
    if (is.na(x$.estimate %||% NA_real_))
        stop("test(): estimate is NA.", call. = FALSE)

    # -- Cram\u00e9r's V: logit Wald or chi\u00b2 ---------------------------------------
    if (identical(x$.measure, "cramers_v")) {
        V    <- x$.estimate
        null <- max(0, min(1, null))

        if (null == 0) {
            # Standard chi\u00b2 test for independence
            chi2_obs <- x$.chi2_pop * x$.n_eff
            df_chi   <- x$.df_chi
            p        <- switch(ha,
                "two-sided" = pchisq(chi2_obs, df_chi, lower.tail = FALSE),
                "greater"   = pchisq(chi2_obs, df_chi, lower.tail = FALSE),
                "less"      = pchisq(chi2_obs, df_chi, lower.tail = TRUE))
            z_stat   <- sqrt(chi2_obs)   # sign-less; chi\u00b2 is always positive
            se_used  <- x$.se
            scale    <- "chi2"
        } else {
            # Logit Wald test for H\u2080: V = V\u2080, V\u2080 \u2208 (0,1)
            if (!is.na(x$.z_se) && x$.z_se > 0 &&
                V > .Machine$double.eps && V < 1 - .Machine$double.eps &&
                null > .Machine$double.eps && null < 1 - .Machine$double.eps) {
                z_stat  <- (log(V/(1-V)) - log(null/(1-null))) / x$.z_se
                se_used <- x$.z_se
                scale   <- "logit"
            } else if (!is.na(x$.se) && x$.se > 0) {
                z_stat  <- (V - null) / x$.se
                se_used <- x$.se
                scale   <- "original"
            } else {
                stop("test(): no SE available for V > 0 null.", call. = FALSE)
            }
            p <- switch(ha,
                "two-sided" = 2 * pnorm(-abs(z_stat)),
                "greater"   = pnorm(z_stat, lower.tail = FALSE),
                "less"      = pnorm(z_stat, lower.tail = TRUE))
        }

        return(structure(list(
            estimate  = V, null = null, statistic = z_stat,
            se        = se_used, scale = scale, p_value = p, ha = ha,
            measure   = x$.measure, estimand = x$.estimand,
            method    = x$.method, n = x$.n, n_eff = x$.n_eff
        ), class = "corr_test"))
    }

    # -- All other measures: delegate to corrInfer_inference.R version ---------
    # Measures bounded [0,1] store logit SE in .z_se, NOT Fisher z SE.
    # They must use the original-scale Wald test (tau/SE), not atanh.
    BOUNDED_01 <- c("gk_lambda","gk_tau","theil_u")
    is_bounded_01 <- x$.measure %in% BOUNDED_01

    if (abs(null) >= 1 && !is_bounded_01)
        stop("test(): null must be strictly inside (-1, 1).", call. = FALSE)

    has_z  <- !is.na(x$.z_se) && x$.z_se > 0
    has_se <- !is.na(x$.se)   && x$.se   > 0
    is_boot <- isTRUE(x$.method == "bootstrap")

    # For [0,1]-bounded measures, .z_se is logit SE \u2014 do NOT use atanh.
    # Use original-scale Wald statistic instead.
    if (has_z && abs(x$.estimate) < 1 - .Machine$double.eps^0.5
        && !is_bounded_01) {
        z_stat  <- (atanh(x$.estimate) - atanh(null)) / x$.z_se
        se_used <- x$.z_se
        scale   <- "Fisher z"
    } else if (has_se) {
        z_stat  <- (x$.estimate - null) / x$.se
        se_used <- x$.se
        scale   <- if (is_boot) "bootstrap SD" else "original"
    } else {
        stop("test(): no SE available. Refit with method = 'delta', 'Hawkins', or 'bootstrap'.",
             call. = FALSE)
    }

    p <- switch(ha,
        "two-sided" = 2 * pnorm(-abs(z_stat)),
        "greater"   = pnorm(z_stat, lower.tail = FALSE),
        "less"      = pnorm(z_stat, lower.tail = TRUE))

    structure(list(
        estimate  = x$.estimate, null = null, statistic = z_stat,
        se        = se_used, scale = scale, p_value = p, ha = ha,
        measure   = x$.measure, estimand = x$.estimand,
        method    = x$.method, n = x$.n, n_eff = x$.n_eff
    ), class = "corr_test")
}

## == #4c  print.corr_fit override for cramers_v SE label ======================

#' Print method \u2014 measures-aware SE label
#'
#' For cramers_v: .z_se is the logit SE, labelled "SE (logit)" rather than
#' the misleading "SE (z)" that the MCC/Pearson path would display.
#' @noRd
print.corr_fit <- function(x, digits = 3, ...) {
    mlab  <- .measure_label(x$.measure, x$.estimand)
    kstr  <- if (!is.na(x$.n_class %||% NA)) sprintf("K=%d  ", x$.n_class) else ""
    nstr  <- sprintf("n=%d", x$.n)
    neff  <- if (!is.null(x$.n_eff) && !is.na(x$.n_eff) &&
                  abs(x$.n_eff - x$.n) > 0.5)
                 sprintf("  n_eff=%d", round(x$.n_eff)) else ""
    fmt_badge <- switch(x$.input_format %||% "",
        A = " [obs]", B = " [count-CM]", C = " [prob-CM]",
        D = " [soft-prob]", "")

    cat(sprintf(
        "Correlation fit: %s \u00b7 %s%s\n  %s%s%s\n\n",
        mlab, x$.method, fmt_badge, kstr, nstr, neff
    ))
    cat(sprintf("  Estimate : %.*f\n", digits, x$.estimate))

    pct <- round((1 - (x$.alpha %||% 0.05)) * 100)
    if (!is.na(x$.ci_lower))
        cat(sprintf("  %d%% CI   : %s\n", pct,
                    .fmt_ci(x$.ci_lower, x$.ci_upper, digits)))
    if (!is.na(x$.se))
        cat(sprintf("  SE       : %.*f\n", digits, x$.se))

    # Label .z_se correctly: "SE (logit)" for V-bounded measures, "SE (z)" otherwise
    if (!is.na(x$.z_se)) {
        se_lbl <- if (identical(x$.measure, "cramers_v")) "SE (logit)" else "SE (z)"
        cat(sprintf("  %-9s: %.*f\n", se_lbl, digits, x$.z_se))
    }

    if (!is.na(x$.p_value))
        cat(sprintf("  p-value  : %s  (H\u2080: \u03c6 = 0)\n",
                    .fmt_pval(x$.p_value, digits)))
    if (!is.null(x$.n_boot) && !is.na(x$.n_boot))
        cat(sprintf("  Resamples: %d\n", as.integer(x$.n_boot)))
    invisible(x)
}



#' ci() for Cram\u00e9r's V \u2014 logit-scale CI with back-transform to (0, 1)
#'
#' V is bounded strictly between 0 and 1: Fisher z does not apply because V is
#' not bounded on (-1, 1). Instead, logit maps the unit interval to the real line and serves
#' same variance-stabilising role that arctanh serves for Pearson r.
#'
#' Routing priority (when level \u2260 fit-time alpha or no bounds stored):
#'   1. Logit CI: CI on logit(V) scale via stored .z_se = SE_V/(V(1-V)),
#'      back-transformed via expit(). Best coverage; analytically in the open interval (0,1).
#'   2. Simple delta CI: symmetric on V scale, clipped to (0, 1). Used when
#'      V \u2248 0 or V \u2248 1 (logit undefined) or when .z_se is absent.
#'   3. Recomputed from .dphi + .sigma when neither SE is stored.
#'
#' The \code{scale} argument is accepted for API consistency but is ignored
#' for Cram\u00e9r's V fits \u2014 routing is always logit-first.
#'
#' @noRd
#' @export
ci.corr_fit <- function(x, level = 0.95,
                        scale = c("auto","atanh","MT","logit","none"), ...) {
    scale <- match.arg(scale, c("auto","atanh","MT","logit","none"))

    # -- Cram\u00e9r's V: logit-first routing --------------------------------------
    if (identical(x$.measure, "cramers_v")) {
        alpha     <- 1 - level
        stored_ok <- !is.na(x$.ci_lower) && !is.na(x$.ci_upper)
        level_matches <- isTRUE(all.equal(alpha, x$.alpha %||% 0.05, tol = 1e-10))

        # [0.31.11] FIX: previously returned stored bounds whenever
        # level_matches alone was true, ignoring any explicit scale request
        # entirely -- identical bug (and identical fix) to the general
        # ci.corr_fit() in 02_corrInfer_inference.R and the fast-path check
        # applied there. Also: an explicit scale="none" request used to be
        # silently overridden by the logit-first priority ordering below
        # (Priority 1 always ran whenever a valid logit SE existed,
        # regardless of what scale was actually asked for) -- now an
        # explicit "none" skips straight to the raw-scale priority instead.
        scale_matches <- identical(scale, "auto") ||
                          identical(scale, x$.z_transform %||% NA_character_)
        if (level_matches && stored_ok && scale_matches)
            return(c(lower = unname(x$.ci_lower),
                     upper = unname(x$.ci_upper)))

        za2 <- qnorm(1 - alpha / 2)
        V   <- x$.estimate
        want_none <- identical(scale, "none")

        # Priority 1: logit CI (skipped entirely if "none" was explicitly requested)
        # .z_se stores SE_V / (V\u00b7(1-V)) = logit-scale SE for cramers_v fits
        if (!want_none && !is.na(x$.z_se) && x$.z_se > 0 &&
            !is.na(V) && V > .Machine$double.eps &&
            V < 1 - .Machine$double.eps) {
            logit_V <- log(V / (1 - V))
            return(c(lower = 1 / (1 + exp(-(logit_V - za2 * x$.z_se))),
                     upper = 1 / (1 + exp(-(logit_V + za2 * x$.z_se)))))
        }

        # Priority 2: simple delta method (boundary, logit_se unavailable,
        # OR "none" was explicitly requested). [0.31.11] se==0 now gives a
        # valid zero-width CI instead of being excluded by a strict se>0
        # check, consistent with the same fix applied elsewhere this version.
        if (!is.na(x$.se) && x$.se >= 0) {
            if (x$.se == 0) return(c(lower = V, upper = V))
            return(c(lower = max(0, V - za2 * x$.se),
                     upper = min(1, V + za2 * x$.se)))
        }

        # Priority 3: recompute from dphi + sigma (no SE stored)
        if (!is.null(x$.dphi) && !is.null(x$.sigma)) {
            n_eff     <- x$.n_eff %||% x$.n
            var_V     <- as.vector(t(x$.dphi) %*% x$.sigma %*% x$.dphi) / n_eff
            se_recomp <- sqrt(pmax(var_V, 0))
            logit_se_recomp <- if (!is.na(V) && V > .Machine$double.eps &&
                                   V < 1 - .Machine$double.eps)
                se_recomp / (V * (1 - V)) else NA_real_
            if (!want_none && !is.na(logit_se_recomp) && logit_se_recomp > 0) {
                logit_V <- log(V / (1 - V))
                return(c(lower = 1 / (1 + exp(-(logit_V - za2 * logit_se_recomp))),
                         upper = 1 / (1 + exp(-(logit_V + za2 * logit_se_recomp)))))
            }
            if (se_recomp == 0) return(c(lower = V, upper = V))
            return(c(lower = max(0, V - za2 * se_recomp),
                     upper = min(1, V + za2 * se_recomp)))
        }

        stop("ci.corr_fit (cramers_v): no SE available. Refit with method = 'simple' or 'ncp'.",
             call. = FALSE)
    }

    # -- All other measures: delegate to corrInfer_inference.R implementation ---
    if (is.na(x$.estimate)) {
        warning("ci(): estimate is NA; returning NA bounds.", call. = FALSE)
        return(c(lower = NA_real_, upper = NA_real_))
    }

    stored_alpha  <- x$.alpha %||% 0.05
    req_alpha     <- 1 - level
    level_matches <- isTRUE(all.equal(req_alpha, stored_alpha, tolerance = 1e-10))
    has_stored    <- !is.na(x$.ci_lower) && !is.na(x$.ci_upper)
    # [0.31.11] FIX: same scale-matching check as above and as the general
    # ci.corr_fit() -- previously missing here entirely, so ANY measure whose
    # fit reached this generic tail (i.e. everything except cramers_v, since
    # this duplicate definition is the one that's actually active due to file
    # load order) had its transform/scale request silently ignored whenever
    # the fit-time CI succeeded.
    scale_matches <- identical(scale, "auto") ||
                      identical(scale, x$.z_transform %||% NA_character_)
    if (level_matches && has_stored && scale_matches)
        return(c(lower = x$.ci_lower, upper = x$.ci_upper))
    # [0.31.11] FIX: this previously mapped an explicit scale="logit" request
    # to NA (treated identically to "auto"), silently ignoring it too --
    # only "auto" should resolve to NA (meaning "use whatever's stored").
    eff_scale <- if (scale == "auto") NA else scale
    recompute_ci(x, level = level, scale = eff_scale)
}


## == End of corrInfer_cramers_v.R (====================================)
