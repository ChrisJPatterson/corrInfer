# Title:  corrInfer \u2014 Cohen's \u03ba (unweighted and weighted)
# Session: 2.2
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-19
# -----------------------------------------------------------------------------
# Implements corr() dispatch for measure = "kappa".
#
# Estimands:
#   "unweighted" \u2014 standard Cohen's \u03ba
#   "linear"     \u2014 linearly weighted \u03ba
#   "quadratic"  \u2014 quadratically weighted \u03ba  (= ICC(2,1) under certain conditions)
#   "custom"     \u2014 arbitrary user-supplied weight matrix W
#
# Inference methods:
#   "Fleiss"    \u2014 Fleiss (1971) asymptotic SE (the classic formula)
#   "Fisher"    \u2014 Fisher z CI from delta-method z_se (preferred for coverage)
#   "simple"    \u2014 delta-method SE on \u03ba scale (symmetric CI)
#   "bootstrap" \u2014 percentile bootstrap (raw data only)
#
# Key properties:
#   \u03ba \u2208 (\u22121, 1): Fisher z (arctanh) applies as for Pearson r
#   \u03ba = 0 when agreement = chance; \u03ba < 0 means worse than chance
#   Weighted \u03ba with quadratic weights \u2248 ICC(2,1) \u2014 documented below
#
# Source order:
#   source("corrInfer_core.R")         # #1.1
#   source("corrInfer_mcc.R")          # #1.2
#   source("corrInfer_inference.R")    # #1.3
#   source("corrInfer_power.R")        # #1.4
#   source("corrInfer_compare.R")      # #1.5
#   source("corrInfer_multicompare.R") # #1.6
#   source("corrInfer_profile.R")      # #1.7
#   source("corrInfer_cramers_v.R")    # #2.1
#   source("corrInfer_kappa.R")        # this file
#
# -- Sections -----------------------------------------------------------------
#   #1  Weight matrix helpers   .kappa_weights, .kappa_from_tab
#   #2  SE helpers              .kappa_fleiss_se, .kappa_delta_se
#   #3  Primary fitting         corr_kappa()
#   #4  corr() extension        updated dispatch including "kappa"
# -----------------------------------------------------------------------------


## == #1  Weight matrix helpers =================================================

#' Build a K\u00d7K weight matrix for weighted \u03ba
#'
#' @param K        Integer; number of rating categories
#' @param type     "unweighted", "linear", "quadratic", or "custom"
#' @param W_custom K\u00d7K numeric weight matrix (only used when type = "custom")
#' @return K\u00d7K numeric matrix with 1 on the diagonal and weights \u2208 (0, 1)
#' @noRd
.kappa_weights <- function(K, type = "unweighted", W_custom = NULL) {
    if (K < 2L) stop(".kappa_weights: K must be >= 2.", call. = FALSE)

    switch(type,
        unweighted = diag(K),   # w_{ij} = 1 if i=j, 0 otherwise

        linear = {
            # w_{ij} = 1 \u2212 |i\u2212j|/(K\u22121)
            idx  <- seq_len(K)
            W    <- 1 - abs(outer(idx, idx, "-")) / (K - 1)
            W
        },

        quadratic = {
            # w_{ij} = 1 \u2212 ((i\u2212j)/(K\u22121))\u00b2
            idx  <- seq_len(K)
            W    <- 1 - (outer(idx, idx, "-") / (K - 1))^2
            W
        },

        custom = {
            if (is.null(W_custom))
                stop(".kappa_weights: W_custom required for type = 'custom'.",
                     call. = FALSE)
            W <- as.matrix(W_custom)
            if (!isTRUE(all.equal(dim(W), c(K, K))))
                stop(".kappa_weights: W_custom must be a ", K, "\u00d7", K,
                     " matrix.", call. = FALSE)
            if (any(W < 0) || any(W > 1 + 1e-8))
                warning(".kappa_weights: W_custom values outside [0,1]; ",
                        "\u03ba interpretation may be non-standard.", call. = FALSE)
            W
        },

        stop(".kappa_weights: unknown type '", type, "'.", call. = FALSE)
    )
}

#' Compute weighted \u03ba and its components from proportion matrix
#'
#' @param prMat  K\u00d7K proportion matrix (rows = rater 1, cols = rater 2)
#' @param W      K\u00d7K weight matrix (1 = perfect agreement, 0 = maximum disagreement)
#' @return Named list: kappa, p_obs (weighted observed agreement),
#'         p_exp (weighted expected agreement), W, prMat, t_vec, p_vec
#' @noRd
.kappa_from_tab <- function(prMat, W) {
    K     <- nrow(prMat)
    t_vec <- rowSums(prMat)   # rater-1 marginals (row)
    p_vec <- colSums(prMat)   # rater-2 marginals (col)

    # Weighted observed agreement: P_o = \u03a3_{ij} w_{ij} \u00b7 \u03c0_{ij}
    p_obs <- sum(W * prMat)

    # Weighted expected agreement: P_e = \u03a3_{ij} w_{ij} \u00b7 \u03c0_{i+} \u00b7 \u03c0_{+j}
    p_exp <- sum(W * outer(t_vec, p_vec))

    denom <- 1 - p_exp
    if (abs(denom) < .Machine$double.eps)
        return(list(kappa = NA_real_, p_obs = p_obs, p_exp = p_exp,
                    W = W, prMat = prMat, t_vec = t_vec, p_vec = p_vec))

    kappa <- (p_obs - p_exp) / denom
    list(kappa = kappa, p_obs = p_obs, p_exp = p_exp,
         W = W, prMat = prMat, t_vec = t_vec, p_vec = p_vec)
}


## == #2  SE helpers ============================================================

#' Fleiss (1971) asymptotic SE for weighted \u03ba
#'
#' The Fleiss formula is the standard reference implementation.
#' For unweighted \u03ba it reduces to the simpler Cohen 1960 formula.
#'
#' @param kres   Output from .kappa_from_tab()
#' @param N      Sample size
#' @return Scalar SE estimate
#' @noRd
.kappa_fleiss_se <- function(kres, N) {
    W     <- kres$W
    pi    <- kres$prMat
    t_vec <- kres$t_vec
    p_vec <- kres$p_vec
    p_obs <- kres$p_obs
    p_exp <- kres$p_exp
    kappa <- kres$kappa
    K     <- nrow(pi)

    if (is.na(kappa) || N < 2L) return(NA_real_)

    denom <- 1 - p_exp

    # Fleiss variance components (Fleiss, Cohen & Everitt 1969; eq. 12)
    # For each cell (i,j): A_{ij} = w_{ij} \u2212 (row_sum_i + col_sum_j)
    # where row_sum_i = \u03a3_j w_{ij} p_{+j}
    #       col_sum_j = \u03a3_i w_{ij} p_{i+}
    row_sums <- W %*% p_vec   # K-vector: \u03a3_j w_{ij} p_{+j}
    col_sums <- t(W) %*% t_vec # K-vector: \u03a3_i w_{ij} p_{i+}

    A <- matrix(0, K, K)
    for (i in seq_len(K))
        for (j in seq_len(K))
            A[i, j] <- W[i, j] - (row_sums[i] + col_sums[j])

    # Fleiss variance: (1/N) * [\u03a3_{ij} \u03c0_{ij}(A_{ij} - \u03ba(1-p_exp))\u00b2 \u2212 (p_obs - p_exp\u00b7\u03ba)\u00b2] / (1-p_exp)\u2074
    # Simplified via:
    sigma2 <- sum(pi * (A - kappa * denom)^2) -
              (p_obs - 2 * p_exp + kappa * p_exp)^2   # wait \u2014 cleaner Fleiss form:
    # Use standard Fleiss 1971 formula directly:
    # V(\u03ba) = (1/N) \u00b7 1/(1-p_e)^2 \u00b7 [\u03a3\u03c0_{ij}(w_{ij} - (w_{i+} + w_{+j})(1-\u03ba))^2 - (\u03ba - p_e(1-\u03ba))^2]
    B    <- matrix(0, K, K)
    kpe  <- kappa * p_exp
    for (i in seq_len(K))
        for (j in seq_len(K))
            B[i, j] <- W[i, j] - (row_sums[i] + col_sums[j]) * (1 - kappa)

    var_kappa <- (sum(pi * B^2) - (p_obs - 2*p_exp + kpe)^2) / (N * denom^4)

    if (var_kappa <= 0) return(NA_real_)
    sqrt(var_kappa)
}

#' Delta-method SE for weighted \u03ba (via gradient \u2207\u03ba w.r.t. \u03c0)
#'
#' \u2202\u03ba/\u2202\u03c0_{ij} = (w_{ij} - p_exp\u00b7(\u03ba+1) + p_obs\u00b7\u03ba ... ) / (1 - p_exp)
#' Full derivation: quotient rule on \u03ba = (p_obs - p_exp)/(1 - p_exp).
#'
#' @param kres   Output from .kappa_from_tab()
#' @param prVec  K\u00b2-vector of cell proportions (row-major)
#' @param N_eff  Effective sample size
#' @return List: se, z_se, dphi (K\u00b2-gradient), sigma (K\u00b2\u00d7K\u00b2 cov)
#' @noRd
.kappa_delta_se <- function(kres, prVec, N_eff) {
    W     <- kres$W
    K     <- nrow(W)
    K2    <- K^2
    kappa <- kres$kappa
    p_obs <- kres$p_obs
    p_exp <- kres$p_exp
    t_vec <- kres$t_vec
    p_vec <- kres$p_vec

    if (is.na(kappa)) return(list(se=NA_real_, z_se=NA_real_, dphi=NULL, sigma=NULL))

    denom <- 1 - p_exp
    sigma <- varMat(prVec)

    # \u2202p_obs/\u2202\u03c0_{kl} = w_{kl}  (linear in \u03c0)
    dpobs <- c(t(W))

    # \u2202p_exp/\u2202\u03c0_{kl} = \u03a3_j w_{kj}\u00b7p_{+j} + \u03a3_i w_{il}\u00b7p_{i+}
    #                = (W %*% p_vec)[k] + (t(W) %*% t_vec)[l]
    row_sums <- as.numeric(W %*% p_vec)    # K-vector
    col_sums <- as.numeric(t(W) %*% t_vec) # K-vector

    dpexp <- numeric(K2)
    for (k in seq_len(K))
        for (l in seq_len(K))
            dpexp[(k-1L)*K + l] <- row_sums[k] + col_sums[l]

    # Quotient rule: \u2202\u03ba/\u2202\u03c0 = [\u2202p_obs/\u2202\u03c0 \u00b7 (1-p_exp) + (p_obs-p_exp)\u00b7\u2202p_exp/\u2202\u03c0] / (1-p_exp)\u00b2
    dphi <- (dpobs * denom + (p_obs - p_exp) * dpexp) / denom^2
    # Simpler: dphi = dpobs/denom + kappa*dpexp/denom  (equivalent)

    V_simple  <- as.vector(t(dphi) %*% sigma %*% dphi) / N_eff
    se_simple <- if (V_simple > 0) sqrt(V_simple) else NA_real_

    z_se <- if (!is.na(se_simple) && !is.na(kappa) && abs(kappa) < 1)
        se_simple / (1 - kappa^2)
    else NA_real_

    list(se = se_simple, z_se = z_se, dphi = dphi, sigma = sigma)
}


## == #3  Primary fitting function ==============================================

#' Fit a Cohen's \u03ba inference object
#'
#' Estimates Cohen's \u03ba (unweighted or weighted) from a ratings table.
#' Both raters must classify the same subjects into the same K categories.
#'
#' @param data      Data frame with rater1 and rater2 columns (Format A)
#' @param rater1    Column name for rater 1 (or row variable)
#' @param rater2    Column name for rater 2 (or column variable)
#' @param tab       K\u00d7K agreement table (Format B; rows = rater 1, cols = rater 2)
#' @param n         Sample size; required when tab contains proportions
#' @param alpha     Significance level (default 0.05)
#' @param method    "Fleiss" | "Fisher" | "simple" | "bootstrap"
#' @param transform Variance-stabilising transform for CI construction.
#'   \code{"auto"} (default) selects \code{"atanh"} for measures bounded on
#'   minus-1 to 1 and \code{"logit"} for measures bounded on 0 to 1.
#'   \code{"none"} produces raw-scale symmetric CIs.
#' @param estimand  "unweighted" | "linear" | "quadratic" | "custom"
#' @param ha        Alternative: "two-sided" | "greater" | "less"
#' @param W_custom  K\u00d7K weight matrix when estimand = "custom"
#' @param w         Observation weights (Format A only)
#' @param n_boot    Bootstrap resamples when method = "bootstrap"
#' @return A \code{corr_fit} object with measure = "kappa"
#' @export
#' Bootstrap CI for corr_kappa via multinomial resampling from a tab
#' @noRd
.bootstrap_kappa_tab <- function(tab, W_mat, N, n_boot, alpha = 0.05) {
    K       <- nrow(tab)
    pi_hat  <- as.vector(tab) / N

    boot_est <- replicate(as.integer(n_boot), {
        new_counts <- as.integer(rmultinom(1L, N, pi_hat))
        new_tab    <- matrix(new_counts, K, K)
        tryCatch({
            kb <- .kappa_from_tab(new_tab / sum(new_tab), W_mat)$kappa
            if (is.na(kb)) NA_real_ else kb
        }, error = function(e) NA_real_)
    })

    valid <- boot_est[!is.na(boot_est)]
    if (length(valid) < n_boot * 0.5)
        warning("Bootstrap (tab): ", as.integer(n_boot) - length(valid),
                " of ", n_boot, " resamples returned NA.", call. = FALSE)

    if (length(valid) < 2L)
        return(list(se=NA_real_, ci_lower=NA_real_, ci_upper=NA_real_,
                    n_boot_valid=length(valid)))

    list(se           = sd(valid),
         ci_lower     = unname(quantile(valid, alpha / 2)),
         ci_upper     = unname(quantile(valid, 1 - alpha / 2)),
         n_boot_valid = length(valid))
}

corr_kappa <- function(data     = NULL,
                       rater1   = NULL,
                       rater2   = NULL,
                       tab      = NULL,
                       n        = NULL,
                       alpha    = 0.05,
                       method   = c("auto","delta","Fleiss","bootstrap"),
                     transform   = c("auto","atanh","logit","none"),
                       estimand = c("unweighted","linear","quadratic","custom"),
                       ha       = c("two-sided","greater","less"),
                       W_custom = NULL,
                       w        = NULL,
                       n_boot   = 2000L,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    method   <- match.arg(method)
    # [0.31.31] OPEN-12: "auto" was declared and never resolved, leaving .method = "auto" and .se = NA.
    # delta is the analytic default; Fleiss is the multi-rater variant.
    if (identical(method, "auto")) method <- "delta"
    transform   <- match.arg(transform)
    .check_retired_method(method, "corr_kappa()")
    estimand <- match.arg(estimand)
    ha       <- match.arg(ha)

    if (estimand == "custom" && is.null(W_custom))
        stop("W_custom required when estimand = 'custom'.", call. = FALSE)
    # Bootstrap with tab= input: route to multinomial resampler
    # (will be triggered below after kappa is estimated from tab)
    bootstrap_via_tab <- (method == "bootstrap" && is.null(data))

    # -- Parse input ------------------------------------------------------------
    has_df  <- !is.null(data)
    has_tab <- !is.null(tab)
    if (!has_df && !has_tab)
        stop("Supply 'data' or 'tab'.", call. = FALSE)
    if (has_df && has_tab)
        stop("Supply 'data' or 'tab', not both.", call. = FALSE)

    if (has_df) {
        if (is.null(rater1) || is.null(rater2))
            stop("'rater1' and 'rater2' column names required.", call. = FALSE)
        r1v <- data[[rater1]];  r2v <- data[[rater2]]
        if (is.null(r1v)) stop("Column '", rater1, "' not found.", call. = FALSE)
        if (is.null(r2v)) stop("Column '", rater2, "' not found.", call. = FALSE)

        # Build shared level set
        all_levels <- sort(unique(c(as.character(r1v), as.character(r2v))))
        K  <- length(all_levels)
        w_use    <- w %||% rep(1, nrow(data))
        N        <- nrow(data)
        W_sum    <- sum(w_use)
        weighted <- !isTRUE(all.equal(as.numeric(w_use), rep(1, N)))
        N_eff    <- if (weighted) W_sum^2 / sum(w_use^2) else as.numeric(N)

        count_tab <- matrix(0, K, K,
                            dimnames = list(all_levels, all_levels))
        r1_idx <- match(as.character(r1v), all_levels)
        r2_idx <- match(as.character(r2v), all_levels)
        for (i in seq_len(N))
            count_tab[r1_idx[i], r2_idx[i]] <-
                count_tab[r1_idx[i], r2_idx[i]] + w_use[i]

        data_hash <- .data_hash(N, r1_idx)
    } else {
        count_tab <- as.matrix(tab)
        if (!is.matrix(count_tab) || nrow(count_tab) != ncol(count_tab))
            stop("'tab' must be a square matrix.", call. = FALSE)
        if (any(count_tab < 0))
            stop("'tab' must have non-negative entries.", call. = FALSE)
        K     <- nrow(count_tab)
        N     <- if (!is.null(n)) as.integer(n) else
                  as.integer(round(sum(count_tab)))
        N_eff <- as.numeric(N)
        weighted <- FALSE;  w_use <- rep(1, N)
        data_hash <- NA_character_
    }

    prMat <- count_tab / sum(count_tab)
    prVec <- c(t(prMat))   # row-major K\u00b2-vector

    # -- Build weight matrix ----------------------------------------------------
    W_mat <- .kappa_weights(K, type = estimand, W_custom = W_custom)

    # -- Point estimate ---------------------------------------------------------
    kres <- .kappa_from_tab(prMat, W_mat)
    kappa <- kres$kappa

    # -- Note: quadratic weighted \u03ba \u2248 ICC(2,1) ---------------------------------
    # Under the two-way mixed model with no interaction, quadratic weighted \u03ba
    # equals ICC(2,1) when categories are equally spaced. Stored as metadata.
    icc_equiv <- identical(estimand, "quadratic")

    # -- Delta-method quantities (always computed) -----------------------------
    dse <- .kappa_delta_se(kres, prVec, N_eff)
    dphi     <- dse$dphi
    sigma_pi <- dse$sigma

    # -- Fleiss SE (always computed for reference) -----------------------------
    se_fleiss <- .kappa_fleiss_se(kres, round(N_eff))

    # -- Fisher z quantities ---------------------------------------------------
    zK   <- if (!is.na(kappa) && abs(kappa) < 1) atanh(kappa) else NA_real_
    za2  <- qnorm(1 - alpha / 2)

    # -- Initialise result fields -----------------------------------------------
    se       <- NA_real_;  z_se    <- NA_real_
    ci_lower <- NA_real_;  ci_upper <- NA_real_
    p_value  <- NA_real_

    if (!is.na(kappa)) {
        if (method == "Fleiss") {
            # Primary SE is Fleiss; Fisher z SE derived from it for the CI
            se   <- se_fleiss
            z_se <- if (!is.na(se_fleiss) && !is.na(kappa) && abs(kappa) < 1)
                        se_fleiss / (1 - kappa^2)
                    else NA_real_
            if (!is.na(z_se) && z_se > 0 && !is.na(zK)) {
                ci_lower <- tanh(zK - za2 * z_se)
                ci_upper <- tanh(zK + za2 * z_se)
                p_value  <- switch(ha,
                    "two-sided" = 2*pnorm(-abs(zK)/z_se),
                    "greater"   = pnorm(zK/z_se, lower.tail=FALSE),
                    "less"      = pnorm(zK/z_se, lower.tail=TRUE))
            }

        } else if (method == "delta") {
            # Delta-method on Fisher z scale
            se   <- dse$se
            z_se <- dse$z_se
            if (!is.na(z_se) && z_se > 0 && !is.na(zK)) {
                ci_lower <- tanh(zK - za2 * z_se)
                ci_upper <- tanh(zK + za2 * z_se)
                p_value  <- switch(ha,
                    "two-sided" = 2*pnorm(-abs(zK)/z_se),
                    "greater"   = pnorm(zK/z_se, lower.tail=FALSE),
                    "less"      = pnorm(zK/z_se, lower.tail=TRUE))
            }

        } else if (method == "delta") {
            se <- dse$se
            if (!is.na(se) && se > 0) {
                ci_lower <- kappa - za2 * se
                ci_upper <- kappa + za2 * se
                p_value  <- switch(ha,
                    "two-sided" = 2*pnorm(-abs(kappa)/se),
                    "greater"   = pnorm(kappa/se, lower.tail=FALSE),
                    "less"      = pnorm(kappa/se, lower.tail=TRUE))
            }

        } else if (method == "bootstrap") {
            boot_est <- replicate(as.integer(n_boot), {
                idx <- sample(N, replace = TRUE)
                tryCatch({
                    r1b  <- r1v[idx];  r2b <- r2v[idx]
                    ctb  <- matrix(0, K, K,
                                   dimnames=list(all_levels, all_levels))
                    for (i in seq_along(idx)) {
                        ri <- match(as.character(r1b[i]), all_levels)
                        ci_i <- match(as.character(r2b[i]), all_levels)
                        ctb[ri, ci_i] <- ctb[ri, ci_i] + 1
                    }
                    kb <- .kappa_from_tab(ctb/sum(ctb), W_mat)$kappa
                    if (is.na(kb)) NA_real_ else kb
                }, error = function(e) NA_real_)
            })
            valid    <- boot_est[!is.na(boot_est)]
            se       <- sd(valid)
            z_se     <- if (!is.na(kappa) && abs(kappa) < 1 && !is.na(se))
                            se / (1 - kappa^2) else NA_real_
            ci_lower <- unname(quantile(valid, alpha / 2))
            ci_upper <- unname(quantile(valid, 1 - alpha / 2))
            p_value  <- if (!is.na(kappa) && !is.na(se) && se > 0)
                            2*pnorm(-abs(kappa)/se) else NA_real_
        }
    }

    # -- Bootstrap via tab= (no raw data available) -------------------------
    if (isTRUE(bootstrap_via_tab)) {
        bt       <- .bootstrap_kappa_tab(tab, W_mat, N, n_boot, alpha)
        se       <- bt$se
        z_se     <- if (!is.na(kappa) && abs(kappa) < 1 && !is.na(se))
                        se / (1 - kappa^2) else NA_real_
        ci_lower <- bt$ci_lower
        ci_upper <- bt$ci_upper
        p_value  <- if (!is.na(kappa) && !is.na(se) && se > 0)
                        2*pnorm(-abs(kappa)/se) else NA_real_
        n_boot_valid <- as.integer(bt$n_boot_valid)
    }

    # -- Assemble corr_fit ------------------------------------------------------
    fit <- new_corr_fit(
        .estimate   = kappa,
        .measure    = "kappa",
        .estimand   = estimand,
        .method     = method,
        .n          = N,
        .n_eff      = N_eff,
        .n_class    = K,
        .alpha      = alpha,
        .se         = se,
        .z_se       = z_se,
        .z_transform  = "atanh",
        .p_value    = p_value,
        .ci_lower   = ci_lower,
        .ci_upper   = ci_upper,
        .pi_vec     = prVec,
        .sigma      = sigma_pi,
        .dphi       = dphi,
        .data_hash  = data_hash,
        .conf_mat   = count_tab
    )
    # Store \u03ba-specific extras
    fit$.p_obs      <- kres$p_obs    # weighted observed agreement
    fit$.p_exp      <- kres$p_exp    # weighted expected agreement
    fit$.W_mat      <- W_mat         # weight matrix used
    fit$.se_fleiss  <- se_fleiss     # Fleiss SE (always stored for reference)
    fit$.icc_equiv  <- icc_equiv     # TRUE when quadratic weighted \u03ba \u2248 ICC(2,1)
    fit$.input_format <- if (has_df) "A" else "B"
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = NULL,
                           alpha_asm  = alpha_assumptions)
}


## == End of corrInfer_kappa.R (========================================)
