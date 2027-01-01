# Title:  corrInfer \u2014 MCC Fitting Layer
# Session: 1.2
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-19
# -----------------------------------------------------------------------------
# Implements corr() dispatch for measure = "mcc".
# Implements corr_mcc() under the Scheme A+D framework:
#   corr()    \u2192 produces a rich corr_fit (all intermediates stored)
#   ci()      \u2192 derived from corr_fit (session 1.3; uses #1.1 ci.corr_fit)
#   compare() \u2192 derived from corr_fit (session 1.5)
#   profile() \u2192 derived from corr_fit (session 1.7)
#
# Source order:
#   source("corrInfer_core.R")   # must be sourced first
#   source("corrInfer_mcc.R")    # this file
#
# -- Sections -----------------------------------------------------------------
#   #1  Internal utilities      validate_mcc_inputs, check_asymptotic_validity,
#                               suggest_method, .normalize_phi, .min_mcc_given_t
#   #2  Input parsers           parse_mcc_input, .detect_orientation,
#                               .check_method_compat
#   #3  Estimand helpers        .compute_miM_star, .compute_maM, .compute_miM
#   #4  Method helpers          .hawkins_mcc, .bootstrap_mcc
#   #5  Primary entry point     corr() with measure = "mcc" dispatch
#   #6  Normalization           .normalize_mcc_fit
#   # -----------------------------------------------------------------------------


## == #1  Internal utilities ====================================================

#' Validate inputs for MCC (data-frame path)
#' @noRd
validate_mcc_inputs <- function(data, truth, ..., w = NULL) {
    cols <- c(truth, unlist(list(...)))
    miss <- setdiff(cols, names(data))
    if (length(miss) > 0)
        stop("Column(s) not found in data: ", paste(miss, collapse = ", "),
             call. = FALSE)
    for (col in cols)
        if (any(is.na(data[[col]])))
            stop("Column '", col, "' contains NA values.", call. = FALSE)
    if (is.factor(data[[truth]])) {
        lvls <- levels(data[[truth]])
        for (pc in setdiff(cols, truth))
            if (is.factor(data[[pc]])) {
                extra <- setdiff(levels(data[[pc]]), lvls)
                if (length(extra) > 0)
                    warning("'", pc, "': predicted class(es) ",
                            paste(extra, collapse = ", "),
                            " not in truth levels.", call. = FALSE)
            }
    }
    if (!is.null(w)) {
        if (length(w) != nrow(data))
            stop("length(w) = ", length(w), " but nrow(data) = ", nrow(data),
                 call. = FALSE)
        if (anyNA(w))   stop("w contains NA values.",       call. = FALSE)
        if (any(w < 0)) stop("w contains negative values.", call. = FALSE)
        if (sum(w) == 0) stop("Sum of weights is zero.",     call. = FALSE)
    }
    invisible(NULL)
}

#' Check asymptotic validity and issue targeted warnings
#' @noRd
check_asymptotic_validity <- function(n_eff, mcc, n_class, conf_mat, method) {
    if (is.null(conf_mat)) return(invisible(NULL))
    min_cell <- min(conf_mat[conf_mat > 0])
    if (n_eff < 100)
        warning("n_eff = ", round(n_eff, 1),
                ". Asymptotic CIs may be unreliable. Consider method = 'bootstrap'.",
                call. = FALSE)
    if (!is.null(mcc) && !is.na(mcc) && abs(mcc) > 0.8 &&
        n_eff < 500 && method %in% c("delta","delta_quad","Hawkins"))
        warning("|MCC| > 0.8 with n_eff = ", round(n_eff, 1),
                ". Fisher z coverage may be reduced. Consider method = 'bootstrap'.",
                call. = FALSE)
    if (min_cell < 5)
        warning("Sparse confusion matrix: min non-zero cell = ",
                round(min_cell, 2),
                ". Gradient estimates may be unstable.", call. = FALSE)
    invisible(NULL)
}

#' Recommend an inference method based on data characteristics
#' @noRd
suggest_method <- function(n_eff, mcc = NULL, n_class = 2L) {
    n_class <- if (is.null(n_class) || is.na(n_class)) 2L else as.integer(n_class)
    if (n_eff < 50)    return("bootstrap")
    if (n_class > 10)  return("Hawkins")
    return("delta")
}

#' Piecewise linear normalisation preserving the null (phi = 0)
#'
#' phi_norm = phi / |phi_min|  if phi < 0   (rescales [-|phi_min|, 0] \u2192 (-1, 0))
#' phi_norm = phi              if phi >= 0  (positive range unchanged)
#' @noRd
.normalize_phi <- function(phi, phi_min) {
    if (is.na(phi) || is.na(phi_min)) return(NA_real_)
    if (phi >= 0 || phi_min >= 0)     return(phi)
    phi / abs(phi_min)
}

#' Lowest value an MCC can take for a given true-class distribution
#'
#' The worst classifier puts nothing on the diagonal, so this minimises over
#' predicted margins p with sum(p) = 1 and 0 <= p_k <= 1 - t_k.
#' K = 2: -1. miM: -1/(K-1), whatever t is. Otherwise found numerically from
#' fixed starting points, so it uses no random numbers.
#' @noRd
.min_mcc_given_t <- function(t_vec, estimand = "miM_star") {
    K <- length(t_vec)
    if (K == 1L || max(t_vec) >= 1) return(NA_real_)
    if (estimand == "miM") return(-1 / (K - 1))
    if (K == 2L) return(-1)
    G    <- 1 - sum(t_vec^2);  odds <- t_vec / (1 - t_vec)
    obj  <- if (estimand == "maM")
                function(p) -mean(sqrt(odds * p / (1 - p)))
            else
                function(p) -sum(t_vec * p) / sqrt(G * (1 - sum(p^2)))
    cap  <- 1 - t_vec
    # nearest point of {sum(p) = 1, 0 <= p <= cap}
    proj <- function(v) {
        f <- function(s) sum(pmin(pmax(v + s, 0), cap)) - 1
        r <- stats::uniroot(f, c(-max(v) - 1, 1 - min(v)), tol = 1e-13)$root
        pmin(pmax(v + r, 0), cap)
    }
    best <- Inf
    starts <- c(list(rep(1 / K, K)), lapply(seq_len(K), function(k) as.numeric(seq_len(K) == k)))
    for (v in starts) {
        o <- stats::optim(v, function(v) obj(proj(v)), method = "Nelder-Mead",
                          control = list(maxit = 2000L * K, reltol = 1e-12))
        o <- stats::optim(o$par, function(v) obj(proj(v)), method = "Nelder-Mead",
                          control = list(maxit = 2000L * K, reltol = 1e-12))
        best <- min(best, o$value)
    }
    best
}

#' Add the lowest attainable value and the rescaled estimate to a fit
#'
#' [0.32.20] B-162. Negative values are divided by the size of the lowest
#' attainable value, so that the worst possible classifier scores -1. Values of 0
#' and above are unchanged. The interval is rescaled the same way; it treats the
#' true-class distribution as known.
#' @noRd
.normalize_mcc_fit <- function(fit) {
    fit$.est_norm   <- .normalize_phi(fit$.estimate, fit$.min_mcc)
    fit$.lower_norm <- .normalize_phi(unname(fit$.ci_lower), fit$.min_mcc)
    fit$.upper_norm <- .normalize_phi(unname(fit$.ci_upper), fit$.min_mcc)
    fit
}


## == #2  Input parsers ========================================================

#' Detect confusion matrix orientation from dimnames
#' @noRd
.detect_orientation <- function(mat, default = "truth_rows") {
    truth_kw <- c("truth","true","actual","reference","observed","label","class")
    pred_kw  <- c("pred","predicted","forecast","estimated")
    rn <- tolower(rownames(mat) %||% character(0))
    cn <- tolower(colnames(mat) %||% character(0))
    row_is_truth <- any(sapply(truth_kw, function(k) any(grepl(k, rn))))
    col_is_truth <- any(sapply(truth_kw, function(k) any(grepl(k, cn))))
    row_is_pred  <- any(sapply(pred_kw,  function(k) any(grepl(k, rn))))
    if (col_is_truth || row_is_pred) return("truth_cols")
    if (row_is_truth)                return("truth_rows")
    return(default)
}

#' Parse any supported MCC input into a canonical internal representation
#'
#' Returns a list with fixed fields regardless of input format.
#' Fields: TRUTH, PRED, confMat, prMat, nClass, N, W, N_eff, weighted,
#'         has_obs, has_probs, prob_mat, w, available_methods, input_format.
#' @noRd
parse_mcc_input <- function(data        = NULL,
                            truth       = NULL,
                            pred        = NULL,
                            prob_cols   = NULL,
                            conf_mat    = NULL,
                            n           = NULL,
                            w           = NULL,
                            orientation = c("truth_rows","truth_cols")) {
    orientation <- match.arg(orientation)
    has_df <- !is.null(data);  has_cm <- !is.null(conf_mat)
    if (!has_df && !has_cm)
        stop("Supply 'data' (data frame) or 'conf_mat' (confusion matrix).",
             call. = FALSE)
    if (has_df && has_cm)
        stop("Supply 'data' or 'conf_mat', not both.", call. = FALSE)

    # -- Formats B / C: confusion matrix --------------------------------------
    if (has_cm) {
        if (!is.matrix(conf_mat) || nrow(conf_mat) != ncol(conf_mat))
            stop("conf_mat must be a square numeric matrix.", call. = FALSE)
        if (any(conf_mat < 0))
            stop("conf_mat contains negative values.", call. = FALSE)
        orient   <- .detect_orientation(conf_mat, default = orientation)
        if (orient == "truth_cols") conf_mat <- t(conf_mat)
        nClass   <- nrow(conf_mat)
        mat_sum  <- sum(conf_mat)
        is_prop  <- isTRUE(all.equal(mat_sum, 1, tolerance = 1e-6))
        if (is_prop) {
            if (is.null(n))
                stop("conf_mat contains proportions (sums to 1). ",
                     "Supply n = <sample size>.", call. = FALSE)
            prMat    <- conf_mat;  N <- as.integer(n)
            countMat <- round(prMat * N);  fmt <- "C"
        } else {
            N        <- as.integer(round(mat_sum))
            prMat    <- conf_mat / mat_sum
            countMat <- conf_mat;  fmt <- "B"
        }
        if (!is.null(w))
            warning("Observation weights ignored for confusion matrix inputs.",
                    call. = FALSE)
        return(list(
            TRUTH = NULL, PRED = NULL, confMat = countMat, prMat = prMat,
            nClass = nClass, N = N, W = N, N_eff = N, weighted = FALSE,
            has_obs = FALSE, has_probs = FALSE, prob_mat = NULL,
            w = rep(1, N),
            available_methods = c("delta","delta_quad","Hawkins","bootstrap"),
            input_format = fmt
        ))
    }

    # -- Formats A / D: data frame ---------------------------------------------
    has_probs <- !is.null(prob_cols)
    has_pred  <- !is.null(pred) && nchar(pred) > 0

    if (!has_probs && !has_pred)
        stop("Supply 'pred' (hard predictions) or 'prob_cols' (soft probabilities).",
             call. = FALSE)
    if (is.null(truth))
        stop("'truth' column name is required for data frame input.", call. = FALSE)

    if (has_probs && !has_pred) {
        # Format D \u2014 argmax to get hard predictions
        soft <- as.matrix(data[, prob_cols, drop = FALSE])
        if (any(rowSums(soft) < .Machine$double.eps)) {
            warning("Some rows of prob_cols sum to zero; skipping normalisation.",
                    call. = FALSE)
        } else {
            bad <- which(abs(rowSums(soft) - 1) > 1e-4)
            if (length(bad) > 0)
                warning(length(bad), " row(s) of prob_cols do not sum to 1; ",
                        "normalising.", call. = FALSE)
            soft <- soft / rowSums(soft)
        }
        data[[".__pred__"]] <- max.col(soft)
        pred     <- ".__pred__"
        prob_mat <- soft
        fmt      <- "D"
    } else {
        prob_mat <- NULL
        fmt      <- "A"
    }

    validate_mcc_inputs(data, truth, pred, w = w)
    N  <- nrow(data)
    w  <- w %||% rep(1, N)
    W  <- sum(w)
    weighted <- !isTRUE(all.equal(as.numeric(w), rep(1, N)))
    N_eff <- if (weighted) W^2 / sum(w^2) else as.numeric(N)

    # Build class index mapping (handles factor, character, integer)
    truth_vec <- data[[truth]];  pred_vec <- data[[pred]]
    if (is.factor(truth_vec)) {
        classes <- levels(truth_vec)
    } else {
        classes <- sort(unique(c(as.character(truth_vec),
                                 as.character(pred_vec))))
    }
    nClass <- length(classes)
    TRUTH  <- match(as.character(truth_vec), classes)
    PRED   <- match(as.character(pred_vec),  classes)

    # Confusion matrix (rows = truth, cols = pred)
    countMat <- matrix(0L, nClass, nClass,
                       dimnames = list(classes, classes))
    for (i in seq_len(N))
        countMat[TRUTH[i], PRED[i]] <- countMat[TRUTH[i], PRED[i]] + w[i]
    prMat <- countMat / W

    list(
        TRUTH = TRUTH, PRED = PRED,
        confMat = countMat, prMat = prMat,
        nClass = nClass, N = N, W = W, N_eff = N_eff,
        weighted = weighted, has_obs = TRUE,
        has_probs = has_probs, prob_mat = prob_mat,
        w = w,
        available_methods = c("delta","delta_quad","Hawkins","bootstrap"),
        input_format = fmt
    )
}


#' @noRd
.check_method_compat <- function(method, available, input_format) {
    if (method %in% available) return(invisible(NULL))
    fmt_desc <- switch(input_format,
        A = "raw data frame", B = "count confusion matrix",
        C = "probability matrix", D = "soft-probability data frame",
        "unknown format")
    stop("method = '", method, "' is not available for ", fmt_desc, ". ",
         "Available: ", paste(available, collapse = ", "), ".", call. = FALSE)
}


## == #3  Estimand helpers ====================================================

#' Compute miM* (Gorodkin/Pearson) point estimate and K\u00b2-gradient
#' @noRd
.compute_miM_star <- function(prVec, prMat, t_vec, p_vec, nClass) {
    K2     <- nClass^2
    c_val  <- sum(diag(prMat))
    Gval   <- as.vector(1 - t_vec %*% t_vec)
    Hval   <- as.vector(1 - p_vec %*% p_vec)
    GHsqrt <- sqrt(Gval * Hval)
    MCC    <- as.vector((c_val - as.vector(t_vec %*% p_vec)) / GHsqrt)

    # Indicator / aggregation matrices (F/G/H polynomial approach)
    cs   <- matrix(0, K2, K2);  s2 <- matrix(1, K2, K2)
    tMat <- matrix(0, nClass, K2);  pMat <- matrix(0, K2, nClass)
    cs[seq(1L, K2, by = nClass + 1L), ] <- 1
    for (i in 0L:(nClass - 1L)) {
        tMat[i + 1L, (i*nClass + 1L):((i + 1L)*nClass)] <- 1
        pMat[seq(i + 1L, K2, by = nClass), i + 1L] <- 1
    }
    tp <- t(pMat %*% tMat);  t2 <- t(tMat) %*% tMat;  p2 <- pMat %*% t(pMat)
    df <- (cs - tp) + t(cs - tp)
    dg <- (s2 - t2) + t(s2 - t2)
    dh <- (s2 - p2) + t(s2 - p2)

    dphi <- numeric(K2)
    for (k in seq_len(K2))
        dphi[k] <- as.vector(
            (df[k, ] %*% prVec) / GHsqrt -
            MCC / 2 * ((dg[k, ] %*% prVec) / Gval +
                       (dh[k, ] %*% prVec) / Hval))

    list(MCC = MCC, dphi = dphi,
         Gval = Gval, Hval = Hval, GHsqrt = GHsqrt,
         c_val = c_val)
}

#' Compute maM (macro-averaged) point estimate and K\u00b2-gradient
#' Delegates to compute_maM_stats() from MCC_Functions.R / #4 of that file.
#' Re-implemented here to keep corrInfer_mcc.R self-contained.
#' @noRd
.compute_maM <- function(prMat, t_vec, p_vec, nClass) {
    K <- nClass;  K2 <- K^2
    biM_k <- Ak_v <- Bk_v <- Ck_v <- sqBC_v <- numeric(K)
    for (k in seq_len(K)) {
        bk <- t_vec[k];  pk <- p_vec[k];  ck <- prMat[k, k]
        Ak <- ck - bk*pk;  Bk <- bk*(1-bk);  Ck <- pk*(1-pk)
        sq <- sqrt(Bk * Ck)
        Ak_v[k] <- Ak;  Bk_v[k] <- Bk;  Ck_v[k] <- Ck;  sqBC_v[k] <- sq
        biM_k[k] <- if (sq < .Machine$double.eps) NA_real_ else Ak / sq
    }
    maM      <- mean(biM_k, na.rm = TRUE)
    dphi_maM <- numeric(K2)
    for (k0 in 0L:(K - 1L)) {
        k1 <- k0 + 1L;  if (is.na(biM_k[k1])) next
        bk <- t_vec[k1];  pk <- p_vec[k1]
        Ak <- Ak_v[k1];  Bk <- Bk_v[k1];  Ck <- Ck_v[k1]
        sqBC <- sqBC_v[k1];  BkCk <- Bk * Ck
        dp      <- k0*K + k0 + 1L
        dA_d    <- 1 - pk - bk;  dB_d <- 1 - 2*bk;  dC_d <- 1 - 2*pk
        dq_d    <- (dB_d*Ck + Bk*dC_d) / (2*sqBC)
        dphi_maM[dp] <- dphi_maM[dp] + (dA_d*sqBC - Ak*dq_d) / (BkCk * K)
        for (j0 in 0L:(K - 1L)) {
            if (j0 == k0) next
            fp      <- k0*K + j0 + 1L
            dA_fn   <- -pk;  dB_fn <- 1 - 2*bk
            dq_fn   <- (dB_fn * Ck) / (2*sqBC)
            dphi_maM[fp] <- dphi_maM[fp] + (dA_fn*sqBC - Ak*dq_fn) / (BkCk * K)
        }
        for (i0 in 0L:(K - 1L)) {
            if (i0 == k0) next
            fp      <- i0*K + k0 + 1L
            dA_fp   <- -bk;  dC_fp <- 1 - 2*pk
            dq_fp   <- (Bk * dC_fp) / (2*sqBC)
            dphi_maM[fp] <- dphi_maM[fp] + (dA_fp*sqBC - Ak*dq_fp) / (BkCk * K)
        }
    }
    list(MCC = maM, dphi = dphi_maM, biM_k = biM_k,
         Gval = NA_real_, Hval = NA_real_, GHsqrt = NA_real_)
}

#' Compute miM (micro-averaged) point estimate and K\u00b2-gradient
#' @noRd
.compute_miM <- function(prVec, nClass) {
    K2  <- nClass^2
    MCC <- (nClass * sum(prVec[seq(1L, K2, by = nClass + 1L)]) - 1) /
           (nClass - 1)
    dphi <- numeric(K2)
    dphi[seq(1L, K2, by = nClass + 1L)] <- nClass / (nClass - 1)
    list(MCC = MCC, dphi = dphi,
         Gval = NA_real_, Hval = NA_real_, GHsqrt = NA_real_)
}


## == #4  Method helpers ======================================================

#' Hawkins U-statistic SE for miM* (A/D inputs only)
#'
#' Computes per-observation h\u2081 projections (v_A, v_B, v_C) and the 3\u00d73
#' Hawkins covariance S, then derives SE on both MCC and Fisher z scales.
#' Stores h\u2081 projections for later use by compare() paired path.
#'
#' @param TRUTH   Integer n-vector of true class indices
#' @param PRED    Integer n-vector of predicted class indices
#' @param prMat   K\u00d7K proportion matrix
#' @param MCC     Scalar miM* estimate
#' @param Gval    Scalar G = 1 - sum(t\u00b2)
#' @param Hval    Scalar H = 1 - sum(p\u00b2)
#' @param GHsqrt  Scalar sqrt(G\u00b7H)
#' @param c_val   Scalar sum of diagonal proportions
#' @param w       Numeric weight vector (rep(1,N) if unweighted)
#' @param W       Scalar sum of weights
#' @param weighted Logical
#' @return List: SE, zSE, h1_A, h1_B, h1_C, g, g_z, S
#' @noRd
.hawkins_mcc <- function(TRUTH, PRED, prMat, MCC,
                          Gval, Hval, GHsqrt, c_val,
                          w, W, weighted) {
    t_vec <- rowSums(prMat);  p_vec <- colSums(prMat)
    t_i   <- t_vec[TRUTH];    p_i   <- p_vec[PRED]

    # h\u2081 projections \u2014 per-observation contributions
    v_A <- as.numeric(TRUTH == PRED) + c_val - t_i - p_i  # numerator F
    v_B <- 2 * (1 - p_i)                                   # denominator H
    v_C <- 2 * (1 - t_i)                                   # denominator G

    # Gradient scalars mapping (F, H, G) \u2192 MCC and arctanh(MCC)
    g   <- c(1/(2*GHsqrt), -MCC/(4*Hval), -MCC/(4*Gval))
    g_z <- g / (1 - MCC^2)

    if (!weighted) {
        S   <- cov(cbind(v_A, v_B, v_C))
        N   <- length(TRUTH)
        SE  <- sqrt(4/N * as.vector(t(g)   %*% S %*% g))
        zSE <- sqrt(4/N * as.vector(t(g_z) %*% S %*% g_z))
    } else {
        wn  <- w / W
        vb  <- c(sum(wn*v_A), sum(wn*v_B), sum(wn*v_C))
        pc  <- cbind(v_A - vb[1], v_B - vb[2], v_C - vb[3])
        Sw  <- t(pc * (w/W)) %*% pc
        SE  <- sqrt(4 * as.vector(t(g)   %*% Sw %*% g))
        zSE <- sqrt(4 * as.vector(t(g_z) %*% Sw %*% g_z))
        S   <- Sw
    }
    list(SE = SE, zSE = zSE,
         h1_A = v_A, h1_B = v_B, h1_C = v_C,
         g = g, g_z = g_z, S = S)
}


#' Bootstrap CI for corr_mcc via multinomial resampling from a confusion matrix
#'
#' Used when only a confusion matrix is available (no subject-level data).
#' Resamples by drawing new confusion matrices from Multinomial(N, pi_hat).
#' @noRd
.bootstrap_mcc_cm <- function(confMat, N, estimand, n_boot, transform_eff = "atanh") {
    pi_hat  <- as.vector(t(confMat)) / N   # row-major vectorisation (truth × pred)
    K       <- nrow(confMat)
    K2      <- K * K

    boot_est <- replicate(as.integer(n_boot), {
        new_counts <- as.integer(rmultinom(1L, N, pi_hat))
        new_cm     <- matrix(new_counts, K, K, byrow = TRUE)
        pr         <- new_cm / N
        t_v        <- rowSums(pr);  p_v <- colSums(pr)
        tryCatch({
            est <- switch(estimand,
                miM_star = .compute_miM_star(as.vector(t(pr)), pr, t_v, p_v, K)$MCC,
                maM      = .compute_maM(pr, t_v, p_v, K)$MCC,
                miM      = .compute_miM(as.vector(t(pr)), K)$MCC
            )
            est
        }, error = function(e) NA_real_)
    })

    valid <- boot_est[!is.na(boot_est)]
    if (length(valid) < n_boot * 0.5)
        warning("Bootstrap (conf_mat): ", as.integer(n_boot) - length(valid),
                " of ", n_boot, " resamples returned NA.", call. = FALSE)

    eps <- .Machine$double.eps^0.5
    ci  <- if (length(valid) < 2L) {
        list(lower = NA_real_, upper = NA_real_)
    } else if (transform_eff == "atanh") {
        zv <- atanh(pmin(pmax(valid, -1 + eps), 1 - eps))
        list(lower = tanh(quantile(zv, 0.025, names = FALSE)),
             upper = tanh(quantile(zv, 0.975, names = FALSE)))
    } else if (transform_eff == "logit") {
        pv <- pmin(pmax(valid, eps), 1 - eps)
        lv <- log(pv / (1 - pv))
        list(lower = 1/(1 + exp(-quantile(lv, 0.025, names = FALSE))),
             upper = 1/(1 + exp(-quantile(lv, 0.975, names = FALSE))))
    } else {
        list(lower = quantile(valid, 0.025, names = FALSE),
             upper = quantile(valid, 0.975, names = FALSE))
    }

    list(
        SE           = if (length(valid) > 1L) sd(valid) else NA_real_,
        ci_lower     = unname(ci$lower),
        ci_upper     = unname(ci$upper),
        n_boot_valid = length(valid)
    )
}


#' @noRd
.bootstrap_mcc <- function(data, truth, pred, prob_cols, estimand,
                            w, weighted, n_boot, transform_eff = "atanh") {
    N       <- nrow(data)
    # "delta" not "delta_quad": numerically identical (asserted at Stage 0 to
    # 1e-12) but O(K^2) rather than O(K^4), and this runs n_boot times per
    # call -- the one place in the module where the cost actually compounds.
    inner_m <- "delta"
    inner_t <- if (estimand == "miM") "none" else transform_eff
    boot_pred      <- if (!is.null(pred) && pred != ".__pred__") pred else NULL
    boot_prob_cols <- prob_cols

    boot_est <- replicate(as.integer(n_boot), {
        idx <- sample(N, replace = TRUE)
        tryCatch({
            fit <- .mcc_fit_internal(
                data      = data[idx, drop = FALSE],
                truth     = truth,
                pred      = boot_pred,
                prob_cols = boot_prob_cols,
                method    = inner_m,
                transform = "none",   # raw estimates; transform applied below
                estimand  = estimand,
                w         = if (weighted) w[idx] else NULL,
                warn      = FALSE
            )
            fit$.estimate
        }, error = function(e) NA_real_)
    })

    valid <- boot_est[!is.na(boot_est)]
    if (length(valid) < n_boot * 0.9)
        warning("Bootstrap: ", as.integer(n_boot) - length(valid), " of ",
                n_boot, " resamples returned NA.", call. = FALSE)
    eps <- .Machine$double.eps^0.5
    ci  <- if (transform_eff == "atanh") {
        zv <- atanh(pmin(pmax(valid, -1 + eps), 1 - eps))
        list(lower = tanh(quantile(zv, 0.025)),
             upper = tanh(quantile(zv, 0.975)))
    } else if (transform_eff == "logit") {
        pv <- pmin(pmax(valid, eps), 1 - eps)
        lv <- log(pv / (1 - pv))
        list(lower = 1/(1+exp(-quantile(lv, 0.025))),
             upper = 1/(1+exp(-quantile(lv, 0.975))))
    } else {
        list(lower = quantile(valid, 0.025),
             upper = quantile(valid, 0.975))
    }

    list(
        SE           = sd(valid),
        ci_lower     = unname(ci$lower),
        ci_upper     = unname(ci$upper),
        n_boot_valid = length(valid)
    )
}


## == #5  Primary entry point ==================================================

#' Fit an MCC inference object (internal workhorse)
#'
#' Separated from corr() so bootstrap can call it recursively on sub-samples
#' without going through argument parsing again.
#' @noRd
.mcc_fit_internal <- function(data        = NULL,
                               truth       = NULL,
                               pred        = NULL,
                               prob_cols   = NULL,
                               conf_mat    = NULL,
                               n           = NULL,
                               orientation = "truth_rows",
                               alpha       = 0.05,
                               method      = "delta",
                               transform   = "auto",
                               estimand    = "miM_star",
                               ha          = "two-sided",
                               w           = NULL,
                               n_boot      = 2000L,
                               warn        = TRUE,
                               normalize   = FALSE) {

    .check_retired_method(method, "corr_mcc()")
    method <- match.arg(method,
        c("delta","delta_quad","Hawkins","bootstrap"))
    transform_eff <- .resolve_transform("mcc", transform)


    # -- Parse input -----------------------------------------------------------
    inp <- parse_mcc_input(data = data, truth = truth, pred = pred,
                           prob_cols = prob_cols, conf_mat = conf_mat,
                           n = n, w = w, orientation = orientation)

    # -- Hawkins restricted to miM_star ----------------------------------------
    if (method == "Hawkins" && estimand != "miM_star") {
        warning("method = 'Hawkins' is implemented for estimand = 'miM_star' only. ",
                "Falling back to method = 'delta'.", call. = FALSE)
        method <- "delta"
    }
    .check_method_compat(method, inp$available_methods, inp$input_format)

    # -- Unpack ----------------------------------------------------------------
    TRUTH    <- inp$TRUTH;    PRED     <- inp$PRED
    confMat  <- inp$confMat;  prMat    <- inp$prMat
    nClass   <- inp$nClass;   N        <- inp$N
    W        <- inp$W;        N_eff    <- inp$N_eff
    weighted <- inp$weighted; w_use    <- inp$w
    t_vec    <- rowSums(prMat);  p_vec <- colSums(prMat)
    K2       <- nClass^2;    prVec <- c(t(prMat))

    if (warn && method != "bootstrap")
        check_asymptotic_validity(N_eff, NULL, nClass, confMat, method)

    # -- Data hash (for paired-comparison auto-detection later) ----------------
    dhash <- if (inp$has_obs)
        .data_hash(N, TRUTH)
    else
        NA_character_

    # -- Theoretical minimum MCC (only computed when normalize = TRUE) -----------
    phi_min <- if (normalize) .min_mcc_given_t(t_vec, estimand) else NA_real_

    # -- Degenerate single-class -----------------------------------------------
    if (nClass == 1L) {
        return(new_corr_fit(
            .estimate     = NA_real_,
            .measure      = "mcc",
            .estimand     = estimand,
            .method       = method,
            .n            = N,
            .n_eff        = N_eff,
            .n_class      = 1L,
            .alpha        = alpha,
            .pi_vec       = prVec,
            .conf_mat     = confMat,
            .data_hash    = dhash,
            .truth_vec    = TRUTH,
            .pred_vec     = PRED,
            .prob_mat     = inp$prob_mat,
            .min_mcc      = NA_real_,
            .z_transform  = "none",
            .input_format = inp$input_format
        ))
    }

    # -- Point estimate and gradient -------------------------------------------
    est_res <- switch(estimand,
        miM_star = .compute_miM_star(prVec, prMat, t_vec, p_vec, nClass),
        maM      = .compute_maM(prMat, t_vec, p_vec, nClass),
        miM      = .compute_miM(prVec, nClass)
    )
    MCC    <- est_res$MCC
    dphi   <- est_res$dphi
    Gval   <- est_res$Gval
    Hval   <- est_res$Hval
    GHsqrt <- est_res$GHsqrt

    if (warn && method != "bootstrap")
        check_asymptotic_validity(N_eff, MCC, nClass, confMat, method)

    dzphi <- if (!is.na(MCC) && abs(MCC) < 1) dphi / (1 - MCC^2) else rep(NA_real_, K2)
    zMCC  <- if (!is.na(MCC) && abs(MCC) < 1) atanh(MCC) else NA_real_

    # -- Delta-method \u03a3(\u03c0) (shared by simple, Fisher, Hawkins delta fallback) --
    sigma <- scale <- NULL
    if (method %in% c("delta", "delta_quad")) {
        if (!weighted) {
            # "delta" never materialises sigma in the unweighted case --
            # building it would defeat the point, since varMat() IS the
            # O(K^4) step. "delta_quad" always builds it: that is what makes
            # it an independent implementation and therefore usable as the
            # Stage 0 cross-check.
            sigma <- if (method == "delta_quad") varMat(prVec) else NULL
            scale <- 1/W
        } else {
            sigma <- build_sigma_weighted(TRUTH, PRED, prVec, w_use, nClass)
            scale <- 1
        }
    }

    # -- Initialise result fields ----------------------------------------------
    se       <- NA_real_;  z_se    <- NA_real_
    p_value  <- NA_real_
    ci_lower <- NA_real_;  ci_upper <- NA_real_
    h1_A <- h1_B <- h1_C <- g <- g_z <- S3 <- NULL
    n_boot_valid <- NA_integer_

    # -- Method branches -------------------------------------------------------
    if (!is.na(MCC)) {

        if (method == "delta_quad") {
            # O(K^4) full delta method \u2014 Itaya et al. (2025)
            se   <- sqrt(as.vector(t(dphi) %*% sigma %*% dphi) * scale)
            z_se <- .se_to_z_se(se, MCC, transform_eff)
            ci   <- .apply_transform_ci(MCC, se, z_se, transform_eff, alpha, ha)
            ci_lower <- ci$lower;  ci_upper <- ci$upper;  p_value <- ci$p_value

        } else if (method == "delta") {
            # Canonical delta method for MCC \u2014 Tamura et al. (2025), Sec 3.1.
            # Named "delta" for consistency with every other measure in the
            # package; MCC was previously the lone outlier calling its delta
            # method "delta_quad", which is part of why it needs its own spec
            # grid and special-casing in the simulation harness.
            #
            # Tamura et al. give the asymptotic variance as
            #     grad^T phi(pi) grad / n,   phi(pi) = diag(pi) - pi pi^T
            # and for that particular covariance the quadratic form collapses:
            #     d^T (diag(pi) - pi pi^T) d = sum_i pi_i d_i^2 - (sum_i pi_i d_i)^2
            # i.e. Var(D) for the discrete rv D taking value d_i w.p. pi_i.
            # O(K^2) in two reductions, with no K^2 x K^2 matrix allocated.
            #
            # WEIGHTED INPUT still uses the explicit quadratic form. That is
            # not a fallback to a different METHOD -- it is the same delta
            # method applied to the covariance the data actually has. The
            # sandwich estimator is not of the form diag(pi) - pi pi^T, so the
            # O(K^2) identity simply does not hold for it and there is nothing
            # to shortcut.
            if (weighted) {
                qform <- as.vector(t(dphi) %*% sigma %*% dphi)
            } else {
                qform <- sum(prVec * dphi^2) - sum(prVec * dphi)^2
            }
            se       <- sqrt(max(qform, 0) * scale)
            z_se     <- .se_to_z_se(se, MCC, transform_eff)
            ci       <- .apply_transform_ci(MCC, se, z_se, transform_eff, alpha, ha)
            ci_lower <- ci$lower;  ci_upper <- ci$upper;  p_value <- ci$p_value

        } else if (method == "Hawkins") {
            # Expand conf_mat to subject-level vectors if needed
            TRUTH_H <- TRUTH; PRED_H <- PRED
            if (is.null(TRUTH_H) || length(TRUTH_H) == 0L) {
                idx_nz  <- which(confMat > 0L, arr.ind = TRUE)
                TRUTH_H <- rep(idx_nz[, 1L], confMat[idx_nz])
                PRED_H  <- rep(idx_nz[, 2L], confMat[idx_nz])
            } else { PRED_H <- PRED }
            hk   <- .hawkins_mcc(TRUTH_H, PRED_H, prMat, MCC,
                                  Gval, Hval, GHsqrt, est_res$c_val,
                                  w_use, W, weighted)
            se   <- hk$SE;  z_se <- hk$zSE
            h1_A <- hk$h1_A;  h1_B <- hk$h1_B;  h1_C <- hk$h1_C
            g    <- hk$g;     g_z  <- hk$g_z;    S3   <- hk$S
            # Hawkins computes both raw SE and z_se; use transform_eff for CI
            ci   <- .apply_transform_ci(MCC, se, z_se, transform_eff, alpha, ha)
            ci_lower <- ci$lower;  ci_upper <- ci$upper;  p_value <- ci$p_value

        } else if (method == "bootstrap") {
            if (!is.null(data)) {
                bt <- .bootstrap_mcc(data, truth, pred, prob_cols, estimand,
                                     w_use, weighted, n_boot, transform_eff)
            } else {
                # Bootstrap via multinomial resampling from confMat
                bt <- .bootstrap_mcc_cm(confMat, N, estimand,
                                        n_boot, transform_eff)
            }
            se           <- bt$SE
            ci_lower     <- bt$ci_lower
            ci_upper     <- bt$ci_upper
            n_boot_valid <- as.integer(bt$n_boot_valid)
            # [0.31.19] OPEN-15. The delta and Hawkins branches both populate
            # z_se via .se_to_z_se(); this branch did not, so a bootstrap fit
            # carried .z_se = NA while still declaring .z_transform = "atanh".
            # It worked only because .ci_with_transform()'s missing-.z_se
            # fallback happens to cover "atanh" -- i.e. by luck of which
            # transform this measure uses, not by design. Nothing failed, so
            # nothing would have caught it if that fallback's scope changed.
            z_se         <- .se_to_z_se(se, MCC, transform_eff)
        }
    }

    # -- miM: chance value from the margins ------------------------------------
    # [0.32.20] B-161. With unrelated labels miM averages (K sum(t p) - 1)/(K - 1),
    # which is 0 only when a margin is even. Until 0.32.19 it was tested against 0.
    # The chance value is estimated from the same subjects, so the SE of the test
    # is that of miM - chance. It is taken at independence, as Fleiss, Cohen &
    # Everitt (1969) do for kappa: with classes at 80/15/5 and n = 50 this rejects
    # 4% of the time under independence, and the SE at the data 14%.
    chance <- null_se <- V1 <- NULL
    if (estimand == "miM" && !is.na(MCC)) {
        chance  <- (nClass * sum(t_vec * p_vec) - 1) / (nClass - 1)
        d       <- nClass / (nClass - 1) *
                   (diag(nClass) - matrix(p_vec, nClass, nClass) -
                    matrix(t_vec, nClass, nClass, byrow = TRUE))
        V       <- function(P) max(0, sum(P * d^2) - sum(P * d)^2)
        V1      <- V(prMat)                                   # at the data, for planning
        null_se <- sqrt(V(outer(t_vec, p_vec)) / N_eff)
        if (method != "bootstrap" && null_se > 0) {
            z0      <- (MCC - chance) / null_se
            p_value <- switch(ha, "two-sided" = 2 * pnorm(-abs(z0)),
                              "greater" = pnorm(-z0), "less" = pnorm(z0))
        }
    }

    # -- Assemble corr_fit -----------------------------------------------------
    fit <- new_corr_fit(
        .estimate     = MCC,
        .measure      = "mcc",
        .estimand     = estimand,
        .method       = method,
        .n            = N,
        .n_eff        = N_eff,
        .n_class      = nClass,
        .alpha        = alpha,
        .se           = se,
        .z_se         = z_se,
        .z_transform  = transform_eff,
        .p_value      = p_value,
        .ci_lower     = ci_lower,
        .ci_upper     = ci_upper,
        # Sufficient statistics (enable downstream inference)
        .pi_vec       = prVec,
        .sigma        = sigma,
        .dphi         = dphi,
        .G            = Gval,
        .H            = Hval,
        # Hawkins projections (NULL for simple/Fisher/bootstrap)
        .h1_A         = h1_A,
        .h1_B         = h1_B,
        .h1_C         = h1_C,
        .if_obs       = if (inp$has_obs)
                            .if_table(dphi, TRUTH, PRED, nClass, w_use) else NULL,
        # Data provenance
        .conf_mat     = confMat,
        .data_hash    = dhash,
        .truth_vec    = TRUTH,
        .pred_vec     = PRED,
        .prob_mat     = inp$prob_mat,
        # MCC-specific extras
        .min_mcc      = phi_min,
        .n_boot       = n_boot_valid,
        .input_format = inp$input_format,
        # Class balance diagnostics
        .truth_balance = -sum(t_vec * log(t_vec + .Machine$double.eps)) /
                          log(nClass),
        .precision     = diag(prMat) / p_vec,
        .recall        = diag(prMat) / t_vec
    )

    # -- Normalization (optional, post-hoc) ------------------------------------
    if (!is.null(null_se)) {
        fit$.null <- chance;  fit$.null_se <- null_se;  fit$.null_V1 <- V1
    }
    if (normalize) fit <- .normalize_mcc_fit(fit)
    .post_process_fit(fit)
}


#' Fit a correlation for measure = "mcc"
#'
#' This is the MCC method of the package-level \code{corr()} generic.
#' Calling \code{corr(data, ..., measure = "mcc")} dispatches here.
#'
#' @param data        Data frame (Formats A / D) or NULL if using conf_mat
#' @param truth       Column name of true class labels
#' @param pred        Column name of hard predictions (Format A)
#' @param prob_cols   Column names of soft probabilities (Format D)
#' @param conf_mat    K\u00d7K count or proportion matrix (Formats B / C)
#' @param n           Sample size; required for proportion conf_mat (Format C)
#' @param orientation Confusion matrix orientation ("truth_rows" / "truth_cols")
#' @param alpha       Significance level (default 0.05)
#' @param method      "simple", "Fisher", "Hawkins" (A/D only), "bootstrap" (A/D only)
#' @param transform Variance-stabilising transform for CI construction.
#'   \code{"auto"} (default) selects \code{"atanh"} for measures bounded on
#'   minus-1 to 1 and \code{"logit"} for measures bounded on 0 to 1.
#'   \code{"none"} produces raw-scale symmetric CIs.
#' @param estimand    "miM_star" (default), "maM", or "miM". Unrelated labels give miM
#'                    an average above 0 when classes are unequal. The p-value,
#'                    \code{test()}, \code{power()} and \code{size()} use that chance
#'                    value, estimated from the margins, unless another is given.
#' @param ha          Alternative hypothesis: "two-sided", "greater", "less"
#' @param w           Observation weight vector (A/D only)
#' @param n_boot      Bootstrap resamples when method = "bootstrap" (default 2000)
#' @param warn        If FALSE, suppress asymptotic validity warnings
#' @param normalize   If TRUE, also give the lowest value attainable with these true
#'                    classes (.min_mcc) and the estimate and interval with their
#'                    negative part divided by its size (.est_norm, .lower_norm,
#'                    .upper_norm), so that the worst possible classifier scores -1.
#' @return S3 object of class "corr_fit" with measure = "mcc"
#' @export
corr_mcc <- function(data        = NULL,
                     truth       = NULL,
                     pred        = NULL,
                     prob_cols   = NULL,
                     conf_mat    = NULL,
                     n           = NULL,
                     orientation = c("truth_rows","truth_cols"),
                     alpha       = 0.05,
                     method      = c("auto","delta","delta_quad","Hawkins","bootstrap"),
                     transform   = c("auto","atanh","logit","none"),
                     estimand    = c("miM_star","maM","miM"),
                     ha          = c("two-sided","greater","less"),
                     w           = NULL,
                     n_boot      = 2000L,
                     warn        = TRUE,
                     normalize   = FALSE,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {

    .check_retired_method(method, "corr_mcc()")  # before match.arg
    method      <- match.arg(method)
    transform   <- match.arg(transform)
    estimand    <- match.arg(estimand)
    ha          <- match.arg(ha)
    orientation <- match.arg(orientation)
    if (method == "auto") method <- suggest_method(
        n_eff   = if (!is.null(data)) nrow(data) else if (!is.null(n)) n else 200L,
        n_class = NA_integer_  # will be resolved inside
    )

    fit <- .mcc_fit_internal(
        data = data, truth = truth, pred = pred, prob_cols = prob_cols,
        conf_mat = conf_mat, n = n, orientation = orientation,
        alpha = alpha, method = method, transform = transform,
        estimand = estimand, ha = ha,
        w = w, n_boot = n_boot, warn = warn, normalize = normalize
    )
    # Apply test_assumptions at the corr_mcc level
    if (!isFALSE(test_assumptions)) {
        fit$tests <- tryCatch(
            check_assumptions(fit, data = NULL,
                              tests = if (isTRUE(test_assumptions)) "auto"
                                      else test_assumptions,
                              alpha = alpha_assumptions),
            error = function(e) NULL
        )
    }
    fit
}


#' Planning for miM against its chance value
#'
#' [0.32.20] B-161. Takes the chance value and the variance of (miM - chance)
#' from the fit, so the margins are those of the pilot data. Gives power when n is
#' supplied and the smallest n when power is.
#' @noRd
.miM_plan <- function(x, n, power, r1, alpha, ha) {
    r1    <- r1 %||% x$.estimate;  r0 <- x$.null
    alpha <- alpha %||% x$.alpha %||% 0.05
    s0    <- sqrt(x$.n_eff) * x$.null_se;  s1 <- sqrt(x$.null_V1)
    za    <- qnorm(1 - alpha / if (ha == "two-sided") 2 else 1)
    f     <- function(n) {
        up <- pnorm((sqrt(n) * (r1 - r0) - za * s0) / s1)
        lo <- pnorm((-sqrt(n) * (r1 - r0) - za * s0) / s1)
        switch(ha, "two-sided" = up + lo, "greater" = up, "less" = lo)
    }
    out <- list(r0 = r0, r1 = r1, alpha = alpha, scale = "original", ha = ha,
                measure = "mcc", estimand = "miM", variance_src = "delta, chance value estimated",
                margins_src = "from fit")
    if (is.null(power)) {
        n <- n %||% x$.n
        return(structure(c(list(power = f(n), n = n), out), class = "corr_power"))
    }
    if (r1 == r0 || (ha == "greater" && r1 < r0) || (ha == "less" && r1 > r0))
        stop("size(): r1 must differ from the chance value, ", signif(r0, 3),
             ", in the direction of ha.", call. = FALSE)
    hi <- 4;  while (f(hi) < power && hi < 1e9) hi <- hi * 2
    lo <- hi / 2
    while (hi - lo > 1) { m <- (lo + hi) %/% 2; if (f(m) >= power) hi <- m else lo <- m }
    structure(c(list(n = hi, power = power, power_target = power,
                     power_achieved = f(hi)), out), class = "corr_size")
}


## == End of corrInfer_mcc.R (==========================================)
