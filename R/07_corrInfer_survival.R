# Title:  corrInfer \u2014 Survival Concordance Measures (Session 2.19)
# Session: 2.19
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-26
# -----------------------------------------------------------------------------
#
# Three concordance measures for survival/time-to-event outcomes:
#
# -- AUC (DeLong) -------------------------------------------------------------
#   AUC = U / (n\u2081\u00b7n\u2080) = P(score_i > score_j | event_i=1, event_j=0)
#   For binary outcome (ignoring censoring); standard Mann-Whitney AUC.
#   SE: DeLong (1988) V-statistic variance.
#   h\u2081: group-specific V-vectors stored in .h1_A (group-1) and .h1_B (group-0).
#   Equivalent to rank-biserial r (session 2.12) for binary outcome.
#   Note: For survival data with censoring, Harrell's C or Uno's C is preferred.
#
# -- Harrell's C --------------------------------------------------------------
#   C = #{concordant usable pairs} / #{usable pairs}
#   Usable pair (i,j): t_i < t_j and event_i = 1 (i is uncensored).
#   Concordant: risk_i > risk_j (subject i had higher predicted hazard).
#   Ties: contribute 0.5 to the numerator.
#   Ref: Harrell (1982) Prog. Cardiovasc. Dis. 25:103\u20139.
#
#   SE: DeLong-style V-vector decomposition on the usable-pair subset:
#     V1_i = #{j: t_j>t_i, risk_i>risk_j} / #{j: t_j>t_i}    [event subjects]
#     V0_j = #{i: t_i<t_j, status_i=1, risk_i>risk_j} / #{usable i's for j}
#     SE(C) = \u221a(Var(V1)/n_ev + Var(V0)/n)
#   Stored in .h1_A (events) and .h1_B (all subjects).
#   Note: Harrell's C ignores censoring; biased downward when censoring is heavy.
#   compare() paired: novel; requires same subjects (same time/status).
#
# -- Uno's C ------------------------------------------------------------------
#   IPCW-weighted concordance (Uno 2011):
#     C_U = \u03a3_{i<j: t_i<t_j\u2264\u03c4, status_i=1} 1{risk_i>risk_j} / G(t_i)\u00b2
#           -----------------------------------------------------------------
#           \u03a3_{i<j: t_i\u2264\u03c4, status_i=1} 1 / G(t_i)\u00b2
#   G(t) = Kaplan-Meier estimate of censoring survival at t (G(t) = P(C > t)).
#   \u03c4 = truncation time (75th percentile of observed times by default).
#   Ref: Uno (2011) Stat. Med. 30:1105\u20131117.
#
#   SE: sandwich estimator via per-observation influence scores (Uno 2011, #3.3):
#     \u03c8i = I(status_i=1, t_i\u2264\u03c4) \u00b7 {1{risk_i>risk_j} \u2212 C_U} / G(t_i)\u00b2
#          summed over valid j's, then divided by denominator.
#   Stored in .h1_A; SE = \u221a(\u03a3 \u03c8i\u00b2 / n).
#   compare() paired: novel; stored .h1_A enables .paired_uno().
#
# -- Relationships -------------------------------------------------------------
#   AUC = C = 0.5   \u27fa   no discriminatory ability
#   AUC (binary)  = Harrell's C (no censoring, binary outcome)
#   Uno's C \u2248 Harrell's C when censoring is light
#   Uno's C is unbiased for the population C at \u03c4; Harrell's C is biased when
#   censoring is heavy (censored subjects inflate the usable-pair denominator)
#   All three: C \u2208 [0,1]; C=1 perfect concordance; C=0.5 random
#
# -- compare() across measure types -------------------------------------------
#   compare(mcc_fit, auc_fit, design="independent"): both store z_se; Zou path.
#   compare() paired across measure types: NOT supported (measures are different
#   scales and estimands); a warning is issued.
#
# Dependencies:
#   source("corrInfer_core.R")
#   source("corrInfer_compare.R")
#   source("corrInfer_biserial.R")     # .paired_rank_biserial reused for AUC
#   source("corrInfer_dcor.R")         # for .paired_hawkins capture
#
# -- Sections ------------------------------------------------------------------
#   #1  Survival parser      .parse_survival()
#   #2  KM censoring         .km_censoring()
#   #3  AUC / DeLong         .auc_delong_stats() / corr_auc()
#   #4  Harrell's C          .harrell_stats()   / corr_harrell()
#   #5  Uno's C              .uno_stats()       / corr_uno()
#   #6  Paired compare       .paired_harrell() / .paired_uno()
#   #7  .paired_hawkins()    adds survival dispatches
#   #8  print / tidy         corr_fit extensions
#   #9  corr() dispatcher    adds "auc_delong", "harrell_c", "uno_c"
# -----------------------------------------------------------------------------


## == #1  Survival parser =======================================================

#' Parse survival inputs: time, status, risk score
#'
#' @param time    Numeric vector of observed times (> 0)
#' @param status  Integer/logical vector: 1 = event, 0 = censored
#' @param risk    Numeric vector of predicted risk scores (higher = higher risk)
#' @param data    Optional data frame; time/status/risk then column names
#' @return Named list: time, status, risk, n, n_ev, event_idx, data_hash
#' @noRd
.parse_survival <- function(time, status, risk, data=NULL) {
    if (!is.null(data)) {
        if (!is.character(time) || !is.character(status) || !is.character(risk))
            stop(".parse_survival: with data=, time/status/risk must be column names.",
                 call.=FALSE)
        tv <- as.numeric(data[[time]])
        sv <- as.integer(data[[status]])
        rv <- as.numeric(data[[risk]])
    } else {
        tv <- as.numeric(time)
        sv <- as.integer(status)
        rv <- as.numeric(risk)
    }
    n <- length(tv)
    if (length(sv) != n || length(rv) != n)
        stop(".parse_survival: time, status, and risk must have the same length.",
             call.=FALSE)
    ok <- !is.na(tv) & !is.na(sv) & !is.na(rv) & tv > 0
    if (sum(ok) < n)
        warning(n - sum(ok), " observations removed (NA or non-positive time).",
                call.=FALSE)
    tv <- tv[ok];  sv <- sv[ok];  rv <- rv[ok]
    n     <- length(tv)
    n_ev  <- sum(sv)
    if (n_ev == 0L) stop(".parse_survival: no events in the data.", call.=FALSE)
    list(time=tv, status=sv, risk=rv, n=n, n_ev=n_ev,
         event_idx=which(sv == 1L),
         data_hash=.data_hash(n, rank(tv, ties.method="first")))
}


## == #2  KM censoring distribution ============================================

#' Kaplan-Meier estimate of the censoring survival function G(t) = P(C > t)
#'
#' Computed by reversing the event indicator: censored observations (status=0)
#' are treated as "events" in the KM estimator for G(t).
#'
#' Returns G(t_i^-) \u2014 the KM estimate just before time t_i \u2014 for each
#' observation i. This is the left-continuous version needed for IPCW weights
#' (Uno 2011).
#'
#' @param time    Numeric time vector (length n)
#' @param status  Integer status vector: 1=event, 0=censored
#' @return n-vector of G(t_i^-) values, floored at a small epsilon
#' @noRd
.km_censoring <- function(time, status) {
    n   <- length(time)
    ord <- order(time)
    t_ord <- time[ord];  s_ord <- status[ord]

    G_prev   <- numeric(n)   # G just before each observation's time
    current_G <- 1.0

    for (k in seq_len(n)) {
        G_prev[ord[k]] <- current_G
        # If censored (status=0), the censoring distribution drops
        if (s_ord[k] == 0L) {
            n_at_risk <- n - k + 1L   # subjects still at risk (including k)
            current_G <- current_G * (1 - 1 / n_at_risk)
        }
    }
    pmax(G_prev, 1e-6)   # floor to avoid division by zero
}


## == #3  AUC / DeLong ========================================================

#' Compute AUC, DeLong V-vectors, SE and h\u2081 scores for binary outcome
#'
#' AUC = U/(n\u2081\u00b7n\u2080) = P(score_1 > score_0).
#' SE: DeLong (1988) via V-vectors (identical to rank-biserial from session 2.12).
#'
#' @param inp  Output of .parse_survival()
#' @return Named list: AUC, r_rb (= 2*AUC-1), n1, n0, V1, V0, se, z_se, h1_A, h1_B
#' @noRd
.auc_delong_stats <- function(inp) {
    score <- inp$risk
    n1    <- inp$n_ev;  n0 <- inp$n - n1
    if (n0 == 0L || n1 == 0L) return(list(AUC=NA_real_, r_rb=NA_real_,
        n1=n1, n0=n0, V1=NULL, V0=NULL, se=NA_real_, z_se=NA_real_,
        h1_A=NULL, h1_B=NULL))

    y1 <- score[inp$event_idx];  y0 <- score[-inp$event_idx]
    U  <- sum(outer(y1, y0, ">")) / (n1 * n0)
    V1 <- vapply(seq_along(y1), function(i) mean(y1[i] > y0), numeric(1L))
    V0 <- vapply(seq_along(y0), function(j) mean(y1 > y0[j]), numeric(1L))

    se_auc <- sqrt(var(V1)/n1 + var(V0)/n0)
    r_rb   <- 2*U - 1
    se_rb  <- 2 * se_auc
    z_se   <- if (abs(r_rb) < 1 && se_rb > 0) se_rb/(1-r_rb^2) else NA_real_

    # h\u2081 on r_rb scale (= 2*(V - AUC)) for paired compare
    h1_A <- 2*(V1 - U);  h1_B <- 2*(V0 - U)

    list(AUC=U, r_rb=r_rb, n1=n1, n0=n0, V1=V1, V0=V0,
         se=se_rb, z_se=z_se, h1_A=h1_A, h1_B=h1_B)
}


#' Fit an AUC inference object (DeLong SE, binary outcome)
#'
#' Equivalent to corr_rank_biserial() from session 2.12, recast for the
#' survival/prediction framework. The primary estimand is AUC, ranging from 0 to 1.
#' The stored r_rb = 2*AUC - 1 (ranging from -1 to 1) enables cross-measure compare().
#'
#' @param time   Observed times or column name
#' @param status Event indicator (1=event) or column name
#' @param risk   Predicted risk scores or column name
#' @param data   Optional data frame
#' @param alpha  Significance level
#' @param ha     Alternative hypothesis direction
#' @return corr_fit with measure = "auc_delong"
#' @export
corr_auc <- function(time, status, risk, data=NULL, alpha=0.05,
                      ha=c("two-sided","greater","less"),
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    ha  <- match.arg(ha)
    inp <- .parse_survival(time=time, status=status, risk=risk, data=data)
    st  <- .auc_delong_stats(inp)

    AUC  <- st$AUC;  r_rb <- st$r_rb
    z_se <- st$z_se

    ci_lower <- NA_real_;  ci_upper <- NA_real_;  p_value <- NA_real_
    if (!is.na(r_rb) && !is.na(z_se) && z_se > 0) {
        za2      <- qnorm(1 - alpha/2)
        z_r      <- atanh(r_rb)
        ci_lower <- (tanh(z_r - za2*z_se) + 1) / 2   # back to AUC scale
        ci_upper <- (tanh(z_r + za2*z_se) + 1) / 2
        p_value  <- switch(ha,
            "two-sided" = 2*pnorm(-abs(z_r)/z_se),
            "greater"   = pnorm(z_r/z_se, lower.tail=FALSE),
            "less"      = pnorm(z_r/z_se))
    }

    fit <- new_corr_fit(
        .estimate=AUC, .measure="auc_delong", .estimand="AUC",
        .method="DeLong", .n=inp$n, .n_eff=as.numeric(inp$n), .alpha=alpha,
        .se=st$se/2,   # SE on AUC scale = SE(r_rb)/2
        .z_se=z_se,
        .z_transform  = "logit", .p_value=p_value,
        .ci_lower=ci_lower, .ci_upper=ci_upper,
        .h1_A=st$h1_A, .h1_B=st$h1_B, .h1_C=NULL,
        .data_hash=inp$data_hash)
    fit$.r_rb  <- r_rb;  fit$.n_ev <- inp$n_ev
    fit$.n1    <- st$n1;  fit$.n0 <- st$n0
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = NULL,
                           alpha_asm  = alpha_assumptions)
}


## == #4  Harrell's C ===========================================================

#' Compute Harrell's C and DeLong-style SE
#'
#' @param inp Output of .parse_survival()
#' @return Named list: C, n_conc, n_pairs, V1 (event subjects), V0 (all), se, h1_A, h1_B
#' @noRd
.harrell_stats <- function(inp) {
    time <- inp$time;  status <- inp$status;  risk <- inp$risk
    n    <- inp$n;  ev_idx <- inp$event_idx;  n_ev <- inp$n_ev
    eps  <- .Machine$double.eps

    n_conc <- 0;  n_pairs <- 0
    V1 <- numeric(n_ev)
    V0 <- numeric(n)

    for (ii in seq_along(ev_idx)) {
        i     <- ev_idx[ii]
        j_set <- which(time > time[i])
        nj    <- length(j_set)
        if (nj == 0L) { V1[ii] <- NA_real_; next }
        conc_ij <- sum(risk[i] > risk[j_set]) + 0.5*sum(risk[i] == risk[j_set])
        n_conc  <- n_conc + conc_ij
        n_pairs <- n_pairs + nj
        V1[ii]  <- conc_ij / nj
    }

    for (j in seq_len(n)) {
        i_set <- intersect(ev_idx, which(time < time[j]))
        if (length(i_set) == 0L) { V0[j] <- NA_real_; next }
        V0[j] <- sum(risk[i_set] > risk[j]) / length(i_set)
    }

    C  <- if (n_pairs > 0) n_conc / n_pairs else NA_real_
    if (is.na(C)) return(list(C=NA_real_, n_conc=n_conc, n_pairs=n_pairs,
        V1=V1, V0=V0, se=NA_real_, h1_A=NULL, h1_B=NULL))

    h1_A <- V1 - C;  h1_A[is.na(h1_A)] <- 0
    h1_B <- V0 - C;  h1_B[is.na(h1_B)] <- 0
    se   <- sqrt(var(h1_A, na.rm=TRUE)/n_ev + var(h1_B, na.rm=TRUE)/n)

    list(C=C, n_conc=n_conc, n_pairs=n_pairs,
         V1=V1, V0=V0, se=se, h1_A=h1_A, h1_B=h1_B)
}


#' Fit a Harrell's C inference object
#'
#' Harrell's C (also called c-statistic or concordance index) counts the
#' proportion of usable pairs where the model correctly orders survival times.
#' Unlike AUC, it handles censoring by restricting to usable pairs (pairs where
#' the earlier subject experienced an event). It is biased downward under heavy
#' censoring; use Uno's C when censoring is > 20%.
#'
#' @param time   Observed times or column name
#' @param status Event indicator or column name
#' @param risk   Predicted risk scores or column name
#' @param data   Optional data frame
#' @param alpha  Significance level
#' @param ha     Alternative hypothesis direction
#' @return corr_fit with measure = "harrell_c"
#' @export
corr_harrell <- function(time, status, risk, data=NULL, alpha=0.05,
                          ha=c("two-sided","greater","less"),
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    ha  <- match.arg(ha)
    inp <- .parse_survival(time=time, status=status, risk=risk, data=data)
    st  <- .harrell_stats(inp)

    C    <- st$C;  se <- st$se
    z_se <- if (!is.na(C) && !is.na(se) && se > 0 && abs(2*C-1) < 1)
                se / (1 - (2*C-1)^2) else NA_real_

    ci_lower <- NA_real_;  ci_upper <- NA_real_;  p_value <- NA_real_
    if (!is.na(C) && !is.na(se) && se > 0) {
        za2 <- qnorm(1 - alpha/2)
        if (!is.na(z_se) && z_se > 0) {
            # Fisher z on 2*C-1 (= rank-biserial r scale)
            z_c      <- atanh(2*C - 1)
            ci_lower <- (tanh(z_c - za2*z_se) + 1) / 2
            ci_upper <- (tanh(z_c + za2*z_se) + 1) / 2
            p_value  <- switch(ha,
                "two-sided" = 2*pnorm(-abs(z_c)/z_se),
                "greater"   = pnorm(z_c/z_se, lower.tail=FALSE),
                "less"      = pnorm(z_c/z_se))
        } else {
            ci_lower <- C - za2*se;  ci_upper <- C + za2*se
        }
    }

    fit <- new_corr_fit(
        .estimate=C, .measure="harrell_c", .estimand="C",
        .method="DeLong_concordance", .n=inp$n, .n_eff=as.numeric(inp$n), .alpha=alpha,
        .se=se, .z_se=z_se,
        .z_transform  = "logit", .p_value=p_value,
        .ci_lower=ci_lower, .ci_upper=ci_upper,
        .h1_A=st$h1_A, .h1_B=st$h1_B, .h1_C=NULL,
        .data_hash=inp$data_hash)
    fit$.n_pairs <- st$n_pairs;  fit$.n_ev <- inp$n_ev
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = NULL,
                           alpha_asm  = alpha_assumptions)
}


## == #5  Uno's C ===============================================================

#' Compute Uno's C and sandwich SE
#'
#' @param inp Output of .parse_survival()
#' @param tau Truncation time (default: 75th percentile of observed times)
#' @return Named list: C_uno, tau, Uno_num, Uno_den, se, h1_A
#' @noRd
.uno_stats <- function(inp, tau=NULL) {
    time   <- inp$time;  status <- inp$status;  risk <- inp$risk
    n      <- inp$n;  ev_idx <- inp$event_idx
    G_vals <- .km_censoring(time, status)
    eps    <- .Machine$double.eps

    if (is.null(tau)) tau <- as.numeric(quantile(time, 0.75))

    Uno_num <- 0;  Uno_den <- 0
    psi_vec <- numeric(n)   # per-observation influence scores

    for (ii in seq_along(ev_idx)) {
        i <- ev_idx[ii]
        if (time[i] > tau) next
        w_i   <- 1 / max(G_vals[i]^2, eps)
        j_set <- which(time > time[i])
        nj    <- length(j_set)
        if (nj == 0L) next
        conc_ij  <- sum(risk[i] > risk[j_set])
        Uno_num  <- Uno_num + w_i * conc_ij
        Uno_den  <- Uno_den + w_i * nj
        psi_vec[i] <- w_i * conc_ij
    }

    C_uno <- if (Uno_den > eps) Uno_num / Uno_den else NA_real_
    if (is.na(C_uno)) return(list(C_uno=NA_real_, tau=tau,
        Uno_num=Uno_num, Uno_den=Uno_den, se=NA_real_, h1_A=NULL))

    # Per-observation influence scores (sandwich SE)
    # \u03c8_i = (psi_vec[i] - C_uno * w_i * n_j_i) / Uno_den
    # Simpler: h1_i = (V1_i - C_uno) where V1_i = conc_ij / n_j_i weighted
    # Uno (2011) eq. 3.3: SE = sqrt(\u03a3_i \u03c8_i\u00b2) / n
    for (ii in seq_along(ev_idx)) {
        i <- ev_idx[ii]
        if (time[i] > tau) next
        w_i   <- 1 / max(G_vals[i]^2, eps)
        j_set <- which(time > time[i])
        nj    <- length(j_set)
        if (nj == 0L) next
        conc_ij   <- sum(risk[i] > risk[j_set])
        psi_vec[i] <- (w_i * conc_ij - C_uno * w_i * nj) / Uno_den
    }
    # Uno (2011): SE = sqrt(Sigma psi_i^2); NOT divided by n.
    # psi_i already scales by 1/Uno_den; extra /n causes ~sqrt(n) underestimate.
    se <- sqrt(sum(psi_vec^2))

    list(C_uno=C_uno, tau=tau, Uno_num=Uno_num, Uno_den=Uno_den,
         se=se, h1_A=psi_vec)
}


#' Fit an Uno's C inference object
#'
#' Uno's C is an IPCW-weighted concordance statistic that is unbiased for the
#' population concordance at truncation time \u03c4, even under heavy censoring.
#' Unlike Harrell's C, it weights concordant pairs by 1/G(t_i)\u00b2 where G(t)
#' is the KM estimate of the censoring distribution.
#'
#' @param time   Observed times or column name
#' @param status Event indicator or column name
#' @param risk   Predicted risk scores or column name
#' @param data   Optional data frame
#' @param tau    Truncation time (default: 75th percentile of observed times)
#' @param alpha  Significance level
#' @param ha     Alternative hypothesis direction
#' @return corr_fit with measure = "uno_c"
#' @export
corr_uno <- function(time, status, risk, data=NULL, tau=NULL, alpha=0.05,
                      ha=c("two-sided","greater","less"),
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    ha  <- match.arg(ha)
    inp <- .parse_survival(time=time, status=status, risk=risk, data=data)
    st  <- .uno_stats(inp, tau=tau)

    C_uno <- st$C_uno;  se <- st$se
    z_se  <- if (!is.na(C_uno) && !is.na(se) && se > 0 && abs(2*C_uno-1) < 1)
                 se / (1 - (2*C_uno-1)^2) else NA_real_

    ci_lower <- NA_real_;  ci_upper <- NA_real_;  p_value <- NA_real_
    if (!is.na(C_uno) && !is.na(se) && se > 0) {
        za2 <- qnorm(1 - alpha/2)
        if (!is.na(z_se) && z_se > 0) {
            z_c      <- atanh(2*C_uno - 1)
            ci_lower <- (tanh(z_c - za2*z_se) + 1) / 2
            ci_upper <- (tanh(z_c + za2*z_se) + 1) / 2
            p_value  <- switch(ha,
                "two-sided" = 2*pnorm(-abs(z_c)/z_se),
                "greater"   = pnorm(z_c/z_se, lower.tail=FALSE),
                "less"      = pnorm(z_c/z_se))
        } else {
            ci_lower <- C_uno - za2*se;  ci_upper <- C_uno + za2*se
        }
    }

    fit <- new_corr_fit(
        .estimate=C_uno, .measure="uno_c", .estimand="C_uno",
        .method="Uno_IPCW", .n=inp$n, .n_eff=as.numeric(inp$n), .alpha=alpha,
        .se=se, .z_se=z_se,
        .z_transform  = "logit", .p_value=p_value,
        .ci_lower=ci_lower, .ci_upper=ci_upper,
        .h1_A=st$h1_A, .h1_B=NULL, .h1_C=NULL,
        .data_hash=inp$data_hash)
    fit$.tau    <- st$tau
    fit$.n_ev   <- inp$n_ev
    fit$.Uno_den <- st$Uno_den
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = NULL,
                           alpha_asm  = alpha_assumptions)
}


## == #6  Paired compare functions ==============================================

#' Paired compare for Harrell's C via h\u2081 influence scores
#'
#' Uses V-vector influence scores stored in .h1_A (events) and .h1_B (all).
#' SE formula: SE(C\u2081\u2212C\u2082) = \u221a(Var(h1A_diff)/n_ev + Var(h1B_diff)/n).
#' Requires same subjects (same time/status); risk scores may differ.
#' @noRd
.paired_harrell <- function(fit1, fit2, alpha, ha) {
    for (fld in c(".h1_A",".h1_B",".n_ev")) {
        if (is.null(fit1[[fld]]) || is.null(fit2[[fld]]))
            stop("paired Harrell's C: ", fld, " missing. Refit.", call.=FALSE)
    }
    n    <- fit1$.n;  n_ev <- fit1$.n_ev
    if (n != fit2$.n || n_ev != fit2$.n_ev)
        stop("paired Harrell's C: n or n_ev mismatch.", call.=FALSE)

    h1A_diff <- fit1$.h1_A - fit2$.h1_A
    h1B_diff <- fit1$.h1_B - fit2$.h1_B
    est      <- fit1$.estimate - fit2$.estimate
    SE       <- sqrt(var(h1A_diff, na.rm=TRUE)/n_ev + var(h1B_diff, na.rm=TRUE)/n)
    za2      <- qnorm(1 - alpha/2)
    p        <- switch(ha,
        "two-sided" = 2*pnorm(-abs(est)/SE),
        "greater"   = pnorm(est/SE, lower.tail=FALSE),
        "less"      = pnorm(est/SE))
    lo <- est - za2*SE;  hi <- est + za2*SE

    list(estimate=est, se=SE, z_se=NA_real_, p_value=p,
         ci_lower=lo, ci_upper=hi, corr12=NA_real_,
         method="harrell_DeLong_paired")
}


#' Paired compare for Uno's C via sandwich influence scores
#'
#' Uses \u03c8-scores stored in .h1_A. SE = \u221a(\u03a3(\u03c8_i1\u2212\u03c8_i2)\u00b2 / n).
#' @noRd
.paired_uno <- function(fit1, fit2, alpha, ha) {
    if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
        stop("paired Uno's C: .h1_A missing.", call.=FALSE)
    n <- fit1$.n;  if (n != fit2$.n) stop("paired Uno's C: n mismatch.", call.=FALSE)
    h1_diff <- fit1$.h1_A - fit2$.h1_A
    est     <- fit1$.estimate - fit2$.estimate
    SE      <- sqrt(sum(h1_diff^2) / n)
    za2     <- qnorm(1 - alpha/2)
    p       <- switch(ha,
        "two-sided" = 2*pnorm(-abs(est)/SE),
        "greater"   = pnorm(est/SE, lower.tail=FALSE),
        "less"      = pnorm(est/SE))
    lo <- est - za2*SE;  hi <- est + za2*SE

    list(estimate=est, se=SE, z_se=NA_real_, p_value=p,
         ci_lower=lo, ci_upper=hi, corr12=NA_real_,
         method="uno_sandwich_paired")
}


## == #7  .paired_hawkins() \u2014 adds survival dispatches ==========================

.paired_hawkins <- function(fit1, fit2, alpha, ha) {
    if (isTRUE(fit1$.measure %in% c("somers_d","gk_gamma")))
        return(.paired_hawkins_2comp(fit1, fit2, alpha, ha))
    if (isTRUE(fit1$.measure == "spearman"))
        return(.paired_spearman(fit1, fit2, alpha, ha))
    if (isTRUE(fit1$.measure == "tau_c"))
        return(.paired_tau_c(fit1, fit2, alpha, ha))
    if (isTRUE(fit1$.estimand == "tau_b_w"))
        return(.paired_tau_b_w(fit1, fit2, alpha, ha))
    if (isTRUE(fit1$.measure == "polychoric")) {
        d1<-fit1$.dphi; d2<-fit2$.dphi
        if (is.null(d1)||is.null(d2)||length(d1)!=length(d2))
            return(.paired_Zou(fit1,fit2,alpha,ha))
        return(.paired_delta(fit1,fit2,alpha,ha))
    }
    if (isTRUE(fit1$.measure == "polyserial")) {
        if (is.null(fit1$.h1_A)||is.null(fit2$.h1_A))
            return(.paired_Zou(fit1,fit2,alpha,ha))
        return(.paired_polyserial(fit1,fit2,alpha,ha))
    }
    if (isTRUE(fit1$.measure == "biserial"))      return(.paired_biserial(fit1,fit2,alpha,ha))
    if (isTRUE(fit1$.measure == "rank_biserial")) return(.paired_rank_biserial(fit1,fit2,alpha,ha))
    if (isTRUE(fit1$.measure == "point_biserial"))return(.paired_Zou(fit1,fit2,alpha,ha))
    if (isTRUE(fit1$.measure == "eta_sq"))        return(.paired_eta2(fit1,fit2,alpha,ha))
    if (isTRUE(fit1$.measure == "pearson")) {
        if (is.null(fit1$.h1_A)||is.null(fit2$.h1_A))
            return(.paired_Zou(fit1,fit2,alpha,ha))
        return(.paired_pearson(fit1,fit2,alpha,ha))
    }
    if (isTRUE(fit1$.measure %in% c("partial_r","semi_partial_r")))
        return(.paired_partial(fit1,fit2,alpha,ha))
    if (isTRUE(fit1$.measure == "icc"))       return(.paired_icc(fit1,fit2,alpha,ha))
    if (isTRUE(fit1$.measure == "ccc"))       return(.paired_ccc(fit1,fit2,alpha,ha))
    if (isTRUE(fit1$.measure == "blomqvist")) return(.paired_blomqvist(fit1,fit2,alpha,ha))
    if (isTRUE(fit1$.measure == "dcor")) {
        if (is.null(fit1$.h1_A)||is.null(fit2$.h1_A))
            return(.paired_Zou(fit1,fit2,alpha,ha))
        return(.paired_dcor(fit1,fit2,alpha,ha))
    }
    # AUC: reuse rank-biserial DeLong paired (same V-vector structure)
    if (isTRUE(fit1$.measure == "auc_delong"))
        return(.paired_rank_biserial(fit1, fit2, alpha, ha))
    # Harrell's C: custom paired
    if (isTRUE(fit1$.measure == "harrell_c"))
        return(.paired_harrell(fit1, fit2, alpha, ha))
    # Uno's C: sandwich paired
    if (isTRUE(fit1$.measure == "uno_c"))
        return(.paired_uno(fit1, fit2, alpha, ha))

    # Session 1.5: 5-component MCC / \u03c4_b
    N<-fit1$.n; if(N!=fit2$.n) stop("Hawkins paired: n mismatch.",call.=FALSE)
    phi1<-fit1$.estimate; phi2<-fit2$.estimate
    G1<-fit1$.G; H1<-fit1$.H; G2<-fit2$.G; H2<-fit2$.H
    GH1<-sqrt(G1*H1); GH2<-sqrt(G2*H2)
    proj5<-cbind(h1_A1=fit1$.h1_A,h1_A2=fit2$.h1_A,h1_B1=fit1$.h1_B,h1_B2=fit2$.h1_B,h1_C=fit1$.h1_C)
    is_tb<-identical(fit1$.measure,"tau_b"); sN<-if(is_tb) 2 else 1
    deMCC<-phi1-phi2
    g5<-c(sN/(2*GH1),-sN/(2*GH2),-phi1/(4*H1),phi2/(4*H2),-deMCC/(4*G1))
    g5z<-g5/(1-deMCC^2); S5<-cov(proj5)
    SE<-sqrt(4/N*as.vector(t(g5)%*%S5%*%g5)); zSE<-sqrt(4/N*as.vector(t(g5z)%*%S5%*%g5z))
    za2<-qnorm(1-alpha/2)
    p<-switch(ha,"two-sided"=2*pnorm(-abs(deMCC)/SE),"greater"=pnorm(deMCC/SE,lower.tail=FALSE),"less"=pnorm(deMCC/SE))
    zd<-atanh(deMCC)
    list(estimate=deMCC,se=SE,z_se=zSE,p_value=p,
         ci_lower=tanh(zd-za2*zSE),ci_upper=tanh(zd+za2*zSE),
         corr12=NA_real_,method="Hawkins",S5=S5,g5=g5,proj5=proj5)
}


## == #8  print / tidy extensions ==============================================

{
    .print_corr_fit_pre_surv <- print.corr_fit

    #' @export
    print.corr_fit <- function(x, digits=3, ...,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
        m <- x$.measure %||% ""
        if (!isTRUE(m %in% c("auc_delong","harrell_c","uno_c")))
            return(.print_corr_fit_pre_surv(x, digits=digits, ...))

        lbl <- switch(m,
            "auc_delong" = "AUC  \u00b7  DeLong SE",
            "harrell_c"  = "Harrell's C  \u00b7  DeLong concordance SE",
            "uno_c"      = "Uno's C (IPCW)  \u00b7  sandwich SE")
        cat(sprintf("Correlation fit: %s\n", lbl))
        cat(sprintf("  n = %d  (n_events = %d)\n\n", x$.n, x$.n_ev %||% NA))
        cat(sprintf("  Estimate : %.*f\n", digits, x$.estimate))
        if (isTRUE(m == "uno_c") && !is.na(x$.tau %||% NA_real_))
            cat(sprintf("  tau      : %.4f  (truncation time)\n", x$.tau))
        if (!is.na(x$.ci_lower) && !is.na(x$.ci_upper))
            cat(sprintf("  %d%% CI   : [%.*f, %.*f]\n",
                        as.integer(round((1-x$.alpha)*100)),
                        digits, x$.ci_lower, digits, x$.ci_upper))
        if (!is.na(x$.se %||% NA_real_))
            cat(sprintf("  SE       : %.*f\n", digits, x$.se))
        if (!is.na(x$.p_value))
            cat(sprintf("  p-value  : %s  (H\u2080: C = 0.5)\n",
                        formatC(x$.p_value, format="g", digits=digits+1L)))
        invisible(x)
    }
}


#' @export
tidy.corr_fit <- function(x, ...,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    base <- data.frame(
        measure=x$.measure%||%NA_character_, estimand=x$.estimand%||%NA_character_,
        method=x$.method%||%NA_character_, n=x$.n%||%NA_integer_,
        n_eff=x$.n_eff%||%NA_real_, estimate=x$.estimate%||%NA_real_,
        se=x$.se%||%NA_real_, z_se=x$.z_se%||%NA_real_,
        p_value=x$.p_value%||%NA_real_, ci_lower=x$.ci_lower%||%NA_real_,
        ci_upper=x$.ci_upper%||%NA_real_, alpha=x$.alpha%||%NA_real_,
        stringsAsFactors=FALSE)
    # Polychoric
    if (isTRUE(x$.measure=="polychoric")) {
        fv<-function(v) if(!is.null(v))paste(round(v,6),collapse=";") else NA_character_
        base$thresholds_x<-fv(x$.thresholds_x); base$thresholds_y<-fv(x$.thresholds_y)
        base$loglik<-x$.loglik%||%NA_real_; base$gof_chisq<-x$.gof_chisq%||%NA_real_
        base$gof_df<-x$.gof_df%||%NA_integer_; base$gof_p<-x$.gof_p%||%NA_real_
        base$r_dim<-x$.r%||%NA_integer_; base$s<-x$.s%||%NA_integer_; base$n_par<-x$.n_par%||%NA_integer_
    }
    if (isTRUE(x$.measure=="polyserial")) {
        fv<-function(v) if(!is.null(v))paste(round(v,6),collapse=";") else NA_character_
        base$thresholds<-fv(x$.thresholds); base$loglik<-x$.loglik%||%NA_real_
        base$K<-x$.K%||%NA_integer_; base$mu_x<-x$.mu_x%||%NA_real_; base$sd_x<-x$.sd_x%||%NA_real_
        base$weighted<-x$.weighted%||%FALSE
    }
    if (isTRUE(x$.measure %in% c("point_biserial","biserial","rank_biserial"))) {
        base$n1<-x$.n1%||%NA_integer_; base$n0<-x$.n0%||%NA_integer_; base$p_hat<-x$.p_hat%||%NA_real_
        if(isTRUE(x$.measure=="biserial")) base$r_pb<-x$.r_pb%||%NA_real_
        if(isTRUE(x$.measure=="rank_biserial")){base$AUC<-x$.AUC%||%NA_real_;base$U<-x$.U%||%NA_integer_}
    }
    if (isTRUE(x$.measure=="eta_sq")) {
        base$eta2<-x$.eta2%||%NA_real_; base$eta<-x$.eta%||%NA_real_
        base$partial_eta2<-x$.partial_eta2%||%NA_real_; base$f_cohen<-x$.f_cohen%||%NA_real_
        base$F_stat<-x$.F_stat%||%NA_real_; base$df_b<-x$.df_b%||%NA_integer_
        base$df_w<-x$.df_w%||%NA_integer_; base$K_eta<-x$.K%||%NA_integer_
    }
    if (isTRUE(x$.measure=="pearson")) {
        base$weighted<-x$.weighted%||%FALSE; base$mu_x<-x$.mu_x%||%NA_real_
        base$mu_y<-x$.mu_y%||%NA_real_; base$sd_x<-x$.sd_x%||%NA_real_; base$sd_y<-x$.sd_y%||%NA_real_
    }
    if (isTRUE(x$.measure %in% c("partial_r","semi_partial_r"))) {
        base$p_cov<-x$.p%||%NA_integer_; base$df<-x$.df%||%NA_integer_
        if(isTRUE(x$.measure=="semi_partial_r")){base$which<-x$.which%||%NA_character_;base$delta_r2<-x$.delta_r2%||%NA_real_}
    }
    if (isTRUE(x$.measure=="icc")) {
        base$icc_form<-x$.icc_form%||%NA_character_; base$model<-x$.model%||%NA_character_
        base$type<-x$.type%||%NA_character_; base$unit<-x$.unit%||%NA_character_
        base$n_s<-x$.n_s%||%NA_integer_; base$n_r<-x$.n_r%||%NA_integer_
        base$MSB<-x$.MSB%||%NA_real_; base$MSW<-x$.MSW%||%NA_real_
        base$MSC<-x$.MSC%||%NA_real_; base$MSE<-x$.MSE%||%NA_real_
        if(!is.null(x$.all_iccs)){ic<-x$.all_iccs
            base$icc11<-ic["icc11"]%||%NA_real_; base$icc21<-ic["icc21"]%||%NA_real_
            base$icc31<-ic["icc31"]%||%NA_real_; base$icc1k<-ic["icc1k"]%||%NA_real_
            base$icc2k<-ic["icc2k"]%||%NA_real_; base$icc3k<-ic["icc3k"]%||%NA_real_}
    }
    if (isTRUE(x$.measure=="ccc")) {
        base$r_pearson<-x$.r%||%NA_real_; base$Cb<-x$.Cb%||%NA_real_
        base$mu_x<-x$.mu_x%||%NA_real_; base$mu_y<-x$.mu_y%||%NA_real_
        base$s_x<-x$.s_x%||%NA_real_; base$s_y<-x$.s_y%||%NA_real_
    }
    if (isTRUE(x$.measure=="blomqvist")) {
        base$n_conc<-x$.n_conc%||%NA_integer_; base$n_disc<-x$.n_disc%||%NA_integer_
        base$n_off<-x$.n_off%||%NA_integer_; base$P_conc<-x$.P_conc%||%NA_real_
    }
    if (isTRUE(x$.measure=="hoeffding_d")) base$n_boot<-x$.n_boot%||%NA_integer_
    if (isTRUE(x$.measure=="dcor")) {
        base$dCor<-x$.dCor%||%NA_real_; base$dCor2<-x$.dCor2%||%NA_real_
        base$dCov2<-x$.dCov2%||%NA_real_; base$dVarX<-x$.dVarX%||%NA_real_
        base$dVarY<-x$.dVarY%||%NA_real_; base$n_perm<-x$.n_perm%||%NA_integer_
    }
    if (isTRUE(x$.measure %in% c("auc_delong","harrell_c","uno_c"))) {
        base$n_ev <- x$.n_ev %||% NA_integer_
        if (isTRUE(x$.measure == "auc_delong")) base$r_rb <- x$.r_rb %||% NA_real_
        if (isTRUE(x$.measure == "harrell_c"))  base$n_pairs <- x$.n_pairs %||% NA_integer_
        if (isTRUE(x$.measure == "uno_c"))      base$tau <- x$.tau %||% NA_real_
    }
    base
}


## == #9  corr() dispatcher ====================================================

#' Package-level corr() entry point (extended through session 2.19)
#'
#' Note: survival measures (auc_delong, harrell_c, uno_c) require 3 inputs:
#' corr(list(time, status, risk), measure="harrell_c")
#'
#' @export


## == End of corrInfer_survival.R (=====================================)
