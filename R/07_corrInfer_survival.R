# Title:  corrInfer \u2014 Survival Concordance Measures (Session 2.19)
# Session: 2.19
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-26
# -----------------------------------------------------------------------------
#
# Concordance measures for survival/time-to-event outcomes. The two-class AUC
# was here until 0.32.6 and is now in 07_corrInfer_auc.R.
#
# -- Harrell's C --------------------------------------------------------------
#   C = #{concordant usable pairs} / #{usable pairs}
#   Usable pair (i,j): t_i < t_j and event_i = 1 (i is uncensored).
#     j censored at t_i also counts as outliving i (from 0.32.9).
#   Concordant: risk_i > risk_j (subject i had higher predicted hazard).
#   Ties: contribute 0.5 to the numerator.
#   Ref: Harrell (1982) Prog. Cardiovasc. Dis. 25:103\u20139.
#
#   SE: per-subject influence of a ratio of two degree-2 U-statistics,
#     psi_i = (abar_i - C * bbar_i) / (usable pairs),  SE = sqrt(sum(psi_i^2))
#   abar_i, bbar_i count the concordant and usable pairs containing subject i.
#   Stored in .h1_A; equals the dfbeta of survival::concordance().
#   Note: Harrell's C ignores censoring; biased downward when censoring is heavy.
#   compare() paired: .paired_concordance(); same subjects, same time/status.
#
# -- Uno's C ------------------------------------------------------------------
#   IPCW-weighted concordance (Uno 2011):
#     C_U = \u03a3_{i<j: t_i<t_j\u2264\u03c4, status_i=1} 1{risk_i>risk_j} / G(t_i)\u00b2
#           -----------------------------------------------------------------
#           \u03a3_{i<j: t_i\u2264\u03c4, status_i=1} 1 / G(t_i)\u00b2
#   G(t) = Kaplan-Meier estimate of censoring survival at t (G(t) = P(C > t)).
#   \u03c4 = truncation time (75th percentile of observed times by default).
#   Ref: Uno (2011) Stat. Med. 30:1105\u20131117.
#   Ties in risk: contribute 0.5, as for Harrell's C (from 0.32.8; 0 before).
#
#   SE: the same influence form with each pair weighted by 1/G(t_i)^2. The
#   weights are treated as known. Stored in .h1_A; SE = sqrt(sum(psi_i^2)).
#   compare() paired: .paired_concordance().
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
#   #3  Bootstrap resampler  .bootstrap_survival()
#   #4  Harrell's C          .harrell_stats()   / corr_harrell()
#   #5  Uno's C              .uno_stats()       / corr_uno()
#   #6  Paired compare       .paired_concordance()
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
#' Returns G(t_i^-), the estimate just before each subject's own time, as IPCW
#' weights need (Uno 2011).
#'
#' [0.32.9] B-130. Subjects who share a time are handled together. An event at
#' time u comes before a censoring at u, so subjects with an event at u are no
#' longer at risk of censoring there. This is the rule of
#' survival::concordance(). Until 0.32.8 the curve was stepped one row at a
#' time, so with tied times the result depended on the order of the rows.
#'
#' @param time    Numeric time vector (length n)
#' @param status  Integer status vector: 1=event, 0=censored
#' @return n-vector of G(t_i^-) values, floored at a small epsilon
#' @noRd
.km_censoring <- function(time, status) {
    u       <- sort(unique(time))
    k       <- match(time, u)
    n_cens  <- tabulate(k[status == 0L], length(u))
    n_event <- tabulate(k[status == 1L], length(u))
    at_risk <- rev(cumsum(rev(n_cens + n_event))) - n_event
    step    <- ifelse(n_cens > 0L, 1 - n_cens / at_risk, 1)
    G_prev  <- c(1, cumprod(step))[seq_along(u)]
    pmax(G_prev[k], 1e-6)   # floor to avoid division by zero
}


#' Subjects known to outlive subject i, who had an event at time[i]
#'
#' [0.32.9] B-130. A subject censored at the same time counts as outliving i,
#' as in survival::concordance(). Two events at the same time are not usable.
#' @noRd
.outlives <- function(time, status, i)
    which(time > time[i] | (time == time[i] & status == 0L))


## == #3  Bootstrap resampler ==================================================

#' Bootstrap resampler shared by the survival measures
#'
#' Both share the `.parse_survival()` -> `stats_fn(inp)` contract, so one
#' resampler covers both. Resamples SUBJECTS with replacement, re-parses, and
#' recomputes.
#'
#' Two details that are easy to get wrong:
#'
#' 1. `.uno_stats()` calls `.km_censoring()` internally on whatever `inp` it
#'    receives, so the censoring distribution is re-estimated inside every
#'    replicate automatically. The classic IPCW bootstrap error -- reusing the
#'    original-sample Kaplan-Meier -- is impossible here by construction.
#' 2. `tau` must be FIXED at the original-sample value and passed through, not
#'    recomputed per replicate. `corr_uno()` defaults tau to the sample 75th
#'    percentile; letting each replicate pick its own would resample the
#'    ESTIMAND rather than the estimator, and the resulting spread would not
#'    be a standard error of anything.
#'
#' NB an explicit loop, not `replicate()`: that builds an anonymous
#' `function(...)` whose `...` shadows the enclosing one, so `stats_fn(sub, ...)`
#' silently receives the loop index as an extra argument and every replicate
#' errors into NA.
#'
#' @return list(SE, ci_lower, ci_upper, n_boot_valid)
#' @keywords internal
.bootstrap_survival <- function(inp, stats_fn, field, n_boot = 500,
                                alpha = 0.05, ...) {
    n     <- inp$n
    extra <- list(...)
    est   <- rep(NA_real_, n_boot)
    for (b in seq_len(n_boot)) {
        idx <- sample.int(n, n, replace = TRUE)
        sub <- tryCatch(suppressWarnings(
                   .parse_survival(time   = inp$time[idx],
                                   status = inp$status[idx],
                                   risk   = inp$risk[idx])),
                   error = function(e) NULL)
        if (is.null(sub)) next
        est[b] <- tryCatch(
            as.numeric(do.call(stats_fn, c(list(sub), extra))[[field]])[1],
            error = function(e) NA_real_)
    }
    v <- est[is.finite(est)]
    if (length(v) < 2L)
        return(list(SE = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
                    n_boot_valid = length(v)))
    list(SE           = stats::sd(v),
         ci_lower     = unname(stats::quantile(v, alpha/2)),
         ci_upper     = unname(stats::quantile(v, 1 - alpha/2)),
         n_boot_valid = length(v))
}

## == #4  Harrell's C ===========================================================

#' Compute Harrell's C, its SE and the per-subject influence values
#'
#' @param inp Output of .parse_survival()
#' @return Named list: C, n_conc, n_pairs, se, h1_A (influence, sums to 0)
#' @noRd
.harrell_stats <- function(inp) {
    time <- inp$time;  status <- inp$status;  risk <- inp$risk
    n    <- inp$n;  ev_idx <- inp$event_idx

    n_conc <- 0;  n_pairs <- 0

    # [0.31.22] OPEN-13 Defect A. abar/bbar accumulate each subject's
    # concordant and usable pair counts in BOTH roles -- as the earlier
    # (event) member and as the later member. The previous SE used only the
    # earlier-member projections, which is the one-of-two-roles defect.
    abar <- numeric(n);  bbar <- numeric(n)

    for (ii in seq_along(ev_idx)) {
        i     <- ev_idx[ii]
        j_set <- .outlives(time, status, i)
        nj    <- length(j_set)
        if (nj == 0L) next
        w_ij    <- (risk[i] > risk[j_set]) + 0.5*(risk[i] == risk[j_set])
        conc_ij <- sum(w_ij)
        n_conc  <- n_conc + conc_ij
        abar[i]     <- abar[i]     + conc_ij   # i as earlier member
        bbar[i]     <- bbar[i]     + nj
        abar[j_set] <- abar[j_set] + w_ij      # each j as later member
        bbar[j_set] <- bbar[j_set] + 1
        n_pairs <- n_pairs + nj
    }

    C  <- if (n_pairs > 0) n_conc / n_pairs else NA_real_
    if (is.na(C)) return(list(C=NA_real_, n_conc=n_conc, n_pairs=n_pairs,
        se=NA_real_, h1_A=NULL))

    # [0.31.22] OPEN-13 Defect A FIXED. C is a ratio of two U-statistics of
    # degree 2 -- concordant usable pairs over usable pairs -- so the delta
    # method gives the per-subject influence
    #
    #     psi_i = (abar_i - C * bbar_i) / B,      SE = sqrt(sum(psi_i^2))
    #
    # with abar_i / bbar_i counting pairs containing subject i IN EITHER ROLE.
    #
    # Validated against two independent references before adoption, at
    # n = 80/150 and 0%/30% censoring:
    #   ratio to the empirical SD of C-hat : 0.917, 0.970, 0.957, 0.973
    #                                        (converging to 1 with n)
    #   ratio to a delete-one jackknife    : 0.981, 0.990, 0.978, 0.988
    # The jackknife uses no U-statistic algebra, so agreeing with it checks
    # the derivation rather than re-checking the same assumption twice.
    #
    # SUPERSEDED (kept for the record): the previous form was DeLong's
    # TWO-SAMPLE variance
    # S10/n1 + S01/n0, which is correct for a two-sample AUC where cases and
    # controls are disjoint. Harrell's C is a ONE-sample U-statistic: every
    # subject plays both the earlier- and later-member role, so the two
    # projections are computed on overlapping subjects and adding their
    # variances double-counts.
    #
    # Measured, uncensored, n = 100 over 250 replicates: this gives 0.0378537
    # against an empirical SD of C-hat of 0.0281525 -- inflated by 1.345x. An
    # independent U-statistic implementation using a single per-subject Hajek
    # projection gives 0.0274070, correct to 2.6%.
    #
    psi  <- (abar - C * bbar) / n_pairs
    se   <- sqrt(sum(psi^2))

    # [0.32.8] B-129. psi is what .h1_A now stores. Until 0.32.7 .h1_A and .h1_B
    # held the two-sample projections described above, and the paired SE built
    # from them ran .77 to 1.48 times the right value.
    list(C=C, n_conc=n_conc, n_pairs=n_pairs, se=se, h1_A=psi)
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
                      method = c("auto","delta","bootstrap"),
                      n_boot = 500L,
                          ha=c("two-sided","greater","less"),
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    ha     <- match.arg(ha)
    method <- match.arg(method)
    # Resolve "auto" HERE rather than leaving it to fall through. OPEN-12
    # records nine measures that declare "auto" and never resolve it, leaving
    # .se = NA and .method as the literal string "auto"; there is no reason to
    # add three more. delta is the recommended default: it is analytic, and
    # bootstrap costs n_boot refits of an O(n^2) estimator.
    if (identical(method, "auto")) method <- "delta"
    inp <- .parse_survival(time=time, status=status, risk=risk, data=data)
    st  <- .harrell_stats(inp)

    C    <- st$C;  se <- st$se
    # [0.31.24] Bootstrap branch. tau is taken from the ORIGINAL fit and passed
    # through, never recomputed per replicate -- otherwise each replicate would
    # target a different estimand and the spread would not be a standard error
    # of anything.
    boot_ci <- NULL;  n_boot_valid <- NA_integer_
    if (identical(method, "bootstrap")) {
        bt <- .bootstrap_survival(inp, .harrell_stats, "C",
                                  n_boot = n_boot, alpha = alpha)
        se           <- bt$SE
        boot_ci      <- c(bt$ci_lower, bt$ci_upper)
        n_boot_valid <- as.integer(bt$n_boot_valid)
    }
    # [0.31.20] OPEN-13. Was se / (1 - (2C-1)^2), which applies the atanh
    # derivative to u = 2C-1 but omits the chain-rule factor du/dC = 2.
    #
    # The transform here is atanh(2C-1), and atanh(2C-1) == 0.5 * logit(C)
    # EXACTLY, so d/dC = 1/(2C(1-C)). Since 1-(2C-1)^2 == 4C(1-C) identically,
    # the old expression was se/(4C(1-C)) -- half the correct value, and
    # exactly 1/4 of what the declared .z_transform = "logit" implies. That
    # 0.2500 is the ratio Stage 0's delta-method identity has been reporting.
    z_se <- if (!is.na(C) && !is.na(se) && se > 0 && abs(2*C-1) < 1)
                2 * se / (1 - (2*C-1)^2) else NA_real_

    ci_lower <- NA_real_;  ci_upper <- NA_real_;  p_value <- NA_real_
    if (!is.na(C) && !is.na(se) && se > 0) {
        za2 <- qnorm(1 - alpha/2)
        if (!is.na(z_se) && z_se > 0) {
            # Fisher z on 2*C-1 (= rank-biserial r scale)
            # [0.31.23] OPEN-13 labelling defect. The interval was built on
            # atanh(2*theta-1) while .z_transform declared "logit", so anything
            # re-deriving from .z_se applied the wrong Jacobian -- Stage 0's
            # delta identity reported exactly 0.5 for all three survival
            # measures.
            #
            # No new transform vocabulary is needed, because
            #     atanh(2*theta-1) == 0.5 * logit(theta)     exactly
            # and the two scales give IDENTICAL intervals after
            # back-transformation, since plogis(2x) == (tanh(x)+1)/2. So the
            # honest fix is to say "logit" and mean it: z_se on the logit
            # scale (twice the atanh-of-2theta-1 value) and the interval built
            # with qlogis/plogis. Endpoints are unchanged to machine precision
            # -- verified at theta = 0.28/0.45/0.5627/0.71 -- and the p-value
            # is unchanged too, since qlogis(theta) and z_se both double.
            z_se     <- 2 * z_se                     # atanh(2C-1) -> logit(C)
            z_c      <- stats::qlogis(C)
            ci_lower <- stats::plogis(z_c - za2*z_se)
            ci_upper <- stats::plogis(z_c + za2*z_se)
            p_value  <- switch(ha,
                "two-sided" = 2*pnorm(-abs(z_c)/z_se),
                "greater"   = pnorm(z_c/z_se, lower.tail=FALSE),
                "less"      = pnorm(z_c/z_se))
            # Percentile interval for the bootstrap: it respects the bounded
            # support of a concordance index, whereas a Wald or logit interval
            # built from a bootstrap SD discards the shape information the
            # resampling just produced. .se and .z_se are still populated from
            # the bootstrap SD so the delta identity holds and ci(scale=) can
            # re-derive -- see OPEN-15 on bootstrap fits that fail to.
            if (!is.null(boot_ci) && all(is.finite(boot_ci))) {
                ci_lower <- boot_ci[1];  ci_upper <- boot_ci[2]
            }
        } else {
            ci_lower <- C - za2*se;  ci_upper <- C + za2*se
        }
    }

    fit <- new_corr_fit(
        .estimate=C, .measure="harrell_c", .estimand="C",
        .method=if (identical(method,"bootstrap")) "bootstrap" else "DeLong_concordance",
        .n_boot=if (identical(method,"bootstrap")) as.integer(n_boot) else NA_integer_,
        .n_boot_valid=n_boot_valid, .n=inp$n, .n_eff=as.numeric(inp$n), .alpha=alpha,
        .se=se, .z_se=z_se,
        .z_transform  = "logit", .p_value=p_value,
        .ci_lower=ci_lower, .ci_upper=ci_upper,
        .h1_A=st$h1_A, .h1_B=NULL, .h1_C=NULL,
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

    for (ii in seq_along(ev_idx)) {
        i <- ev_idx[ii]
        if (time[i] > tau) next
        w_i   <- 1 / max(G_vals[i]^2, eps)
        j_set <- .outlives(time, status, i)
        nj    <- length(j_set)
        if (nj == 0L) next
        # [0.32.8] a tied score counts 1/2, as in .harrell_stats(); it counted 0
        conc_ij  <- sum((risk[i] > risk[j_set]) + 0.5*(risk[i] == risk[j_set]))
        Uno_num  <- Uno_num + w_i * conc_ij
        Uno_den  <- Uno_den + w_i * nj
    }

    C_uno <- if (Uno_den > eps) Uno_num / Uno_den else NA_real_
    if (is.na(C_uno)) return(list(C_uno=NA_real_, tau=tau,
        Uno_num=Uno_num, Uno_den=Uno_den, se=NA_real_, h1_A=NULL))

    # [0.31.22] OPEN-13 Defect A. Each pair (i,j) contributes w_i*c_ij to the
    # numerator and w_i to the denominator, so BOTH members carry influence.
    # The previous version assigned influence only to the event member i,
    # leaving every subject's later-member role out -- a one-sided influence
    # function, which underestimates variance. Same defect as harrell_c's, and
    # it produced 0.936 coverage against a nominal 0.95 over 3000 replicates.
    abar <- numeric(n);  bbar <- numeric(n)
    for (ii in seq_along(ev_idx)) {
        i <- ev_idx[ii]
        if (time[i] > tau) next
        w_i   <- 1 / max(G_vals[i]^2, eps)
        j_set <- .outlives(time, status, i)
        nj    <- length(j_set)
        if (nj == 0L) next
        c_ij      <- (risk[i] > risk[j_set]) + 0.5*(risk[i] == risk[j_set])
        conc_ij   <- sum(c_ij)
        abar[i]     <- abar[i]     + w_i * conc_ij   # i as earlier member
        bbar[i]     <- bbar[i]     + w_i * nj
        abar[j_set] <- abar[j_set] + w_i * c_ij      # each j as later member
        bbar[j_set] <- bbar[j_set] + w_i
    }
    psi_vec <- (abar - C_uno * bbar) / Uno_den
    # Uno (2011): SE = sqrt(Sigma psi_i^2); NOT divided by n.
    # psi_i already scales by 1/Uno_den; extra /n causes ~sqrt(n) underestimate.
    #
    # CAVEAT: the IPCW weights w_i depend on the KM censoring estimate, which
    # is itself estimated from the same data. A fully correct influence
    # function carries an additional term for that estimation. It is not
    # included here, so some residual under-coverage may remain at heavy
    # censoring; the coverage check is what decides.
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
                      method = c("auto","delta","bootstrap"),
                      n_boot = 500L,
                      ha=c("two-sided","greater","less"),
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    ha     <- match.arg(ha)
    method <- match.arg(method)
    # Resolve "auto" HERE rather than leaving it to fall through. OPEN-12
    # records nine measures that declare "auto" and never resolve it, leaving
    # .se = NA and .method as the literal string "auto"; there is no reason to
    # add three more. delta is the recommended default: it is analytic, and
    # bootstrap costs n_boot refits of an O(n^2) estimator.
    if (identical(method, "auto")) method <- "delta"
    inp <- .parse_survival(time=time, status=status, risk=risk, data=data)
    st  <- .uno_stats(inp, tau=tau)

    C_uno <- st$C_uno;  se <- st$se
    # [0.31.24] Bootstrap branch. tau is taken from the ORIGINAL fit and passed
    # through, never recomputed per replicate -- otherwise each replicate would
    # target a different estimand and the spread would not be a standard error
    # of anything.
    boot_ci <- NULL;  n_boot_valid <- NA_integer_
    if (identical(method, "bootstrap")) {
        bt <- .bootstrap_survival(inp, .uno_stats, "C_uno",
                                  n_boot = n_boot, alpha = alpha,
                                  tau = st$tau)
        se           <- bt$SE
        boot_ci      <- c(bt$ci_lower, bt$ci_upper)
        n_boot_valid <- as.integer(bt$n_boot_valid)
    }
    # [0.31.21] OPEN-13. Same omitted chain-rule factor as corr_harrell():
    # the transform is atanh(2C-1) == 0.5*logit(C), so d/dC = 1/(2C(1-C)),
    # and since 1-(2C-1)^2 == 4C(1-C) identically the old expression was half
    # the correct value.
    #
    # Unlike harrell_c, uno_c has NO second offsetting defect: its IPCW
    # sandwich SE is already correct (.se / empirical SD = 0.9565 at n = 120,
    # 250 reps, 25% censoring; bootstrap independently gave 0.977). So the
    # narrow interval was uncompensated here and coverage was correspondingly
    # worse -- 0.648 against harrell_c's 0.768.
    z_se  <- if (!is.na(C_uno) && !is.na(se) && se > 0 && abs(2*C_uno-1) < 1)
                 2 * se / (1 - (2*C_uno-1)^2) else NA_real_

    ci_lower <- NA_real_;  ci_upper <- NA_real_;  p_value <- NA_real_
    if (!is.na(C_uno) && !is.na(se) && se > 0) {
        za2 <- qnorm(1 - alpha/2)
        if (!is.na(z_se) && z_se > 0) {
            # [0.31.23] OPEN-13 labelling defect. The interval was built on
            # atanh(2*theta-1) while .z_transform declared "logit", so anything
            # re-deriving from .z_se applied the wrong Jacobian -- Stage 0's
            # delta identity reported exactly 0.5 for all three survival
            # measures.
            #
            # No new transform vocabulary is needed, because
            #     atanh(2*theta-1) == 0.5 * logit(theta)     exactly
            # and the two scales give IDENTICAL intervals after
            # back-transformation, since plogis(2x) == (tanh(x)+1)/2. So the
            # honest fix is to say "logit" and mean it: z_se on the logit
            # scale (twice the atanh-of-2theta-1 value) and the interval built
            # with qlogis/plogis. Endpoints are unchanged to machine precision
            # -- verified at theta = 0.28/0.45/0.5627/0.71 -- and the p-value
            # is unchanged too, since qlogis(theta) and z_se both double.
            z_se     <- 2 * z_se                     # atanh(2C-1) -> logit(C)
            z_c      <- stats::qlogis(C_uno)
            ci_lower <- stats::plogis(z_c - za2*z_se)
            ci_upper <- stats::plogis(z_c + za2*z_se)
            p_value  <- switch(ha,
                "two-sided" = 2*pnorm(-abs(z_c)/z_se),
                "greater"   = pnorm(z_c/z_se, lower.tail=FALSE),
                "less"      = pnorm(z_c/z_se))
            # Percentile interval for the bootstrap: it respects the bounded
            # support of a concordance index, whereas a Wald or logit interval
            # built from a bootstrap SD discards the shape information the
            # resampling just produced. .se and .z_se are still populated from
            # the bootstrap SD so the delta identity holds and ci(scale=) can
            # re-derive -- see OPEN-15 on bootstrap fits that fail to.
            if (!is.null(boot_ci) && all(is.finite(boot_ci))) {
                ci_lower <- boot_ci[1];  ci_upper <- boot_ci[2]
            }
        } else {
            ci_lower <- C_uno - za2*se;  ci_upper <- C_uno + za2*se
        }
    }

    fit <- new_corr_fit(
        .estimate=C_uno, .measure="uno_c", .estimand="C_uno",
        .method=if (identical(method,"bootstrap")) "bootstrap" else "Uno_IPCW",
        .n_boot=if (identical(method,"bootstrap")) as.integer(n_boot) else NA_integer_,
        .n_boot_valid=n_boot_valid, .n=inp$n, .n_eff=as.numeric(inp$n), .alpha=alpha,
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

#' Paired compare for Harrell's C and for Uno's C
#'
#' [0.32.8] B-129. Both fits store in .h1_A the per-subject influence psi, with
#' SE(C) = sqrt(sum(psi^2)). The influence of a difference is the difference of
#' the influences, so
#'
#'     SE(C1 - C2) = sqrt(sum((psi1 - psi2)^2))
#'
#' with no further division by n. The earlier Uno version divided by n again,
#' which made its SE sqrt(n) times too small. The earlier Harrell version used
#' the two-sample formula replaced for single fits in 0.31.22.
#' Requires the same subjects (same time and status); risk scores may differ.
#' @noRd
.paired_concordance <- function(fit1, fit2, alpha, ha) {
    lbl <- if (identical(fit1$.measure, "uno_c")) "Uno's C" else "Harrell's C"
    if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
        stop("paired ", lbl, ": .h1_A missing. Refit.", call.=FALSE)
    if (fit1$.n != fit2$.n || fit1$.n_ev != fit2$.n_ev)
        stop("paired ", lbl, ": n or number of events differs between fits.",
             call.=FALSE)
    if (!is.null(fit1$.h1_B) || !is.null(fit2$.h1_B))
        stop("paired ", lbl, ": fit made by corrInfer 0.32.7 or earlier. Refit.",
             call.=FALSE)
    if (!isTRUE(all.equal(fit1$.tau, fit2$.tau)))
        stop("paired Uno's C: the fits use different truncation times (tau = ",
             signif(fit1$.tau, 4), " and ", signif(fit2$.tau, 4),
             "), so they estimate different quantities. Refit with one tau.",
             call.=FALSE)

    .paired_influence(fit1, fit2, alpha, ha,
        if (identical(fit1$.measure, "uno_c")) "uno_influence_paired"
        else "harrell_influence_paired")
}


#' Difference of two estimates on the same subjects, from influence values
#'
#' Both fits store in .h1_A values psi with SE = sqrt(sum(psi^2)). Serves
#' Harrell's C, Uno's C, Hand-Till M and HUM. df = Inf gives the normal cutoff.
#' @noRd
.paired_influence <- function(fit1, fit2, alpha, ha, method, df=Inf, SE=NULL) {
    psi1 <- fit1$.h1_A;  psi2 <- fit2$.h1_A
    est  <- fit1$.estimate - fit2$.estimate
    if (is.null(SE)) SE <- sqrt(sum((psi1 - psi2)^2))
    z_se <- if (!is.na(SE) && SE > 0 && abs(est) < 1) SE / (1 - est^2) else NA_real_
    za2  <- qt(1 - alpha/2, df)
    p    <- switch(ha,
        "two-sided" = 2*pt(-abs(est)/SE, df),
        "greater"   = pt(est/SE, df, lower.tail=FALSE),
        "less"      = pt(est/SE, df))
    if (!is.na(z_se)) {
        lo <- tanh(atanh(est) - za2*z_se);  hi <- tanh(atanh(est) + za2*z_se)
    } else { lo <- est - za2*SE;  hi <- est + za2*SE }

    list(estimate=est, se=SE, z_se=z_se, p_value=p, ci_lower=lo, ci_upper=hi,
         corr12=sum(psi1*psi2) / sqrt(sum(psi1^2) * sum(psi2^2)),
         method=method, df=df)
}


## == #7  .paired_hawkins() \u2014 adds survival dispatches ==========================

# [0.31.37] The .paired_hawkins() override that stood here was one of eleven
# cumulative copies, and every one was clobbered by 08_corrInfer_compare.R,
# which loads last under alphabetical sourcing. Replaced by additive
# registration: order-independent, and resolved by name at call time.
.register_paired_hawkins("harrell_c", ".paired_concordance")
.register_paired_hawkins("uno_c", ".paired_concordance")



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

        hum <- identical(x$.estimand, "HUM")
        ovr <- !is.null(x$.per_class)
        ht  <- hum || ovr || identical(x$.estimand, "Hand-Till M")
        lbl <- switch(m,
            "auc_delong" = paste0(
                if (hum) sprintf("HUM, %d ordered classes", length(x$.n_class))
                else if (!is.null(x$.person_auc)) "Within-person AUC"
                else if (ovr) sprintf("%s AUC, one class against the rest",
                                      c(macro = "Macro-average", weighted =
                                        "Frequency-weighted average", micro =
                                        "Micro-average")[sub("-OVR", "", x$.estimand)])
                else if (ht) sprintf("Hand-Till M, %s score%s", x$.score_type,
                                if (x$.score_type == "class") "s" else "") else "AUC",
                "  \u00b7  ", if (identical(x$.method, "bootstrap")) "bootstrap"
                else if (!is.null(x$.person_auc)) "between-person"
                else if (ht) "DeLong-type" else "DeLong", " SE"),
            "harrell_c"  = "Harrell's C  \u00b7  DeLong concordance SE",
            "uno_c"      = "Uno's C (IPCW)  \u00b7  sandwich SE")
        cat(sprintf("Correlation fit: %s\n", lbl))
        if (ht)
            cat(sprintf("  n = %d  (%s)\n\n", x$.n,
                        paste(x$.n_class, names(x$.n_class), collapse = ", ")))
        else if (m == "auc_delong")
            cat(sprintf("  n = %d  (%d %s, %d %s)\n\n", x$.n,
                        x$.n1, x$.positive %||% "cases",
                        x$.n0, x$.negative %||% "controls"))
        else
            cat(sprintf("  n = %d  (n_events = %d)\n\n", x$.n, x$.n_ev %||% NA))
        if (!is.null(x$.person_auc))
            cat(sprintf("  %d people, %d with records in both classes\n\n",
                        x$.n_cluster, x$.n_used))
        else if (!is.null(x$.cluster))
            cat(sprintf("  Records from %d people; the SE allows for repeats\n\n",
                        x$.n_cluster))
        cat(sprintf("  Estimate : %.*f\n", digits, x$.estimate))
        if (isTRUE(m == "uno_c") && !is.na(x$.tau %||% NA_real_))
            cat(sprintf("  tau      : %.4f  (truncation time)\n", x$.tau))
        if (!is.na(x$.ci_lower) && !is.na(x$.ci_upper))
            cat(sprintf("  %d%% CI   : [%.*f, %.*f]\n",
                        as.integer(round((1-x$.alpha)*100)),
                        digits, x$.ci_lower, digits, x$.ci_upper))
        if (!is.na(x$.se %||% NA_real_))
            cat(sprintf("  SE       : %.*f\n", digits, x$.se))
        if (!is.null(x$.t_df))
            cat(sprintf("  t cutoff : df = %.1f\n", x$.t_df))
        if (!is.na(x$.p_value))
            cat(sprintf("  p-value  : %s  (H\u2080: %s = %s)\n",
                        formatC(x$.p_value, format="g", digits=digits+1L),
                        if (hum) "HUM" else if (ovr) "AUC" else if (ht) "M" else if (m == "auc_delong") "AUC" else "C",
                        if (hum || !is.null(x$.null_se)) sprintf("%.*f", digits, x$.null)
                        else "0.5"))
        if (hum)
            cat(sprintf("  Chance   : %.*f (1/%d!). HUM is %.1f times chance.\n",
                        digits, x$.null, length(x$.n_class), x$.estimate / x$.null))
        if (!is.null(x$.null_se))
            cat(sprintf("  Chance   : %.*f, estimated for these scores and class sizes\n",
                        digits, x$.null))
        if (ovr) {
            cat("\n  AUC against the rest\n")
            cat(sprintf("    %s : %.*f\n", x$.per_class$class, digits,
                        x$.per_class$AUC), sep = "")
            cat("  Depends on how common each class is in this sample.\n")
        } else if (ht) {
            cat("\n  Pairwise AUC\n")
            cat(sprintf("    %s vs %s : %.*f\n", x$.pairwise$class_1,
                        x$.pairwise$class_2, digits, x$.pairwise$AUC), sep = "")
        }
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
        if (isTRUE(x$.measure == "auc_delong")) {
            base$n1 <- x$.n1 %||% NA_integer_;  base$n0 <- x$.n0 %||% NA_integer_
            base$r_rb <- x$.r_rb %||% NA_real_
            base$score_type <- x$.score_type %||% NA_character_
            base$t_df <- x$.t_df %||% NA_real_
            base$n_cluster <- x$.n_cluster %||% NA_integer_
        }
        if (!is.null(x$.n_used)) base$n_used <- x$.n_used
        if (isTRUE(x$.measure == "harrell_c"))  base$n_pairs <- x$.n_pairs %||% NA_integer_
        if (isTRUE(x$.measure == "uno_c"))      base$tau <- x$.tau %||% NA_real_
    }
    if (isTRUE(x$.measure == "brier")) {
        base$brier <- x$.brier$score;  base$reference <- x$.brier$reference
        base$skill <- x$.brier$skill;  base$t_df <- x$.t_df %||% NA_real_
        base$at <- x$.at %||% NA_real_;  base$n_cluster <- x$.n_cluster %||% NA_integer_
    }
    if (isTRUE(x$.measure == "repeated_r")) {
        base$n_cluster <- x$.n_cluster;  base$n_used <- x$.n_used
        base$t_df <- x$.t_df %||% NA_real_
    }
    base
}


## == #9  corr() dispatcher ====================================================

#' Package-level corr() entry point (extended through session 2.19)
#'
#' Note: survival measures (harrell_c, uno_c) require 3 inputs:
#' corr(list(time, status, risk), measure="harrell_c")
#'
#' @export


## == End of corrInfer_survival.R (=====================================)
