# Title:  corrInfer \u2014 Intraclass Correlation Coefficient (Session 2.16)
# Session: 2.16
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-26
# -----------------------------------------------------------------------------
#
# Six ICC forms following Shrout & Fleiss (1979) and McGraw & Wong (1996):
#
#   Model       Unit    Type        Label
#   One-way     Single  Agreement   ICC(1,1)  \u2190 "1way", "single", "agreement"
#   One-way     Average Agreement   ICC(1,k)  \u2190 "1way", "average", "agreement"
#   Two-way Rnd Single  Agreement   ICC(2,1)  \u2190 "2way", "single", "agreement"
#   Two-way Rnd Average Agreement   ICC(2,k)  \u2190 "2way", "average", "agreement"
#   Two-way Mix Single  Consistency ICC(3,1)  \u2190 "2way", "single", "consistency"
#   Two-way Mix Average Consistency ICC(3,k)  \u2190 "2way", "average", "consistency"
#
# -- ANOVA decomposition -------------------------------------------------------
#   Input: n\u00d7k matrix Y, rows = subjects, columns = raters
#   MSB = SSB/(n-1)           between-subjects MS
#   MSW = SSW/(n(k-1))        within-subjects MS  (one-way error)
#   MSC = SSC/(k-1)           between-raters MS   (two-way column)
#   MSE = SSE/((n-1)(k-1))   residual MS          (two-way error)
#   where SSW = SST - SSB  and  SSE = SST - SSB - SSC
#
# -- Point estimates -----------------------------------------------------------
#   ICC(1,1) = (MSB \u2212 MSW) / (MSB + (k\u22121)\u00b7MSW)
#   ICC(2,1) = (MSB \u2212 MSE) / (MSB + (k\u22121)\u00b7MSE + k\u00b7(MSC\u2212MSE)/n)
#   ICC(3,1) = (MSB \u2212 MSE) / (MSB + (k\u22121)\u00b7MSE)
#   ICC(x,k) = k \u00b7 ICC(x,1) / (1 + (k\u22121)\u00b7ICC(x,1))   [Spearman-Brown]
#
# -- Confidence intervals ------------------------------------------------------
#   ICC(1,1): exact F-distribution bounds (Shrout & Fleiss 1979, eq. 8)
#     F_obs = MSB/MSW ~ F(n\u22121, n(k\u22121))
#     CI: [(F_L \u2212 1)/(F_L + k\u22121), (F_U \u2212 1)/(F_U + k\u22121)]
#   ICC(3,1): same form with F_obs = MSB/MSE ~ F(n\u22121, (n\u22121)(k\u22121))
#   ICC(2,1): Satterthwaite F interval, Shrout & Fleiss 1979 eq. (7);
#     the same interval is in McGraw & Wong 1996 Table 7
#   Average-score (x,k) CI: transform via Spearman-Brown from (x,1) CI
#     ICC(x,k) CI: [k\u00b7L/(1+(k\u22121)\u00b7L), k\u00b7U/(1+(k\u22121)\u00b7U)]
#
# -- Jackknife influence scores (novel) ----------------------------------------
#   Leave-one-subject-out jackknife, O(n_s\u00b7k) per ICC via ANOVA update:
#     h\u2081_i = (n_s \u2212 1)\u00b7(ICC_full \u2212 ICC_{-i})
#     SE = \u221a(\u03a3 h\u2081_i\u00b2 / (n_s\u00b7(n_s\u22121)))
#   All 6 forms use subject-level jackknife (since subjects = sampling unit).
#   This is novel: existing software (irr, psych) provides only F-dist CIs.
#   The jackknife SE enables paired compare() across studies sharing subjects.
#
# -- Test, power and sample size ------------------------------------------------
#   [0.32.20] B-168. F tests, as in McGraw & Wong (1996) Table 8; see .icc_F().
#   Until 0.32.19 the p-value, power() and size() used 1/sqrt(n_s - 3) on the
#   Fisher z scale, which is right only for two raters and single ratings.
#
# -- Relationship to other measures --------------------------------------------
#   ICC(2,1) agreement = weighted \u03ba under intraclass weights (Fleiss 1971)
#   ICC(3,1) consistency = average pairwise Pearson r (standardised scores)
#   ICC(1,1) = tau\u00b2/(tau\u00b2+sigma\u00b2)   [reliability coefficient in CTT]
#   ICC(2,1) >= ICC(3,1) when MSC > MSE (rater variance inflates denominator)
#
# Dependencies:
#   source("corrInfer_core.R")
#   source("corrInfer_compare.R")
#   source("corrInfer_partial.R")    # for backward-compat .paired_hawkins
#
# -- Sections ------------------------------------------------------------------
#   #1  Input parser        .parse_icc()
#   #2  ANOVA components    .icc_anova()
#   #3  Point estimates     .icc_estimates()
#   #4  F-dist CI           .icc_ci()
#   #4b F test, power       .icc_F(), .icc_power()
#   #5  Jackknife h\u2081        .h1_icc()
#   #6  Primary fitter      corr_icc()
#   #7  power, size, ci     ICC extensions
#   #8  Paired compare      .paired_icc()
#   #9  .paired_hawkins()   adds ICC dispatch
#   #10 print / tidy        corr_fit extensions
#   #11 corr() dispatcher   adds "icc"
# -----------------------------------------------------------------------------


## == #1  Input parser ==========================================================

#' Parse ICC input: n\u00d7k rating matrix
#'
#' Accepts an n\u00d7k numeric matrix/data.frame (rows = subjects, cols = raters),
#' OR a data.frame with a subject ID column and tidy long-format data.
#' Missing values are handled per-subject: subjects with any NA are removed
#' with a warning.
#'
#' @param Y    n\u00d7k numeric matrix or data.frame of ratings
#' @param data Optional; if supplied, Y should be column names
#' @return Named list: Y_mat (n\u00d7k, complete cases), n_s, n_r, data_hash
#' @noRd
.parse_icc <- function(Y, data=NULL) {
    if (!is.null(data)) {
        if (is.character(Y)) {
            Y_mat <- as.matrix(data[, Y, drop=FALSE])
        } else {
            Y_mat <- as.matrix(Y)
        }
    } else {
        Y_mat <- as.matrix(Y)
    }
    if (!is.numeric(Y_mat))
        stop(".parse_icc: rating matrix must be numeric.", call.=FALSE)
    if (length(dim(Y_mat)) != 2L || any(dim(Y_mat) < 2L))
        stop(".parse_icc: need at least a 2\u00d72 rating matrix.", call.=FALSE)

    # Remove subjects (rows) with any NA
    ok <- complete.cases(Y_mat)
    n_removed <- sum(!ok)
    if (n_removed > 0L)
        warning(n_removed, " subject(s) removed due to NA ratings.", call.=FALSE)
    Y_mat <- Y_mat[ok, , drop=FALSE]

    n_s <- nrow(Y_mat);  n_r <- ncol(Y_mat)
    if (n_s < 3L)
        stop(".parse_icc: need at least 3 complete subjects.", call.=FALSE)
    if (n_r < 2L)
        stop(".parse_icc: need at least 2 raters/columns.", call.=FALSE)

    data_hash <- .data_hash(n_s, rank(rowMeans(Y_mat), ties.method="first"))

    list(Y_mat=Y_mat, n_s=n_s, n_r=n_r, data_hash=data_hash)
}


## == #2  ANOVA components ======================================================

#' Compute two-way balanced ANOVA mean squares from an n\u00d7k rating matrix
#'
#' @param Y_mat n\u00d7k numeric matrix (rows = subjects, cols = raters)
#' @return Named list: MSB, MSW, MSC, MSE, SSB, SSW, SSC, SSE, SST,
#'         grand_mean, n_s, n_r
#' @noRd
.icc_anova <- function(Y_mat) {
    n_s  <- nrow(Y_mat);  n_r <- ncol(Y_mat)
    gm   <- mean(Y_mat)
    row_m <- rowMeans(Y_mat)
    col_m <- colMeans(Y_mat)

    SSB  <- n_r * sum((row_m - gm)^2)          # between subjects
    SSC  <- n_s * sum((col_m - gm)^2)          # between raters (columns)
    SST  <- sum((Y_mat - gm)^2)
    SSW  <- SST - SSB                           # within subjects (one-way error)
    SSE  <- SST - SSB - SSC                     # interaction / residual

    MSB  <- SSB / (n_s - 1L)
    MSW  <- if (n_s*(n_r-1L) > 0) SSW / (n_s*(n_r-1L)) else NA_real_
    MSC  <- if (n_r > 1L) SSC / (n_r - 1L) else NA_real_
    MSE  <- if ((n_s-1L)*(n_r-1L) > 0) SSE / ((n_s-1L)*(n_r-1L)) else NA_real_

    list(MSB=MSB, MSW=MSW, MSC=MSC, MSE=MSE,
         SSB=SSB, SSW=SSW, SSC=SSC, SSE=SSE, SST=SST,
         grand_mean=gm, n_s=n_s, n_r=n_r)
}


## == #3  Point estimates =======================================================

#' Compute all 6 ICC point estimates from ANOVA components
#'
#' @param av Output of .icc_anova()
#' @return Named list of 6 ICC values
#' @noRd
.icc_estimates <- function(av) {
    MSB <- av$MSB;  MSW <- av$MSW;  MSC <- av$MSC;  MSE <- av$MSE
    n_s <- av$n_s;  n_r <- av$n_r;  eps <- .Machine$double.eps

    # Single-unit forms
    icc11 <- if (!is.na(MSW) && (MSB + (n_r-1)*MSW) > eps)
                 (MSB - MSW) / (MSB + (n_r-1)*MSW) else NA_real_
    icc21 <- if (!is.na(MSE) && !is.na(MSC)) {
        denom <- MSB + (n_r-1)*MSE + n_r*(MSC-MSE)/n_s
        if (denom > eps) (MSB - MSE) / denom else NA_real_
    } else NA_real_
    icc31 <- if (!is.na(MSE) && (MSB + (n_r-1)*MSE) > eps)
                 (MSB - MSE) / (MSB + (n_r-1)*MSE) else NA_real_

    # Average-unit (Spearman-Brown): ICC(x,k) = k*ICC(x,1) / (1 + (k-1)*ICC(x,1))
    sb <- function(r) if (!is.na(r)) n_r*r / (1 + (n_r-1)*r) else NA_real_
    icc1k <- sb(icc11);  icc2k <- sb(icc21);  icc3k <- sb(icc31)

    list(icc11=icc11, icc21=icc21, icc31=icc31,
         icc1k=icc1k,  icc2k=icc2k,  icc3k=icc3k)
}


## == #4  F-distribution CIs ====================================================

#' Compute F-distribution CIs for all 6 ICC forms
#'
#' Uses exact Shrout & Fleiss (1979) bounds for ICC(1,1) and ICC(3,1),
#' and their eq. (7), a Satterthwaite approximation, for ICC(2,1).
#' Average-score CIs are derived by Spearman-Brown transformation.
#'
#' @param av     Output of .icc_anova()
#' @param ests   Output of .icc_estimates()
#' @param alpha  Significance level
#' @return Named list: ci_lo, ci_hi (each a named numeric vector of length 6)
#' @noRd
.icc_ci <- function(av, ests, alpha) {
    MSB <- av$MSB;  MSW <- av$MSW;  MSC <- av$MSC;  MSE <- av$MSE
    n_s <- av$n_s;  n_r <- av$n_r
    eps <- .Machine$double.eps

    lo6 <- rep(NA_real_, 6L);  hi6 <- rep(NA_real_, 6L)
    names(lo6) <- names(hi6) <- c("icc11","icc21","icc31","icc1k","icc2k","icc3k")

    za2 <- alpha / 2

    # -- ICC(1,1): F = MSB/MSW, df = (n-1, n(k-1)) ----------------------------
    if (!is.na(MSW) && MSW > eps) {
        F1   <- MSB / MSW
        FL1  <- F1 / qf(1 - za2, n_s-1L, n_s*(n_r-1L))
        FU1  <- F1 / qf(za2,     n_s-1L, n_s*(n_r-1L))
        lo6["icc11"] <- (FL1 - 1) / (FL1 + n_r - 1)
        hi6["icc11"] <- (FU1 - 1) / (FU1 + n_r - 1)
    }

    # -- ICC(3,1): F = MSB/MSE, df = (n-1, (n-1)(k-1)) ------------------------
    if (!is.na(MSE) && MSE > eps) {
        F3   <- MSB / MSE
        FL3  <- F3 / qf(1 - za2, n_s-1L, (n_s-1L)*(n_r-1L))
        FU3  <- F3 / qf(za2,     n_s-1L, (n_s-1L)*(n_r-1L))
        lo6["icc31"] <- (FL3 - 1) / (FL3 + n_r - 1)
        hi6["icc31"] <- (FU3 - 1) / (FU3 + n_r - 1)

        # -- ICC(2,1): Shrout & Fleiss (1979) eq. (7) -------------------------
        # [0.32.4] B-115. Satterthwaite interval; the same interval is in
        # McGraw & Wong (1996) Table 7. The interval used until 0.32.3 matched
        # neither paper and treated the rater mean square as fixed.
        r21 <- ests$icc21
        if (!is.na(MSC) && !is.na(r21)) {
            k <- n_r;  n <- n_s
            FJ  <- MSC / MSE
            a_j <- k * r21 * FJ
            b_j <- n * (1 + (k - 1) * r21) - k * r21
            nu  <- (k - 1) * (n - 1) * (a_j + b_j)^2 /
                   ((n - 1) * a_j^2 + b_j^2)
            if (is.finite(nu) && nu > 0) {
                Fu <- qf(1 - za2, n - 1, nu)     # F^*
                Fl <- qf(1 - za2, nu, n - 1)     # F_*
                cc <- k * MSC + (k*n - k - n) * MSE
                lo6["icc21"] <- n * (MSB - Fu * MSE) / (Fu * cc + n * MSB)
                hi6["icc21"] <- n * (Fl * MSB - MSE) / (cc + n * Fl * MSB)
            }
        }
    }

    # -- Average-score: Spearman-Brown transform of single-unit CIs ------------
    sb_ci <- function(r) if (!is.na(r)) n_r*r / (1 + (n_r-1)*r) else NA_real_
    lo6["icc1k"] <- sb_ci(lo6["icc11"])
    hi6["icc1k"] <- sb_ci(hi6["icc11"])
    lo6["icc2k"] <- sb_ci(lo6["icc21"])
    hi6["icc2k"] <- sb_ci(hi6["icc21"])
    lo6["icc3k"] <- sb_ci(lo6["icc31"])
    hi6["icc3k"] <- sb_ci(hi6["icc31"])

    list(ci_lo=lo6, ci_hi=hi6)
}


## == #4b  F test ==============================================================

#' F test that an ICC equals rho0
#'
#' ICC(1,.) and ICC(3,.): MSB / MSerror = lambda F, with
#' lambda = (1 + (k-1) rho) / (1 - rho). Exact for normal data.
#' ICC(2,.): McGraw & Wong (1996) Table 8, MSB / (a MSC + b MSE) with Satterthwaite
#' degrees of freedom. At rho0 = 0 this is MSB / MSE, and exact.
#' A null for an average-rating ICC is first put on the single-rating scale.
#'
#' @param av list with MSB, MSW, MSC, MSE, n_s, n_r
#' @noRd
.icc_F <- function(av, form, rho0 = 0, ha = "two-sided") {
    n <- av$n_s;  k <- av$n_r
    if (grepl("k)", form, fixed = TRUE)) rho0 <- rho0 / (k - (k - 1) * rho0)
    fam <- substr(form, 5L, 5L)
    df1 <- n - 1
    if (fam == "2") {
        a   <- k * rho0 / (n * (1 - rho0))
        b   <- 1 + k * rho0 * (n - 1) / (n * (1 - rho0))
        den <- a * av$MSC + b * av$MSE
        Fv  <- av$MSB / den
        df2 <- den^2 / ((a * av$MSC)^2 / (k - 1) + (b * av$MSE)^2 / ((n - 1) * (k - 1)))
    } else {
        err <- if (fam == "1") av$MSW else av$MSE
        df2 <- if (fam == "1") n * (k - 1) else (n - 1) * (k - 1)
        Fv  <- av$MSB / err * (1 - rho0) / (1 + (k - 1) * rho0)
    }
    if (!is.finite(Fv) || !is.finite(df2))
        return(list(F = NA_real_, df1 = df1, df2 = NA_real_, p_value = NA_real_))
    up <- pf(Fv, df1, df2, lower.tail = FALSE);  lo <- pf(Fv, df1, df2)
    list(F = Fv, df1 = df1, df2 = df2,
         p_value = switch(ha, "two-sided" = min(1, 2 * min(up, lo)),
                          "greater" = up, "less" = lo))
}

#' Power of .icc_F() for n subjects and k raters
#'
#' @param c_r rater variance over error variance; used by ICC(2,.) only
#' @noRd
.icc_power <- function(n, k, form, rho0, rho1, alpha, ha, c_r = 0) {
    if (n < 3) return(0)
    if (grepl("k)", form, fixed = TRUE)) {
        rho0 <- rho0 / (k - (k - 1) * rho0);  rho1 <- rho1 / (k - (k - 1) * rho1)
    }
    fam <- substr(form, 5L, 5L);  df1 <- n - 1
    if (fam == "2") {
        # mean squares expected at the alternative, in units of the error variance
        EB  <- 1 + k * rho1 * (1 + c_r) / (1 - rho1);  EC <- 1 + n * c_r
        a   <- k * rho0 / (n * (1 - rho0))
        b   <- 1 + k * rho0 * (n - 1) / (n * (1 - rho0))
        D   <- a * EC + b
        lam <- EB / D
        df2 <- D^2 / ((a * EC)^2 / (k - 1) + b^2 / ((n - 1) * (k - 1)))
    } else {
        L   <- function(r) (1 + (k - 1) * r) / (1 - r)
        lam <- L(rho1) / L(rho0)
        df2 <- if (fam == "1") n * (k - 1) else (n - 1) * (k - 1)
    }
    q  <- if (ha == "two-sided") alpha / 2 else alpha
    up <- pf(qf(1 - q, df1, df2) / lam, df1, df2, lower.tail = FALSE)
    lo <- pf(qf(q, df1, df2) / lam, df1, df2)
    switch(ha, "two-sided" = up + lo, "greater" = up, "less" = lo)
}

## == #5  Jackknife h\u2081 scores ===================================================

#' Compute subject-level jackknife h\u2081 scores for a single ICC form
#'
#' Leaves out one subject (row) at a time and recomputes the ICC.
#' O(n_s \u00d7 n_r) per LOO computation; total O(n_s\u00b2 \u00d7 n_r).
#'
#' For ICC(1,1), the LOO computation only needs:
#'   n_s', row_mean_i (excluded), and updated SSB/SSW \u2014 computed analytically.
#'
#' For ICC(2,1) and ICC(3,1), the LOO requires the full two-way ANOVA which
#' depends on both row and column means \u2014 an analytical update is more complex,
#' so we use the straightforward O(n_s\u00b2) loop over subjects.
#'
#' @param Y_mat   n_s \u00d7 n_r rating matrix
#' @param icc_fn  Function: (matrix) \u2192 scalar ICC value
#' @param icc_full Scalar ICC for the full data (to avoid recomputation)
#' @return n_s-vector of h\u2081 influence scores
#' @noRd
.h1_icc <- function(Y_mat, icc_fn, icc_full) {
    n_s <- nrow(Y_mat)
    jack <- vapply(seq_len(n_s),
                   function(i) icc_fn(Y_mat[-i, , drop=FALSE]),
                   numeric(1L))
    (n_s - 1L) * (icc_full - jack)
}


## == #6  Primary fitter: corr_icc() ===========================================

#' Fit an ICC inference object
#'
#' Computes one of the six standard ICC forms (Shrout & Fleiss 1979;
#' McGraw & Wong 1996) from an n\u00d7k rating matrix.
#'
#' # Model selection
#'   model = "1way": one-way random \u2014 different raters for each subject
#'           (or raters not of interest; rater effect pooled into error)
#'   model = "2way": two-way \u2014 same raters rate all subjects; rater effect
#'           estimated and treated as random ("random") or fixed ("mixed")
#'
#'   type = "agreement":   rater bias counted against reliability (default for
#'                         clinical agreement; use for systematic bias detection)
#'   type = "consistency": rater mean differences ignored (use when only
#'                         rank agreement matters, e.g. test-retest reliability)
#'
#'   unit = "single":  reliability of a single rater's score (default)
#'   unit = "average": reliability of the mean across all k raters
#'                     (Spearman-Brown: ICC(x,k) = k\u00b7ICC(x,1)/(1+(k-1)\u00b7ICC(x,1)))
#'
#' # CI
#' Exact F-distribution bounds for ICC(1,1) and ICC(3,1); Shrout &
#' Fleiss (1979) eq. (7), an approximation, for ICC(2,1). Average-score CIs derived by
#' Spearman-Brown transformation of single-score CIs.
#'
#' # p-value, power and sample size
#' F test of ICC = 0. Single and average ratings have the same test. \code{test(fit,
#' null = )} takes any null. \code{power()} and \code{size()} use the same test;
#' give \code{n_r} for another number of raters. ICC(2,.) against a null above 0 also
#' depends on the rater variance over the error variance: taken from the fit, or
#' given as \code{rater_var}.
#'
#' # SE
#' Jackknife SE (novel) stored in `.se`. This is NOT the SE used for the CI
#' (which uses F bounds) but enables paired compare() across studies sharing
#' subjects.
#'
#' # compare() paired
#' Both fits must be on the same n_s subjects with same k raters. Jackknife
#' h\u2081 scores in `.h1_A` feed `.paired_icc()` with:
#'   SE(ICC\u2081 \u2212 ICC\u2082) = \u221a(\u03a3(h\u2081_i1 \u2212 h\u2081_i2)\u00b2 / (n_s(n_s\u22121)))
#'
#' # Stored fields (beyond standard corr_fit)
#'   .icc_form    one of "ICC(1,1)", "ICC(2,1)", \u2026, "ICC(3,k)"
#'   .model, .type, .unit  model specification
#'   .n_s, .n_r   number of subjects and raters
#'   .MSB, .MSW, .MSC, .MSE  ANOVA mean squares
#'   .all_iccs    named vector of all 6 ICC values
#'
#' @param Y     n\u00d7k rating matrix (or data.frame); rows = subjects, cols = raters
#' @param model "1way" | "2way" (default "2way")
#' @param type  "agreement" | "consistency" (default "agreement")
#' @param unit  "single" | "average" (default "single")
#' @param data  Optional; if supplied, Y should be column names
#' @param alpha Significance level (default 0.05)
#' @param ha    "two-sided" | "greater" | "less"
#' @return A \code{corr_fit} object with measure = "icc"
#' @export
corr_icc <- function(Y, model=c("2way","1way"),
                      type =c("agreement","consistency"),
                      unit =c("single","average"),
                      data=NULL, alpha=0.05,
                      ha=c("two-sided","greater","less"),
                      compute_h1        = TRUE,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    model <- match.arg(model)
    type  <- match.arg(type)
    unit  <- match.arg(unit)
    ha    <- match.arg(ha)

    inp <- .parse_icc(Y=Y, data=data)
    av  <- .icc_anova(inp$Y_mat)
    est <- .icc_estimates(av)

    # Select the requested form
    form_key <- paste0("icc",
                       switch(model, "1way"="1", "2way"= if (type=="agreement") "2" else "3"),
                       switch(unit, "single"="1", "average"="k"))
    icc_val  <- est[[form_key]]
    icc_form <- paste0("ICC(",
                       switch(model, "1way"="1", "2way"= if (type=="agreement") "2" else "3"),
                       ",",
                       switch(unit, "single"="1", "average"="k"),
                       ")")

    # F-distribution CI
    ci_res   <- .icc_ci(av, est, alpha)
    ci_lower <- ci_res$ci_lo[form_key]
    ci_upper <- ci_res$ci_hi[form_key]

    # [0.32.20] B-168. F test of ICC = 0; the same test for single and average.
    p_value <- .icc_F(av, icc_form, 0, ha)$p_value

    # Jackknife h\u2081 (novel)
        # Jackknife h1 -- gated by compute_h1=FALSE in simulation for speed
    h1_A <- NULL;  se_jack <- NA_real_
    if (isTRUE(compute_h1) && !is.na(icc_val)) {
        fn_key <- form_key
        icc_fn <- function(mat) {
            av2  <- .icc_anova(mat)
            est2 <- .icc_estimates(av2)
            est2[[fn_key]] %||% NA_real_
        }
        h1_A <- tryCatch(.h1_icc(inp$Y_mat, icc_fn, icc_val),
                         error=function(e) NULL)
        se_jack <- if (!is.null(h1_A))
                       sqrt(sum(h1_A^2) / (inp$n_s * (inp$n_s - 1L)))
                   else NA_real_
    }

    fit <- new_corr_fit(
        .estimate  = icc_val,
        .measure   = "icc",
        .estimand  = icc_form,
        .method    = "F_dist",
        .n         = inp$n_s,         # n_s is the sampling unit
        .n_eff     = as.numeric(inp$n_s),
        .alpha     = alpha,
        .se        = se_jack,
        .z_se      = NA_real_,
        .z_transform  = "atanh",        # CI from F; no z_se
        .p_value   = p_value,
        .ci_lower  = as.numeric(ci_lower),
        .ci_upper  = as.numeric(ci_upper),
        .h1_A      = h1_A,
        .h1_B      = NULL,
        .h1_C      = NULL,
        .data_hash = inp$data_hash
    )

    fit$.icc_form <- icc_form
    fit$.model    <- model;  fit$.type <- type;  fit$.unit <- unit
    fit$.n_s      <- inp$n_s;  fit$.n_r <- inp$n_r
    fit$.MSB      <- av$MSB;  fit$.MSW <- av$MSW
    fit$.MSC      <- av$MSC;  fit$.MSE <- av$MSE
    fit$.all_iccs <- unlist(est)
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = list(Y_matrix = Y),
                           alpha_asm  = alpha_assumptions)
}


## == #7  power(), size() and ci() =============================================

#' Shared arguments for planning an ICC study
#' @noRd
.icc_plan_args <- function(x, r0, r1, n_r, rater_var, fn) {
    r1 <- r1 %||% x$.estimate
    k  <- n_r %||% x$.n_r
    if (is.null(r1) || is.na(r1)) stop(fn, "(): supply r1, the ICC to detect.", call. = FALSE)
    if (!isTRUE(k >= 2)) stop(fn, "(): n_r, the number of raters, must be 2 or more.", call. = FALSE)
    lo <- if (identical(x$.unit, "average")) -Inf else -1 / (k - 1)
    if (!isTRUE(r0 < 1 && r1 < 1 && r0 > lo && r1 > lo))
        stop(fn, "(): r0 and r1 are ICCs and must lie below 1",
             if (is.finite(lo)) sprintf(" and above %.3f", lo), ".", call. = FALSE)
    # rater variance over error variance, from the fit unless given
    cr <- rater_var %||% max(0, (x$.MSC / x$.MSE - 1) / x$.n_s)
    list(r0 = r0, r1 = r1, k = k, cr = if (is.finite(cr)) cr else 0)
}

{
    .power_corr_fit_pre_icc <- power.corr_fit

    #' @noRd
    power.corr_fit <- function(x, n = NULL, r0 = 0, r1 = NULL, alpha = NULL,
                                scale = NULL,
                                ha = c("two-sided","greater","less"),
                                n_r = NULL, rater_var = NULL, ...) {
        ha <- match.arg(ha)
        if (!isTRUE(x$.measure == "icc"))
            return(.power_corr_fit_pre_icc(x = x, n = n, r0 = r0, r1 = r1, alpha = alpha,
                                           scale = scale, ha = ha, ...))
        a     <- .icc_plan_args(x, r0, r1, n_r, rater_var, "power")
        alpha <- alpha %||% x$.alpha %||% 0.05
        n     <- n %||% x$.n_s
        structure(list(
            power = .icc_power(n, a$k, x$.icc_form, a$r0, a$r1, alpha, ha, a$cr),
            n = n, r0 = a$r0, r1 = a$r1, alpha = alpha, scale = scale, ha = ha,
            n_r = a$k, icc_form = x$.icc_form, measure = "icc",
            estimand = x$.icc_form, variance_src = "F test",
            margins_src = paste(a$k, "raters")
        ), class = "corr_power")
    }
}

{
    .size_corr_fit_pre_icc <- size.corr_fit

    #' @noRd
    size.corr_fit <- function(x, power = 0.80, r0 = 0, r1 = NULL, alpha = NULL,
                               scale = NULL,
                               ha = c("two-sided","greater","less"),
                               n_r = NULL, rater_var = NULL, ...) {
        ha <- match.arg(ha)
        if (!isTRUE(x$.measure == "icc"))
            return(.size_corr_fit_pre_icc(x = x, power = power, r0 = r0, r1 = r1,
                                          alpha = alpha, scale = scale, ha = ha, ...))
        a     <- .icc_plan_args(x, r0, r1, n_r, rater_var, "size")
        alpha <- alpha %||% x$.alpha %||% 0.05
        if (!isTRUE(power > alpha && power < 1))
            stop("size(): power must lie between alpha and 1.", call. = FALSE)
        if (a$r1 == a$r0 || (ha == "greater" && a$r1 < a$r0) ||
            (ha == "less" && a$r1 > a$r0))
            stop("size(): r1 must differ from r0, in the direction of ha.", call. = FALSE)
        f  <- function(n) .icc_power(n, a$k, x$.icc_form, a$r0, a$r1, alpha, ha, a$cr)
        hi <- 4
        while (f(hi) < power) {
            hi <- hi * 2
            if (hi > 1e6)
                stop("size(): power ", power, " is not reached by 1,000,000 subjects. ",
                     "With few raters, ICC(2,.) against a null above 0 needs more ",
                     "raters, not more subjects.", call. = FALSE)
        }
        lo <- if (hi == 4) 2 else hi / 2
        while (hi - lo > 1) { m <- (lo + hi) %/% 2; if (f(m) >= power) hi <- m else lo <- m }
        structure(list(
            n = hi, power = power, power_target = power, power_achieved = f(hi),
            r0 = a$r0, r1 = a$r1, alpha = alpha, scale = scale, ha = ha,
            n_r = a$k, icc_form = x$.icc_form, measure = "icc",
            estimand = x$.icc_form, variance_src = "F test",
            margins_src = paste(a$k, "raters")
        ), class = "corr_size")
    }
}

{
    .ci_corr_fit_pre_icc <- ci.corr_fit

    # [0.32.20] B-168. At any other level than the fit's, ci() used the jackknife
    # SE. It now gives the F interval at every level.
    #' @noRd
    #' @export
    ci.corr_fit <- function(x, level = 0.95, scale = "auto", ...) {
        if (!identical(x$.measure, "icc") || !identical(scale[1L], "auto"))
            return(.ci_corr_fit_pre_icc(x, level = level, scale = scale, ...))
        av  <- .icc_ms(x)
        key <- paste0("icc", substr(x$.icc_form, 5L, 5L), substr(x$.icc_form, 7L, 7L))
        b   <- .icc_ci(av, .icc_estimates(av), 1 - level)
        c(lower = unname(b$ci_lo[key]), upper = unname(b$ci_hi[key]))
    }
}

#' Mean squares stored in an ICC fit, as .icc_anova() returns them
#' @noRd
.icc_ms <- function(x) list(MSB = x$.MSB, MSW = x$.MSW, MSC = x$.MSC, MSE = x$.MSE,
                            n_s = x$.n_s, n_r = x$.n_r)


## == #8  Paired compare: .paired_icc() ========================================

#' Paired h\u2081-based compare for ICC
#'
#' Both fits must have been computed on the same n_s subjects (same data).
#' SE formula (same as all h\u2081-paired methods):
#'   h\u2081_diff_i = h\u2081_i(fit1) \u2212 h\u2081_i(fit2)
#'   SE(ICC\u2081 \u2212 ICC\u2082) = \u221a(\u03a3 h\u2081_diff_i\u00b2 / (n_s(n_s\u22121)))
#'
#' Typical use: comparing ICC across two time points or two rater sets on
#' the same subjects.
#'
#' @param fit1, fit2  corr_fit with measure="icc" and .h1_A stored
#' @param alpha       Significance level
#' @param ha          Alternative hypothesis direction
#' @return Named list matching .paired_hawkins() output format
#' @noRd
.paired_icc <- function(fit1, fit2, alpha, ha) {
    if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
        stop("paired ICC: .h1_A missing. Refit to enable paired compare.",
             call.=FALSE)
    n_s <- fit1$.n_s %||% fit1$.n
    if (!is.null(fit2$.n_s) && fit2$.n_s != n_s)
        stop("paired ICC: n_s differs between fits.", call.=FALSE)
    h1a <- fit1$.h1_A;  h1b <- fit2$.h1_A
    if (length(h1a) != n_s || length(h1b) != n_s)
        stop("paired ICC: .h1_A length != n_s.", call.=FALSE)

    est     <- fit1$.estimate - fit2$.estimate
    h1_diff <- h1a - h1b
    SE      <- sqrt(sum(h1_diff^2) / (n_s * (n_s - 1L)))
    za2     <- qnorm(1 - alpha/2)
    p_val   <- switch(ha,
        "two-sided" = 2*pnorm(-abs(est)/SE),
        "greater"   = pnorm(est/SE, lower.tail=FALSE),
        "less"      = pnorm(est/SE))
    lo <- est - za2*SE;  hi <- est + za2*SE

    n1 <- sqrt(sum(h1a^2));  n2 <- sqrt(sum(h1b^2))
    corr12 <- if (n1>0 && n2>0) sum(h1a*h1b)/(n1*n2) else NA_real_

    list(estimate=est, se=SE, z_se=NA_real_, p_value=p_val,
         ci_lower=lo, ci_upper=hi, corr12=corr12,
         method="icc_jackknife_paired")
}


## == #9  .paired_hawkins() \u2014 adds ICC dispatch =================================

# [0.31.37] The .paired_hawkins() override that stood here was one of eleven
# cumulative copies, and every one was clobbered by 08_corrInfer_compare.R,
# which loads last under alphabetical sourcing. Replaced by additive
# registration: order-independent, and resolved by name at call time.
.register_paired_hawkins("icc", ".paired_icc")



## == #10  print / tidy extensions =============================================

{
    .print_corr_fit_pre_icc <- print.corr_fit

    #' @export
    print.corr_fit <- function(x, digits=3, ...,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
        if (!isTRUE(x$.measure == "icc"))
            return(.print_corr_fit_pre_icc(x, digits=digits, ...))

        cat(sprintf("Correlation fit: %s  \u00b7  F-distribution CI\n",
                    x$.icc_form %||% "ICC"))
        cat(sprintf("  n_s=%d subjects  n_r=%d raters  model=%s  type=%s  unit=%s\n",
                    x$.n_s %||% x$.n, x$.n_r %||% NA,
                    x$.model %||% NA, x$.type %||% NA, x$.unit %||% NA))
        cat("\n")
        cat(sprintf("  Estimate : %.*f\n", digits, x$.estimate))
        if (!is.na(x$.ci_lower) && !is.na(x$.ci_upper))
            cat(sprintf("  %d%% CI   : [%.*f, %.*f]  (F-distribution)\n",
                        as.integer(round((1-x$.alpha)*100)),
                        digits, x$.ci_lower, digits, x$.ci_upper))
        if (!is.na(x$.se %||% NA_real_))
            cat(sprintf("  SE (jack): %.*f\n", digits, x$.se))
        if (!is.na(x$.p_value))
            cat(sprintf("  p-value  : %s  (H\u2080: ICC = 0)\n",
                        formatC(x$.p_value, format="g", digits=digits+1L)))
        if (!is.null(x$.all_iccs)) {
            cat(sprintf("\n  All 6 ICC values:\n"))
            ic <- x$.all_iccs
            cat(sprintf("    ICC(1,1)=%.3f  ICC(2,1)=%.3f  ICC(3,1)=%.3f\n",
                        ic["icc11"]%||%NA, ic["icc21"]%||%NA, ic["icc31"]%||%NA))
            cat(sprintf("    ICC(1,k)=%.3f  ICC(2,k)=%.3f  ICC(3,k)=%.3f\n",
                        ic["icc1k"]%||%NA, ic["icc2k"]%||%NA, ic["icc3k"]%||%NA))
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
    if (isTRUE(x$.measure=="polychoric")) {
        fv<-function(v) if(!is.null(v)) paste(round(v,6),collapse=";") else NA_character_
        base$thresholds_x<-fv(x$.thresholds_x); base$thresholds_y<-fv(x$.thresholds_y)
        base$loglik<-x$.loglik%||%NA_real_; base$gof_chisq<-x$.gof_chisq%||%NA_real_
        base$gof_df<-x$.gof_df%||%NA_integer_; base$gof_p<-x$.gof_p%||%NA_real_
        base$r_dim<-x$.r%||%NA_integer_; base$s<-x$.s%||%NA_integer_; base$n_par<-x$.n_par%||%NA_integer_
    }
    if (isTRUE(x$.measure=="polyserial")) {
        fv<-function(v) if(!is.null(v)) paste(round(v,6),collapse=";") else NA_character_
        base$thresholds<-fv(x$.thresholds); base$loglik<-x$.loglik%||%NA_real_
        base$K<-x$.K%||%NA_integer_; base$mu_x<-x$.mu_x%||%NA_real_
        base$sd_x<-x$.sd_x%||%NA_real_; base$weighted<-x$.weighted%||%FALSE
    }
    if (isTRUE(x$.measure %in% c("point_biserial","biserial","rank_biserial"))) {
        base$n1<-x$.n1%||%NA_integer_; base$n0<-x$.n0%||%NA_integer_; base$p_hat<-x$.p_hat%||%NA_real_
        if (isTRUE(x$.measure=="biserial")) base$r_pb<-x$.r_pb%||%NA_real_
        if (isTRUE(x$.measure=="rank_biserial")) { base$AUC<-x$.AUC%||%NA_real_; base$U<-x$.U%||%NA_integer_ }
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
        if (isTRUE(x$.measure=="semi_partial_r")) { base$which<-x$.which%||%NA_character_; base$delta_r2<-x$.delta_r2%||%NA_real_ }
    }
    if (isTRUE(x$.measure=="icc")) {
        base$icc_form<-x$.icc_form%||%NA_character_; base$model<-x$.model%||%NA_character_
        base$type<-x$.type%||%NA_character_; base$unit<-x$.unit%||%NA_character_
        base$n_s<-x$.n_s%||%NA_integer_; base$n_r<-x$.n_r%||%NA_integer_
        base$MSB<-x$.MSB%||%NA_real_; base$MSW<-x$.MSW%||%NA_real_
        base$MSC<-x$.MSC%||%NA_real_; base$MSE<-x$.MSE%||%NA_real_
        if (!is.null(x$.all_iccs)) {
            ic<-x$.all_iccs
            base$icc11<-ic["icc11"]%||%NA_real_; base$icc21<-ic["icc21"]%||%NA_real_
            base$icc31<-ic["icc31"]%||%NA_real_; base$icc1k<-ic["icc1k"]%||%NA_real_
            base$icc2k<-ic["icc2k"]%||%NA_real_; base$icc3k<-ic["icc3k"]%||%NA_real_
        }
    }
    base
}


## == #11  corr() dispatcher ====================================================

#' Package-level corr() entry point (extended through session 2.16)
#'
#' @export


## == End of corrInfer_icc.R (==========================================)
