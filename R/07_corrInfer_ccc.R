# Title:  corrInfer \u2014 Lin's CCC + Blomqvist's \u03b2 + Hoeffding's D (Session 2.17)
# Session: 2.17
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-26
# -----------------------------------------------------------------------------
#
# Three continuous-variable association measures in a single file:
#
# -- Lin's Concordance Correlation Coefficient (CCC) --------------------------
#   CCC = \u03c1 \u00b7 C_b   where \u03c1 = Pearson r,  C_b = 2\u03c3_x \u03c3_y / (\u03c3_x\u00b2 + \u03c3_y\u00b2 + (\u03bc_x\u2212\u03bc_y)\u00b2)
#   Alternative:  CCC = 2\u00b7Cov(X,Y) / (Var(X) + Var(Y) + (\u03bc_x \u2212 \u03bc_y)\u00b2)
#   CCC \u2208 (\u22121, 1); CCC = \u03c1 when \u03bc_x = \u03bc_y and \u03c3_x = \u03c3_y (perfect accuracy).
#   C_b \u2208 (0, 1] measures accuracy (systematic bias penalty); \u03c1 measures precision.
#   Ref: Lin (1989) Biometrics 45:255\u2013268.
#
#   SE: delta method propagated through 5 parameters (\u03c1, \u03c3_x, \u03c3_y, \u03bc_x, \u03bc_y).
#   CI: Fisher z transformation: atanh(CCC) \u00b1 z_{\u03b1/2} / \u221a(n\u22122)  (Lin 1989).
#   compare() paired: h\u2081 influence scores via product rule h\u2081_CCC = C_b\u00b7h\u2081_r + \u03c1\u00b7h\u2081_{C_b}.
#
# -- Blomqvist's \u03b2 (Medial Correlation) ----------------------------------------
#   \u03b2 = P(concordant quadrant) \u2212 P(discordant quadrant)
#     = (n_Q1 + n_Q3 \u2212 n_Q2 \u2212 n_Q4) / n
#   where Q1=(X>m_x, Y>m_y), Q2=(X>m_x, Y<m_y), Q3=(X<m_x, Y<m_y), Q4=(X<m_x, Y>m_y),
#   and m_x = median(X), m_y = median(Y). Obs on medians excluded.
#   \u03b2 \u2208 (\u22121, 1); \u03b2 = \u03c4_b when X and Y are jointly symmetric.
#   Ref: Blomqvist (1950) Ann. Math. Stat. 21:593\u2013600.
#
#   SE: Bernoulli: SE(\u03b2) = 2\u00b7\u221a(P_conc\u00b7(1\u2212P_conc)/n) where P_conc = (1+\u03b2)/2.
#   CI: Fisher z. compare() paired: h\u2081_\u03b2 = sign_indicator \u2212 \u03b2 (centred).
#
# -- Hoeffding's D (BKR normalized) --------------------------------------------
#   D = 30\u00b7W_n\u00b2  where W_n\u00b2 = (1/n)\u00b7\u03a3_i(F_n(xi,yi) \u2212 F_1n(xi)\u00b7F_2n(yi))\u00b2
#   F_n = joint empirical CDF, F_1n, F_2n = marginal empirical CDFs.
#   D \u2208 [0, 1]:  D = 0 for independence, D = 1 for perfect monotone dependence.
#   D is symmetric: D(X,Y) = D(X,\u2212Y). Detects any form of dependence (not just linear).
#   Ref: Blum, Kiefer & Rosenblatt (1961) Ann. Math. Stat. 32:485\u2013498.
#
#   Note: the traditional Hoeffding (1948) D has range [\u22120.5, 1]; the negative
#   values require a more complex rank-based formula (not implemented here).
#   This BKR version (\u00d730\u00b7W_n\u00b2) equals 0 under independence and 1 under perfect
#   monotone dependence in the population, making it a practical alternative.
#
#   SE: bootstrap only (BKR asymptotic distribution is a weighted \u03c7\u00b2 \u2014 complex).
#   compare(): NOT provided for D (bootstrap only; paired SE would require joint
#   bootstrap which doubles the computation).
#
# -- Relationships -------------------------------------------------------------
#   CCC \u2264 min(\u03c1, 1)      (accuracy penalty: CCC = \u03c1 iff \u03c3_x=\u03c3_y and \u03bc_x=\u03bc_y)
#   \u03b2 \u2248 (2/\u03c0)\u00b7arcsin(\u03c1)  for bivariate normal (Blomqvist 1950)
#   D \u2248 \u03c1\u00b2\u00b7(2/\u03c0\u00b2)\u00b7...    for bivariate normal (no closed form)
#   CCC \u2212 \u03c1 = \u03c1\u00b7(C_b \u2212 1) \u2264 0   [CCC never exceeds \u03c1]
#
# Dependencies:
#   source("corrInfer_core.R")
#   source("corrInfer_compare.R")
#   source("corrInfer_icc.R")     # for .paired_hawkins capture
#
# -- Sections ------------------------------------------------------------------
#   #1  Input parser         .parse_ccc()
#   #2  CCC statistics       .ccc_stats()
#   #3  CCC fitter           corr_ccc()
#   #4  \u03b2 statistics         .blomqvist_stats()
#   #5  \u03b2 fitter             corr_blomqvist()
#   #6  D statistics         .hoeffding_stats()
#   #7  D fitter             corr_hoeffding()
#   #8  h\u2081 paired compare    .paired_ccc() / .paired_blomqvist()
#   #9  .paired_hawkins()    adds CCC and \u03b2 dispatches
#   #10 print / tidy         corr_fit extensions
#   #11 corr() dispatcher    adds "ccc", "blomqvist", "hoeffding_d"
# -----------------------------------------------------------------------------


## == #1  Input parser ==========================================================

#' Parse two continuous variables (shared by CCC, \u03b2, D)
#' Identical logic to .parse_pearson() \u2014 delegated here to avoid duplication.
#' @noRd
.parse_ccc <- function(x, y, data=NULL, w=NULL) {
    if (!is.null(data)) {
        if (!is.character(x) || !is.character(y))
            stop(".parse_ccc: with data=, x and y must be column names.", call.=FALSE)
        xv <- as.numeric(data[[x]]);  yv <- as.numeric(data[[y]])
        if (is.null(xv)) stop("Column '", x, "' not found.", call.=FALSE)
        if (is.null(yv)) stop("Column '", y, "' not found.", call.=FALSE)
        if (is.character(w)) w <- data[[w]]
    } else {
        xv <- as.numeric(x);  yv <- as.numeric(y)
    }
    n_raw <- length(xv)
    if (length(yv) != n_raw)
        stop(".parse_ccc: x and y must have the same length.", call.=FALSE)
    w_use <- if (!is.null(w)) as.numeric(w) else rep(1, n_raw)
    ok    <- !is.na(xv) & !is.na(yv) & !is.na(w_use) & (w_use > 0)
    if (sum(ok) < n_raw)
        warning(n_raw - sum(ok), " observations removed.", call.=FALSE)
    xv <- xv[ok];  yv <- yv[ok];  w_use <- w_use[ok]
    n  <- length(xv)
    if (n < 4L) stop("Need at least 4 complete observations.", call.=FALSE)
    W      <- sum(w_use)
    n_eff  <- W^2 / sum(w_use^2)
    w_norm <- w_use / mean(w_use)
    list(x=xv, y=yv, w_norm=w_norm, n=n, n_eff=n_eff,
         data_hash=.data_hash(n, rank(xv, ties.method="first")))
}


## == #2  CCC statistics ========================================================


#' @noRd
.ccc_stats <- function(x, y, w, n_eff) {
    n   <- length(x);  W <- sum(w);  eps <- .Machine$double.eps
    mu_x <- sum(w*x)/W;  mu_y <- sum(w*y)/W
    # Use n/(n-1) correction so weighted moments match unweighted cov()/var()
    # when w_i = 1: var_x = \u03a3(x-\u03bc)\u00b2 / (n-1)  [sample variance]
    neff_w <- W^2 / sum(w^2)   # Kish n_eff for denominator correction
    corr_f <- neff_w / (neff_w - 1)   # bias correction factor \u2248 n/(n-1)
    var_x  <- corr_f * sum(w*(x-mu_x)^2)/W
    var_y  <- corr_f * sum(w*(y-mu_y)^2)/W
    cov_xy <- corr_f * sum(w*(x-mu_x)*(y-mu_y))/W
    if (var_x < eps || var_y < eps) return(list(CCC=NA_real_, r=NA_real_, Cb=NA_real_,
        mu_x=mu_x, mu_y=mu_y, s_x=sqrt(var_x), s_y=sqrt(var_y),
        z_se=NA_real_, se=NA_real_, h1_A=NULL))

    s_x  <- sqrt(var_x);  s_y <- sqrt(var_y)
    r    <- cov_xy / (s_x * s_y)
    d    <- var_x + var_y + (mu_x - mu_y)^2
    Cb   <- 2 * s_x * s_y / d
    CCC  <- r * Cb   # = 2*cov_xy / d

    # [0.32.4] B-117. Variance of atanh(CCC) under bivariate normality, from
    # Lin, L. I. (1989). A concordance correlation coefficient to evaluate
    # reproducibility. Biometrics, 45(1), 255-268, with the last two coefficients
    # corrected from the printed 4 and 2 to 2 and 1/2 (checked by simulation,
    # register A-194). Written with Cb = CCC/r so that r = 0 is not special.
    # Until 0.32.3 this was 1/sqrt(n - 2), which is right only when Cb = 1.
    u2   <- (mu_x - mu_y)^2 / (s_x * s_y)
    q2   <- 1 - CCC^2
    vz   <- (1 - r^2) * Cb^2 / q2 +
            2 * CCC^2 * Cb * (1 - CCC) * u2 / q2^2 -
            CCC^2 * Cb^2 * u2^2 / (2 * q2^2)
    z_se <- if (n_eff > 2 && is.finite(vz) && vz > 0) sqrt(vz / (n_eff - 2))
            else NA_real_
    se   <- if (!is.na(z_se)) z_se * (1 - CCC^2) else NA_real_

    # Per-observation influence values of CCC = 2 cov / d, on the scale
    # .paired_ccc() expects: SE = sqrt(sum(h1^2) / (n (n - 1))).
    # [0.32.4] Until 0.32.3 the Cb part was divided by n and the r part was not,
    # so the Cb part vanished from paired comparisons.
    dx   <- x - mu_x;  dy <- y - mu_y
    h1_A <- w * (2 * (dx*dy - cov_xy) -
                 CCC * (dx^2 - var_x + dy^2 - var_y +
                        2 * (mu_x - mu_y) * (dx - dy))) / d

    list(CCC=CCC, r=r, Cb=Cb, mu_x=mu_x, mu_y=mu_y,
         s_x=s_x, s_y=s_y, z_se=z_se, se=se, h1_A=h1_A)
}


## == #3  CCC fitter ============================================================

#' Fit a Lin's CCC inference object
#'
#' CCC = \u03c1 \u00b7 C_b decomposes agreement into precision (\u03c1) and accuracy (C_b).
#' Unlike Pearson r, CCC penalises systematic bias: two methods that produce
#' perfectly correlated but shifted/scaled measurements have CCC < \u03c1.
#'
#' CI via Fisher z (atanh) with Lin's (1989) normal-theory variance, its printed
#' coefficients corrected. For clearly non-normal data use \code{method = "bootstrap"}.
#' compare() paired via h\u2081 influence scores in .h1_A.
#'
#' @param x     Continuous numeric vector or column name
#' @param y     Continuous numeric vector or column name
#' @param data  Optional data frame
#' @param alpha Significance level (default 0.05)
#' @param ha    "two-sided" | "greater" | "less"
#' @param w     Optional weight vector
#' @return corr_fit with measure = "ccc"
#' @export
corr_ccc <- function(x, y=NULL, data=NULL, alpha=0.05,
                      ha=c("two-sided","greater","less"), w=NULL,
                      method = c("auto","Fisher_z_Lin","bootstrap","jackknife"),
                      n_boot = 500L,
                      test_assumptions  = FALSE,
                      alpha_assumptions = 0.05) {
    ha  <- match.arg(ha)
    method <- match.arg(method)
    # [0.31.26] corr_ccc had NO method argument (OPEN-11 group A), so the
    # manifest's delta/Hawkins/bootstrap strata were one computation.
    # "auto" resolved here, not left to fall through (OPEN-12).
    if (identical(method, "auto")) method <- "Fisher_z_Lin"
    inp <- .parse_ccc(x=x, y=y, data=data, w=w)
    st  <- .ccc_stats(inp$x, inp$y, inp$w_norm, inp$n_eff)

    CCC <- st$CCC;  z_se <- st$z_se
    se <- st$se
    boot_ci <- NULL;  n_boot_valid <- NA_integer_
    if (method %in% c("bootstrap","jackknife")) {
        rs <- .bootstrap_generic(
                  n = inp$n,
                  refit = function(idx) .ccc_stats(inp$x[idx], inp$y[idx], if (is.null(inp$w_norm)) NULL else inp$w_norm[idx], length(idx))$CCC,
                  n_boot = n_boot, alpha = alpha, type = method)
        n_boot_valid <- as.integer(rs$n_boot_valid)
        if (isTRUE(is.finite(rs$SE)) && rs$SE > 0) {
            se   <- rs$SE
            # atanh scale, so the delta identity holds and ci(scale=)
            # can re-derive (OPEN-15).
            z_se <- if (abs(CCC) < 1) se/(1 - CCC^2) else NA_real_
            if (all(is.finite(c(rs$ci_lower, rs$ci_upper))))
                boot_ci <- c(rs$ci_lower, rs$ci_upper)
        } else z_se <- NA_real_
    }
    ci_lower <- NA_real_;  ci_upper <- NA_real_;  p_value <- NA_real_

    if (!is.na(CCC) && !is.na(z_se) && z_se > 0) {
        za2      <- qnorm(1 - alpha/2)
        z_ccc    <- atanh(CCC)
        ci_lower <- tanh(z_ccc - za2*z_se)
        ci_upper <- tanh(z_ccc + za2*z_se)
        p_value  <- switch(ha,
            "two-sided" = 2*pnorm(-abs(z_ccc)/z_se),
            "greater"   = pnorm(z_ccc/z_se, lower.tail=FALSE),
            "less"      = pnorm(z_ccc/z_se))
    }

    if (!is.null(boot_ci)) { ci_lower <- boot_ci[1];  ci_upper <- boot_ci[2] }

    fit <- new_corr_fit(
        .estimate=CCC, .measure="ccc", .estimand="CCC",
        .method=if (method %in% c("bootstrap","jackknife")) method else "Fisher_z_Lin",
        .n_boot=if (identical(method,"bootstrap")) as.integer(n_boot) else NA_integer_,
        .n_boot_valid=n_boot_valid, .n=inp$n, .n_eff=inp$n_eff, .alpha=alpha,
        # local se, not st$se -- see SE-ID-PEARSON-BOOT
        .se=se, .z_se=z_se,
        .z_transform  = "atanh", .p_value=p_value,
        .ci_lower=ci_lower, .ci_upper=ci_upper,
        .h1_A=st$h1_A, .h1_B=NULL, .h1_C=NULL, .data_hash=inp$data_hash)

    fit$.r    <- st$r;  fit$.Cb   <- st$Cb
    fit$.mu_x <- st$mu_x;  fit$.mu_y <- st$mu_y
    fit$.s_x  <- st$s_x;   fit$.s_y  <- st$s_y
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = list(x = x, y = y),
                           alpha_asm  = alpha_assumptions)
}


## == #4  \u03b2 statistics ==========================================================


#' @noRd
.blomqvist_stats <- function(x, y) {
    n     <- length(x)
    med_x <- median(x);  med_y <- median(y)

    on_x  <- x == med_x;  on_y <- y == med_y
    q1    <- (x > med_x) & (y > med_y)
    q2    <- (x > med_x) & (y < med_y)
    q3    <- (x < med_x) & (y < med_y)
    q4    <- (x < med_x) & (y > med_y)

    n_conc <- sum(q1) + sum(q3)
    n_disc <- sum(q2) + sum(q4)
    n_off  <- n - n_conc - n_disc
    n_used <- n_conc + n_disc

    beta   <- if (n_used > 0L) (n_conc - n_disc) / n_used else NA_real_
    P_conc <- if (!is.na(beta)) (1 + beta) / 2 else NA_real_
    se     <- if (!is.na(beta) && n_used > 0L)
                  2 * sqrt(max(0, P_conc*(1-P_conc)) / n_used) else NA_real_
    z_se   <- if (!is.na(se) && se > 0 && abs(beta) < 1)
                  se / (1 - beta^2) else NA_real_

    # h\u2081: per-obs sign contribution (centred at \u03b2)
    s_i <- as.numeric(q1) + as.numeric(q3) - as.numeric(q2) - as.numeric(q4)
    # Scale to match SE formula: h\u2081_i = s_i / n_used * n_used - beta... simpler:
    h1_A <- (s_i - beta * (1 - as.numeric(on_x | on_y))) / n_used * n_used
    # Simpler centred form: h\u2081_i = s_i - beta (numerically near-equivalent)
    h1_A <- s_i - beta

    list(beta=beta, n_conc=n_conc, n_disc=n_disc, n_off=n_off, n_used=n_used,
         P_conc=P_conc, se=se, z_se=z_se, h1_A=h1_A)
}


## == #5  \u03b2 fitter ==============================================================

#' Fit a Blomqvist \u03b2 inference object
#'
#' \u03b2 = medial correlation; uses only sign information relative to medians.
#' Robust to outliers; more efficient than \u03c4 for bivariate normal.
#' \u03b2 \u2248 (2/\u03c0)\u00b7arcsin(\u03c1) for bivariate normal (Blomqvist 1950).
#'
#' @param x     Continuous vector or column name
#' @param y     Continuous vector or column name
#' @param data  Optional data frame
#' @param alpha Significance level
#' @param ha    Alternative hypothesis direction
#' @param w     Observation weights (currently ignored; warning issued)
#' @return corr_fit with measure = "blomqvist"
#' @export
corr_blomqvist <- function(x, y=NULL, data=NULL, alpha=0.05,
                            ha=c("two-sided","greater","less"), w=NULL,
                            # NO jackknife: Blomqvist beta is defined by the
                            # sample MEDIANS, and the delete-one jackknife is
                            # inconsistent for statistics that are not smooth
                            # functions of the data -- deleting one point can
                            # shift a median across a data value and jump the
                            # statistic. Measured at n = 250 against a true
                            # sampling SD of 0.05798952 (2000 samples):
                            #   analytic  1.0020
                            #   bootstrap 1.0793
                            #   jackknife 1.4749   <- 47% too large
                            # Offering it would ship a method that is simply
                            # wrong, which is the defect class this whole
                            # exercise exists to remove.
                            method = c("auto","Bernoulli_SE","bootstrap"),
                      n_boot = 500L,
                      test_assumptions=FALSE, alpha_assumptions=0.05) {
    ha <- match.arg(ha)
    method <- match.arg(method)
    # [0.31.26] corr_blomqvist had NO method argument (OPEN-11 group A), so the
    # manifest's delta/Hawkins/bootstrap strata were one computation.
    # "auto" resolved here, not left to fall through (OPEN-12).
    if (identical(method, "auto")) method <- "Bernoulli_SE"
    if (!is.null(w)) warning("Weights not supported for Blomqvist \u03b2; ignored.", call.=FALSE)
    inp <- .parse_ccc(x=x, y=y, data=data, w=NULL)
    st  <- .blomqvist_stats(inp$x, inp$y)

    beta <- st$beta;  z_se <- st$z_se
    se <- st$se
    boot_ci <- NULL;  n_boot_valid <- NA_integer_
    if (method %in% c("bootstrap","jackknife")) {
        rs <- .bootstrap_generic(
                  n = inp$n,
                  refit = function(idx) .blomqvist_stats(inp$x[idx], inp$y[idx])$beta,
                  n_boot = n_boot, alpha = alpha, type = method)
        n_boot_valid <- as.integer(rs$n_boot_valid)
        if (isTRUE(is.finite(rs$SE)) && rs$SE > 0) {
            se   <- rs$SE
            # atanh scale, so the delta identity holds and ci(scale=)
            # can re-derive (OPEN-15).
            z_se <- if (abs(beta) < 1) se/(1 - beta^2) else NA_real_
            if (all(is.finite(c(rs$ci_lower, rs$ci_upper))))
                boot_ci <- c(rs$ci_lower, rs$ci_upper)
        } else z_se <- NA_real_
    }
    ci_lower <- NA_real_;  ci_upper <- NA_real_;  p_value <- NA_real_

    if (!is.na(beta) && !is.na(z_se) && z_se > 0) {
        za2      <- qnorm(1 - alpha/2)
        z_beta   <- atanh(beta)
        ci_lower <- tanh(z_beta - za2*z_se)
        ci_upper <- tanh(z_beta + za2*z_se)
        p_value  <- switch(ha,
            "two-sided" = 2*pnorm(-abs(z_beta)/z_se),
            "greater"   = pnorm(z_beta/z_se, lower.tail=FALSE),
            "less"      = pnorm(z_beta/z_se))
    } else if (!is.na(st$se) && st$se > 0) {
        za2      <- qnorm(1 - alpha/2)
        ci_lower <- beta - za2*st$se
        ci_upper <- beta + za2*st$se
        p_value  <- switch(ha,
            "two-sided" = 2*pnorm(-abs(beta)/st$se),
            "greater"   = pnorm(beta/st$se, lower.tail=FALSE),
            "less"      = pnorm(beta/st$se))
    }

    if (!is.null(boot_ci)) { ci_lower <- boot_ci[1];  ci_upper <- boot_ci[2] }

    fit <- new_corr_fit(
        .estimate=beta, .measure="blomqvist", .estimand="beta",
        .method=if (method %in% c("bootstrap","jackknife")) method else "Bernoulli_SE",
        .n_boot=if (identical(method,"bootstrap")) as.integer(n_boot) else NA_integer_,
        .n_boot_valid=n_boot_valid, .n=inp$n, .n_eff=inp$n_eff, .alpha=alpha,
        # local se, not st$se -- see SE-ID-PEARSON-BOOT
        .se=se, .z_se=z_se,
        .z_transform  = "atanh", .p_value=p_value,
        .ci_lower=ci_lower, .ci_upper=ci_upper,
        .h1_A=st$h1_A, .h1_B=NULL, .h1_C=NULL, .data_hash=inp$data_hash)

    fit$.n_conc <- st$n_conc;  fit$.n_disc <- st$n_disc
    fit$.n_off  <- st$n_off;   fit$.n_used <- st$n_used
    fit$.P_conc <- st$P_conc
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = list(x = x, y = y),
                           alpha_asm  = alpha_assumptions)
}


## == #6  Hoeffding D statistics ================================================

#' Compute Hoeffding D (BKR, \u00d730 normalized) and bootstrap SE
#'
#' D = 30 \u00b7 W_n\u00b2  where W_n\u00b2 = (1/n)\u00b7\u03a3_i (F_n(xi,yi) \u2212 F_1n(xi)\u00b7F_2n(yi))\u00b2
#' Range: D \u2208 (0, 1);  D = 0 for independence;  D = 1 for perfect monotone dependence.
#' Symmetric: D(X,Y) = D(X,\u2212Y); measures any dependence, not only linear.
#'
#' Bootstrap SE: n_boot samples with replacement; SD of bootstrap D values.
#' For n > 200, O(n\u00b2) computation means bootstrap is slow; warn if n > 250.
#'
#' @param x, y   Numeric vectors (length n)
#' @param n_boot Number of bootstrap replicates
#' @param n_perm Number of permutation replicates (0 to skip)
#' @return Named list: D, se_boot, boot_vals
#' @noRd
# [0.31.12] Fenwick tree (Binary Indexed Tree) for O(log n) prefix-count
# queries. Used below to replace .wd()'s O(n^2) nested-loop joint-CDF
# computation with an O(n log n) sort-and-sweep version computing the
# EXACT SAME quantity -- verified against the original nested-loop
# formula across 200+ random cases (including heavy ties) before this was
# trusted at all; see troubleshoot_gk_lambda_se.R-style verification
# discipline applied here too. Pure speed, zero change to the statistical
# methodology or result.
.fenwick_update <- function(tree, i, n) {
    while (i <= n) { tree[i] <- tree[i] + 1L; i <- i + bitwAnd(i, -i) }
    tree
}
.fenwick_query <- function(tree, i) {
    s <- 0L
    while (i > 0) { s <- s + tree[i]; i <- i - bitwAnd(i, -i) }
    s
}
.fast_joint_cdf <- function(x, y) {
    n <- length(x)
    ry  <- rank(y, ties.method = "max")
    ord <- order(x)
    x_sorted  <- x[ord]
    ry_sorted <- ry[ord]

    Fn_sorted <- integer(n)
    tree <- integer(n)

    i <- 1L
    while (i <= n) {
        j <- i
        while (j < n && x_sorted[j + 1L] == x_sorted[i]) j <- j + 1L
        grp <- i:j
        already <- vapply(grp, function(k) .fenwick_query(tree, ry_sorted[k]), integer(1L))
        within_group <- vapply(grp, function(k) sum(ry_sorted[grp] <= ry_sorted[k]), integer(1L))
        Fn_sorted[grp] <- already + within_group
        for (k in grp) tree <- .fenwick_update(tree, ry_sorted[k], n)
        i <- j + 1L
    }
    Fn <- integer(n)
    Fn[ord] <- Fn_sorted
    Fn / n
}

.hoeffding_stats <- function(x, y, n_boot=500L) {
    n <- length(x)
    if (n < 5L) return(list(D=NA_real_, se_boot=NA_real_, boot_vals=NULL))
    D <- .hoeffding_D(x, y)
    boot_vals <- NULL
    se_boot <- NA_real_
    if (n_boot > 0L) {
        boot_vals <- vapply(seq_len(n_boot), function(b) {
            idx <- sample(n, replace=TRUE)
            tryCatch(.hoeffding_D(x[idx], y[idx]), error=function(e) NA_real_)
        }, numeric(1L))
        se_boot <- sd(boot_vals, na.rm=TRUE)
    }
    list(D=D, se_boot=se_boot, boot_vals=boot_vals)
}

#' Plug-in D = 30 mean((F_n - G_n H_n)^2)
#' @noRd
.hoeffding_D <- function(x, y) {
    n  <- length(x)
    Fn <- if (n <= 600L) rowMeans(outer(x, x, ">=") & outer(y, y, ">="))
          else .fast_joint_cdf(x, y)
    30 * mean((Fn - rank(x, ties.method="max") * rank(y, ties.method="max") / n^2)^2)
}

#' Hoeffding's unbiased D, times 30
#'
#' Hoeffding (1948) eqs. (5.1) and (5.2). Derived for continuous data; NA with ties.
#' @noRd
.hoeffding_U <- function(x, y) {
    n <- length(x)
    if (n < 5L || anyDuplicated(x) || anyDuplicated(y)) return(NA_real_)
    R <- rank(x);  S <- rank(y);  Q <- .fast_joint_cdf(x, y) * n - 1
    A <- sum((R - 1) * (R - 2) * (S - 1) * (S - 2))
    B <- sum((R - 2) * (S - 2) * Q)
    C <- sum(Q * (Q - 1))
    30 * (A - 2 * (n - 2) * B + (n - 2) * (n - 3) * C) /
        (n * (n - 1) * (n - 2) * (n - 3) * (n - 4))
}

## -- Test of independence ------------------------------------------------------
##
## [0.32.20] B-169. Under independence D is not normal: n D / 30 tends to
## sum lambda_i mu_j Z_ij^2, with lambda and mu the eigenvalues of each margin's
## covariance kernel F(min) - F F'. Continuous margin: 1 / (pi i)^2. The p-value
## used until 0.32.19, 2 * pnorm(-D / SE), found dependence in 25% of samples
## where a permutation test found it in 81% (rho = .3, n = 100).

#' Permutation p-value, (1 + count) / (1 + n_perm)
#' @noRd
.hoeffding_perm <- function(x, y, D, n_perm) {
    n  <- length(x)
    Ix <- outer(x, x, ">=") * 1;  Iy <- outer(y, y, ">=") * 1
    G  <- rowMeans(Ix);  H <- rowMeans(Iy)
    d  <- vapply(seq_len(n_perm), function(b) {
        p <- sample.int(n)
        30 * mean((rowMeans(Ix * Iy[p, p]) - G * H[p])^2)
    }, 0)
    (1 + sum(d >= D - 1e-12)) / (1 + n_perm)
}

#' Large-sample p-value of D, for any pattern of ties
#' @noRd
.hoeffding_asy <- function(x, y, D) {
    n   <- length(x)
    eig <- function(v) {
        if (!anyDuplicated(v)) return(1 / (pi * seq_len(60L))^2)
        cum <- rank(v, ties.method = "max") / n
        u   <- sort(unique(ceiling(cum * 400) / 400))        # at most 400 levels
        Fv  <- vapply(u, function(q) max(cum[cum <= q + 1e-12]), 0)
        m   <- diff(c(0, Fv))
        K   <- outer(Fv, Fv, pmin) - outer(Fv, Fv)
        e   <- eigen(sqrt(m) * t(sqrt(m) * K), symmetric = TRUE, only.values = TRUE)$values
        e[e > 1e-10]
    }
    ex  <- eig(x);  ey <- eig(y)
    lam <- sort(as.vector(outer(ex, ey)), decreasing = TRUE)
    tot <- sum(lam)
    # exact permutation mean of sum((F - G H)^2), from the hypergeometric law
    a   <- rank(x, ties.method = "max");  b <- rank(y, ties.method = "max")
    mu  <- outer(a - 1, b - 1) / (n - 1)
    vr  <- mu * outer(n - a, n - b) / ((n - 1) * max(n - 2, 1))
    m1  <- mean(vr + (1 + mu - outer(a, b) / n)^2) / n
    .pchisq_mix(n * D / 30 * tot / m1, lam)
}

#' Upper tail of sum(lam * chi-square_1), by Imhof's integral
#'
#' Below 1e-4 it uses the leading term of the tail, which the largest weight
#' decides, because the integral is then lost in rounding.
#' @noRd
.pchisq_mix <- function(q, lam) {
    top  <- lam[1L];  keep <- lam > top * 1e-4
    q    <- (q - sum(lam[!keep])) / top                       # small weights: their mean
    l    <- lam[keep] / top
    if (q <= 0) return(1)
    f <- function(u) vapply(u, function(v)
        sin(0.5 * sum(atan(l * v)) - 0.5 * q * v) /
            (v * exp(0.25 * sum(log1p((l * v)^2)))), 0)
    # the integrand is negligible once its envelope is
    up <- 1
    while (exp(0.25 * sum(log1p((l * up)^2))) * up < 1e9 && up < 1e6) up <- up * 1.5
    cuts <- c(0, up * 2^(-(14:0)))
    p <- 0.5 + sum(vapply(seq_len(length(cuts) - 1L), function(i)
        stats::integrate(f, cuts[i], cuts[i + 1L], rel.tol = 1e-9, abs.tol = 1e-10,
                         subdivisions = 2000L, stop.on.error = FALSE)$value, 0)) / pi
    if (is.finite(p) && p > 1e-4) return(min(1, p))
    min(1e-4, pchisq(q, 1, lower.tail = FALSE) / sqrt(prod(1 - l[-1L])))
}

## == #7  Hoeffding D fitter ====================================================

#' Fit a Hoeffding D inference object
#'
#' D = 30\u00b7W_n\u00b2 (BKR normalised) measures any form of statistical dependence.
#' Unlike CCC and \u03b2, D is symmetric (D(X,Y) = D(X,\u2212Y)) and detects non-monotone
#' associations (e.g., U-shaped relationships).
#'
#' D is always above 0 in a sample, by about \code{30 * (1/36) / n} for unrelated
#' continuous data. \code{estimator = "unbiased"} removes this; it can then be
#' slightly negative, and is not defined with ties.
#'
#' \strong{Ties.} D = 0 means independence only for continuous data (Hoeffding 1948).
#' With \code{y = 1 - x} and 0/1 data, D is 0 although y is fully determined by x.
#'
#' SE and interval: bootstrap.
#'
#' p-value: a test of independence. \code{method = "permutation"} always permutes
#' (\code{n_perm} times); \code{"asymptotic"} always uses the large-sample
#' distribution of D, which allows for ties; \code{"bootstrap"}, the default,
#' permutes up to n = 200 and uses the large-sample distribution above that.
#'
#' @param x     Continuous vector or column name
#' @param y     Continuous vector or column name
#' @param data  Optional data frame
#' @param alpha Significance level
#' @param method How the p-value is found; see above. All methods bootstrap the SE,
#'   with fewer draws for "permutation" (100) and "asymptotic" (50)
#' @param n_boot Bootstrap draws (default 500)
#' @param n_perm Permutations (default 999)
#' @param estimator "plug-in" (default) or "unbiased"
#' @param w     Reserved (ignored with warning)
#' @return corr_fit with measure = "hoeffding_d"
#' @export
corr_hoeffding <- function(x, y=NULL, data=NULL, alpha=0.05,
                            method=c("bootstrap","permutation","asymptotic"),
                            n_boot=500L, n_perm=999L, w=NULL,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05,
                            estimator=c("plug-in","unbiased")) {
    estimator <- match.arg(estimator)
    if (identical(method, "auto")) method <- "bootstrap"
    method <- match.arg(method, c("bootstrap","permutation","asymptotic"))
    if (!is.null(w)) warning("Weights not supported for Hoeffding D; ignored.", call.=FALSE)
    inp <- .parse_ccc(x=x, y=y, data=data, w=NULL)
    n   <- inp$n

    ties <- anyDuplicated(inp$x) > 0 || anyDuplicated(inp$y) > 0
    if (estimator == "unbiased" && ties)
        stop("corr_hoeffding(): the unbiased estimate needs data without ties.", call.=FALSE)

    eff_n_boot <- switch(method,
        bootstrap   = as.integer(n_boot),
        permutation = min(as.integer(n_boot), 100L),
        asymptotic  = min(as.integer(n_boot), 50L))

    st  <- .hoeffding_stats(inp$x, inp$y, n_boot = eff_n_boot)
    D   <- st$D;  se_boot <- st$se_boot
    p_method <- if (is.na(D)) NA_character_
                else if (method == "permutation" || (method == "bootstrap" && n <= 200L))
                    "permutation" else "asymptotic"
    p_value  <- if (is.na(D)) NA_real_ else switch(p_method,
        permutation = .hoeffding_perm(inp$x, inp$y, D, as.integer(n_perm)),
        asymptotic  = .hoeffding_asy(inp$x, inp$y, D))
    if (estimator == "unbiased") D <- .hoeffding_U(inp$x, inp$y)

    # [0.31.12] FIX: this used to be a percentile bootstrap CI
    # (quantile(bv, alpha/2) / quantile(bv, 1-alpha/2)), which is badly
    # miscalibrated for D specifically -- confirmed via direct empirical
    # testing, not guessed: at n=500 under true independence, the
    # percentile CI gave 0% coverage across repeated trials, while a
    # normal-approximation (Wald) CI using the IDENTICAL bootstrap SE gave
    # 100%. D is a non-negative, sum-of-squared-deviations-type statistic
    # (structurally similar to a variance or chi-squared statistic), so its
    # bootstrap resample distribution is itself right-skewed near the
    # independence boundary -- raw percentiles of that skewed distribution
    # systematically exclude the true value (0) even when the SE itself is
    # a perfectly good, symmetric measure of spread. Switched to a Wald CI
    # (est +/- za2*se) using that same SE, which is exactly what "none"-
    # scale recomputation was already doing via recompute_ci() -- so this
    # also makes the fit-time default consistent with what requesting
    # scale="none" already produced.
    # [0.31.30] The reasoning above compared PERCENTILE against WALD and chose
    # Wald on measured coverage. It did not test a third option: Wald on the
    # ATANH scale, tanh(atanh(D) +/- za2*z_se), which is not a percentile
    # interval and so is not excluded by that evidence. Since .z_transform
    # declares "atanh", the declared scale is now used where it is defined --
    # and verified against the documented Wald baseline before adoption.
    za2 <- qnorm(1 - alpha / 2)
    .z_se_h <- if (isTRUE(is.finite(se_boot)) && se_boot > 0 &&
                   isTRUE(is.finite(D)) && abs(D) < 1) se_boot / (1 - D^2) else NA_real_
    if (isTRUE(is.finite(.z_se_h)) && abs(D) < 1) {
        ci_lower <- tanh(atanh(D) - za2 * .z_se_h)
        ci_upper <- tanh(atanh(D) + za2 * .z_se_h)
    } else {
        ci_lower <- if (!is.na(se_boot)) D - za2 * se_boot else NA_real_
        ci_upper <- if (!is.na(se_boot)) D + za2 * se_boot else NA_real_
    }

    fit <- new_corr_fit(
        .estimate=D, .measure="hoeffding_d", .estimand="D",
        .method=method, .n=n, .n_eff=as.numeric(n), .alpha=alpha,
        # [0.31.29] .z_se was hardcoded NA while .z_transform declared
        # "atanh" -- the OPEN-15 defect class, third instance after the
        # cramers_v/mcc bootstraps and biserial. With no .z_se,
        # ci(scale="atanh") had nothing to re-derive from, so hoeffding_D's
        # transform strata collapsed: verify_vocabulary.R found
        # bootstrap/none == bootstrap/atanh.
        .se=se_boot,
        .z_se = if (isTRUE(is.finite(se_boot)) && se_boot > 0 &&
                    isTRUE(is.finite(D)) && abs(D) < 1)
                    se_boot / (1 - D^2) else NA_real_,
        .z_transform  = "atanh", .p_value=p_value,
        .ci_lower=as.numeric(ci_lower), .ci_upper=as.numeric(ci_upper),
        .h1_A=NULL, .h1_B=NULL, .h1_C=NULL, .data_hash=inp$data_hash)

    fit$.n_boot <- eff_n_boot
    fit$.p_method  <- switch(p_method, permutation = sprintf("permutation, %d draws", as.integer(n_perm)),
                             asymptotic = "large-sample distribution of D", NA_character_)
    fit$.estimator <- estimator
    fit$.ties      <- ties
    .post_process_fit(fit,
                           test_assumptions_arg = test_assumptions,
                           raw_data   = list(x = x, y = y),
                           alpha_asm  = alpha_assumptions)
}


## == #8  Paired compare functions ==============================================

#' Paired h\u2081 compare for Lin's CCC
#' SE = \u221a(\u03a3(h\u2081_i1 \u2212 h\u2081_i2)\u00b2 / (n(n\u22121)))  [same as Pearson h\u2081-paired]
#' @noRd
.paired_ccc <- function(fit1, fit2, alpha, ha) {
    if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
        stop("paired CCC: .h1_A missing.", call.=FALSE)
    n <- fit1$.n;  if (n != fit2$.n) stop("paired CCC: n mismatch.", call.=FALSE)
    h1a <- fit1$.h1_A;  h1b <- fit2$.h1_A
    if (length(h1a) != n || length(h1b) != n) stop("paired CCC: .h1_A length != n.", call.=FALSE)
    est     <- fit1$.estimate - fit2$.estimate
    h1_diff <- h1a - h1b
    SE      <- sqrt(sum(h1_diff^2) / (n*(n-1L)))
    z_se    <- if (!is.na(SE) && SE > 0 && abs(est) < 1) SE/(1-est^2) else NA_real_
    za2     <- qnorm(1 - alpha/2)
    p       <- switch(ha,
        "two-sided"=2*pnorm(-abs(est)/SE), "greater"=pnorm(est/SE,lower.tail=FALSE),
        "less"=pnorm(est/SE))
    if (!is.na(z_se) && z_se > 0 && abs(est) < 1) {
        z_e <- atanh(est);  lo <- tanh(z_e-za2*z_se);  hi <- tanh(z_e+za2*z_se)
    } else { lo <- est-za2*SE;  hi <- est+za2*SE }
    n1<-sqrt(sum(h1a^2)); n2<-sqrt(sum(h1b^2))
    corr12<-if(n1>0&&n2>0) sum(h1a*h1b)/(n1*n2) else NA_real_
    list(estimate=est, se=SE, z_se=z_se, p_value=p,
         ci_lower=lo, ci_upper=hi, corr12=corr12, method="ccc_h1_paired")
}

#' Paired h\u2081 compare for Blomqvist \u03b2
#' @noRd
.paired_blomqvist <- function(fit1, fit2, alpha, ha) {
    if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
        stop("paired \u03b2: .h1_A missing.", call.=FALSE)
    n <- fit1$.n;  if (n != fit2$.n) stop("paired \u03b2: n mismatch.", call.=FALSE)
    h1a <- fit1$.h1_A;  h1b <- fit2$.h1_A
    est     <- fit1$.estimate - fit2$.estimate
    h1_diff <- h1a - h1b
    SE      <- sqrt(sum(h1_diff^2) / (n*(n-1L)))
    z_se    <- if (!is.na(SE) && SE > 0 && abs(est) < 1) SE/(1-est^2) else NA_real_
    za2     <- qnorm(1 - alpha/2)
    p       <- switch(ha,
        "two-sided"=2*pnorm(-abs(est)/SE), "greater"=pnorm(est/SE,lower.tail=FALSE),
        "less"=pnorm(est/SE))
    if (!is.na(z_se) && z_se > 0 && abs(est) < 1) {
        z_e<-atanh(est); lo<-tanh(z_e-za2*z_se); hi<-tanh(z_e+za2*z_se)
    } else { lo<-est-za2*SE; hi<-est+za2*SE }
    n1<-sqrt(sum(h1a^2)); n2<-sqrt(sum(h1b^2))
    corr12<-if(n1>0&&n2>0) sum(h1a*h1b)/(n1*n2) else NA_real_
    list(estimate=est, se=SE, z_se=z_se, p_value=p,
         ci_lower=lo, ci_upper=hi, corr12=corr12, method="blomqvist_h1_paired")
}


## == #9  .paired_hawkins() update ==============================================

# [0.31.37] The .paired_hawkins() override that stood here was one of eleven
# cumulative copies, and every one was clobbered by 08_corrInfer_compare.R,
# which loads last under alphabetical sourcing. Replaced by additive
# registration: order-independent, and resolved by name at call time.
.register_paired_hawkins("ccc", ".paired_ccc")
.register_paired_hawkins("blomqvist", ".paired_blomqvist")



## == #9b  No planning formula for Hoeffding's D ===============================

# [0.32.20] B-171. power() and size() read D as a Pearson correlation: 9% power
# where the test has 97% (rho = .4, n = 100).
{
    .power_corr_fit_pre_hd <- power.corr_fit
    .size_corr_fit_pre_hd  <- size.corr_fit
    .no_hoeffding_plan <- function(fn) stop(fn, "(): there is no planning formula for ",
        "Hoeffding's D. Simulate data of the kind you expect and count how often ",
        "corr_hoeffding() gives p < alpha.", call. = FALSE)

    #' @noRd
    power.corr_fit <- function(x, ...) {
        if (identical(x$.measure, "hoeffding_d")) .no_hoeffding_plan("power")
        .power_corr_fit_pre_hd(x, ...)
    }
    #' @noRd
    size.corr_fit <- function(x, ...) {
        if (identical(x$.measure, "hoeffding_d")) .no_hoeffding_plan("size")
        .size_corr_fit_pre_hd(x, ...)
    }
}


## == #10  print / tidy extensions ==============================================

{
    .print_corr_fit_pre_ccc <- print.corr_fit

    #' @export
    print.corr_fit <- function(x, digits=3, ...) {
        m <- x$.measure %||% ""
        if (!isTRUE(m %in% c("ccc","blomqvist","hoeffding_d")))
            return(.print_corr_fit_pre_ccc(x, digits=digits, ...))

        lbl <- switch(m,
            "ccc"        = "Lin's CCC  \u00b7  Fisher z",
            "blomqvist"  = "Blomqvist \u03b2  \u00b7  Bernoulli SE",
            "hoeffding_d"= "Hoeffding D (BKR)  \u00b7  bootstrap")
        cat(sprintf("Correlation fit: %s\n", lbl))
        cat(sprintf("  n = %d\n\n", x$.n))
        cat(sprintf("  Estimate : %.*f\n", digits, x$.estimate))
        if (isTRUE(m == "ccc") && !is.na(x$.r %||% NA_real_))
            cat(sprintf("  \u03c1 (Pearson): %.*f  |  Cb (accuracy): %.*f\n",
                        digits, x$.r, digits, x$.Cb))
        if (isTRUE(m == "blomqvist") && !is.na(x$.n_conc %||% NA_integer_))
            cat(sprintf("  n_concordant=%d  n_discordant=%d  n_on_median=%d\n",
                        x$.n_conc, x$.n_disc, x$.n_off))
        if (!is.na(x$.ci_lower) && !is.na(x$.ci_upper))
            cat(sprintf("  %d%% CI   : [%.*f, %.*f]\n",
                        as.integer(round((1-x$.alpha)*100)),
                        digits, x$.ci_lower, digits, x$.ci_upper))
        if (!is.na(x$.se %||% NA_real_))
            cat(sprintf("  SE       : %.*f\n", digits, x$.se))
        if (!is.na(x$.p_value))
            cat(sprintf("  p-value  : %s%s\n",
                        formatC(x$.p_value, format="g", digits=digits+1L),
                        if (isTRUE(m == "hoeffding_d"))
                            sprintf("  (independence; %s)", x$.p_method) else ""))
        if (isTRUE(x$.ties) && isTRUE(m == "hoeffding_d"))
            cat("  Note     : the data have ties, so D can be 0 for dependent variables.\n")
        invisible(x)
    }
}


#' @export
tidy.corr_fit <- function(x, ...) {
    base <- data.frame(
        measure=x$.measure%||%NA_character_, estimand=x$.estimand%||%NA_character_,
        method=x$.method%||%NA_character_, n=x$.n%||%NA_integer_,
        n_eff=x$.n_eff%||%NA_real_, estimate=x$.estimate%||%NA_real_,
        se=x$.se%||%NA_real_, z_se=x$.z_se%||%NA_real_,
        p_value=x$.p_value%||%NA_real_, ci_lower=x$.ci_lower%||%NA_real_,
        ci_upper=x$.ci_upper%||%NA_real_, alpha=x$.alpha%||%NA_real_,
        stringsAsFactors=FALSE)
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
        if(isTRUE(x$.measure=="rank_biserial")) { base$AUC<-x$.AUC%||%NA_real_; base$U<-x$.U%||%NA_integer_ }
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
        if(isTRUE(x$.measure=="semi_partial_r")) { base$which<-x$.which%||%NA_character_; base$delta_r2<-x$.delta_r2%||%NA_real_ }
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
    if (isTRUE(x$.measure=="hoeffding_d")) {
        base$n_boot<-x$.n_boot%||%NA_integer_
    }
    base
}


## == #11  corr() dispatcher ====================================================

#' Package-level corr() entry point (extended through session 2.17)
#'
#' @export


## == End of corrInfer_ccc.R (==========================================)
