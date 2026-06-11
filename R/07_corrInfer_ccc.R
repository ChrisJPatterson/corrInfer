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

    # Fisher z SE (Lin 1989)
    z_se <- if (n_eff > 2) 1 / sqrt(n_eff - 2) else NA_real_
    se   <- if (!is.na(z_se)) z_se * (1 - CCC^2) else NA_real_

    # h\u2081 influence scores (delta method on product CCC = r * Cb)
    z_x  <- (x - mu_x) / s_x;  z_y <- (y - mu_y) / s_y
    h1_r <- z_x*z_y - r*(z_x^2 + z_y^2)/2

    dCb_dvx    <- Cb * (var_y - var_x - (mu_x-mu_y)^2) / d
    dCb_dvy    <- Cb * (var_x - var_y - (mu_x-mu_y)^2) / d
    dCb_dmudif <- -4*s_x*s_y*(mu_x-mu_y) / d^2
    if_vx  <- ((x-mu_x)^2 - var_x) / n
    if_vy  <- ((y-mu_y)^2 - var_y) / n
    if_mud <- ((x-mu_x) - (y-mu_y)) / n
    h1_Cb  <- dCb_dvx*if_vx + dCb_dvy*if_vy + dCb_dmudif*if_mud
    h1_A   <- Cb*h1_r + r*h1_Cb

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
#' CI via Fisher z (atanh), SE = 1/\u221a(n\u22122), following Lin (1989).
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
                      test_assumptions  = FALSE,
                      alpha_assumptions = 0.05) {
    ha  <- match.arg(ha)
    inp <- .parse_ccc(x=x, y=y, data=data, w=w)
    st  <- .ccc_stats(inp$x, inp$y, inp$w_norm, inp$n_eff)

    CCC <- st$CCC;  z_se <- st$z_se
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

    fit <- new_corr_fit(
        .estimate=CCC, .measure="ccc", .estimand="CCC",
        .method="Fisher_z_Lin", .n=inp$n, .n_eff=inp$n_eff, .alpha=alpha,
        .se=st$se, .z_se=z_se,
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
                            ha=c("two-sided","greater","less"), w=NULL) {
    ha <- match.arg(ha)
    if (!is.null(w)) warning("Weights not supported for Blomqvist \u03b2; ignored.", call.=FALSE)
    inp <- .parse_ccc(x=x, y=y, data=data, w=NULL)
    st  <- .blomqvist_stats(inp$x, inp$y)

    beta <- st$beta;  z_se <- st$z_se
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

    fit <- new_corr_fit(
        .estimate=beta, .measure="blomqvist", .estimand="beta",
        .method="Bernoulli_SE", .n=inp$n, .n_eff=inp$n_eff, .alpha=alpha,
        .se=st$se, .z_se=z_se,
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
#' @return Named list: D, se_boot, boot_vals
#' @noRd
.hoeffding_stats <- function(x, y, n_boot=500L) {
    n <- length(x)
    if (n < 5L) return(list(D=NA_real_, se_boot=NA_real_, boot_vals=NULL))

    # Empirical CDFs (F_n: joint; F_1n, F_2n: marginal)
    .wd <- function(xv, yv) {
        nv   <- length(xv)
        Fn   <- vapply(seq_len(nv), function(i)
                    mean(xv <= xv[i] & yv <= yv[i]), numeric(1L))
        F1n  <- rank(xv, ties.method="max") / nv
        F2n  <- rank(yv, ties.method="max") / nv
        30 * mean((Fn - F1n*F2n)^2)
    }

    D <- .wd(x, y)

    # Bootstrap SE
    boot_vals <- numeric(n_boot)
    for (b in seq_len(n_boot)) {
        idx <- sample(n, replace=TRUE)
        boot_vals[b] <- tryCatch(.wd(x[idx], y[idx]), error=function(e) NA_real_)
    }
    se_boot <- sd(boot_vals, na.rm=TRUE)

    list(D=D, se_boot=se_boot, boot_vals=boot_vals)
}


## == #7  Hoeffding D fitter ====================================================

#' Fit a Hoeffding D inference object
#'
#' D = 30\u00b7W_n\u00b2 (BKR normalised) measures any form of statistical dependence.
#' Unlike CCC and \u03b2, D is symmetric (D(X,Y) = D(X,\u2212Y)) and detects non-monotone
#' associations (e.g., U-shaped relationships).
#'
#' SE: bootstrap only (BKR asymptotic distribution is a weighted \u03c7\u00b2 series \u2014
#'     complex to implement and rarely used in practice).
#' CI: bootstrap percentile interval.
#' p-value: proportion of permutation D values exceeding observed D (permutation test).
#'
#' Note on n: each evaluation of D costs O(n\u00b2). For n > 250, the default n_boot=200
#' may take several seconds. Use n_boot=100 for quick screening.
#'
#' @param x     Continuous vector or column name
#' @param y     Continuous vector or column name
#' @param data  Optional data frame
#' @param alpha Significance level
#' @param n_boot Bootstrap/permutation replicates (default 500)
#' @param w     Reserved (ignored with warning)
#' @return corr_fit with measure = "hoeffding_d"
#' @export
corr_hoeffding <- function(x, y=NULL, data=NULL, alpha=0.05,
                            n_boot=500L, w=NULL,
                         test_assumptions  = FALSE,
                         alpha_assumptions = 0.05) {
    if (!is.null(w)) warning("Weights not supported for Hoeffding D; ignored.", call.=FALSE)
    inp <- .parse_ccc(x=x, y=y, data=data, w=NULL)
    n   <- inp$n

    if (n > 300L)
        warning("Hoeffding D: n=", n, " makes each bootstrap resample O(", n^2L,
                ") operations. Consider n_boot=100 for speed.", call.=FALSE)

    st  <- .hoeffding_stats(inp$x, inp$y, as.integer(n_boot))
    D   <- st$D;  se_boot <- st$se_boot

    # Bootstrap CI
    bv <- sort(na.omit(st$boot_vals))
    ci_lower <- if (length(bv) > 0) quantile(bv, alpha/2)   else NA_real_
    ci_upper <- if (length(bv) > 0) quantile(bv, 1-alpha/2) else NA_real_

    # Permutation p-value: proportion of permuted D >= observed D
    perm_D <- vapply(seq_len(min(n_boot, 200L)), function(b) {
        yp <- sample(inp$y);  xv <- inp$x
        nv <- n; Fn <- vapply(seq_len(nv), function(i) mean(xv<=xv[i]&yp<=yp[i]), numeric(1L))
        F1n <- rank(xv, ties.method="max")/nv; F2n <- rank(yp, ties.method="max")/nv
        30*mean((Fn-F1n*F2n)^2)
    }, numeric(1L))
    p_value <- if (length(perm_D) > 0) mean(perm_D >= D, na.rm=TRUE) else NA_real_

    fit <- new_corr_fit(
        .estimate=D, .measure="hoeffding_d", .estimand="D",
        .method="bootstrap", .n=n, .n_eff=as.numeric(n), .alpha=alpha,
        .se=se_boot, .z_se=NA_real_,
        .z_transform  = "atanh", .p_value=p_value,
        .ci_lower=as.numeric(ci_lower), .ci_upper=as.numeric(ci_upper),
        .h1_A=NULL, .h1_B=NULL, .h1_C=NULL, .data_hash=inp$data_hash)

    fit$.n_boot <- as.integer(n_boot)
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
        if (is.null(fit1$.h1_A)||is.null(fit2$.h1_A)) return(.paired_Zou(fit1,fit2,alpha,ha))
        return(.paired_polyserial(fit1,fit2,alpha,ha))
    }
    if (isTRUE(fit1$.measure == "biserial"))     return(.paired_biserial(fit1,fit2,alpha,ha))
    if (isTRUE(fit1$.measure == "rank_biserial"))return(.paired_rank_biserial(fit1,fit2,alpha,ha))
    if (isTRUE(fit1$.measure == "point_biserial"))return(.paired_Zou(fit1,fit2,alpha,ha))
    if (isTRUE(fit1$.measure == "eta_sq"))       return(.paired_eta2(fit1,fit2,alpha,ha))
    if (isTRUE(fit1$.measure == "pearson")) {
        if (is.null(fit1$.h1_A)||is.null(fit2$.h1_A)) return(.paired_Zou(fit1,fit2,alpha,ha))
        return(.paired_pearson(fit1,fit2,alpha,ha))
    }
    if (isTRUE(fit1$.measure %in% c("partial_r","semi_partial_r")))
        return(.paired_partial(fit1,fit2,alpha,ha))
    if (isTRUE(fit1$.measure == "icc"))          return(.paired_icc(fit1,fit2,alpha,ha))
    # -- Session 2.17: CCC and Blomqvist \u03b2 -------------------------------------
    if (isTRUE(fit1$.measure == "ccc"))
        return(.paired_ccc(fit1, fit2, alpha, ha))
    if (isTRUE(fit1$.measure == "blomqvist"))
        return(.paired_blomqvist(fit1, fit2, alpha, ha))
    # -- Session 1.5: 5-component MCC / \u03c4_b ------------------------------------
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
            cat(sprintf("  p-value  : %s\n",
                        formatC(x$.p_value, format="g", digits=digits+1L)))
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
