## == 04c_corrInfer_power_dispatch.R ===================================
##
## OPEN-24 / OPEN-25: measure-specific power handlers, restored as decorators.
##
## WHY THIS FILE EXISTS
##
## `power.corr_fit` had ten definitions across R/. Six were plain top-level
## assignments, each destroying everything defined before it. Under the
## alphabetical load order that preceded `Collate:` (0.31.40), the surviving base
## was `04_corrInfer_tau.R:444`, which handles tau_b, cramers_v and mcc and drops
## everything else to a naive Fisher z. Four measures -- pearson, spearman,
## somers_d, mcc -- returned the bit-identical value 0.99144536 at
## (n = 200, r0 = 0, r1 = 0.3) under four different `variance_src` labels.
##
## Converting the destroyed definitions to decorators in place is NOT sufficient:
## `04_corrInfer_spearman.R` collates BEFORE `04_corrInfer_tau.R`, so a decorator
## there is still bulldozed by tau's plain assignment. This file therefore sits
## AFTER `04_corrInfer_tau.R` in `Collate:` and captures whatever is bound at that
## point, in the chain-of-responsibility pattern `print.corr_fit` already uses:
##
##     tau:444 (base) -> tau:1457 (tau_c) -> [THIS FILE] -> eta -> pearson -> icc
##
## Anything not handled here is passed down untouched.
##
## WHAT IS DELIBERATELY *NOT* CHANGED
##
## `.bw_se()` is measured to over-correct: the true Fisher-scale inflation is
## ~1.013 at rho_S = 0.3 and ~1.133 at 0.9 against BW's 1.022 and 1.185, an
## asymptotic error stable in n from 30 to 500. BW is retained anyway -- it is the
## SE that `ci()` and `test()` already use, so adopting it here makes `power()`
## consistent with the rest of the package for the first time. Adopting a
## *different* formula in `power()` alone would recreate the defect this file
## exists to remove. See OPEN-24 and
## docs/REPORT_spearman_variance_literature_20260813.md.
##
## So: this restores the intended dispatch. It does not claim the arithmetic
## behind `.bw_se()` is correct, and OPEN-24 stays open on that point.

{
    .power_corr_fit_pre_p24 <- power.corr_fit   # capture the tau chain

    #' @noRd
    power.corr_fit <- function(x, n = NULL, r0 = 0, r1 = NULL, alpha = NULL,
                                scale = NULL,
                                ha = c("two-sided","greater","less"), ...) {
        ha        <- match.arg(ha)
        alpha_use <- alpha %||% x$.alpha %||% 0.05
        r1_use    <- r1    %||% x$.estimate
        n_use     <- n     %||% x$.n

        meas <- x$.measure %||% ""

        ## somers_d moved to 04d_corrInfer_tau_planning.R in 0.32.2.
        if (identical(meas, "spearman")) {

            if (is.null(r1_use) || is.na(r1_use))
                stop("power(): provide r1 or a fit with a valid estimate.", call. = FALSE)
            if (is.null(n_use) || is.na(n_use))
                stop("power(): provide n.", call. = FALSE)

            ## [0.32.21] B-110. SE and cutoff follow the fitted method; see
            ## .spearman_plan(). Until 0.32.20 this was always Bonett-Wright.
            pl   <- .spearman_plan(x, r1_use, n_use)
            z_se <- pl$z_se
            za   <- qt(1 - alpha_use / if (ha == "two-sided") 2 else 1, pl$df)
            vsrc <- pl$src
            est  <- "rho"

            if (is.na(z_se) || z_se <= 0)
                return(structure(list(
                    power = NA_real_, n = n_use, r0 = r0, r1 = r1_use,
                    alpha = alpha_use, scale = scale, ha = ha,
                    measure = meas, estimand = est, variance_src = vsrc
                ), class = "corr_power"))

            z_nc <- (atanh(r1_use) - atanh(r0)) / z_se
            pwr  <- switch(ha,
                "two-sided" = pnorm(abs(z_nc) - za) + pnorm(-abs(z_nc) - za),
                "greater"   = pnorm(z_nc - za),
                "less"      = pnorm(-z_nc - za))

            return(structure(list(
                power = pwr, n = n_use, r0 = r0, r1 = r1_use,
                alpha = alpha_use, scale = scale, ha = ha,
                measure = meas, estimand = est, variance_src = vsrc
            ), class = "corr_power"))
        }

        .power_corr_fit_pre_p24(x = x, n = n, r0 = r0, r1 = r1, alpha = alpha,
                                 scale = scale, ha = ha, ...)
    }

    .size_corr_fit_pre_b110 <- size.corr_fit

    ## [0.32.21] B-110. size() used the Pearson formula while power() did not, so
    ## it asked for too few people. It now inverts power().
    #' @noRd
    size.corr_fit <- function(x, power = 0.80, r0 = 0, r1 = NULL, alpha = NULL,
                               scale = NULL,
                               ha = c("two-sided","greater","less"), ...) {
        ha <- match.arg(ha)
        if (!identical(x$.measure, "spearman"))
            return(.size_corr_fit_pre_b110(x = x, power = power, r0 = r0, r1 = r1,
                                           alpha = alpha, scale = scale %||% "Fisher",
                                           ha = ha, ...))
        alpha_use <- alpha %||% x$.alpha %||% 0.05
        r1_use    <- r1 %||% x$.estimate
        if (is.null(r1_use) || is.na(r1_use))
            stop("size(): provide r1 or a fit with a valid estimate.", call. = FALSE)
        pw  <- function(n) power.corr_fit(x, n = n, r0 = r0, r1 = r1_use,
                                          alpha = alpha_use, ha = ha)$power
        n   <- .compute_size_bisect(pw, power, n_lo = 4L)
        structure(list(
            n = n, power_target = power,
            power_achieved = if (is.na(n)) NA_real_ else pw(n),
            r0 = r0, r1 = r1_use, alpha = alpha_use, scale = scale, ha = ha,
            measure = "spearman", estimand = "rho",
            variance_src = .spearman_plan(x, r1_use, 100)$src
        ), class = "corr_size")
    }
}

#' SE and cutoff for planning a Spearman study
#'
#' [0.32.21] B-110. Follows the method that was fitted, so planning matches the test
#' that will be run. For a Hawkins fit, the variance in the data relative to
#' Bonett-Wright's carries over to the planned rho and n, with a t cutoff.
#' @noRd
.spearman_plan <- function(x, r1, n) {
    bw  <- .bw_se(r1, n)
    fit <- .bw_se(x$.estimate %||% NA_real_, x$.n %||% NA_real_)
    if (identical(x$.method, "Hawkins") && isTRUE(x$.z_se > 0) && isTRUE(fit > 0))
        return(list(z_se = bw * x$.z_se / fit, df = max(n - 2, 1), src = "fitted_SE"))
    list(z_se = if (isTRUE(bw > 0)) bw else NA_real_, df = Inf, src = "BW_corrected")
}

## == End of 04c_corrInfer_power_dispatch.R ============================

## -- MCC power from its asymptotic variance (OPEN-25) ---------------------
##
## Kept here rather than in 02_corrInfer_inference.R so that the OPEN-25 fix is
## in one file. Deliberately NOT `.compute_power_from_V()`: that helper builds
## SE = sqrt(V/n) on the ORIGINAL scale and then divides an atanh() numerator by
## it with no Jacobian -- the OPEN-22 scale mismatch, in power() rather than
## test(). V from `.mcc_var_from_fit()` is an original-scale variance, so the
## Fisher-scale SE is SE / (1 - r^2).
#' @noRd
.mcc_power_from_V <- function(V, n, r0, r1, alpha, ha = "two-sided") {
    if (!is.finite(V) || V <= 0 || !is.finite(n) || n < 2L) return(NA_real_)
    if (!is.finite(r1) || abs(r1) >= 1)                     return(NA_real_)
    se   <- sqrt(V / n)
    z_se <- se / (1 - r1^2)          # delta-method Jacobian onto the Fisher scale
    if (!is.finite(z_se) || z_se <= 0) return(NA_real_)
    za   <- qnorm(1 - alpha / if (ha == "two-sided") 2 else 1)
    z_nc <- abs(atanh(r1) - atanh(r0)) / z_se
    switch(ha,
        "two-sided" = pnorm(z_nc - za) + pnorm(-z_nc - za),
        "greater"   = pnorm(z_nc - za),
        "less"      = pnorm(z_nc - za))
}
