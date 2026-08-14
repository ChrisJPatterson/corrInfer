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

        if (identical(meas, "spearman") || identical(meas, "somers_d")) {

            if (is.null(r1_use) || is.na(r1_use))
                stop("power(): provide r1 or a fit with a valid estimate.", call. = FALSE)
            if (is.null(n_use) || is.na(n_use))
                stop("power(): provide n.", call. = FALSE)

            za <- qnorm(1 - alpha_use / if (ha == "two-sided") 2 else 1)

            if (identical(meas, "spearman")) {
                ## Bonett-Wright z_se AT THE ALTERNATIVE. This is the same helper
                ## ci() and test() use for `.z_se`, so power() and test() now agree
                ## about the variance of the same fit. They did not before.
                z_se <- .bw_se(r1_use, n_use)
                if (is.na(z_se) || z_se <= 0)
                    z_se <- if (n_use > 3) 1 / sqrt(n_use - 3) else NA_real_
                vsrc <- "BW_corrected"
                est  <- "rho"
            } else {
                ## Somers' D: Noether SE scaled by the sqrt ratio of the two
                ## denominator means, then propagated to the Fisher scale.
                se_n  <- sqrt((2 * (2 * n_use + 5)) / (9 * n_use * (n_use - 1)))
                ratio <- if (!is.null(x$.H) && !is.null(x$.G) &&
                             !is.na(x$.G) && x$.G > .Machine$double.eps)
                             sqrt(x$.H / x$.G) else 1
                se_D  <- se_n * ratio
                z_se  <- if (abs(r1_use) < 1) se_D / (1 - r1_use^2) else NA_real_
                if (is.na(z_se) || z_se <= 0) z_se <- se_D
                vsrc <- "Noether_propagation"
                est  <- x$.estimand %||% NA_character_
            }

            if (is.na(z_se) || z_se <= 0)
                return(structure(list(
                    power = NA_real_, n = n_use, r0 = r0, r1 = r1_use,
                    alpha = alpha_use, scale = scale, ha = ha,
                    measure = meas, estimand = est, variance_src = vsrc
                ), class = "corr_power"))

            z_nc <- abs(atanh(r1_use) - atanh(r0)) / z_se
            pwr  <- switch(ha,
                "two-sided" = pnorm(z_nc - za) + pnorm(-z_nc - za),
                "greater"   = pnorm(z_nc - za),
                "less"      = pnorm(z_nc - za))

            return(structure(list(
                power = pwr, n = n_use, r0 = r0, r1 = r1_use,
                alpha = alpha_use, scale = scale, ha = ha,
                measure = meas, estimand = est, variance_src = vsrc
            ), class = "corr_power"))
        }

        .power_corr_fit_pre_p24(x = x, n = n, r0 = r0, r1 = r1, alpha = alpha,
                                 scale = scale, ha = ha, ...)
    }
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
