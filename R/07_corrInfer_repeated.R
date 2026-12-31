# corrInfer: correlation when people have several records
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# -----------------------------------------------------------------------------
#
# [0.32.15] B-137. Several records per person give more than one correlation:
#
#   within    When a person's x is above their own average, is their y too?
#             Bland & Altman 1995 part 1; the same number as rmcorr.
#   between   Do people whose x is higher on average have higher y? The
#             correlation of the people's true averages, with visit-to-visit
#             variation taken out (one-way ANOVA variance components).
#   means     The correlation of the observed averages, weighted by the number of
#             records. Bland & Altman 1995 part 2. Visit-to-visit variation stays
#             in, so it depends on how many records each person has.
#
# Contents
#   .repeated_parse()    x, y and id to per-person sums
#   .repeated_est()      the three estimates from per-person sums
#   .repeated_loo()      the same with each person left out, in closed form
#   corr_repeated()
#   .paired_repeated()   paired compare()
#   print, power(), size()
# -----------------------------------------------------------------------------


#' @noRd
.repeated_parse <- function(x, y, id, data = NULL) {
    if (!is.null(data)) {
        if (!is.data.frame(data))
            stop("corr_repeated(): 'data' must be a data frame.", call. = FALSE)
        pick <- function(v, what) {
            if (!is.character(v) || length(v) != 1L || is.null(data[[v]]))
                stop("corr_repeated(): with data=, ", what,
                     " must be the name of a column.", call. = FALSE)
            data[[v]]
        }
        x <- pick(x, "x");  y <- pick(y, "y");  id <- pick(id, "id")
    }
    if (!is.numeric(x) || !is.numeric(y))
        stop("corr_repeated(): x and y must be numeric.", call. = FALSE)
    if (length(x) != length(y) || length(x) != length(id))
        stop("corr_repeated(): x, y and id must have the same length.", call. = FALSE)
    if (anyNA(id)) stop("corr_repeated(): id has missing values.", call. = FALSE)
    ok <- is.finite(x) & is.finite(y)
    if (any(!ok))
        warning("corr_repeated(): ", sum(!ok), " records with a missing x or y removed.",
                call. = FALSE)
    x <- x[ok];  y <- y[ok];  id <- as.character(id)[ok]
    g <- match(id, unique(id))
    if (!anyDuplicated(id))
        stop("corr_repeated(): every person has one record, so there is nothing ",
             "repeated. Use corr_pearson().", call. = FALSE)
    if (max(g) < 3L)
        stop("corr_repeated(): needs at least 3 people.", call. = FALSE)
    x <- x - mean(x);  y <- y - mean(y)              # keeps the sums of squares exact
    S <- rowsum(cbind(x, y, x * x, y * y, x * y), g)
    m <- tabulate(g)
    Q <- cbind(S[, 1L]^2, S[, 2L]^2, S[, 1L] * S[, 2L]) / m
    W <- S[, 3:5, drop = FALSE] - Q                  # sums of squares about own mean
    W[m == 1L, ] <- 0
    list(P = unname(cbind(m, S[, 1:2], Q, W)), id = id, M = length(x), N = length(m),
         m = m, data_hash = .data_hash(length(x), c(g, rank(y, ties.method = "first"))))
}

#' Estimate from totals: records, sum x, sum y, Q (3), W (3); and people
#' @noRd
.repeated_core <- function(A, N, estimand) {
    r <- function(s) ifelse(s[, 1L] > 0 & s[, 2L] > 0,
                            s[, 3L] / sqrt(pmax(s[, 1L], 0) * pmax(s[, 2L], 0)), NA_real_)
    w <- A[, 7:9, drop = FALSE]
    if (estimand == "within") return(r(w))
    M <- A[, 1L]
    B <- A[, 4:6, drop = FALSE] - cbind(A[, 2L]^2, A[, 3L]^2, A[, 2L] * A[, 3L]) / M
    if (estimand == "means") return(r(B))
    r(B / (N - 1) - w / (M - N))                     # m0 cancels in a correlation
}

#' @noRd
.repeated_est <- function(P, estimand)
    .repeated_core(matrix(colSums(P), 1L), nrow(P), estimand)

#' @noRd
.repeated_loo <- function(P, estimand)
    .repeated_core(sweep(-P, 2L, colSums(P), "+"), nrow(P) - 1L, estimand)


#' Correlation when people have several records
#'
#' Repeated records give more than one correlation, and they can differ in size and
#' even in sign. Choose with \code{estimand}:
#' \describe{
#'   \item{\code{"within"}}{When a person's x is above their own average, is their y
#'     too? The repeated-measures correlation of Bland and Altman (1995a), the same
#'     number that rmcorr gives. People with one record add nothing to it.}
#'   \item{\code{"between"}}{Do people with a higher true average of x have a higher
#'     true average of y? Visit-to-visit variation is taken out, by one-way analysis
#'     of variance.}
#'   \item{\code{"means"}}{The correlation of the observed averages, weighted by each
#'     person's number of records (Bland and Altman 1995b). Visit-to-visit variation
#'     stays in, so its size depends on how many records people have.}
#' }
#'
#' @section What to watch for:
#' If x and y both drift with time, that alone gives a within-person correlation.
#' Take the time trend out first if it is not what you are asking about.
#'
#' \code{"between"} assumes that a person's records vary independently around their
#' average. When a high visit tends to be followed by another high visit, the
#' estimate is pulled toward the within-person correlation, and more people do not
#' fix it: with an autocorrelation of 0.7 and a within-person correlation of 0.5 it
#' was off by up to 0.29. \code{"within"} and \code{"means"} do not have this problem.
#'
#' \code{"between"} can be undefined when people differ little compared with the
#' variation between their own visits. The estimate is then \code{NA}, with a warning.
#'
#' @param x,y Numeric vectors, one value per record; or column names when
#'   \code{data} is given.
#' @param id Person each record belongs to: a vector, or a column name.
#' @param data Optional data frame, one row per record.
#' @param estimand \code{"within"} (default), \code{"between"} or \code{"means"}.
#' @param alpha Significance level.
#' @param ha Direction of the alternative to a correlation of 0.
#' @param method How the standard error is found.
#'   \describe{
#'     \item{\code{"jackknife"}}{Leaves out one person at a time, with a t cutoff.
#'       What \code{"auto"} uses. It allows for autocorrelation and for people
#'       having different slopes.}
#'     \item{\code{"bootstrap"}}{Resamples whole people.}
#'     \item{\code{"delta"}}{The formula interval: rmcorr's for \code{"within"}, and
#'       the usual one for \code{"means"}. For \code{"within"} it assumes independent
#'       errors and one common slope. When either failed, 95\% intervals covered as
#'       little as 57\%. Not available for \code{"between"}.}
#'   }
#' @param n_boot Number of bootstrap resamples.
#' @param test_assumptions,alpha_assumptions As for the other fitting functions.
#' @return corr_fit with measure = "repeated_r". Compare two fits on the same
#'   records with \code{compare()}.
#' @references
#' Bland JM, Altman DG. Statistics notes: Calculating correlation coefficients with
#' repeated observations: Part 1, correlation within subjects. BMJ.
#' 1995;310(6977):446.
#'
#' Bland JM, Altman DG. Statistics notes: Calculating correlation coefficients with
#' repeated observations: Part 2, correlation between subjects. BMJ.
#' 1995;310(6980):633.
#'
#' Bakdash JZ, Marusich LR. Repeated measures correlation. Front Psychol. 2017;8:456.
#' @export
corr_repeated <- function(x, y, id, data = NULL,
                          estimand = c("within", "between", "means"), alpha = 0.05,
                          ha = c("two-sided", "greater", "less"),
                          method = c("auto", "jackknife", "bootstrap", "delta"),
                          n_boot = 500L,
                          test_assumptions = FALSE, alpha_assumptions = 0.05) {
    ha       <- match.arg(ha)
    method   <- match.arg(method)
    estimand <- match.arg(estimand)
    if (method == "auto") method <- "jackknife"
    if (method == "delta" && estimand == "between")
        stop("corr_repeated(): there is no formula interval for the between-person ",
             "correlation. Use \"jackknife\" or \"bootstrap\".", call. = FALSE)

    inp  <- .repeated_parse(x, y, id, data)
    use  <- if (estimand == "within") inp$m > 1L else rep(TRUE, inp$N)
    P    <- inp$P[use, , drop = FALSE]
    N    <- nrow(P)                                  # people who carry information
    if (N < 3L)
        stop("corr_repeated(): needs at least 3 people with two or more records.",
             call. = FALSE)
    raw  <- .repeated_est(P, estimand)
    est  <- if (isTRUE(abs(raw) <= 1 + 1e-12)) max(-1, min(1, raw)) else NA_real_
    if (is.na(est))
        warning("corr_repeated(): no estimate. ", if (estimand != "between")
            "x or y does not vary." else if (is.na(raw)) paste(
            "People differ too little in x or y, compared with the variation between",
            "their own records.") else sprintf(paste(
            "The between-person estimate came out as %.2f, outside -1 to 1. People differ",
            "too little compared with the variation between their own records."), raw),
            call. = FALSE)

    # Influence values from leaving out one person: SE = sqrt(sum(psi^2)), r scale.
    psi  <- NULL
    z_se <- NA_real_
    t_df <- NULL
    if (!is.na(est) && abs(est) < 1) {
        l <- .repeated_loo(P, estimand)
        if (all(is.finite(l) & abs(l) < 1)) {
            z   <- atanh(l)
            psi <- numeric(inp$N)
            psi[use] <- (mean(z) - z) * sqrt((N - 1) / N) * (1 - est^2)
        }
    }
    n_boot_valid <- NA_integer_
    if (method == "jackknife" && !is.null(psi)) {
        z_se <- sqrt(sum(psi^2)) / (1 - est^2)
        t_df <- N - 1
    } else if (method == "bootstrap" && isTRUE(abs(est) < 1)) {
        b <- vapply(seq_len(n_boot), function(i)
            .repeated_est(P[sample.int(N, replace = TRUE), , drop = FALSE], estimand),
            numeric(1L))
        b <- b[is.finite(b) & abs(b) < 1]            # a resample can have no estimate
        n_boot_valid <- length(b)
        if (n_boot_valid > 1L) z_se <- stats::sd(atanh(b))
        t_df <- N - 1
    } else if (method == "delta") {
        # within: r with M - N - 1 degrees of freedom has Fisher SE 1/sqrt(df - 1)
        d <- if (estimand == "within") sum(P[, 1L]) - N - 2 else N - 3
        if (d > 0) z_se <- 1 / sqrt(d)
    }
    if (!isTRUE(z_se > 0)) { z_se <- NA_real_;  t_df <- NULL }
    if (!is.na(est) && is.na(z_se))
        warning("corr_repeated(): no SE or interval. ",
                if (abs(est) == 1) "The correlation is exactly 1 or -1."
                else if (method == "jackknife") paste("Leaving out one person leaves no",
                    "estimate, so the result rests on that person. Try",
                    "method = \"bootstrap\", and read it with care.")
                else "There are too few records.", call. = FALSE)
    if (method == "bootstrap" && isTRUE(n_boot_valid < 0.95 * n_boot))
        warning(sprintf(paste("corr_repeated(): %.0f%% of the resamples gave no",
                "estimate and were left out, so the interval may be off."),
                100 * (1 - n_boot_valid / n_boot)), call. = FALSE)

    ci <- c(NA_real_, NA_real_);  p <- NA_real_
    if (!is.na(z_se)) {
        d  <- t_df %||% Inf                          # Inf is the normal
        z  <- atanh(est)
        ci <- tanh(z + c(-1, 1) * stats::qt(1 - alpha/2, d) * z_se)
        p  <- switch(ha,
            "two-sided" = 2 * stats::pt(-abs(z) / z_se, d),
            "greater"   = stats::pt(-z / z_se, d),
            "less"      = stats::pt(z / z_se, d))
    }

    fit <- new_corr_fit(
        .estimate = est, .measure = "repeated_r", .estimand = estimand,
        .method = method,
        .n_boot = if (method == "bootstrap") as.integer(n_boot) else NA_integer_,
        .n_boot_valid = as.integer(n_boot_valid),
        .n = inp$M, .n_eff = as.numeric(inp$M), .alpha = alpha,
        .se = z_se * (1 - est^2), .z_se = z_se, .z_transform = "atanh",
        .p_value = p, .ci_lower = ci[1L], .ci_upper = ci[2L],
        .h1_A = psi, .h1_B = NULL, .h1_C = NULL, .data_hash = inp$data_hash)
    fit$.t_df      <- t_df
    fit$.cluster   <- inp$id
    fit$.n_cluster <- inp$N
    fit$.n_used    <- N
    .post_process_fit(fit, test_assumptions_arg = test_assumptions,
                      raw_data = NULL, alpha_asm = alpha_assumptions)
}


#' Paired compare: the same people in both fits
#' @noRd
.paired_repeated <- function(fit1, fit2, alpha, ha) {
    if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
        stop("paired repeated_r: one fit has no leave-one-out values, so the ",
             "difference has no SE.", call. = FALSE)
    if (!identical(fit1$.cluster, fit2$.cluster))
        stop("paired repeated_r: the fits have different records, or records in a ",
             "different order.", call. = FALSE)
    .paired_influence(fit1, fit2, alpha, ha, "repeated_influence_paired",
                      df = fit1$.n_used - 1)
}

.register_paired_hawkins("repeated_r", ".paired_repeated")


## == Print and planning ========================================================

{
    .print_corr_fit_pre_rep <- print.corr_fit

    #' @export
    print.corr_fit <- function(x, digits = 3, ...) {
        if (!isTRUE(x$.measure == "repeated_r"))
            return(.print_corr_fit_pre_rep(x, digits = digits, ...))
        cat(sprintf("Correlation fit: %s  \u00b7  %s SE\n", switch(x$.estimand,
            within  = "Within-person r",
            between = "Between-person r",
            means   = "r of the person averages"), if (x$.method == "delta") "formula" else x$.method))
        cat(sprintf("  %d records from %d people%s\n\n", x$.n, x$.n_cluster,
            if (x$.n_used < x$.n_cluster) sprintf(
                " (%d with one record do not count here)",
                x$.n_cluster - x$.n_used) else ""))
        cat(sprintf("  Estimate : %.*f\n", digits, x$.estimate))
        if (!is.na(x$.ci_lower))
            cat(sprintf("  %d%% CI   : [%.*f, %.*f]\n",
                        as.integer(round((1 - x$.alpha) * 100)),
                        digits, x$.ci_lower, digits, x$.ci_upper))
        if (!is.na(x$.se)) cat(sprintf("  SE       : %.*f\n", digits, x$.se))
        if (!is.null(x$.t_df)) cat(sprintf("  t cutoff : df = %d\n", as.integer(x$.t_df)))
        if (!is.na(x$.p_value))
            cat(sprintf("  p-value  : %s  (H\u2080: r = 0)\n",
                        formatC(x$.p_value, format = "g", digits = digits + 1L)))
        if (x$.estimand == "within" && x$.method == "delta")
            cat("  Assumes independent errors and the same slope for everyone.\n")
        if (x$.estimand == "between")
            cat("  Assumes each person's records vary independently around their average.\n")
        invisible(x)
    }
}

{
    .power_corr_fit_pre_rep <- power.corr_fit
    .size_corr_fit_pre_rep  <- size.corr_fit

    #' @noRd
    power.corr_fit <- function(x, ...) {
        if (isTRUE(x$.measure == "repeated_r"))
            stop("power(): there is no planning formula for several records per person ",
                 "yet.", call. = FALSE)
        .power_corr_fit_pre_rep(x, ...)
    }

    #' @noRd
    size.corr_fit <- function(x, ...) {
        if (isTRUE(x$.measure == "repeated_r"))
            stop("size(): there is no planning formula for several records per person ",
                 "yet.", call. = FALSE)
        .size_corr_fit_pre_rep(x, ...)
    }
}

## == End of 07_corrInfer_repeated.R ===========================================
