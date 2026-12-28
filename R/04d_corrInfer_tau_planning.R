## == 04d_corrInfer_tau_planning.R ======================================
##
## [0.32.2] B-108. Planning variances for the Kendall family: tau_b, tau_c and
## Somers' d. Collates after 04c and wraps the power()/size() chain bound there;
## every other measure is passed down untouched.
##
## WHY THESE EXIST AT ALL. With data in hand the Hawkins SE handles ties and a
## non-zero tau together. power() and size() run before the data exist, so the
## variance has to come from what a planner knows: n, the alternative, and
## usually the margins of the scale.
##
## All three measures share the numerator C - D, so each is tau_b times a factor
## kappa that depends only on the margins. Planning is done once, on the tau_b
## scale. With H = 1 - sum(p^2) and T = (1 - sum(p^3)) / H for each margin:
##
##   null variance          v0 = (4/9) Tx Ty / n        large-n limit of the exact
##                                                      .var_taub_null()
##   variance at tau1       v1 = v0 (1 - tau1^2)        "hybrid", Patterson
##   kappa  tau_b = 1;  D(Y|X) = sqrt(Hy/Hx);  tau_c = m/(m-1) sqrt(Hx Hy)
##
## The test of zero uses the SE AT zero, so its power needs BOTH variances:
##
##   power = Phi( (tau1 - z sqrt(v0)) / sqrt(v1) )      (+ the other tail)
##
## Using one SE for both, as 0.32.1 did, over-states the n needed as tau1 grows.
##
## [0.32.6] The default test of tau_b = 0 also requires the Hawkins SE to reject
## at t(n - 2). Its cutoff, t sqrt(v1), is below z sqrt(v0) except in small
## samples, so planned sizes barely change; power uses the larger cutoff.


#' Normalise planning margins
#'
#' @param margins NULL, a vector (used for both variables), or a list with
#'   elements x and y. Counts or proportions; "continuous" means no ties.
#' @return list(x=, y=) of probability vectors, numeric(0) meaning no ties;
#'   NULL if no margins are available
#' @noRd
.plan_margins <- function(margins, fit = NULL) {
    if (is.null(margins)) margins <- fit$.margins
    if (is.null(margins)) return(NULL)
    if (!is.list(margins)) margins <- list(x = margins, y = margins)
    if (is.null(names(margins)) && length(margins) == 2L)
        names(margins) <- c("x", "y")
    if (!all(c("x", "y") %in% names(margins)))
        stop("margins: give one vector for both variables, or list(x = , y = ).",
             call. = FALSE)
    one <- function(p, nm) {
        if (identical(p, "continuous") || length(p) == 0L) return(numeric(0))
        p <- as.numeric(p)
        if (anyNA(p) || any(!is.finite(p)) || any(p < 0) || sum(p > 0) < 2L)
            stop("margins$", nm, ": need at least two categories with positive ",
                 "weight, or \"continuous\".", call. = FALSE)
        p <- p[p > 0]
        p / sum(p)
    }
    list(x = one(margins$x, "x"), y = one(margins$y, "y"))
}

#' Observed margins in the form .plan_margins() takes; no ties gives numeric(0)
#' @noRd
.obs_margins <- function(x, y) {
    one <- function(v) {
        k <- tabulate(match(v, unique(v)))
        if (all(k == 1L)) numeric(0) else k[order(unique(v))] / length(v)
    }
    list(x = one(x), y = one(y))
}

.tie_H <- function(p) if (length(p)) 1 - sum(p^2) else 1
.tie_T <- function(p) if (length(p)) (1 - sum(p^3)) / (1 - sum(p^2)) else 1

#' kappa: the measure divided by tau_b
#' @noRd
.tau_family_kappa <- function(measure, estimand, mg) {
    if (identical(measure, "tau_b")) return(1)
    if (is.null(mg)) return(NA_real_)
    Hx <- .tie_H(mg$x);  Hy <- .tie_H(mg$y)
    if (identical(measure, "somers_d"))
        return(if (identical(estimand, "Xy")) sqrt(Hx / Hy) else sqrt(Hy / Hx))
    kx <- if (length(mg$x)) length(mg$x) else Inf
    ky <- if (length(mg$y)) length(mg$y) else Inf
    m  <- min(kx, ky)
    (if (is.finite(m)) m / (m - 1) else 1) * sqrt(Hx * Hy)
}

#' Joint cell probabilities: a latent bivariate normal cut at the given margins
#' @noRd
.latent_cells <- function(px, py, rho, M = 600L) {
    r  <- length(px)
    b  <- stats::qnorm(cumsum(py)[-length(py)])
    lo <- c(0, cumsum(px)[-r])
    t(vapply(seq_len(r), function(i) {
        u  <- stats::qnorm(lo[i] + px[i] * (seq_len(M) - 0.5) / M)
        cp <- vapply(b, function(q)
                  mean(stats::pnorm((q - rho * u) / sqrt(1 - rho^2))), numeric(1L))
        px[i] * diff(c(0, cp, 1))
    }, numeric(length(py))))
}

.sign_kernel <- function(r, k) {
    i <- rep(seq_len(r), k);  j <- rep(seq_len(k), each = r)
    sign(outer(i, i, "-")) * sign(outer(j, j, "-"))
}

.cells_tau_b <- function(Q) {
    p <- c(Q)
    sum(p * (.sign_kernel(nrow(Q), ncol(Q)) %*% p)) /
        sqrt((1 - sum(rowSums(Q)^2)) * (1 - sum(colSums(Q)^2)))
}

#' Latent correlation giving a target population tau_b under the margins
#' @noRd
.latent_rho <- function(px, py, tau) {
    if (abs(tau) < 1e-12) return(0)
    f   <- function(r) .cells_tau_b(.latent_cells(px, py, r)) - tau
    lim <- 0.9999
    if (f(-lim) > 0 || f(lim) < 0)
        stop(sprintf(paste0("These margins cannot give tau_b = %.3f: the ",
                            "attainable range is about %.3f to %.3f."),
                     tau, f(-lim) + tau, f(lim) + tau), call. = FALSE)
    stats::uniroot(f, c(-lim, lim), tol = 1e-7)$root
}

#' Estimate and SE of each family member for many tables at once
#'
#' N is an (r*k) x R matrix of cell counts, each column one simulated table.
#' Reproduces corr_tau_b(), corr_tau_c() and corr_somers_d() default fits.
#' @noRd
.tau_family_tables <- function(N, r, k, n, measure, estimand) {
    A  <- (.sign_kernel(r, k) %*% N) / (n - 1)
    ix <- rep(seq_len(r), k);  iy <- rep(seq_len(k), each = r)
    nx <- rowsum(N, ix);       ny <- rowsum(N, iy)
    HX <- (n - nx[ix, , drop = FALSE]) / (n - 1)
    HY <- (n - ny[iy, , drop = FALSE]) / (n - 1)
    mn <- function(H) colSums(N * H) / n
    cv <- function(a, b, ma, mb) (colSums(N * a * b) - n * ma * mb) / (n - 1)
    Nb <- mn(A);  Qx <- mn(HX);  Qy <- mn(HY)
    sNN <- cv(A, A, Nb, Nb)
    if (identical(measure, "somers_d")) {
        H <- if (identical(estimand, "Xy")) HY else HX
        G <- if (identical(estimand, "Xy")) Qy else Qx
        d <- Nb / G
        v <- sNN - 2 * d * cv(A, H, Nb, G) + d^2 * cv(H, H, G, G)
        return(list(est = d, se = sqrt(pmax(0, 4 / n * v)) / G))
    }
    if (identical(measure, "tau_c")) {
        m <- pmin(colSums(nx > 0), colSums(ny > 0))
        s <- m / (m - 1) * (n - 1) / n
        return(list(est = s * Nb,
                    se  = 2 * s * sqrt(pmax(0, sNN) * (n - 1) / n) / sqrt(n)))
    }
    tb <- Nb / sqrt(Qx * Qy)
    g1 <- 1 / sqrt(Qx * Qy);  g2 <- -tb / (2 * Qx);  g3 <- -tb / (2 * Qy)
    v  <- g1^2 * sNN + g2^2 * cv(HX, HX, Qx, Qx) + g3^2 * cv(HY, HY, Qy, Qy) +
          2 * g1 * g2 * cv(A, HX, Nb, Qx) + 2 * g1 * g3 * cv(A, HY, Nb, Qy) +
          2 * g2 * g3 * cv(HX, HY, Qx, Qy)
    n0 <- n * (n - 1)                       # as .var_taub_null(), many tables
    f2 <- function(m) colSums(m * (m - 1));  tx <- f2(nx);  ty <- f2(ny)
    f3 <- function(m) colSums(m * (m - 1) * (m - 2))
    f5 <- function(m) colSums(m * (m - 1) * (2 * m + 5))
    vS <- (n0 * (2 * n + 5) - f5(nx) - f5(ny)) / 18 + tx * ty / (2 * n0) +
          f3(nx) * f3(ny) / (9 * n0 * (n - 2))
    s0 <- sqrt(4 * vS / ((n0 - tx) * (n0 - ty)))
    list(est = tb, se = sqrt(pmax(0, 4 / n * v)), se_null = s0)
}

#' Simulated power of the test the package actually runs
#' @noRd
.tau_family_sim <- function(n, tau1, r0, alpha, ha, mg, measure, estimand, nsim) {
    grid <- function(p) if (length(p)) p else rep(1 / 60, 60)
    rho  <- if (!length(mg$x) && !length(mg$y)) sin(pi * tau1 / 2)
            else .latent_rho(grid(mg$x), grid(mg$y), tau1)
    discrete <- length(mg$x) && length(mg$y) && length(mg$x) * length(mg$y) <= 400L
    if (discrete) {
        Q <- .latent_cells(mg$x, mg$y, rho)
        N <- stats::rmultinom(nsim, n, c(Q))
        e <- suppressWarnings(
                 .tau_family_tables(N, nrow(Q), ncol(Q), n, measure, estimand))
        tail_p <- function(q, cdf) switch(ha, "two-sided" = 2 * cdf(-abs(q)),
                                              "greater" = cdf(-q), "less" = cdf(q))
        p <- if (r0 == 0 && identical(measure, "tau_b"))
                 # the default test: both SEs must reject, see .taub_zero_test()
                 pmax(tail_p(e$est / e$se_null, stats::pnorm),
                      ifelse(e$se > 1e-10,
                             tail_p(e$est / e$se, function(q) stats::pt(q, n - 2)), 0))
             else tail_p(ifelse(abs(e$est) < 1,
                         (atanh(pmin(pmax(e$est, -1), 1)) - atanh(r0)) *
                             (1 - e$est^2) / e$se, NA_real_), stats::pnorm)
    } else {
        cutp <- function(v, q) if (length(q))
            findInterval(v, stats::qnorm(cumsum(q)[-length(q)])) else v
        p <- vapply(seq_len(nsim), function(i) {
            u <- stats::rnorm(n);  w <- rho * u + sqrt(1 - rho^2) * stats::rnorm(n)
            a <- cutp(u, mg$x);    b <- cutp(w, mg$y)
            tryCatch(suppressWarnings({
                f <- switch(measure, tau_b = corr_tau_b(a, b), tau_c = corr_tau_c(a, b),
                            somers_d = corr_somers_d(a, b, estimand = estimand))
                test.corr_fit(f, null = r0, ha = ha)$p_value
            }), error = function(e) NA_real_)
        }, numeric(1L))
    }
    ## A sample with no usable statistic does not reject; it is not dropped.
    pw <- mean(!is.na(p) & p < alpha)
    c(power = pw, mc_se = sqrt(pw * (1 - pw) / nsim))
}

#' Run code under a seed without disturbing the caller's random stream
#' @noRd
.with_seed <- function(seed, expr) {
    if (is.null(seed)) return(expr)
    old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
               get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv())
            else assign(".Random.seed", old, envir = globalenv()))
    set.seed(seed)
    expr
}

#' Everything power() and size() share for the Kendall family
#' @return list(power_at = function(n) c(power, mc_se), src, margins, tau1, r1)
#' @noRd
.tau_family_plan <- function(x, r0, r1, alpha, ha, variance, margins, nsim) {
    measure  <- x$.measure
    estimand <- x$.estimand %||% measure
    if (is.null(r1) || is.na(r1)) stop("Provide r1, the value to detect.", call. = FALSE)
    if (abs(r1) >= 1 || abs(r0) >= 1)
        stop("r0 and r1 must be strictly inside (-1, 1).", call. = FALSE)
    mg  <- .plan_margins(margins, x)
    src <- if (!is.null(margins)) "stated" else if (!is.null(mg)) "from fit" else "none"
    if (variance == "auto") variance <- if (is.null(mg)) "bound" else "hybrid"
    if (is.null(mg) && (variance != "bound" || !identical(measure, "tau_b")))
        stop("This needs margins: give margins = , e.g. rep(1/5, 5) for a ",
             "uniform 5-point scale.", call. = FALSE)
    kap  <- .tau_family_kappa(measure, estimand, mg)
    tau1 <- r1 / kap
    if (abs(tau1) >= 1)
        stop(sprintf("These margins cannot give %s = %.3f.", measure, r1), call. = FALSE)
    za <- stats::qnorm(1 - alpha / if (ha == "two-sided") 2 else 1)

    if (variance == "simulate") {
        big  <- length(mg$x) && length(mg$y) && length(mg$x) * length(mg$y) <= 400L
        nsim <- as.integer(nsim %||% if (big) 10000L else 2000L)
        if (is.na(nsim) || nsim < 100L) stop("nsim must be at least 100.", call. = FALSE)
        return(list(power_at = function(n) .tau_family_sim(n, tau1, r0, alpha, ha, mg,
                                                measure, estimand, nsim),
                    src = "simulation", margins = src, nsim = nsim))
    }
    if (variance == "hybrid") {
        v0 <- 4 / 9 * .tie_T(mg$x) * .tie_T(mg$y);  v1 <- v0 * (1 - tau1^2)
    } else {
        ## Daniels & Kendall (1947) eq. (9.1): an upper bound, used at both ends.
        v1 <- 2 * (1 - tau1^2);  v0 <- v1
    }
    ps <- function(n) {
        if (r0 == 0 && variance == "hybrid") {
            s1 <- sqrt(v1 / n);  s0 <- za * sqrt(v0 / n)
            ## [0.32.6] tau_b's default test needs both SEs to reject, so the
            ## larger of the two cutoffs applies.
            if (identical(measure, "tau_b") && n > 2)
                s0 <- max(s0, stats::qt(stats::pnorm(za), n - 2) * s1)
            up <- stats::pnorm((tau1 - s0) / s1);  dn <- stats::pnorm((-tau1 - s0) / s1)
        } else {
            k  <- (atanh(r1) - atanh(r0)) * (1 - r1^2) / (kap * sqrt(v1 / n))
            up <- stats::pnorm(k - za);  dn <- stats::pnorm(-k - za)
        }
        c(power = switch(ha, "two-sided" = up + dn, "greater" = up, "less" = dn),
          mc_se = NA_real_)
    }
    hyb <- variance == "hybrid"
    list(power_at = ps, margins = if (hyb) src else "not used",
         nsim = NA_integer_, src = if (hyb) "hybrid_margins" else "DK_bound")
}

.TAU_FAMILY <- c("tau_b", "tau_c", "somers_d")

{
    .power_corr_fit_pre_plan <- power.corr_fit

    #' @noRd
    power.corr_fit <- function(x, n = NULL, r0 = 0, r1 = NULL, alpha = NULL,
                                scale = NULL,
                                ha = c("two-sided","greater","less"),
                                variance = c("auto","hybrid","bound","simulate"),
                                margins = NULL, nsim = NULL, seed = NULL, ...) {
        if (!isTRUE(x$.measure %in% .TAU_FAMILY)) {
            if (!missing(variance) || !is.null(margins))
                warning("variance = and margins = apply to tau_b, tau_c and ",
                        "somers_d only; ignored.", call. = FALSE)
            return(.power_corr_fit_pre_plan(x = x, n = n, r0 = r0, r1 = r1,
                       alpha = alpha, scale = scale, ha = ha, ...))
        }
        ha <- match.arg(ha);  variance <- match.arg(variance)
        alpha <- alpha %||% x$.alpha %||% 0.05
        r1 <- r1 %||% x$.estimate;  n <- n %||% x$.n
        if (is.null(n) || is.na(n) || n < 3) stop("power(): provide n >= 3.", call. = FALSE)
        pl <- .tau_family_plan(x, r0, r1, alpha, ha, variance, margins, nsim)
        pw <- .with_seed(seed, pl$power_at(n))
        structure(list(power = pw[["power"]], n = n, r0 = r0, r1 = r1, alpha = alpha,
                       scale = scale, ha = ha, measure = x$.measure,
                       estimand = x$.estimand %||% x$.measure, variance_src = pl$src,
                       margins_src = pl$margins, mc_se = pw[["mc_se"]],
                       nsim = pl$nsim, seed = seed), class = "corr_power")
    }
}

{
    .size_corr_fit_pre_plan <- size.corr_fit

    #' @noRd
    size.corr_fit <- function(x, power = 0.80, r0 = 0, r1 = NULL, alpha = NULL,
                               scale = NULL,
                               ha = c("two-sided","greater","less"),
                               variance = c("auto","hybrid","bound","simulate"),
                               margins = NULL, nsim = NULL, seed = NULL, ...) {
        if (!isTRUE(x$.measure %in% .TAU_FAMILY)) {
            if (!missing(variance) || !is.null(margins))
                warning("variance = and margins = apply to tau_b, tau_c and ",
                        "somers_d only; ignored.", call. = FALSE)
            return(.size_corr_fit_pre_plan(x = x, power = power, r0 = r0, r1 = r1,
                       alpha = alpha, scale = scale, ha = ha, ...))
        }
        ha <- match.arg(ha);  variance <- match.arg(variance)
        alpha <- alpha %||% x$.alpha %||% 0.05
        r1 <- r1 %||% x$.estimate
        if (!is.finite(power) || power <= alpha || power >= 1)
            stop("size(): power must lie between alpha and 1.", call. = FALSE)
        if (isTRUE(r1 == r0) || (ha == "greater" && isTRUE(r1 < r0)) ||
            (ha == "less" && isTRUE(r1 > r0)))
            stop("size(): r1 must differ from r0, in the direction of ha.", call. = FALSE)
        pl <- .tau_family_plan(x, r0, r1, alpha, ha, variance, margins, nsim)
        f  <- function(n) pl$power_at(n)[["power"]]
        search <- function(f, lo, hi) {
            while (f(hi) < power) {
                lo <- hi;  hi <- hi * 2L
                if (hi > 5e7) stop("size(): no feasible n found.", call. = FALSE)
            }
            while (hi - lo > 1L) {
                md <- (lo + hi) %/% 2L
                if (f(md) >= power) hi <- md else lo <- md
            }
            hi
        }
        n_req <- .with_seed(seed, {
            if (pl$src == "simulation") {
                ## Start from the hybrid answer; power is noisy, so stay near it.
                hb <- .tau_family_plan(x, r0, r1, alpha, ha, "hybrid", margins, NULL)
                n0 <- search(function(n) hb$power_at(n)[["power"]], 3L, 10L)
                lo <- max(3L, n0 %/% 2L)
                while (lo > 3L && f(lo) >= power) lo <- max(3L, lo %/% 2L)
                search(f, lo, max(n0, lo + 1L))
            } else search(f, 3L, 10L)
        })
        pw <- .with_seed(seed, pl$power_at(n_req))
        structure(list(n = n_req, power = power, power_target = power,
                       power_achieved = pw[["power"]], r0 = r0, r1 = r1, alpha = alpha,
                       scale = scale, ha = ha, measure = x$.measure,
                       estimand = x$.estimand %||% x$.measure, variance_src = pl$src,
                       margins_src = pl$margins, mc_se = pw[["mc_se"]],
                       nsim = pl$nsim, seed = seed), class = "corr_size")
    }
}

## == End of 04d_corrInfer_tau_planning.R ===============================
