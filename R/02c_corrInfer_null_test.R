# 02c_corrInfer_null_test.R
# [0.32.22] B-98. Tests against a value other than zero, with the SE taken at the
# value being tested. test.corr_fit() offers it for the seven measures in
# .NULL_SE_MEASURES, and by default reports it together with the Wald test: see there.
#
# How it works. The data put weight w on each distinct pair (x, y). The weights are
# changed as little as possible, along the direction in which each subject moves the
# estimate, until the measure equals the tested value. The SE is then computed from
# the changed weights. The statistic is (estimate - null) / SE, with a t cutoff on
# n - 2 degrees of freedom.

.NULL_SE_MEASURES <- c("tau_b", "tau_c", "somers_d", "gk_gamma", "spearman",
                       "mcc", "kappa")

#' Distinct values, their shares and their mid-distribution positions
#' @noRd
.nt_margin <- function(v, w) {
    k <- match(v, sort(unique(v)))
    p <- as.numeric(rowsum(w, k))
    list(k = k, p = p, at = p[k], F = (cumsum(p) - p / 2)[k])
}

#' Concordance (+1, -1, or 0 for a tie) of every two pairs; the tau family only
#' @noRd
.nt_signs <- function(x, y, measure)
    if (measure %in% c("tau_b", "tau_c", "somers_d", "gk_gamma"))
        sign(outer(x, x, "-")) * sign(outer(y, y, "-"))

#' Value and influence function of a measure at weights w on distinct pairs
#'
#' @param x,y  numeric codes of the distinct pairs
#' @param w    weights summing to 1
#' @param W    agreement weights, for kappa
#' @param S    .nt_signs() of x and y, so that it is computed once
#' @return list(value, influence), the influence averaging 0 under w
#' @noRd
.nt_value <- function(x, y, w, measure, W = NULL, S = .nt_signs(x, y, measure)) {
    A <- .nt_margin(x, w);  B <- .nt_margin(y, w)
    if (measure %in% c("tau_b", "tau_c", "somers_d", "gk_gamma")) {
        a  <- as.numeric(S %*% w)
        N  <- sum(w * a)
        iN <- 2 * (a - N)
        if (measure == "tau_c") {
            m <- min(length(A$p), length(B$p));  k <- m / (m - 1)
            return(list(k * N, k * iN))
        }
        if (measure == "gk_gamma") {
            u <- as.numeric((S != 0) %*% w);  U <- sum(w * u)
            return(list(N / U, (iN - N / U * 2 * (u - U)) / U))
        }
        Dx <- 1 - sum(A$p^2);  ix <- -2 * (A$at - sum(A$p^2))
        if (measure == "somers_d") return(list(N / Dx, (iN - N / Dx * ix) / Dx))
        Dy <- 1 - sum(B$p^2);  iy <- -2 * (B$at - sum(B$p^2))
        v  <- N / sqrt(Dx * Dy)
        return(list(v, iN / sqrt(Dx * Dy) - v / 2 * (ix / Dx + iy / Dy)))
    }
    if (measure == "spearman") {
        th <- sum(w * A$F * B$F)
        above <- function(M, h) {
            s <- as.numeric(rowsum(w * h, M$k))
            ((sum(s) - cumsum(s)) + s / 2)[M$k]
        }
        iN <- A$F * B$F + above(A, B$F) + above(B, A$F) - 3 * th
        vf <- function(M) list(V = (1 - sum(M$p^3)) / 12, i = -(M$at^2 - sum(M$p^3)) / 4)
        vx <- vf(A);  vy <- vf(B);  s <- sqrt(vx$V * vy$V)
        v  <- (th - 0.25) / s
        return(list(v, iN / s - v / 2 * (vx$i / vx$V + vy$i / vy$V)))
    }
    # Agreement: x and y are codes of the same K categories
    K <- if (is.null(W)) max(x, y) else nrow(W)
    r <- q <- numeric(K)
    r[sort(unique(x))] <- A$p;  q[sort(unique(y))] <- B$p
    if (measure == "mcc") {
        d <- x == y;  N <- sum(w * d) - sum(r * q)
        a <- 1 - sum(r^2);  b <- 1 - sum(q^2);  s <- sqrt(a * b)
        h <- (d - q[x] - r[y]) / s + N / s * (r[x] / a + q[y] / b)
        v <- N / s
    } else {
        if (is.null(W)) W <- diag(K)
        d  <- W[cbind(x, y)]
        pe <- sum(W * outer(r, q));  v <- (sum(w * d) - pe) / (1 - pe)
        h  <- (d - (1 - v) * (as.numeric(W %*% q)[x] + as.numeric(r %*% W)[y])) / (1 - pe)
    }
    list(v, h - sum(w * h))
}

#' The distinct pairs and weights behind a fit, or NULL if it does not keep them
#' @noRd
.nt_cells <- function(fit) {
    n <- fit$.n
    if (!isTRUE(all.equal(as.numeric(fit$.n_eff %||% n), as.numeric(n)))) return(NULL)
    swap <- FALSE
    if (fit$.measure %in% c("mcc", "kappa")) {
        if (is.null(fit$.pi_vec) ||
            (fit$.measure == "mcc" && !identical(fit$.estimand, "miM_star"))) return(NULL)
        K <- as.integer(round(sqrt(length(fit$.pi_vec))))
        P <- matrix(fit$.pi_vec, K, K, byrow = TRUE)
        x <- as.integer(row(P));  y <- as.integer(col(P));  w <- as.numeric(P)
    } else {
        if (is.null(fit$.xv) || length(fit$.xv) != n) return(NULL)
        x <- match(fit$.xv, sort(unique(fit$.xv)))
        y <- match(fit$.yv, sort(unique(fit$.yv)))
        if (identical(fit$.measure, "somers_d") && identical(fit$.estimand, "Xy")) {
            s <- x;  x <- y;  y <- s
        }
        key <- (x - 1) * max(y) + y
        i   <- which(!duplicated(key))
        w   <- tabulate(match(key, key[i])) / n
        x   <- x[i];  y <- y[i]
    }
    keep <- w > 0
    list(x = x[keep], y = y[keep], w = w[keep] / sum(w[keep]), n = n,
         W = if (fit$.measure == "kappa") fit$.W_mat)
}

#' SE of a measure when its true value is null
#'
#' If the observed pairs cannot reach the tested value however they are weighted, half
#' a subject is spread over all combinations of the observed categories, and it is
#' tried once more. That happens in small samples with strong association.
#' @return SE, or NA
#' @noRd
.nt_se <- function(cells, measure, null) {
    try1 <- function(x, y, w) tryCatch({
        S <- .nt_signs(x, y, measure)
        z <- .nt_value(x, y, w, measure, cells$W, S)
        h <- z[[2]] / max(abs(z[[2]]))
        if (!is.finite(z[[1]]) || !all(is.finite(h))) return(NA_real_)
        tilt <- function(l) { v <- w * exp(l * h - max(l * h));  v / sum(v) }
        gap  <- function(l) .nt_value(x, y, tilt(l), measure, cells$W, S)[[1]] - null
        s <- sign(null - z[[1]]);  l <- 0
        if (s != 0) {
            hi <- 0.5
            while (hi < 64 && isTRUE(sign(gap(s * hi)) == -s)) hi <- 2 * hi
            l <- stats::uniroot(gap, sort(c(0, s * hi)), tol = 1e-8)$root
        }
        v <- tilt(l)
        sqrt(sum(v * .nt_value(x, y, v, measure, cells$W, S)[[2]]^2) / (cells$n - 1))
    }, error = function(e) NA_real_)
    se <- try1(cells$x, cells$y, cells$w)
    if (!is.na(se) && se > 0) return(se)
    ux <- sort(unique(cells$x));  uy <- sort(unique(cells$y))
    if (length(ux) * length(uy) > 2500) return(NA_real_)
    P  <- matrix(0, length(ux), length(uy))
    P[cbind(match(cells$x, ux), match(cells$y, uy))] <- cells$w
    P  <- P + 0.5 / cells$n * outer(rowSums(P), colSums(P));  P <- P / sum(P)
    se <- try1(ux[row(P)], uy[col(P)], as.numeric(P))
    if (!is.na(se) && se > 0) se else NA_real_
}

#' Test against a non-zero value with the SE at that value
#' @return A corr_test, or NULL when the fit does not support it
#' @noRd
.test_at_null <- function(x, null, ha) {
    uses_influence <- switch(x$.measure,
        tau_c = , kappa = identical(x$.method, "delta"),
        mcc   = x$.method %in% c("delta", "delta_quad", "Hawkins"),
        identical(x$.method, "Hawkins"))
    if (!isTRUE(uses_influence) || x$.n < 4L) return(NULL)
    cells <- .nt_cells(x)
    if (is.null(cells) || length(cells$w) > 3000L) return(NULL)   # n x n work above this
    se <- .nt_se(cells, x$.measure, null)
    if (is.na(se)) return(NULL)
    t <- (x$.estimate - null) / se;  df <- x$.n - 2
    structure(list(
        estimate = x$.estimate, null = null, statistic = t, se = se,
        scale = "original, SE at the null",
        p_value = switch(ha, "two-sided" = 2 * stats::pt(-abs(t), df),
                         "greater" = stats::pt(-t, df), "less" = stats::pt(t, df)),
        ha = ha, measure = x$.measure, estimand = x$.estimand, method = x$.method,
        n = x$.n, n_eff = x$.n_eff, df = df, null_test = "score"
    ), class = "corr_test")
}
