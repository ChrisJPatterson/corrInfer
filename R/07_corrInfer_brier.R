# corrInfer: Brier score and Brier skill score
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# -----------------------------------------------------------------------------
#
# [0.32.17] B-100. The Brier score is the mean squared distance between predicted
# probabilities and what happened. It rewards ranking and calibration together, and
# lower is better. The skill score, 1 - BS/BS_ref, compares it with giving everyone the
# same prediction: the class frequencies (Brier 1950) or, for survival, the
# Kaplan-Meier estimate (Graf et al. 1999, who call it R^2). Skill 0 is no better than
# that, 1 is perfect, and there is no lower limit.
#
# BS_ref is estimated from the same data, and its sampling error is in every SE here.
#
# Contents
#   .parse_brier()       probabilities and labels
#   .brier_class()       both scores, influence, and each subject left out
#   .brier_surv()        the same for survival at one time, with censoring weights
#   .brier_fit()         SE, interval and test shared by both
#   corr_brier(), corr_brier_surv()
#   .test_brier(), .paired_brier(), print, power(), size()
#
# Intervals are built on log(1 - skill) = log(BS/BS_ref), and on log(BS).
# -----------------------------------------------------------------------------


#' @noRd
.parse_brier <- function(prob, label, data, positive) {
    fn <- "corr_brier(): "
    if (!is.null(data)) {
        if (!is.data.frame(data)) stop(fn, "'data' must be a data frame.", call. = FALSE)
        if (!is.character(label) || length(label) != 1L || is.null(data[[label]]))
            stop(fn, "with data=, label must be the name of a column.", call. = FALSE)
        if (!is.character(prob) || !all(prob %in% names(data)))
            stop(fn, "with data=, prob must hold column names.", call. = FALSE)
        label <- data[[label]]
        prob  <- if (length(prob) == 1L) data[[prob]]
                 else stats::setNames(data[prob], names(prob) %||% prob)
    }
    if (!is.matrix(prob) && !is.data.frame(prob)) {
        if (!is.numeric(prob)) stop(fn, "prob must be numeric.", call. = FALSE)
        a <- .parse_auc(prob, label, NULL, positive)
        P <- cbind(1 - a$score, a$score)
        colnames(P) <- c(a$negative, a$positive)
        k <- a$case + 1L;  keep <- a$keep
    } else {
        if (!is.null(positive))
            stop(fn, "positive applies to a single column of probabilities.", call. = FALSE)
        P <- as.matrix(prob)
        if (!is.numeric(P)) stop(fn, "prob must be numeric.", call. = FALSE)
        if (is.null(colnames(P)) || anyDuplicated(colnames(P)) || ncol(P) < 2L)
            stop(fn, "name each column of prob after its class.", call. = FALSE)
        if (nrow(P) != length(label))
            stop(fn, "prob and label must have the same number of subjects.", call. = FALSE)
        miss <- setdiff(as.character(unique(label[!is.na(label)])), colnames(P))
        if (length(miss))
            stop(fn, "no column of prob for class ", paste(miss, collapse = ", "), ".",
                 call. = FALSE)
        keep <- !is.na(label) & stats::complete.cases(P)
        if (any(!keep))
            warning(fn, sum(!keep), " observations with a missing probability or label ",
                    "removed.", call. = FALSE)
        P <- P[keep, , drop = FALSE]
        k <- match(as.character(label)[keep], colnames(P))
        if (length(unique(k)) < 2L) stop(fn, "label has only one class.", call. = FALSE)
    }
    if (any(P < 0 | P > 1))
        stop(fn, "prob must lie between 0 and 1. The Brier score needs probabilities, ",
             "not scores.", call. = FALSE)
    if (any(abs(rowSums(P) - 1) > 1e-3))
        stop(fn, "each subject's probabilities must add up to 1.", call. = FALSE)
    list(P = P, k = k, n = length(k), keep = keep, classes = colnames(P))
}

#' Brier score, reference and influence for K classes. f = 1/2 puts two classes on the
#' usual 0 to 1 scale; Brier's own sum over classes runs from 0 to 2.
#' @noRd
.brier_class <- function(P, k, g = NULL) {
    n  <- length(k);  K <- ncol(P);  nk <- tabulate(k, K)
    f  <- if (K == 2L) 0.5 else 1
    Y  <- matrix(0, n, K);  Y[cbind(seq_len(n), k)] <- 1
    d  <- f * rowSums((P - Y)^2)
    B  <- mean(d);  p <- nk / n;  R <- f * (1 - sum(p^2))
    # each subject (or person, with g) left out, from totals
    g  <- g %||% seq_len(n)
    Dg <- rowsum(d, g)[, 1L];  Ng <- rowsum(Y, g)
    m  <- n - rowSums(Ng)
    Nl <- matrix(nk, nrow(Ng), K, byrow = TRUE) - Ng
    list(B = B, R = R, b = d - B, r = -2 * f * (p[k] - sum(p^2)),
         Bl = (sum(d) - Dg) / m, Rl = f * (1 - rowSums(Nl^2) / m^2), d = d, nk = nk)
}

#' Brier score at time t0 under random censoring (Graf et al. 1999)
#'
#' surv is each person's predicted chance of being event-free at t0. Someone censored
#' exactly at t0 is known to be event-free then, and events come before censorings at
#' the same time; both as in survival::brier(). The influence values include the
#' Kaplan-Meier estimates of censoring (weights) and of survival (reference).
#' @noRd
.brier_surv <- function(time, event, surv, t0) {
    n  <- length(time)
    ok <- time > t0 | (time == t0 & !event)          # event-free at t0
    u  <- sort(unique(time[time <= t0]));  J <- length(u)
    j  <- match(time, u);  early <- !is.na(j)
    ev <- tabulate(j[event & early], J);  ce <- tabulate(j[!event & early], J)
    rk <- n - c(0, cumsum(ev + ce))[seq_len(J)];  rc <- pmax(rk - ev, 1)
    lc <- ifelse(u < t0, ce / rc, 0);  le <- ev / rk
    Gm <- c(1, cumprod(1 - lc))                      # just before each time
    a  <- event & early
    W  <- numeric(n);  W[a] <- 1 / Gm[j[a]];  W[ok] <- 1 / Gm[J + 1L]
    L  <- W * (ok - surv)^2;  B <- mean(L)
    S  <- prod(1 - le);  R <- S * (1 - S)
    pos <- ifelse(early, j, J)
    # estimated censoring distribution
    by <- numeric(J)
    if (any(a)) { s <- rowsum(L[a], j[a]);  by[as.integer(rownames(s))] <- s }
    h  <- ifelse(lc > 0, (sum(L) - cumsum(by)) / rc, 0)
    H  <- c(0, cumsum(ifelse(lc > 0, h * lc / (1 - lc), 0)))
    Mc <- -H[ifelse(a, pos - 1L, pos) + 1L]
    q  <- which(!event & early & time < t0)
    Mc[q] <- Mc[q] + h[j[q]] / (1 - lc[j[q]])
    # Kaplan-Meier survival at t0
    M  <- numeric(n)
    if (S > 0) {
        w <- n / rk;  M <- -c(0, cumsum(w * le / (1 - le)))[pos + 1L]
        q <- which(a);  M[q] <- M[q] + w[j[q]] / (1 - le[j[q]])
    }
    list(B = B, R = R, b = L - B + Mc, r = -(1 - 2 * S) * S * M, S = S,
         k = ifelse(a, 2L, 1L), cens_early = sum(!event & time < t0))
}

#' @noRd
.brier_df <- function(psi, k, g = NULL) {
    v  <- tapply(psi^2, k, sum)
    m  <- if (is.null(g)) tapply(psi, k, length)
          else tapply(g, k, function(z) length(unique(z)))
    if (!isTRUE(sum(v) > 0)) return(NULL)
    d  <- sum(v)^2 / sum(v^2 / pmax(m - 1, 1))
    max(1, if (is.null(g)) d else min(d, max(g) - 1))
}

#' SE, interval and p-value on the log scale; shared by both functions
#' @noRd
.brier_fit <- function(st, k, estimand, method, alpha, ha, boot = NULL, g = NULL,
                       n, hash, max_score) {
    skill <- 1 - st$B / st$R
    psi_s <- -st$b / st$R + st$B * st$r / st$R^2     # influence of the skill score
    if (method == "jackknife") {
        N  <- length(st$Bl);  c1 <- sqrt((N - 1) / N)
        lb <- log(st$Bl);     ls <- lb - log(st$Rl)
        sb <- c1 * sqrt(sum((lb - mean(lb))^2));  ss <- c1 * sqrt(sum((ls - mean(ls))^2))
    } else if (method == "bootstrap") {
        ok <- is.finite(boot[1L, ]) & is.finite(boot[2L, ])
        sb <- stats::sd(boot[1L, ok]);  ss <- stats::sd(boot[1L, ok] - boot[2L, ok])
    } else {
        scale <- if (is.null(g)) function(x) sqrt(sum(x^2) / (n * (n - 1)))
                 else function(x) { I <- max(g)
                     sqrt(I / (I - 1) * sum((rowsum(x, g)[, 1L] / n)^2)) }
        sb <- scale(st$b) / st$B;  ss <- scale(psi_s) / (1 - skill)
    }
    good <- function(s) if (isTRUE(is.finite(s) && s > 1e-10 && st$B > 0)) s else NA_real_
    # Predictions equal to the reference, or perfect: no variation to build an SE on
    if (!isTRUE(max(abs(psi_s)) > 1e-10)) ss <- NA_real_
    if (!isTRUE(max(abs(st$b)) > 1e-10))  sb <- NA_real_
    sb <- good(sb);  ss <- good(ss)
    ds <- .brier_df(psi_s, k, g);  db <- .brier_df(st$b, k, g)
    isk  <- estimand == "skill"
    est  <- if (isk) skill else st$B
    z_se <- if (isk) ss else sb
    df   <- if (isk) ds else db
    ci   <- c(NA_real_, NA_real_)
    if (!is.na(z_se)) {
        q  <- c(-1, 1) * stats::qt(1 - alpha / 2, df) * z_se
        ci <- if (isk) 1 - (1 - est) * exp(rev(q)) else pmin(est * exp(q), max_score)
    }
    fit <- new_corr_fit(
        .estimate = est, .measure = "brier", .estimand = estimand, .method = method,
        .n_boot = if (is.null(boot)) NA_integer_ else ncol(boot),
        .n_boot_valid = if (is.null(boot)) NA_integer_ else sum(ok),
        .n = n, .n_eff = as.numeric(n), .alpha = alpha,
        .se = z_se * (if (isk) 1 - est else est), .z_se = z_se,
        .z_transform = if (isk) "log1m" else "log", .p_value = NA_real_,
        .ci_lower = ci[1L], .ci_upper = ci[2L],
        .h1_A = (if (isk) psi_s else st$b) / sqrt(n * (n - 1)),
        .h1_B = NULL, .h1_C = NULL, .data_hash = hash)
    fit$.t_df <- if (!is.na(z_se)) df
    fit$.brier <- list(score = st$B, reference = st$R, skill = skill, log_se = ss, df = ds,
                       max = max_score)
    fit$.null  <- if (isk) 0 else st$R
    fit$.class_idx <- k
    if (is.na(ss))
        warning("corr_brier(): the skill score has no SE. The predictions are perfect, or ",
                "the same as the reference.", call. = FALSE)
    fit$.p_value <- .test_brier(fit, NULL, ha)$p_value
    fit
}


#' Brier score and Brier skill score
#'
#' How close predicted probabilities are to what happened. Unlike AUC, which only looks
#' at ranking, it also punishes probabilities that are too high or too low.
#'
#' \code{"skill"} is \eqn{1 - BS/BS_{ref}}, where the reference gives everyone the class
#' frequencies of this sample. 0 means no better than that, 1 is perfect, and it can be
#' negative. \code{"score"} is the Brier score itself, where lower is better. For two
#' classes it runs from 0 to 1, and for three or more it is Brier's sum over classes,
#' from 0 to 2.
#'
#' Both depend on how common the classes are, so neither carries over to a cohort with a
#' different mix. If the probabilities come from a model fitted to the same data, the
#' result is too good; use new data or cross-validated probabilities.
#'
#' @param prob Predicted probabilities. Two classes: a vector, the probability of the
#'   positive class. Any number of classes: a matrix or data frame with one column per
#'   class, named after the classes. With \code{data}, the column names.
#' @param label What happened. A column name when \code{data} is given.
#' @param data Optional data frame.
#' @param positive For a vector: which label \code{prob} refers to. Default as in
#'   \code{\link{corr_auc}}.
#' @param estimand \code{"skill"} (default) or \code{"score"}.
#' @param alpha Significance level.
#' @param ha Direction of the alternative.
#' @param method \code{"jackknife"} leaves out one subject at a time and is what
#'   \code{"auto"} uses. \code{"delta"} is the formula, and \code{"bootstrap"} resamples
#'   subjects.
#' @param n_boot Number of bootstrap resamples.
#' @param id Person each record belongs to, when people have several records.
#' @param test_assumptions,alpha_assumptions As for the other fitting functions.
#' @return corr_fit with measure = "brier". The p-value tests skill = 0.
#' @references
#' Brier GW. Verification of forecasts expressed in terms of probability. Mon Weather
#' Rev. 1950;78(1):1-3.
#' @export
corr_brier <- function(prob, label, data = NULL, positive = NULL,
                       estimand = c("skill", "score"), alpha = 0.05,
                       ha = c("two-sided", "greater", "less"),
                       method = c("auto", "jackknife", "delta", "bootstrap"),
                       n_boot = 500L, id = NULL,
                       test_assumptions = FALSE, alpha_assumptions = 0.05) {
    ha <- match.arg(ha);  method <- match.arg(method);  estimand <- match.arg(estimand)
    if (method == "auto") method <- "jackknife"
    if (!is.null(id) && !is.null(data)) {
        if (!is.character(id) || length(id) != 1L || is.null(data[[id]]))
            stop("corr_brier(): with data=, id must be the name of a column.",
                 call. = FALSE)
        id <- data[[id]]
    }
    if (anyNA(id)) stop("corr_brier(): id has missing values.", call. = FALSE)
    inp <- .parse_brier(prob, label, data, positive)
    g   <- NULL
    if (!is.null(id)) {
        if (length(id) != length(inp$keep))
            stop("corr_brier(): id must have one value per record.", call. = FALSE)
        id <- as.character(id)[inp$keep]
        if (anyDuplicated(id)) g <- match(id, unique(id))
    }
    st <- .brier_class(inp$P, inp$k, g)
    units <- if (is.null(g)) st$nk[st$nk > 0L]
             else tapply(g, inp$k, function(z) length(unique(z)))
    if (min(units) < 2L)
        warning("corr_brier(): one class has a single ", if (is.null(g)) "subject"
                else "person", ". Intervals were tested with 2 or more.", call. = FALSE)
    boot <- NULL
    if (method == "bootstrap") {
        rows <- split(seq_len(inp$n), g %||% seq_len(inp$n))
        boot <- vapply(seq_len(n_boot), function(i) {
            j <- unlist(rows[sample.int(length(rows), replace = TRUE)], use.names = FALSE)
            p <- tabulate(inp$k[j], ncol(inp$P)) / length(j)
            log(c(mean(st$d[j]), (if (ncol(inp$P) == 2L) 0.5 else 1) * (1 - sum(p^2))))
        }, numeric(2L))
    }
    fit <- .brier_fit(st, inp$k, estimand, method, alpha, ha, boot, g, inp$n,
                      .data_hash(inp$n, inp$k), if (ncol(inp$P) == 2L) 1 else 2)
    fit$.kind    <- "class"
    fit$.n_class <- stats::setNames(st$nk, inp$classes)
    if (!is.null(g)) { fit$.cluster <- id;  fit$.n_cluster <- max(g) }
    .post_process_fit(fit, test_assumptions_arg = test_assumptions, raw_data = NULL,
                      alpha_asm = alpha_assumptions)
}


#' Brier score and skill score for survival predictions at one time
#'
#' The Brier score of Graf et al. (1999): each person's predicted chance of being
#' event-free at time \code{at} against whether they were. People censored before then
#' are allowed for by weighting the others. The skill score compares it with giving
#' everyone the Kaplan-Meier estimate at \code{at}; Graf et al. call it \eqn{R^2}, and it
#' is also known as the index of prediction accuracy.
#'
#' Censoring must be unrelated to both survival and the predictors. When it depends on
#' the predictors the result is biased (Gerds and Schumacher 2006). Choose \code{at} where
#' many people are still followed; Graf et al. suggest the median follow-up. If the
#' predictions come from a model fitted to the same data, the result is too good.
#'
#' @param time Follow-up time.
#' @param status 1 or TRUE for an event, 0 or FALSE for censored.
#' @param surv Predicted probability of being event-free at time \code{at}. For a
#'   predicted risk, give 1 minus the risk.
#' @param at The time the predictions are for.
#' @param data Optional data frame; then \code{time}, \code{status} and \code{surv} are
#'   column names.
#' @param estimand,alpha,ha,n_boot,test_assumptions,alpha_assumptions As for
#'   \code{\link{corr_brier}}.
#' @param method \code{"jackknife"} leaves out one person at a time, \code{"delta"} is the
#'   formula, \code{"bootstrap"} resamples people. All allow for the estimated censoring
#'   weights and reference. \code{"auto"} is the jackknife up to 500 people and the
#'   formula above that, where they agree and the formula is faster.
#' @return corr_fit with measure = "brier". The p-value tests skill = 0.
#' @references
#' Graf E, Schmoor C, Sauerbrei W, Schumacher M. Assessment and comparison of prognostic
#' classification schemes for survival data. Stat Med. 1999;18(17-18):2529-2545.
#'
#' Gerds TA, Schumacher M. Consistent estimation of the expected Brier score in general
#' survival models with right-censored event times. Biom J. 2006;48(6):1029-1040.
#' @export
corr_brier_surv <- function(time, status, surv, at, data = NULL,
                            estimand = c("skill", "score"), alpha = 0.05,
                            ha = c("two-sided", "greater", "less"),
                            method = c("auto", "jackknife", "delta", "bootstrap"),
                            n_boot = 500L,
                            test_assumptions = FALSE, alpha_assumptions = 0.05) {
    fn <- "corr_brier_surv(): "
    ha <- match.arg(ha);  method <- match.arg(method);  estimand <- match.arg(estimand)
    if (missing(at) || !is.numeric(at) || length(at) != 1L || !isTRUE(at > 0))
        stop(fn, "at must be one positive time, the time the predictions are for.",
             call. = FALSE)
    if (!is.null(data)) {
        pick <- function(v, what) {
            if (!is.character(v) || length(v) != 1L || is.null(data[[v]]))
                stop(fn, "with data=, ", what, " must be the name of a column.",
                     call. = FALSE)
            data[[v]]
        }
        time <- pick(time, "time");  status <- pick(status, "status")
        surv <- pick(surv, "surv")
    }
    if (!is.numeric(time) || !is.numeric(surv))
        stop(fn, "time and surv must be numeric.", call. = FALSE)
    if (length(time) != length(status) || length(time) != length(surv))
        stop(fn, "time, status and surv must have the same length.", call. = FALSE)
    if (!all(status %in% c(0, 1, NA)))
        stop(fn, "status must be 1 (event) or 0 (censored). Competing events are not ",
             "supported.", call. = FALSE)
    keep <- !is.na(time) & !is.na(status) & !is.na(surv)
    if (any(!keep))
        warning(fn, sum(!keep), " people with missing values removed.", call. = FALSE)
    time <- time[keep];  event <- as.logical(status[keep]);  surv <- surv[keep]
    if (any(surv < 0 | surv > 1))
        stop(fn, "surv must be probabilities, between 0 and 1.", call. = FALSE)
    n <- length(time)
    if (!any(event & time <= at) || !any(time > at | (time == at & !event)))
        stop(fn, "there must be events by time ", at, " and people followed to it.",
             call. = FALSE)
    if (method == "auto") method <- if (n <= 500L) "jackknife" else "delta"

    one <- function(i) .brier_surv(time[i], event[i], surv[i], at)[c("B", "R")]
    lg  <- function(i) { z <- one(i);  suppressWarnings(log(c(z$B, z$R))) }
    st  <- .brier_surv(time, event, surv, at)
    if (method == "jackknife") {
        l <- vapply(seq_len(n), function(i) lg(-i), numeric(2L))
        st$Bl <- exp(l[1L, ]);  st$Rl <- exp(l[2L, ])
    }
    if (sum(st$k == 2L) < 4L)
        warning(fn, "only ", sum(st$k == 2L), " events by time ", at, ". The interval may ",
                "be off.", call. = FALSE)
    boot <- if (method == "bootstrap") vapply(seq_len(n_boot), function(i) {
        j <- sample.int(n, replace = TRUE)
        if (!any(event[j] & time[j] <= at) || !any(time[j] >= at)) c(NA, NA) else lg(j)
    }, numeric(2L))
    fit <- .brier_fit(st, st$k, estimand, method, alpha, ha, boot, NULL, n,
                      .data_hash(n, rank(time, ties.method = "first")), 1)
    fit$.kind  <- "survival"
    fit$.at    <- at
    fit$.n_ev  <- sum(st$k == 2L)
    fit$.n_cens_early <- st$cens_early
    fit$.km    <- st$S
    .post_process_fit(fit, test_assumptions_arg = test_assumptions, raw_data = NULL,
                      alpha_asm = alpha_assumptions)
}


#' Test of a Brier fit. null = NULL tests skill = 0, whichever estimand was fitted.
#' @noRd
.test_brier <- function(x, null, ha) {
    b <- x$.brier
    if (is.null(null) || x$.estimand == "skill") {
        null <- null %||% 0
        if (null >= 1) stop("test(): null must be below 1 for a skill score.", call. = FALSE)
        z  <- (log(1 - null) - log(1 - b$skill)) / b$log_se;  df <- b$df
        se <- b$log_se;  sc <- "log(1 - skill)";  what <- "skill"
    } else {
        if (null <= 0) stop("test(): null must be above 0 for a Brier score.", call. = FALSE)
        z  <- (log(x$.estimate) - log(null)) / x$.z_se;  df <- x$.t_df %||% Inf
        se <- x$.z_se;  sc <- "log";  what <- "score"
    }
    df <- df %||% Inf
    structure(list(
        estimate = if (what == "skill") b$skill else x$.estimate, null = null,
        statistic = z, se = se, scale = sc,
        p_value = switch(ha, "two-sided" = 2 * stats::pt(-abs(z), df),
                         "greater" = stats::pt(-z, df), "less" = stats::pt(z, df)),
        ha = ha, measure = "brier", estimand = what, method = x$.method, n = x$.n,
        n_eff = x$.n_eff, df = if (is.finite(df)) df
    ), class = "corr_test")
}

#' Paired compare: the same subjects and outcomes, two sets of predictions
#' @noRd
.paired_brier <- function(fit1, fit2, alpha, ha) {
    if (!identical(fit1$.class_idx, fit2$.class_idx) ||
        !identical(fit1$.cluster, fit2$.cluster) || fit1$.n != fit2$.n)
        stop("paired brier: the fits have different records, or records in a different ",
             "order, or only one has id.", call. = FALSE)
    d  <- fit1$.h1_A - fit2$.h1_A
    g  <- if (!is.null(fit1$.cluster)) match(fit1$.cluster, unique(fit1$.cluster))
    n  <- fit1$.n
    SE <- if (is.null(g)) sqrt(sum(d^2)) else {
        I <- max(g);  sqrt(I / (I - 1) * (n - 1) / n * sum(rowsum(d, g)[, 1L]^2)) }
    .paired_influence(fit1, fit2, alpha, ha, "brier_influence_paired",
                      df = .brier_df(d, fit1$.class_idx, g) %||% Inf, SE = SE)
}

.register_paired_hawkins("brier", ".paired_brier")


## == Print and planning ========================================================

{
    .print_corr_fit_pre_brier <- print.corr_fit

    #' @export
    print.corr_fit <- function(x, digits = 3, ...) {
        if (!isTRUE(x$.measure == "brier"))
            return(.print_corr_fit_pre_brier(x, digits = digits, ...))
        b <- x$.brier;  sv <- x$.kind == "survival"
        cat(sprintf("Correlation fit: %s%s  \u00b7  %s SE\n",
                    if (x$.estimand == "skill") "Brier skill score" else "Brier score",
                    if (sv) sprintf(", event-free at time %g", x$.at) else "",
                    if (x$.method == "delta") "formula" else x$.method))
        if (sv)
            cat(sprintf("  n = %d  (%d events by then, %d censored earlier)\n\n", x$.n,
                        x$.n_ev, x$.n_cens_early))
        else
            cat(sprintf("  n = %d  (%s)\n\n", x$.n,
                        paste0(names(x$.n_class), ": ", x$.n_class, collapse = ", ")))
        if (!is.null(x$.cluster))
            cat(sprintf("  Records from %d people; the SE allows for repeats\n\n",
                        x$.n_cluster))
        cat(sprintf("  Estimate : %.*f\n", digits, x$.estimate))
        if (!is.na(x$.ci_lower))
            cat(sprintf("  %d%% CI   : [%.*f, %.*f]\n",
                        as.integer(round((1 - x$.alpha) * 100)),
                        digits, x$.ci_lower, digits, x$.ci_upper))
        if (!is.na(x$.se)) cat(sprintf("  SE       : %.*f\n", digits, x$.se))
        if (!is.null(x$.t_df)) cat(sprintf("  t cutoff : df = %.1f\n", x$.t_df))
        if (!is.na(x$.p_value))
            cat(sprintf("  p-value  : %s  (H\u2080: skill = 0)\n",
                        formatC(x$.p_value, format = "g", digits = digits + 1L)))
        cat(sprintf("\n  Brier score : %.*f   (0 to %g, lower is better)\n", digits,
                    b$score, b$max))
        cat(sprintf("  Reference   : %.*f   (%s for everyone)\n", digits, b$reference,
                    if (sv) sprintf("Kaplan-Meier, %.*f,", digits, x$.km)
                    else "the class frequencies"))
        cat(sprintf("  Skill score : %.*f   (0 = no better than the reference, 1 = perfect)\n",
                    digits, b$skill))
        invisible(x)
    }
}

{
    .power_corr_fit_pre_brier <- power.corr_fit
    .size_corr_fit_pre_brier  <- size.corr_fit

    #' @noRd
    power.corr_fit <- function(x, ...) {
        if (isTRUE(x$.measure == "brier"))
            stop("power(): there is no planning formula for the Brier score yet.",
                 call. = FALSE)
        .power_corr_fit_pre_brier(x, ...)
    }

    #' @noRd
    size.corr_fit <- function(x, ...) {
        if (isTRUE(x$.measure == "brier"))
            stop("size(): there is no planning formula for the Brier score yet.",
                 call. = FALSE)
        .size_corr_fit_pre_brier(x, ...)
    }
}

## == End of 07_corrInfer_brier.R ==============================================
