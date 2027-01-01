# Title:  corrInfer \u2014 AUC for classification
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# -----------------------------------------------------------------------------
#
# AUC = P(score of a case > score of a control) + P(tie)/2 = U/(n1 n0)
#
# [0.32.7] B-103. Moved here from 07_corrInfer_survival.R. Until 0.32.6 the call
# was corr_auc(time, status, risk), and time was never used in the estimate.
# corr_auc(score, label) says what it is. The old form is gone, by decision.
#
# Contents
#   .parse_auc()         score and label to cases and controls
#   .auc_delong_stats()  AUC, DeLong SE, per-subject components
#   .parse_hand_till()   score and label for three or more classes
#   .hand_till_stats()   Hand-Till M, SE, per-subject influence
#   .hum_stats()         hypervolume under the ROC manifold, SE, influence
#   corr_auc()
#   .ovr_stats()         one-vs-rest averages, influence, chance value
#   .corr_auc_ovr()      fit for the one-vs-rest averages
#   .corr_auc_within()   each person's own AUC, averaged
#   .paired_auc()        paired compare()
#   planning             power() and size() against a null of 0.5
# -----------------------------------------------------------------------------


#' Sort scores into cases and controls
#'
#' Which class is the case is never guessed from alphabetical order:
#'   logical                TRUE
#'   numeric                the larger of the two values
#'   factor                 the second level
#'   character              `positive` is required
#' @noRd
.parse_auc <- function(score, label, data = NULL, positive = NULL) {
    if (!is.null(data)) {
        if (!is.data.frame(data))
            stop("corr_auc(): 'data' must be a data frame. Since 0.32.7 the call is ",
                 "corr_auc(score, label); time is no longer an argument.",
                 call. = FALSE)
        pick <- function(v, what) {
            if (!is.character(v) || length(v) != 1L || is.null(data[[v]]))
                stop("corr_auc(): with data=, ", what, " must be the name of a column.",
                     call. = FALSE)
            data[[v]]
        }
        score <- pick(score, "score");  label <- pick(label, "label")
    }
    if (!is.numeric(score) && !is.ordered(score))
        stop("corr_auc(): score must be numeric or an ordered factor.", call. = FALSE)
    score <- as.numeric(score)
    if (length(score) != length(label))
        stop("corr_auc(): score and label must have the same length.", call. = FALSE)

    ok <- !is.na(score) & !is.na(label)
    if (any(!ok))
        warning("corr_auc(): ", sum(!ok), " observations with a missing score or ",
                "label removed.", call. = FALSE)
    score <- score[ok];  label <- label[ok]

    vals <- if (is.factor(label)) levels(droplevels(label)) else sort(unique(label))
    if (length(vals) > 2L)
        stop("corr_auc(): label has ", length(vals), " classes, and AUC needs two. ",
             "For all classes at once use estimand = \"Hand-Till\" with score_type.",
             call. = FALSE)
    if (length(vals) < 2L)
        stop("corr_auc(): label has only one class.", call. = FALSE)

    if (is.null(positive)) {
        if (is.character(label))
            stop("corr_auc(): say which label is the case, for example positive = \"",
                 vals[2L], "\".", call. = FALSE)
        positive <- vals[2L]
    } else if (length(positive) != 1L || !as.character(positive) %in% as.character(vals))
        stop("corr_auc(): positive must be one of the two labels: ",
             paste(vals, collapse = ", "), ".", call. = FALSE)

    case <- as.character(label) == as.character(positive)
    list(score = score, case = case, n = length(score), keep = ok,
         positive = as.character(positive),
         negative = setdiff(as.character(vals), as.character(positive)),
         data_hash = .data_hash(length(score), case))
}


#' AUC, DeLong SE and per-subject components
#'
#' DeLong, E. R., DeLong, D. M., & Clarke-Pearson, D. L. (1988). Comparing the
#' areas under two or more correlated receiver operating characteristic curves:
#' a nonparametric approach. Biometrics, 44(3), 837-845.
#'
#' Each component is a difference of midranks, so the cost is that of a sort. A
#' tied pair counts 1/2.
#' @return list(AUC, n1, n0, V1, V0, se)
#' @noRd
.auc_delong_stats <- function(score, case) {
    n1 <- sum(case);  n0 <- sum(!case)
    if (n1 == 0L || n0 == 0L)
        return(list(AUC = NA_real_, n1 = n1, n0 = n0, V1 = NULL, V0 = NULL,
                    se = NA_real_))
    r  <- rank(score)
    V1 <- (r[case] - rank(score[case])) / n0         # share of controls below
    V0 <- 1 - (r[!case] - rank(score[!case])) / n1   # share of cases above
    list(AUC = mean(V1), n1 = n1, n0 = n0, V1 = V1, V0 = V0,
         se = if (n1 > 1L && n0 > 1L) sqrt(stats::var(V1)/n1 + stats::var(V0)/n0)
              else NA_real_)
}


## == Hand-Till M ==============================================================
##
## [0.32.10] B-99, B-105. The average of the pairwise AUCs, each pair of classes
## weighted equally, so class sizes do not enter the estimand:
##
##     M = 2/(K(K-1)) * sum over k < l of A(k, l)
##
## Hand, D. J., & Till, R. J. (2001). A simple generalisation of the area under
## the ROC curve for multiple class classification problems. Machine Learning,
## 45(2), 171-186.
##
## Two kinds of score give two different estimands, and the caller must say which:
##   "class"   one score per class, e.g. predicted probabilities. This is Hand &
##             Till's own setting. A(k, l) = [A(k|l) + A(l|k)]/2, where A(k|l)
##             uses the class-k score to separate class k from class l.
##   "shared"  one score for everyone and classes in order. A(k, l) is the chance
##             that a subject of the higher class has the higher score.
##
## Hand & Till give no SE and recommend the bootstrap. The SE here is ours. M is
## a linear combination of two-sample U-statistics, so each subject's influence
## is the matching combination of its DeLong components, summed over every pair
## its class belongs to. Dropping the covariance between pairs would make the SE
## about 10% too small (A-35).
##
## [0.32.11] B-131. Intervals and p-values use a t cutoff with Satterthwaite
## degrees of freedom, because the SE rests on one variance per class and a small
## class estimates its own badly. A normal cutoff covered .81-.94 with 3 subjects
## in the smallest class and .91-.94 with 6 (sizes 42/12/6). With two classes M is
## the ordinary AUC and follows the AUC's rule, in .uses_t().

#' Does an AUC or a Hand-Till M use a t cutoff?
#'
#' [0.32.12] B-133. With three or more classes, always. With two, when one group
#' is at least 3 times the other. Chosen from a grid of 756 cells: a normal cutoff
#' is too narrow when groups are unequal, and t is too wide when both are small
#' and equal. The rule is the same for DeLong and bootstrap SEs, whose coverage
#' agreed closely.
#' @param nk Class sizes
#' @noRd
.uses_t <- function(nk) length(nk) > 2L || max(nk) >= 3 * min(nk)

#' Satterthwaite degrees of freedom from influence values and their classes
#'
#' With v_k the part of the variance that comes from class k,
#' df = (sum v_k)^2 / sum(v_k^2 / (n_k - 1)).
#' @noRd
.class_df <- function(psi, k) {
    v  <- tapply(psi^2, k, sum);  nk <- tapply(psi, k, length)
    if (!isTRUE(sum(v) > 0)) return(NA_real_)
    sum(v)^2 / sum(v^2 / (nk - 1))
}

#' Parse score and label for Hand-Till M
#' @return list(S, k, classes, n, type, data_hash). S is a matrix with one column
#'   per class ("class") or one column ("shared"); k is the class index.
#' @noRd
.parse_hand_till <- function(score, label, data = NULL, score_type) {
    if (!is.null(data)) {
        if (!is.data.frame(data))
            stop("corr_auc(): 'data' must be a data frame.", call. = FALSE)
        if (!is.character(label) || length(label) != 1L || is.null(data[[label]]))
            stop("corr_auc(): with data=, label must be the name of a column.",
                 call. = FALSE)
        if (!is.character(score) || !all(score %in% names(data)))
            stop("corr_auc(): with data=, score must hold column names.", call. = FALSE)
        cols  <- score
        score <- if (score_type == "class")
                     stats::setNames(data[cols], names(cols) %||% cols)
                 else if (length(cols) == 1L) data[[cols]] else data[cols]
        label <- data[[label]]
    }

    if (score_type == "shared") {
        if (is.data.frame(score) || NCOL(score) != 1L)
            stop("corr_auc(): score_type = \"shared\" needs one score per subject. ",
                 "For one score per class use score_type = \"class\".", call. = FALSE)
        if (!is.numeric(score) && !is.ordered(score))
            stop("corr_auc(): score must be numeric or an ordered factor.", call. = FALSE)
        if (is.character(label))
            stop("corr_auc(): a shared score needs ordered classes. Make label a ",
                 "factor with its levels from lowest to highest.", call. = FALSE)
        S <- matrix(as.numeric(score), ncol = 1L)
    } else {
        if (!is.matrix(score) && !is.data.frame(score))
            stop("corr_auc(): score_type = \"class\" needs a matrix or data frame ",
                 "with one column per class.", call. = FALSE)
        S <- as.matrix(score)
        if (!is.numeric(S))
            stop("corr_auc(): the class scores must be numeric.", call. = FALSE)
        if (is.null(colnames(S)) || anyDuplicated(colnames(S)))
            stop("corr_auc(): name each score column after its class.", call. = FALSE)
    }
    if (nrow(S) != length(label))
        stop("corr_auc(): score and label must have the same number of subjects.",
             call. = FALSE)

    ok <- !is.na(label) & stats::complete.cases(S)
    if (any(!ok))
        warning("corr_auc(): ", sum(!ok), " observations with a missing score or ",
                "label removed.", call. = FALSE)
    S <- S[ok, , drop = FALSE];  label <- label[ok]
    classes <- as.character(if (is.factor(label)) levels(droplevels(label))
                            else sort(unique(label)))
    if (length(classes) < 2L)
        stop("corr_auc(): label has only one class.", call. = FALSE)

    if (score_type == "class") {
        miss <- setdiff(classes, colnames(S))
        if (length(miss))
            stop("corr_auc(): no score column for class ", paste(miss, collapse = ", "),
                 ". Columns: ", paste(colnames(S), collapse = ", "), ".", call. = FALSE)
        extra <- setdiff(colnames(S), classes)
        if (length(extra))
            warning("corr_auc(): no subjects in class ", paste(extra, collapse = ", "),
                    "; M averages over the other classes only.", call. = FALSE)
        S <- S[, classes, drop = FALSE]
    }
    k <- match(as.character(label), classes)
    list(S = S, k = k, classes = classes, n = length(k), type = score_type, keep = ok,
         data_hash = .data_hash(length(k), k))
}


#' Hand-Till M, its SE, the pairwise AUCs and per-subject influence values
#'
#' psi is scaled so that SE(M) = sqrt(sum(psi^2)); with two classes this is
#' DeLong's SE.
#' @noRd
.hand_till_stats <- function(S, k, K) {
    nk <- tabulate(k, K)
    if (any(nk == 0L)) return(list(M = NA_real_, se = NA_real_))
    w <- 2 / (K * (K - 1))
    h <- numeric(length(k));  A <- matrix(NA_real_, K, K)
    for (a in seq_len(K - 1L)) for (b in (a + 1L):K) {
        i <- which(k == a | k == b);  hi <- k[i] == b
        if (ncol(S) == 1L) {
            st <- .auc_delong_stats(S[i, 1L], hi)
            up <- st$V1;  dn <- st$V0
        } else {
            sb <- .auc_delong_stats(S[i, b], hi)     # A(b|a): b above a on score b
            sa <- .auc_delong_stats(S[i, a], !hi)    # A(a|b): a above b on score a
            up <- (sb$V1 + sa$V0) / 2                # subjects of class b
            dn <- (sb$V0 + sa$V1) / 2                # subjects of class a
        }
        h[i[hi]]  <- h[i[hi]]  + w * up
        h[i[!hi]] <- h[i[!hi]] + w * dn
        A[a, b] <- A[b, a] <- mean(up)
    }
    M   <- w * sum(A[upper.tri(A)])
    psi <- if (all(nk > 1L))
               (h - (rowsum(h, k)[, 1L] / nk)[k]) / sqrt(nk * (nk - 1))[k] else NULL
    list(M = M, se = if (is.null(psi)) NA_real_ else sqrt(sum(psi^2)),
         psi = psi, A = A, nk = nk)
}


## == Several records per person ===============================================
##
## [0.32.14] B-138. The estimate pools all records. The SE sums each person's
## influence values within each class before squaring, and adds the covariance
## between classes for a person with records in more than one. With two classes
## this is equation (4) of
##
## Obuchowski, N. A. (1997). Nonparametric analysis of clustered ROC curve data.
## Biometrics, 53(2), 567-578.
##
## and applied to psi1 - psi2 it is her equation (6) for two scores on the same
## people. The extension to Hand-Till and HUM is ours: both are sums of
## per-record influence values, one class at a time, just as the AUC is.

#' SE and degrees of freedom when records are grouped by person
#'
#' df is Satterthwaite's over the classes, with people as the units, and at most
#' the number of people less one.
#' @param psi Influence values with SE = sqrt(sum(psi^2)) for independent records.
#' @param id  Person, coded 1..I.
#' @noRd
.cluster_se <- function(psi, k, id) {
    K  <- max(k);  I <- max(id);  nk <- tabulate(k, K)
    e  <- psi * sqrt((nk - 1) / nk)[k]              # (h - M) / n_k
    E  <- matrix(0, I, K)
    s  <- rowsum(e, id + I * (k - 1L))
    E[as.integer(rownames(s))] <- s                 # person by class
    Ik <- tabulate((unique(id + I * (k - 1L)) - 1L) %/% I + 1L, K)
    if (any(Ik < 2L)) return(list(se = NA_real_, df = NULL, Ik = Ik))
    v  <- Ik / (Ik - 1) * colSums(E^2)
    V  <- sum(v) + I / (I - 1) * (sum(rowSums(E)^2) - sum(E^2))
    list(se = sqrt(max(0, V)), Ik = Ik,
         df = if (sum(v) > 0) min(sum(v)^2 / sum(v^2 / (Ik - 1)), I - 1))
}


## == HUM =====================================================================
##
## [0.32.13] B-99, B-24. The chance that one subject drawn from each class is
## ranked in the right order by one shared score:
##
##     HUM = P(S_1 < S_2 < ... < S_K)
##
## Nakas, C. T., & Yiannoutsos, C. T. (2004). Ordered multiple-class ROC analysis
## with continuous measurements. Statistics in Medicine, 23(22), 3437-3449.
##
## Chance is 1/K!, not 1/2, so HUMs with different numbers of classes cannot be
## compared. With two classes HUM is the AUC. Class sizes do not enter it.
##
## Ties (their p. 3440, three classes): a tied pair counts 1/2 and a three-way tie
## 1/6. That is the chance of the right order when ties are broken at random, so
## a run of m tied classes counts 1/m!, which is the rule used here for any K.
##
## The SE uses each subject's projection, as for the AUC. Their appendix sums over
## all K-tuples; here two chains over the distinct scores give the same estimate
## and projections in time proportional to K^2 times the number of distinct scores.

#' HUM, its SE and per-subject influence values
#'
#' A[, j + 1] is the chance that one draw from each of classes 1..j is in order
#' with none above the current score; B[, j] the same for classes j..K with none
#' below it. A run of classes tied at the current score is added in one step.
#' psi is scaled so that SE = sqrt(sum(psi^2)).
#' @noRd
.hum_stats <- function(s, k, K) {
    nk <- tabulate(k, K)
    if (any(nk == 0L)) return(list(M = NA_real_, se = NA_real_))
    u <- sort(unique(s));  v <- match(s, u);  D <- length(u)
    p <- matrix(tabulate(v + (k - 1L) * D, D * K), D, K) / rep(nk, each = D)

    below <- function(x) c(0, x[-D])               # value at the next score down
    above <- function(x) c(x[-1L], 0)              # value at the next score up
    Ab <- cbind(1, matrix(0, D, K))                # A just below each score
    Ba <- cbind(matrix(0, D, K), 1)                # B just above each score
    M  <- NA_real_
    for (j in seq_len(K)) {
        run <- 1;  add <- 0
        for (i in j:1L) { run <- run * p[, i];  add <- add + Ab[, i] * run / factorial(j - i + 1L) }
        A <- cumsum(add);  Ab[, j + 1L] <- below(A)
        if (j == K) M <- A[D]
    }
    for (j in K:1L) {
        run <- 1;  add <- 0
        for (m in j:K) { run <- run * p[, m];  add <- add + run * Ba[, m + 1L] / factorial(m - j + 1L) }
        Ba[, j] <- above(rev(cumsum(rev(add))))
    }
    # Projection: fix one class-k subject at each score, average over the others.
    H <- matrix(0, D, K)
    for (a in seq_len(K)) for (b in a:K) for (c in a:b) {
        r <- 1
        for (o in setdiff(a:b, c)) r <- r * p[, o]
        H[, c] <- H[, c] + Ab[, a] * r * Ba[, b + 1L] / factorial(b - a + 1L)
    }
    h   <- H[cbind(v, k)]
    psi <- if (all(nk > 1L)) (h - M) / sqrt(nk * (nk - 1))[k] else NULL
    list(M = M, se = if (is.null(psi)) NA_real_ else sqrt(sum(psi^2)),
         psi = psi, h = h, nk = nk)
}


#' Area under the ROC curve, for two classes or for several
#'
#' The probability that a randomly chosen case scores higher than a randomly
#' chosen control, counting a tie as one half. No discrimination is 0.5.
#'
#' With three or more classes, \code{estimand = "Hand-Till"} averages the AUCs of
#' all pairs of classes, each pair counting equally (Hand & Till 2001). No
#' discrimination is again 0.5. Say with \code{score_type} which score you have:
#' the two kinds measure different things and are not comparable.
#'
#' \code{estimand = "HUM"} is the chance that one subject from each class is
#' ranked in the right order by a single score (Nakas & Yiannoutsos 2004). Use it
#' for ordered classes, such as disease stages. No discrimination is 1/K!, for
#' example 0.167 for three classes and 0.042 for four, so compare HUMs only when
#' the number of classes is the same. The label must give the classes in order.
#' It uses a t cutoff at every size. In simulation a 95\% interval covered 93-98\%
#' with at least 10 subjects in the smallest class, and as little as 80\% with 5.
#'
#' For a time-to-event outcome with censoring use \code{\link{corr_harrell}} or
#' \code{\link{corr_uno}}.
#'
#' The interval and p-value use a t distribution with Satterthwaite degrees of
#' freedom for Hand-Till with three or more classes, and for two classes when one
#' group is at least 3 times the other; otherwise the normal. This holds for
#' DeLong and bootstrap SEs. Intervals can still be too narrow with fewer than 5
#' subjects in a class (Hand-Till warns), and for an AUC near 0.9 when the smaller
#' group's scores are also the more variable.
#'
#' With several records per person, give \code{id}. The estimate is the same and
#' still counts every record equally, so people with more records count more. The
#' SE, interval and p-value then allow for the repeats (Obuchowski 1997), and the
#' cutoff is always t. The outcome may be fixed for a person or change between
#' records. Without \code{id} the interval is too narrow: in simulation, with 1 to
#' 5 records each, a 95\% interval covered as little as 69\%, against 91-96\% with
#' \code{id}. When the outcome changes within a person, the AUC still mostly
#' compares different people. It does not say how well the score follows changes
#' within one person.
#'
#' If the score was fitted to these same subjects, neither the AUC nor its SE
#' allows for that fitting. Score new subjects, or cross-validate.
#'
#' @param score Numeric score (or ordered factor), higher meaning more likely to
#'   be a case. A column name when \code{data} is given. For Hand-Till with
#'   \code{score_type = "class"}: a matrix or data frame with one column per
#'   class, named after the classes; with \code{data}, the column names, named by
#'   class where they differ, as in \code{c(CN = "p_cn", AD = "p_ad")}.
#' @param label Outcome: 0/1 or any two numbers, logical, factor, or character.
#'   A column name when \code{data} is given. For a shared score with several
#'   classes, numbers or a factor with its levels from lowest to highest.
#' @param data  Optional data frame.
#' @param positive Which label is the case. Default: \code{TRUE}, the larger
#'   number, or the second factor level. Required for character labels.
#' @param estimand \code{"AUC"} for two classes; \code{"Hand-Till"} or
#'   \code{"HUM"} for two or more. \code{"within"} is for two classes and people
#'   with several records: each person's own AUC, averaged over the people who have
#'   records in both classes. It asks whether the score rises when a given person is a
#'   case, where \code{"AUC"} with \code{id} asks whether it separates case records
#'   from control records across people. The two can differ a lot. Michael H, Tian L.
#'   The population and personalized areas under the receiver operating characteristic
#'   curve. Statistica Sinica (preprint). doi:10.5705/ss.202024.0100.
#'
#'   One-vs-rest averages, for one score per class. Each class is set against all the
#'   others: \code{"macro-OVR"} averages the K AUCs equally, \code{"weighted-OVR"} by
#'   class frequency, and \code{"micro-OVR"} pools every score of every subject into one
#'   AUC. They match scikit-learn's \code{roc_auc_score}. All three depend on how common
#'   the classes are in the sample, so they do not carry over to a cohort with a
#'   different mix; \code{"Hand-Till"} does. For \code{"micro-OVR"} the value expected
#'   from uninformative scores is not 0.5 when classes are unequal. It is estimated,
#'   shown, and used for the p-value.
#' @param score_type Required for Hand-Till. \code{"class"}: one score per class,
#'   such as predicted probabilities. \code{"shared"}: one score for everyone, with
#'   the classes in order.
#' @param id Person each record belongs to, when people have several records: a
#'   vector, or a column name when \code{data} is given. Must have no missing values.
#' @param alpha Significance level.
#' @param method \code{"DeLong"} (what \code{"auto"} uses; \code{"delta"} is the
#'   same thing) or \code{"bootstrap"}, which resamples subjects (whole people when
#'   \code{id} is given).
#' @param n_boot Number of bootstrap resamples.
#' @param ha Direction of the alternative to AUC = 0.5.
#' @param test_assumptions,alpha_assumptions As for the other fitting functions.
#' @return corr_fit with measure = "auc_delong". The interval is built on the
#'   logit scale; the p-value tests AUC = 0.5.
#' @export
corr_auc <- function(score, label, data = NULL, positive = NULL,
                     estimand = c("AUC", "Hand-Till", "HUM", "within",
                                  "macro-OVR", "weighted-OVR", "micro-OVR"),
                     alpha = 0.05,
                     method = c("auto", "DeLong", "delta", "bootstrap"),
                     n_boot = 500L,
                     ha = c("two-sided", "greater", "less"),
                     test_assumptions = FALSE, alpha_assumptions = 0.05,
                     score_type = NULL, id = NULL) {
    if (!is.null(id)) {
        if (!is.null(data)) {
            if (!is.character(id) || length(id) != 1L || is.null(data[[id]]))
                stop("corr_auc(): with data=, id must be the name of a column.",
                     call. = FALSE)
            id <- data[[id]]
        }
        if (anyNA(id)) stop("corr_auc(): id has missing values.", call. = FALSE)
    }
    ha       <- match.arg(ha)
    method   <- match.arg(method)
    estimand <- match.arg(estimand)
    if (method %in% c("auto", "delta")) method <- "DeLong"

    if (estimand == "within") {
        if (!is.null(score_type))
            stop("corr_auc(): score_type applies to estimand = \"Hand-Till\" only.",
                 call. = FALSE)
        if (is.null(id))
            stop("corr_auc(): estimand = \"within\" compares a person's own records, ",
                 "so it needs id.", call. = FALSE)
        fit <- .corr_auc_within(score, label, data, positive, alpha, method, n_boot,
                                ha, id)
        return(.post_process_fit(fit, test_assumptions_arg = test_assumptions,
                                 raw_data = NULL, alpha_asm = alpha_assumptions))
    }

    if (endsWith(estimand, "-OVR")) {
        if (!identical(score_type %||% "class", "class"))
            stop("corr_auc(): one-vs-rest needs one score per class. With one shared ",
                 "score, a middle class has no direction against the rest. Use ",
                 "\"HUM\" or \"Hand-Till\".", call. = FALSE)
        if (!is.null(positive))
            stop("corr_auc(): positive applies to two-class AUC only.", call. = FALSE)
        fit <- .corr_auc_ovr(score, label, data, sub("-OVR", "", estimand), alpha,
                             method, n_boot, ha, id)
        return(.post_process_fit(fit, test_assumptions_arg = test_assumptions,
                                 raw_data = NULL, alpha_asm = alpha_assumptions))
    }

    multi <- estimand != "AUC"
    hum   <- estimand == "HUM"
    null  <- 0.5
    t_df  <- NULL                 # NULL means a normal cutoff
    if (hum) {
        if (!is.null(score_type) && !identical(score_type, "shared"))
            stop("corr_auc(): HUM is built for one shared score and ordered classes ",
                 "only. For one score per class use estimand = \"Hand-Till\".",
                 call. = FALSE)
        if (!is.null(positive))
            stop("corr_auc(): positive applies to two-class AUC only.", call. = FALSE)
        inp    <- .parse_hand_till(score, label, data, "shared")
        K      <- length(inp$classes)
        null   <- 1 / factorial(K)
        st     <- .hum_stats(inp$S[, 1L], inp$k, K)
        st$A   <- .hand_till_stats(inp$S, inp$k, K)$A
        AUC    <- st$M
        psi    <- st$psi;  nk <- st$nk;  k <- inp$k
        if (is.null(id) && K > 2L && min(nk) < 10L)
            warning("corr_auc(): the smallest class has ", min(nk), " subjects. ",
                    "The interval may be too narrow: in simulation a 95% interval ",
                    "covered as little as 80% with 5 subjects in the smallest class.",
                    call. = FALSE)
        refit  <- function(i) .hum_stats(inp$S[i, 1L], inp$k[i], K)$M
    } else if (multi) {
        if (!isTRUE(score_type %in% c("shared", "class")))
            stop("corr_auc(): Hand-Till needs score_type. Use \"class\" for one score ",
                 "per class (such as predicted probabilities), or \"shared\" for one ",
                 "score and ordered classes.", call. = FALSE)
        if (!is.null(positive))
            stop("corr_auc(): positive applies to two-class AUC only.", call. = FALSE)
        inp    <- .parse_hand_till(score, label, data, score_type)
        K      <- length(inp$classes)
        st     <- .hand_till_stats(inp$S, inp$k, K)
        AUC    <- st$M
        psi  <- st$psi;  nk <- st$nk
        k    <- inp$k
        if (is.null(id) && K > 2L && min(nk) < 5L)
            warning("corr_auc(): the smallest class has ", min(st$nk), " subjects. ",
                    "The interval may be too narrow: in simulation a 95% interval ",
                    "covered 86-96% with 3 subjects in the smallest class.",
                    call. = FALSE)
        refit  <- function(i) .hand_till_stats(inp$S[i, , drop = FALSE], inp$k[i], K)$M
    } else {
        if (!is.null(score_type))
            stop("corr_auc(): score_type applies to estimand = \"Hand-Till\" only.",
                 call. = FALSE)
        inp    <- .parse_auc(score, label, data, positive)
        st     <- .auc_delong_stats(inp$score, inp$case)
        AUC    <- st$AUC
        nk     <- c(st$n0, st$n1)
        k      <- inp$case + 1L
        psi    <- if (is.na(st$se)) NULL else {
            p <- numeric(inp$n)
            p[inp$case]  <- (st$V1 - AUC) / sqrt(st$n1 * (st$n1 - 1))
            p[!inp$case] <- (st$V0 - AUC) / sqrt(st$n0 * (st$n0 - 1))
            p
        }
        refit  <- function(i) .auc_delong_stats(inp$score[i], inp$case[i])$AUC
    }
    se <- st$se
    if (!is.null(id)) {
        if (length(id) != length(inp$keep))
            stop("corr_auc(): id must have one value per record.", call. = FALSE)
        id <- as.character(id)[inp$keep]
        if (!anyDuplicated(id)) id <- NULL          # one record each: nothing to do
    }
    cl <- NULL
    if (!is.null(id)) {
        g  <- match(id, unique(id))
        cl <- .cluster_se(psi %||% rep(NA_real_, inp$n), k, g)
        se <- cl$se;  t_df <- cl$df
        if (min(cl$Ik) %in% 2:9)
            warning("corr_auc(): one class has records from only ", min(cl$Ik),
                    " people. Intervals with id were tested with 10 or more, and may ",
                    "be too narrow here.", call. = FALSE)
    } else if (!is.null(psi) && .uses_t(nk)) {
        t_df <- .class_df(psi, k)
        if (is.na(t_df)) t_df <- NULL
    }

    n_boot_valid <- NA_integer_
    if (method == "bootstrap") {
        rows <- if (!is.null(cl)) split(seq_len(inp$n), g)
        draw <- if (is.null(cl)) function() sample.int(inp$n, replace = TRUE)
                else function() unlist(rows[sample.int(length(rows), replace = TRUE)],
                                       use.names = FALSE)
        b <- vapply(seq_len(n_boot), function(i) refit(draw()), numeric(1L))
        b <- b[is.finite(b)]                    # a resample can miss a class
        n_boot_valid <- length(b)
        se <- if (n_boot_valid > 1L) stats::sd(b) else NA_real_
    }

    z_se <- ci_lower <- ci_upper <- p_value <- NA_real_
    if (AUC > 0 && AUC < 1 && isTRUE(se > 0)) {
        z_se <- se / (AUC * (1 - AUC))
        z    <- stats::qlogis(AUC)
        z0   <- z - stats::qlogis(null)
        d    <- t_df %||% Inf     # qt() and pt() with Inf are the normal
        ci   <- stats::plogis(z + c(-1, 1) * stats::qt(1 - alpha/2, d) * z_se)
        ci_lower <- ci[1L];  ci_upper <- ci[2L]
        p_value  <- switch(ha,
            "two-sided" = 2 * stats::pt(-abs(z0) / z_se, d),
            "greater"   = stats::pt(-z0 / z_se, d),
            "less"      = stats::pt(z0 / z_se, d))
    } else if (hum && isTRUE(AUC == 0))
        warning("corr_auc(): no SE or interval. No set of subjects, one from each ",
                "class, is in the right order. Is the class order right?", call. = FALSE)
    else warning("corr_auc(): no SE or interval. The score separates the classes ",
                   "completely, or a class has only one ",
                   if (is.null(cl)) "subject." else "person.", call. = FALSE)

    fit <- new_corr_fit(
        .estimate = AUC, .measure = "auc_delong",
        .estimand = if (hum) "HUM" else if (multi) "Hand-Till M" else "AUC",
        .method = method,
        .n_boot = if (method == "bootstrap") as.integer(n_boot) else NA_integer_,
        .n_boot_valid = as.integer(n_boot_valid),
        .n = inp$n, .n_eff = as.numeric(inp$n), .alpha = alpha,
        .se = se, .z_se = z_se, .z_transform = "logit",
        .p_value = p_value, .ci_lower = ci_lower, .ci_upper = ci_upper,
        # Hand-Till and HUM: influence values with SE = sqrt(sum(psi^2)), in .h1_A alone.
        # Two-class AUC: DeLong components, on the AUC scale. Until 0.32.6 these were on the 2 AUC - 1 scale while
        # the estimate was not, which doubled the SE of every paired comparison.
        .h1_A = if (multi) st$psi else st$V1 - AUC,
        .h1_B = if (multi) NULL else st$V0 - AUC, .h1_C = NULL,
        .data_hash = inp$data_hash)
    fit$.t_df      <- t_df
    fit$.null      <- null
    fit$.class_idx <- k
    if (!is.null(cl)) {
        fit$.cluster   <- id
        fit$.n_cluster <- max(g)
        fit$.psi       <- psi
    }
    if (multi) {
        fit$.score_type <- inp$type
        fit$.n_class    <- stats::setNames(st$nk, inp$classes)
        ab <- which(upper.tri(st$A), arr.ind = TRUE)
        ab <- ab[order(ab[, 1L], ab[, 2L]), , drop = FALSE]
        fit$.pairwise   <- data.frame(class_1 = inp$classes[ab[, 1L]],
                                      class_2 = inp$classes[ab[, 2L]],
                                      AUC = st$A[ab], stringsAsFactors = FALSE)
    } else {
        fit$.r_rb     <- 2 * AUC - 1
        fit$.n1       <- st$n1;         fit$.n0       <- st$n0
        fit$.positive <- inp$positive;  fit$.negative <- inp$negative
    }
    .post_process_fit(fit, test_assumptions_arg = test_assumptions,
                      raw_data = NULL, alpha_asm = alpha_assumptions)
}

#' Within-person AUC: each person's own AUC, averaged over people
#'
#' [0.32.15] B-144. The personalized AUC of Michael and Tian, theta_11: every person
#' with records in both classes counts once, whatever their number of records.
#' @noRd
.corr_auc_within <- function(score, label, data, positive, alpha, method, n_boot, ha,
                             id) {
    inp <- .parse_auc(score, label, data, positive)
    if (length(id) != length(inp$keep))
        stop("corr_auc(): id must have one value per record.", call. = FALSE)
    id   <- as.character(id)[inp$keep]
    g    <- match(id, unique(id))
    rows <- split(seq_len(inp$n), g)
    a    <- vapply(rows, function(i) {
        case <- inp$case[i]
        n1 <- sum(case);  n0 <- length(i) - n1
        if (n1 == 0L || n0 == 0L) return(NA_real_)
        (sum(rank(inp$score[i])[case]) - n1 * (n1 + 1) / 2) / (n1 * n0)
    }, numeric(1L), USE.NAMES = FALSE)
    has  <- !is.na(a)
    I    <- sum(has)
    if (I == 0L)
        stop("corr_auc(): nobody has records in both classes, so there is no ",
             "within-person AUC.", call. = FALSE)
    A    <- mean(a[has])
    psi  <- ifelse(has, a - A, 0) / sqrt(I * max(1, I - 1))
    se   <- if (I > 1L) sqrt(sum(psi^2)) else NA_real_
    n_boot_valid <- NA_integer_
    if (method == "bootstrap" && I > 1L) {
        ah <- a[has]
        se <- stats::sd(vapply(seq_len(n_boot), function(i)
            mean(ah[sample.int(I, replace = TRUE)]), numeric(1L)))
        n_boot_valid <- as.integer(n_boot)
    }
    z_se <- lo <- hi <- p <- NA_real_
    if (A > 0 && A < 1 && isTRUE(se > 0)) {
        z_se <- se / (A * (1 - A));  z <- stats::qlogis(A);  d <- I - 1
        ci   <- stats::plogis(z + c(-1, 1) * stats::qt(1 - alpha/2, d) * z_se)
        lo   <- ci[1L];  hi <- ci[2L]
        p    <- switch(ha,
            "two-sided" = 2 * stats::pt(-abs(z) / z_se, d),
            "greater"   = stats::pt(-z / z_se, d),
            "less"      = stats::pt(z / z_se, d))
        if (I < 10L)
            warning("corr_auc(): only ", I, " people have records in both classes. ",
                    "Intervals were tested with 10 or more, and may be too narrow here.",
                    call. = FALSE)
    } else warning("corr_auc(): no SE or interval. Every person's own AUC is the same, ",
                   "or only one person has records in both classes.", call. = FALSE)
    fit <- new_corr_fit(
        .estimate = A, .measure = "auc_delong", .estimand = "within-person AUC",
        .method = if (method == "bootstrap") method else "person means",
        .n_boot = if (method == "bootstrap") as.integer(n_boot) else NA_integer_,
        .n_boot_valid = n_boot_valid,
        .n = inp$n, .n_eff = as.numeric(inp$n), .alpha = alpha, .se = se, .z_se = z_se,
        .z_transform = "logit", .p_value = p, .ci_lower = lo, .ci_upper = hi,
        .h1_A = psi, .h1_B = NULL, .h1_C = NULL, .data_hash = inp$data_hash)
    fit$.t_df       <- if (I > 1L) I - 1
    fit$.null       <- 0.5
    fit$.class_idx  <- inp$case + 1L
    fit$.cluster    <- id
    fit$.n_cluster  <- max(g)
    fit$.n_used     <- I
    fit$.person_auc <- stats::setNames(a, unique(id))
    fit$.r_rb       <- 2 * A - 1
    fit$.n1         <- sum(inp$case);   fit$.n0       <- inp$n - fit$.n1
    fit$.positive   <- inp$positive;    fit$.negative <- inp$negative
    fit
}

#' One-vs-rest AUC averaged over classes, with influence values
#'
#' [0.32.16] B-99. Averages: "macro" (equal weights), "weighted" (by class frequency),
#' "micro" (every subject-by-class entry pooled into one AUC). Same definitions, and
#' the same numbers, as scikit-learn's roc_auc_score.
#'
#' The SE treats subjects as a random sample, so class sizes, the mixture that makes up
#' "the rest", and the class-frequency weights all vary from sample to sample. Each
#' subject's K entries are kept together. Returns psi with SE = sqrt(sum(psi^2)).
#' @noRd
.ovr_stats <- function(S, k, K, average) {
    n  <- length(k);  nk <- tabulate(k, K);  all <- sqrt(n * (n - 1))
    if (any(nk == 0L)) return(list(M = NA_real_))
    comp <- function(x, y) {                       # P(x_i > y) and P(x > y_j), ties half
        r <- rank(c(x, y));  i <- seq_along(x)
        list(x = (r[i] - rank(x)) / length(y), y = 1 - (r[-i] - rank(y)) / length(x))
    }
    A <- vapply(seq_len(K), function(a) mean(comp(S[k == a, a], S[k != a, a])$x), 0)
    if (average != "micro") {
        w   <- if (average == "macro") rep(1 / K, K) else nk / n
        M   <- sum(w * A)
        psi <- numeric(n)
        for (a in seq_len(K)) {
            hi <- k == a;  v <- comp(S[hi, a], S[!hi, a]);  r <- n - nk[a]
            psi[hi]  <- psi[hi]  + w[a] * (v$x - A[a]) / sqrt(nk[a] * (nk[a] - 1))
            psi[!hi] <- psi[!hi] + w[a] * (v$y - A[a]) / sqrt(r * (r - 1))
        }
        if (average == "weighted") psi <- psi + (A[k] - M) / all
        return(list(M = M, psi = if (all(nk > 1L)) psi, A = A, nk = nk, null = 0.5))
    }
    own <- cbind(seq_len(n), k)
    neg <- matrix(TRUE, n, K);  neg[own] <- FALSE
    v   <- comp(S[own], S[neg])
    M   <- mean(v$x)
    y   <- as.vector(rowsum(v$y, row(S)[neg])) / (K - 1)
    psi <- (v$x + y - 2 * M) / all
    # Chance is not 0.5 here. It is what these scores would give if they belonged to
    # other subjects: own column drawn by class frequency, the rest by its complement.
    p <- nk / n;  B <- matrix(0.5, K, K);  f <- numeric(n)
    for (a in seq_len(K)) for (b in seq_len(K)) if (a != b) {
        u <- comp(S[, a], S[, b]);  B[a, b] <- mean(u$x)
        f <- f + p[a] * (1 - p[b]) * (u$x + u$y - 2 * B[a, b])
    }
    g    <- as.vector(B %*% (1 - p)) - as.vector(p %*% B)
    f    <- (f + g[k] - sum(g * p)) / (K - 1)
    null <- sum(p * (B %*% (1 - p))) / (K - 1)
    list(M = M, psi = if (all(nk > 1L)) psi, A = A, nk = nk, null = null,
         psi0 = psi - f / all)                     # influence of M minus its chance value
}

#' SE and df from OVR influence values; people are the units when g is given
#' @noRd
.ovr_se <- function(psi, k, g = NULL) {
    if (is.null(psi)) return(list(se = NA_real_, df = NULL))
    if (is.null(g)) {
        d <- .class_df(psi, k)
        return(list(se = sqrt(sum(psi^2)), df = if (!is.na(d)) d))
    }
    n <- length(psi);  I <- max(g)
    E <- rowsum(psi * sqrt((n - 1) / n), g)[, 1L]
    # df as without id, with people for subjects
    Ik <- tabulate(unique(cbind(g, k))[, 2L]);  v <- tapply(psi^2, k, sum)
    list(se = sqrt(I / (I - 1) * sum(E^2)),
         df = if (sum(v) > 0) max(1, min(sum(v)^2 / sum(v^2 / pmax(Ik - 1, 1)), I - 1)))
}

#' @noRd
.corr_auc_ovr <- function(score, label, data, average, alpha, method, n_boot, ha, id) {
    inp <- .parse_hand_till(score, label, data, "class")
    K   <- length(inp$classes);  k <- inp$k
    g   <- NULL
    if (!is.null(id)) {
        if (length(id) != length(inp$keep))
            stop("corr_auc(): id must have one value per record.", call. = FALSE)
        id <- as.character(id)[inp$keep]
        if (anyDuplicated(id)) g <- match(id, unique(id))
    }
    st   <- .ovr_stats(inp$S, k, K, average)
    v    <- .ovr_se(st$psi, k, g)
    M    <- st$M;  se <- v$se;  d <- v$df %||% Inf
    small <- if (is.null(g)) min(st$nk) else min(tabulate(unique(cbind(g, k))[, 2L]))
    if (small < 4L)
        warning("corr_auc(): the smallest class has ", small, if (is.null(g)) " subjects"
                else " people", ". Intervals were tested with 4 or more, and may ",
                "be too narrow here.", call. = FALSE)
    n_boot_valid <- NA_integer_
    if (method == "bootstrap") {
        rows <- if (is.null(g)) as.list(seq_len(inp$n)) else split(seq_len(inp$n), g)
        b <- vapply(seq_len(n_boot), function(i) {
            j <- unlist(rows[sample.int(length(rows), replace = TRUE)], use.names = FALSE)
            .ovr_stats(inp$S[j, , drop = FALSE], k[j], K, average)$M
        }, numeric(1L))
        b <- b[is.finite(b)];  n_boot_valid <- length(b)     # one can miss a class
        se <- if (n_boot_valid > 1L) stats::sd(b) else NA_real_
    }
    z_se <- lo <- hi <- p <- NA_real_
    if (isTRUE(M > 0 && M < 1 && se > 0)) {
        z_se <- se / (M * (1 - M))
        ci   <- stats::plogis(stats::qlogis(M) + c(-1, 1) * stats::qt(1 - alpha/2, d) * z_se)
        lo   <- ci[1L];  hi <- ci[2L]
    } else warning("corr_auc(): no SE or interval. The scores separate the classes ",
                   "completely, or a class has only one subject.", call. = FALSE)
    se0 <- if (average == "micro") .ovr_se(st$psi0, k, g)$se     # its null is estimated
    if (!is.na(z_se)) {
        z <- if (is.null(se0)) stats::qlogis(M) / z_se else (M - st$null) / se0
        p <- switch(ha, "two-sided" = 2 * stats::pt(-abs(z), d),
                    "greater" = stats::pt(-z, d), "less" = stats::pt(z, d))
    }
    fit <- new_corr_fit(
        .estimate = M, .measure = "auc_delong", .estimand = paste0(average, "-OVR"),
        .method = method,
        .n_boot = if (method == "bootstrap") as.integer(n_boot) else NA_integer_,
        .n_boot_valid = as.integer(n_boot_valid),
        .n = inp$n, .n_eff = as.numeric(inp$n), .alpha = alpha, .se = se, .z_se = z_se,
        .z_transform = "logit", .p_value = p, .ci_lower = lo, .ci_upper = hi,
        .h1_A = st$psi, .h1_B = NULL, .h1_C = NULL, .data_hash = inp$data_hash)
    fit$.t_df       <- v$df
    fit$.null       <- st$null
    fit$.null_se    <- se0                         # SE of estimate minus chance value
    fit$.class_idx  <- k
    fit$.score_type <- "class"
    fit$.n_class    <- stats::setNames(st$nk, inp$classes)
    fit$.per_class  <- data.frame(class = inp$classes, n = st$nk, AUC = st$A,
                                  stringsAsFactors = FALSE)
    if (!is.null(g)) { fit$.cluster <- id;  fit$.n_cluster <- max(g) }
    fit
}

#' Paired compare for two-class AUC and for Hand-Till M
#' @noRd
.paired_auc <- function(fit1, fit2, alpha, ha) {
    if (!identical(fit1$.estimand, fit2$.estimand))
        stop("paired AUC: one fit is ", fit1$.estimand, " and the other ",
             fit2$.estimand, ", so they estimate different quantities.", call. = FALSE)
    nm <- switch(fit1$.estimand, "Hand-Till M" = "Hand-Till", fit1$.estimand)
    if (!is.null(fit1$.class_idx) && !is.null(fit2$.class_idx) &&
        fit1$.n == fit2$.n && !identical(fit1$.class_idx, fit2$.class_idx) &&
        identical(tabulate(fit1$.class_idx), tabulate(fit2$.class_idx)))
        stop("paired ", nm, ": the class labels are not in the same order, so the rows are not ",
             "the same subjects.", call. = FALSE)
    if (endsWith(nm, "-OVR")) {
        if (!identical(fit1$.class_idx, fit2$.class_idx) ||
            !identical(fit1$.cluster, fit2$.cluster))
            stop("paired ", nm, ": the fits have different records, or records in a ",
                 "different order, or only one has id.", call. = FALSE)
        if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
            stop("paired ", nm, ": every class needs at least two subjects.", call. = FALSE)
        cl <- fit1$.cluster
        v  <- .ovr_se(fit1$.h1_A - fit2$.h1_A, fit1$.class_idx,
                      if (!is.null(cl)) match(cl, unique(cl)))
        return(.paired_influence(fit1, fit2, alpha, ha, "OVR_influence_paired",
                                 df = v$df %||% Inf, SE = v$se))
    }
    if (!is.null(fit1$.cluster) || !is.null(fit2$.cluster)) {
        if (is.null(fit1$.cluster) || is.null(fit2$.cluster))
            stop("paired ", nm, ": one fit has id and the other does not. Give id to ",
                 "both.", call. = FALSE)
        if (!identical(fit1$.cluster, fit2$.cluster) ||
            !identical(fit1$.class_idx, fit2$.class_idx))
            stop("paired ", nm, ": the fits have different records, or records in a ",
                 "different order.", call. = FALSE)
        if (identical(nm, "within-person AUC"))
            return(.paired_influence(fit1, fit2, alpha, ha, "AUC_within_paired",
                                     df = fit1$.n_used - 1))
        if (is.null(fit1$.psi) || is.null(fit2$.psi))
            stop("paired ", nm, ": every class needs at least two records.", call. = FALSE)
        se_of <- function(p) .cluster_se(p, fit1$.class_idx,
                                         match(fit1$.cluster, unique(fit1$.cluster)))
        s1 <- se_of(fit1$.psi)$se;  s2 <- se_of(fit2$.psi)$se
        sd <- se_of(fit1$.psi - fit2$.psi)
        res <- .paired_influence(fit1, fit2, alpha, ha, paste0(
            switch(nm, "Hand-Till" = "HandTill", nm), "_cluster_paired"),
            df = sd$df %||% Inf, SE = sd$se)
        res$corr12 <- (s1^2 + s2^2 - sd$se^2) / (2 * s1 * s2)
        return(res)
    }
    if (identical(fit1$.estimand, "AUC")) {
        res <- .paired_rank_biserial(fit1, fit2, alpha, ha)
        # [0.32.12] The caller builds the interval and p-value from res$df.
        if (.uses_t(c(fit1$.n1, fit1$.n0))) {
            v  <- c(stats::var(fit1$.h1_A - fit2$.h1_A) / fit1$.n1,
                    stats::var(fit1$.h1_B - fit2$.h1_B) / fit1$.n0)
            if (sum(v) > 0)
                res$df <- sum(v)^2 / sum(v^2 / (c(fit1$.n1, fit1$.n0) - 1))
        }
        return(res)
    }
    if (is.null(fit1$.h1_A) || is.null(fit2$.h1_A))
        stop("paired ", nm, ": every class needs at least two subjects.", call. = FALSE)
    if (fit1$.n != fit2$.n || !identical(fit1$.n_class, fit2$.n_class))
        stop("paired ", nm, ": the fits have different subjects or classes.",
             call. = FALSE)
    if (is.null(fit1$.class_idx) || is.null(fit2$.class_idx))
        stop("paired ", nm, ": fit made by corrInfer 0.32.10. Refit.", call. = FALSE)
    d <- if (.uses_t(fit1$.n_class))
             .class_df(fit1$.h1_A - fit2$.h1_A, fit1$.class_idx) else Inf
    .paired_influence(fit1, fit2, alpha, ha,
                      if (nm == "HUM") "HUM_influence_paired" else "HandTill_influence_paired",
                      df = if (is.na(d)) Inf else d)
}

.register_paired_hawkins("auc_delong", ".paired_auc")


## == Planning =================================================================
##
## [0.32.7] B-128. Until 0.32.6 power() and size() planned an AUC like a
## correlation, against a null of 0, and said n = 14 would do for AUC = 0.70.
##
## The exact variance of U/(n1 n0) needs P(two random cases both beat one control)
## and its mirror image. They are taken from two normal distributions with equal
## variance and the stated AUC (the equal-variance binormal model). The test is
## the one in the fit: logit(AUC) against logit(r0), with the SE at the AUC, and a
## t cutoff where the fit uses one.

#' @noRd
.auc_plan_var <- function(A, n1, n0) {
    mu <- sqrt(2) * stats::qnorm(A)
    Q  <- stats::integrate(function(x) stats::pnorm(mu - x)^2 * stats::dnorm(x),
                           -Inf, Inf, rel.tol = 1e-9)$value
    (A * (1 - A) + (n1 + n0 - 2) * (Q - A^2)) / (n1 * n0)
}

#' @noRd
.auc_plan_power <- function(n, r0, r1, alpha, ha, prop) {
    n1 <- max(2, round(n * prop));  n0 <- n - n1
    if (n0 < 2) return(0)
    k  <- (stats::qlogis(r1) - stats::qlogis(r0)) * r1 * (1 - r1) /
          sqrt(.auc_plan_var(r1, n1, n0))
    # [0.32.12] Same cutoff as the fit: t when one group is planned at 3 times the
    # other or more. In the binormal model each group's share of the variance is
    # proportional to 1/size, which gives the degrees of freedom.
    q  <- alpha / if (ha == "two-sided") 2 else 1
    if (max(prop, 1 - prop) >= 3 * min(prop, 1 - prop) - 1e-9) {
        v  <- 1 / c(n1, n0)
        d  <- sum(v)^2 / sum(v^2 / (c(n1, n0) - 1))
        tc <- stats::qt(1 - q, d)
        up <- stats::pt(tc, d, ncp = k, lower.tail = FALSE)
        lo <- stats::pt(-tc, d, ncp = k)
    } else {
        za <- stats::qnorm(1 - q)
        up <- stats::pnorm(k - za);  lo <- stats::pnorm(-k - za)
    }
    switch(ha, "two-sided" = up + lo, "greater" = up, "less" = lo)
}

#' @noRd
.auc_plan_args <- function(x, r0, r1, alpha, ha, prop, fn) {
    if (!identical(x$.measure, "auc_delong"))
        stop(fn, "(): there is no planning formula for ", x$.measure, " yet.",
             call. = FALSE)
    if (!identical(x$.estimand, "AUC"))
        stop(fn, "(): there is no planning formula for ", x$.estimand, " yet.",
             call. = FALSE)
    if (!is.null(x$.cluster))
        stop(fn, "(): there is no planning formula for several records per person yet.",
             call. = FALSE)
    r1    <- r1 %||% x$.estimate
    alpha <- alpha %||% x$.alpha %||% 0.05
    prop  <- prop %||% (x$.n1 / (x$.n1 + x$.n0))
    if (!isTRUE(r0 > 0 && r0 < 1 && r1 > 0 && r1 < 1))
        stop(fn, "(): r0 and r1 are AUCs and must lie between 0 and 1.", call. = FALSE)
    if (!isTRUE(prop > 0 && prop < 1))
        stop(fn, "(): prop, the share of cases, must lie between 0 and 1.", call. = FALSE)
    list(r0 = r0, r1 = r1, alpha = alpha, prop = prop,
         margins = sprintf("%.0f%% cases", 100 * prop))
}

.CONCORDANCE <- c("auc_delong", "harrell_c", "uno_c")

{
    .power_corr_fit_pre_auc <- power.corr_fit

    #' @noRd
    power.corr_fit <- function(x, n = NULL, r0 = NULL, r1 = NULL, alpha = NULL,
                                scale = NULL,
                                ha = c("two-sided", "greater", "less"),
                                prop = NULL, ...) {
        if (identical(x$.estimand, "miM") && is.null(r0))
            return(.miM_plan(x, n, NULL, r1, alpha, match.arg(ha)))
        if (!isTRUE(x$.measure %in% .CONCORDANCE))
            return(.power_corr_fit_pre_auc(x = x, n = n, r0 = r0 %||% 0, r1 = r1,
                       alpha = alpha, scale = scale, ha = ha, ...))
        ha <- match.arg(ha)
        a  <- .auc_plan_args(x, r0 %||% 0.5, r1, alpha, ha, prop, "power")
        n  <- n %||% x$.n
        structure(list(power = .auc_plan_power(n, a$r0, a$r1, a$alpha, ha, a$prop),
                       n = n, r0 = a$r0, r1 = a$r1, alpha = a$alpha, scale = scale,
                       ha = ha, measure = x$.measure, estimand = "AUC",
                       variance_src = "binormal", margins_src = a$margins),
                  class = "corr_power")
    }
}

{
    .size_corr_fit_pre_auc <- size.corr_fit

    #' @noRd
    size.corr_fit <- function(x, power = 0.80, r0 = NULL, r1 = NULL, alpha = NULL,
                               scale = NULL,
                               ha = c("two-sided", "greater", "less"),
                               prop = NULL, ...) {
        if (identical(x$.estimand, "miM") && is.null(r0))
            return(.miM_plan(x, NULL, power, r1, alpha, match.arg(ha)))
        if (!isTRUE(x$.measure %in% .CONCORDANCE))
            return(.size_corr_fit_pre_auc(x = x, power = power, r0 = r0 %||% 0,
                       r1 = r1, alpha = alpha, scale = scale, ha = ha, ...))
        ha <- match.arg(ha)
        a  <- .auc_plan_args(x, r0 %||% 0.5, r1, alpha, ha, prop, "size")
        if (!isTRUE(power > a$alpha && power < 1))
            stop("size(): power must lie between alpha and 1.", call. = FALSE)
        if (a$r1 == a$r0 || (ha == "greater" && a$r1 < a$r0) ||
            (ha == "less" && a$r1 > a$r0))
            stop("size(): r1 must differ from r0, in the direction of ha.",
                 call. = FALSE)
        f  <- function(n) .auc_plan_power(n, a$r0, a$r1, a$alpha, ha, a$prop)
        hi <- 8
        while (f(hi) < power) {
            hi <- hi * 2
            if (hi > 5e7) stop("size(): no feasible n found.", call. = FALSE)
        }
        # Rounding the number of cases makes power dip a little between n's.
        lo <- max(4, hi / 2)
        while (hi - lo > 1) { ns <- (lo + hi) %/% 2; if (f(ns) >= power) hi <- ns else lo <- ns }
        structure(list(n = hi, power = power, power_target = power,
                       power_achieved = f(hi), r0 = a$r0, r1 = a$r1, alpha = a$alpha,
                       scale = scale, ha = ha, measure = x$.measure, estimand = "AUC",
                       variance_src = "binormal", margins_src = a$margins),
                  class = "corr_size")
    }
}

## == End of 07_corrInfer_auc.R ================================================
