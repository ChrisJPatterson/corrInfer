# Title:  corrInfer \u2014 Authoritative corr() dispatcher
# Session: P.1 (package)
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-27
# -----------------------------------------------------------------------------
# Single authoritative definition of corr(). All 30 implemented measures are
# registered here. Each measure-specific file defines its corr_*() function
# only; this file owns the dispatch.
#
# Source order: all corrInfer_*.R files, then this file (loaded last via
# alphabetical ordering because 'corrInfer_dispatch' sorts after most files
# but see corrInfer_zzz.R for .onLoad hook if ordering matters).
#
# -----------------------------------------------------------------------------


#' Fit a correlation coefficient \u2014 unified entry point
#'
#' Estimates any of the supported correlation measures and returns a
#' `corr_fit` object carrying the point estimate, standard error, confidence
#' interval, p-value, and all intermediate quantities needed by downstream
#' generics (`ci()`, `test()`, `compare()`, `breakdown()`, `power()`,
#' `size()`).
#'
#' @param data  Input data. Interpretation depends on `measure`:
#'   * **Confusion-matrix measures** (`"mcc"`, `"cramers_v"`, `"kappa"`,
#'     `"gk_lambda"`, `"gk_tau"`, `"theil_u"`, `"tetrachoric"`, `"yule_q"`,
#'     `"yule_y"`): a data frame (raw obs, Format A/D), a count matrix
#'     (Format B), or a proportion matrix (Format C). See the individual
#'     fitting functions for details.
#'   * **Two-vector measures** (`"tau_b"`, `"somers_d"`, `"gk_gamma"`,
#'     `"spearman"`, `"polyserial"`, `"point_biserial"`, `"biserial"`,
#'     `"rank_biserial"`, `"eta"`, `"eta_sq"`, `"pearson"`, `"ccc"`,
#'     `"blomqvist"`, `"hoeffding_d"`, `"dcor"`): a list or two-column
#'     data frame where `data[[1]]` is x and `data[[2]]` is y; or pass
#'     vectors directly to the measure-specific function.
#'   * **`"auc_delong"`**: `data[[1]]` is the score and `data[[2]]` the
#'     two-class label. For three or more classes add
#'     `estimand = "Hand-Till"` and `score_type`, or, for ordered classes,
#'     `estimand = "HUM"`; for one-vs-rest averages, `"macro-OVR"`,
#'     `"weighted-OVR"` or `"micro-OVR"`. Give `id` when people have several records; see
#'     [corr_auc()].
#'   * **Three-vector measures** (`"partial_r"`, `"semi_partial_r"`,
#'     `"harrell_c"`, `"uno_c"`): a list where `data[[1]]`,
#'     `data[[2]]`, `data[[3]]` are the required inputs.
#'   * **`"repeated_r"`**: for several records per person, a list of x, y and
#'     the person id. Add `estimand = "within"` (default), `"between"` or
#'     `"means"`; see [corr_repeated()].
#'   * **`"brier"`**: a list of predicted probabilities and labels, see
#'     [corr_brier()]; or of time, status and predicted survival, with `at`, see
#'     [corr_brier_surv()].
#'   * **`"polychoric"`**: a data frame, a two-element list, or a raw
#'     contingency table; or pass `tab=` directly.
#'   * **`"icc"`**: a data frame in wide format (subjects \u00d7 raters).
#'
#' @param measure Character string selecting the correlation measure.
#'   One of: `"mcc"`, `"cramers_v"`, `"kappa"`, `"gk_lambda"`, `"gk_tau"`,
#'   `"theil_u"`, `"tetrachoric"`, `"yule_q"`, `"yule_y"`, `"tau_b"`,
#'   `"somers_d"`, `"gk_gamma"`, `"spearman"`, `"polychoric"`,
#'   `"polyserial"`, `"point_biserial"`, `"biserial"`, `"rank_biserial"`,
#'   `"eta"`, `"eta_sq"`, `"pearson"`, `"partial_r"`, `"semi_partial_r"`,
#'   `"icc"`, `"ccc"`, `"blomqvist"`, `"hoeffding_d"`, `"dcor"`,
#'   `"auc_delong"`, `"harrell_c"`, `"uno_c"`,
#'   `"repeated_r"`, `"brier"`.
#' @param transform Variance-stabilising transform for CI construction:
#'   `"auto"` (default), `"atanh"` (measures on -1 to 1),
#'   `"logit"` (measures on 0 to 1), or `"none"` (raw scale).
#'   Passing `"atanh"` for a measure bounded on (0, 1) raises an error.
#' @param method Inference method. `"auto"` (default) selects the
#'   recommended method for the measure and sample size. See the
#'   measure-specific help page for available choices.
#' @param ... Additional arguments forwarded to the measure-specific fitting
#'   function (e.g., `alpha`, `estimand`, `ha`, `w`).
#'
#' @return An S3 object of class `"corr_fit"` with fields documented in
#'   [new_corr_fit()].
#'
#' @seealso [ci()], [test()], [compare()], [breakdown()], [power()], [size()]
#'
#' @examples
#' # MCC for multiclass classification
#' dat <- data.frame(
#'   truth = c(1,1,2,2,3,3),
#'   pred  = c(1,2,2,2,3,1)
#' )
#' fit <- corr(dat, truth = "truth", pred = "pred", measure = "mcc")
#' print(fit)
#' ci(fit)
#'
#' # Spearman rho
#' fit2 <- corr(list(rnorm(50), rnorm(50)), measure = "spearman")
#' print(fit2)
#'
#' @export
corr <- function(data = NULL, ..., measure = "mcc",
                 transform = c("auto","atanh","logit","none"),
                 method = "auto") {
    transform <- match.arg(transform)
    .check_retired_method(method, "corr()")
    measure <- match.arg(measure, choices = c(
        "mcc",
        "cramers_v",
        "kappa",
        "gk_lambda",
        "gk_tau",
        "theil_u",
        "tetrachoric",
        "yule_q",
        "yule_y",
        "tau_b",
        "tau_c",
        "somers_d",
        "gk_gamma",
        "spearman",
        "polychoric",
        "polyserial",
        "point_biserial",
        "biserial",
        "rank_biserial",
        "eta",
        "eta_sq",
        "pearson",
        "partial_r",
        "semi_partial_r",
        "icc",
        "ccc",
        "blomqvist",
        "hoeffding_d",
        "dcor",
        "auc_delong",
        "harrell_c",
        "uno_c",
        "repeated_r",
        "brier"
    ))

    switch(measure,
        # -- Confusion-matrix / categorical measures (all accept method=) -----
        mcc           = corr_mcc(data = data, method = method, ...),
        cramers_v     = corr_cramers_v(data = data, method = method, ...),
        kappa         = corr_kappa(data = data, method = method, ...),
        gk_lambda     = corr_gk_lambda(data = data, method = method, ...),
        gk_tau        = corr_gk_tau(data = data, method = method, ...),
        theil_u       = corr_theil_u(data = data, method = method, ...),
        tetrachoric   = corr_tetrachoric(data = data, method = method, ...),
        yule_q        = corr_yule_q(data = data, method = method, ...),
        yule_y        = corr_yule_y(data = data, method = method, ...),

        # -- Ordinal measures (accept method= and transform=) ----------------
        tau_b         = corr_tau_b(data[[1L]], data[[2L]],
                                   method = method, transform = transform, ...),
        tau_c         = corr_tau_c(data[[1L]], data[[2L]],
                                   method = method, transform = transform, ...),
        somers_d      = corr_somers_d(data[[1L]], data[[2L]],
                                      method = method, transform = transform, ...),
        gk_gamma      = corr_gk_gamma(data[[1L]], data[[2L]],
                                      method = method, ...),

        # -- Spearman (accepts method= and transform=) -----------------------
        spearman      = corr_spearman(data[[1L]], data[[2L]],
                                      method = method, transform = transform, ...),

        # -- Polychoric / polyserial -----------------------------------------
        # polychoric accepts method= (two-step vs ML); polyserial does NOT
        # [0.31.25] method= now forwarded. polychoric's dispatch is a
        # four-branch block and none of the branches passed it, so corr() was
        # silently discarding a REAL and WORKING method axis: called directly,
        # two-step gives SE 0.0503812746 and ML gives 0.0501372517; through
        # corr() both returned the two-step value. Note its vocabulary is
        # two-step/ML -- the manifest hands it delta/Hawkins/bootstrap, which
        # is a separate defect on the manifest side.
        polychoric    = {
            if (is.data.frame(data))
                corr_polychoric(data = data, method = method, ...)
            else if (is.list(data) && length(data) >= 2L)
                corr_polychoric(x = data[[1L]], y = data[[2L]], method = method, ...)
            else if (!is.null(data))
                corr_polychoric(tab = data, method = method, ...)
            else
                corr_polychoric(method = method, ...)
        },
        polyserial    = corr_polyserial(data[[1L]], data[[2L]], method = method, ...),

        # -- Biserial family (NO method= parameter) --------------------------
        point_biserial = corr_point_biserial(data[[1L]], data[[2L]], method = method, ...),
        biserial       = corr_biserial(data[[1L]], data[[2L]], method = method, ...),
        rank_biserial  = corr_rank_biserial(data[[1L]], data[[2L]], method = method, ...),

        # -- Continuous measures (NO method= parameter) ----------------------
        eta            = corr_eta(data[[1L]], data[[2L]], estimand = "eta", method = method, ...),
        eta_sq         = corr_eta(data[[1L]], data[[2L]], method = method, ...),
        pearson        = corr_pearson(data[[1L]], data[[2L]], method = method, ...),
        repeated_r     = corr_repeated(data[[1L]], data[[2L]], data[[3L]], method = method, ...),
        brier          = if (length(data) > 2L && !is.data.frame(data[[1L]]) &&
                             !is.matrix(data[[1L]]))
                             corr_brier_surv(data[[1L]], data[[2L]], data[[3L]],
                                             method = method, ...)
                         else corr_brier(data[[1L]], data[[2L]], method = method, ...),
        partial_r      = corr_partial(data[[1L]], data[[2L]], data[[3L]], method = method, ...),
        semi_partial_r = corr_semi_partial(data[[1L]], data[[2L]], data[[3L]], method = method, ...),

        # -- Agreement / reliability (NO method= parameter) ------------------
        icc            = corr_icc(data, ...),
        ccc            = corr_ccc(data[[1L]], data[[2L]], method = method, ...),

        # -- Dependence measures (NO method= parameter) ----------------------
        blomqvist      = corr_blomqvist(data[[1L]], data[[2L]], method = method, ...),
        hoeffding_d    = corr_hoeffding(data[[1L]], data[[2L]], method = method, ...),
        dcor           = corr_dcor(data[[1L]], data[[2L]], method = method, ...),

        # -- Survival concordance --------------------------------------------
        # [0.31.24] method= now forwarded. These three gained delta/bootstrap
        # at 0.31.24; before that they had no method parameter and the comment
        # here said so. Note `method` is a NAMED FORMAL of corr(), so it never
        # enters `...` -- a measure that does not forward it explicitly
        # silently ignores whatever the caller asked for. That is exactly how
        # the manifest came to enumerate delta/Hawkins/bootstrap strata for
        # these measures that were all the same computation (OPEN-11).
        # [0.32.7] AUC takes (score, label); it is not a survival measure.
        auc_delong     = corr_auc(data[[1L]], data[[2L]], method = method, ...),
        harrell_c      = corr_harrell(data[[1L]], data[[2L]], data[[3L]],
                                      method = method, ...),
        uno_c          = corr_uno(data[[1L]], data[[2L]], data[[3L]],
                                  method = method, ...)
    )
}


## == End of corrInfer_dispatch.R ==============================================
