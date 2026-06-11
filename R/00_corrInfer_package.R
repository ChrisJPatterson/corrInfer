# Title:  corrInfer \u2014 Package-level documentation and imports
# Session: P.1 (package)
# Author: Chris Patterson
# Institution: University of Southern California, Imaging Genomics Center (IGC)
# Date: 2026-05-27
# -----------------------------------------------------------------------------

#' corrInfer: Statistical Inference for Correlation Coefficients
#'
#' @description
#' A unified framework for point estimation, confidence intervals, hypothesis
#' testing, power analysis, and paired comparison of correlation coefficients
#' across all variable type combinations. Thirty measures are supported,
#' spanning categorical, ordinal, continuous, agreement, dependence, and
#' survival concordance families.
#'
#' ## Main entry point
#'
#' All measures are accessible through a single function:
#'
#' ```r
#' fit <- corr(data, measure = "mcc", ...)
#' ```
#'
#' Downstream inference uses S3 generics on the returned `corr_fit` object:
#'
#' ```r
#' ci(fit)            # confidence interval
#' test(fit)          # hypothesis test
#' compare(fit1, fit2)  # paired or independent comparison
#' breakdown(fit)     # class-level decomposition (MCC)
#' power(fit, r1 = 0.3)  # power analysis
#' size(fit, r1 = 0.3)   # sample size calculation
#' ```
#'
#' ## Masking note
#'
#' `corrInfer` defines a `power()` generic that masks `stats::power()` (the
#' base R power-of-a-test function) when the package is attached. Use
#' `stats::power()` to access the base version explicitly if needed.
#'
#' ## References
#'
#' Itaya Y, Tamura J, Hayashi K, Yamamoto K (2025). Asymptotic properties of
#' Matthews correlation coefficient. *Stat Med*, 44(1-2):e10303.
#' \doi{10.1002/sim.10303}
#'
#' Tamura J, Itaya Y, Hayashi K, Yamamoto K (2025). Statistical inference of
#' the Matthews correlation coefficient for multiclass classification.
#' *arXiv:2503.06450*.
#'
#' Gorodkin J (2004). Comparing two K-category assignments by a K-category
#' correlation coefficient. *Comput Biol Chem*, 28(5-6):367-374.
#'
#' Hawkins DM (1989). A U-statistic approach to multivariate cluster analysis.
#' In Fisher NI (ed.), *Statistics and Computing*. Springer, Berlin.
#'
#' @docType package
#' @name corrInfer-package
#' @aliases corrInfer
"_PACKAGE"


## -- Block imports from stats --------------------------------------------------
#' @importFrom stats cor qnorm pnorm qt pt qchisq pchisq
#'   var sd median weighted.mean confint vcov
#'   integrate optimize uniroot optim constrOptim
#'   lm lm.fit residuals fitted coef model.matrix
#'   complete.cases na.omit
#'   chisq.test fisher.test cor.test
#'   rnorm rbinom runif rexp
#'   setNames IQR cov dist dnorm pf qf quantile p.adjust
NULL

## -- Block imports from graphics ---------------------------------------------
#' @importFrom graphics abline axis lines mtext points polygon rug segments
NULL

## -- Block imports from grDevices --------------------------------------------
#' @importFrom grDevices adjustcolor
NULL

## -- Block imports from utils -------------------------------------------------
#' @importFrom utils combn
NULL

## -- Block imports from methods -----------------------------------------------
#' @importFrom methods existsFunction
NULL

## -- generics imports (tidy / glance) -----------------------------------------

#' @importFrom generics tidy glance
NULL


## == End of corrInfer_package.R ===============================================

## -- Suppress R CMD check NOTE for dplyr non-standard evaluation -------------
utils::globalVariables(c(
    # dplyr pipe-style variables used in IPW helpers
    ".n_group", ".p_actual", "p_target", "ipw",
    # Forward-declared internal functions defined in later-loading files
    # (R loads files alphabetically; callers in 01_core.R reference these)
    ".normalize_mcc_fit",  # defined in 03_corrInfer_mcc.R
    ".poly_d2ll"           # defined in 06_corrInfer_polyserial.R
))

# ── Generic stubs for tidy() and glance() ─────────────────────────────────────
# These activate only when neither generics nor broom is loaded.
if (!exists("tidy",   mode = "function")) tidy   <- function(x, ...) UseMethod("tidy")
if (!exists("glance", mode = "function")) glance <- function(x, ...) UseMethod("glance")
