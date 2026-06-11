# Title:  corrInfer \u2014 .onAttach / .onLoad hooks
# Session: P.1 (package)
# -----------------------------------------------------------------------------

.onAttach <- function(libname, pkgname) {
    if (interactive()) {
        packageStartupMessage(
            "corrInfer ", utils::packageVersion("corrInfer"),
            " \u2014 statistical inference for correlation coefficients.\n",
            "Note: corrInfer::power() masks stats::power(); ",
            "use stats::power() explicitly if needed."
        )
    }
}


## == End of corrInfer_zzz.R ===================================================
