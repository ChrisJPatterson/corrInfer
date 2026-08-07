# Stage 0 rule: test the INSTALLED package, never sourced files.
LIB <- Sys.getenv("R_LIBS_USER", .libPaths()[1])
if (nzchar(LIB) && dir.exists(LIB)) .libPaths(c(LIB, .libPaths()))
if (!requireNamespace("corrInfer", quietly = TRUE)) {
  cat("ERROR: corrInfer not installed in:", LIB, "\n"); quit(status = 2L) }
suppressPackageStartupMessages(library(corrInfer))
cat("boot_transform.R -- corrInfer", as.character(utils::packageVersion("corrInfer")), "\n\n")
set.seed(20260803)
x <- rnorm(200); y <- 0.6*x + sqrt(1-.36)*rnorm(200)
xo <- as.integer(cut(x,4)); yo <- as.integer(cut(y,5)); xb <- as.integer(x>0)
tab3 <- matrix(c(60,12,6, 14,52,10, 8,16,48),3,3,byrow=TRUE)
tt <- rexp(200); st <- rep(1L,200); rk <- rnorm(200)+.6*log(tt)

cs <- list(
 pearson   = quote(corr(list(x,y), measure="pearson",   method="bootstrap")),
 spearman  = quote(corr(list(x,y), measure="spearman",  method="bootstrap")),
 tau_b     = quote(corr(list(xo,yo), measure="tau_b",   method="bootstrap")),
 somers_d  = quote(corr(list(xo,yo), measure="somers_d",method="bootstrap")),
 ccc       = quote(corr(list(x,y), measure="ccc",       method="bootstrap")),
 mcc       = quote(corr(conf_mat=tab3, measure="mcc",   method="bootstrap")),
 cramers_v = quote(corr(tab=tab3, measure="cramers_v",  method="bootstrap")),
 kappa     = quote(corr(tab=tab3, measure="kappa",      method="bootstrap")),
 gk_lambda = quote(corr(tab=tab3, measure="gk_lambda",  method="bootstrap")),
 gk_tau    = quote(corr(tab=tab3, measure="gk_tau",     method="bootstrap")),
 theil_u   = quote(corr(tab=tab3, measure="theil_u",    method="bootstrap")),
 harrell_c = quote(corr(list(tt,st,rk), measure="harrell_c", method="bootstrap"))
)
cat(sprintf("%-12s %-11s %-13s %s\n","measure",".z_se",".z_transform","transform axis"))
cat(strrep("-",56),"\n")
dead <- character()
for (nm in names(cs)) {
  f <- tryCatch(eval(cs[[nm]]), error=function(e) e)
  if (inherits(f,"error")) { cat(sprintf("%-12s ERROR\n",nm)); next }
  z <- suppressWarnings(as.numeric(f$.z_se)[1]); tr <- as.character(f$.z_transform)[1]
  live <- isTRUE(is.finite(z)) && !identical(tr,"NA") && !is.na(tr)
  if (!live) dead <- c(dead, nm)
  cat(sprintf("%-12s %-11s %-13s %s\n", nm,
      if (is.finite(z)) format(z,digits=6) else "NA", tr,
      if (live) "live" else "*** INERT"))
}
cat("\nbootstrap fits with NO transformed-scale quantity:\n  ",
    if (length(dead)) paste(dead, collapse=", ") else "<none>", "\n")
