# ═══════════════════════════════════════════════════════════════════════════
# audit_default_method.R — does every measure's DOCUMENTED DEFAULT work?
#
# corr()'s help states: method = "auto" (default) selects the recommended
# method for the measure and sample size. This checks that claim against
# every registered measure, on fixtures small enough to be hand-checkable.
#
# Reports three failure classes separately -- they are NOT the same thing:
#   .se is NA          the SE is not materialised on the fit object. Not
#                      necessarily broken: ci() can still work from
#                      (.dphi + .sigma). Cramer's V behaves this way.
#   ci() FAILS         no usable inference at all from the default call.
#   call errors        wrong invocation for that measure's input format
#                      (table measures need tab=/conf_mat=), not a defect.
#
# Run on LONI against the installed package:  Rscript audit_default_method.R
# ═══════════════════════════════════════════════════════════════════════════

library(corrInfer)   # Stage 0 rule: test the INSTALLED package, never sourced files
set.seed(20260730)
x <- rnorm(40); y <- 0.7*x + sqrt(1-0.49)*rnorm(40); z <- rnorm(40)
tab3 <- matrix(c(25,5,2, 6,18,4, 3,7,20), 3,3, byrow=TRUE)
tab2 <- matrix(c(20,5,10,15), 2,2, byrow=TRUE)
xo <- as.integer(cut(x,4)); yo <- as.integer(cut(y,5))
xb <- as.integer(x>0); g <- as.integer(cut(x,3))
s <- rnorm(30); M <- matrix(s,30,3)+matrix(rnorm(90,0,.6),30,3)
sc <- c(rnorm(25,1), rnorm(30,0)); lb <- rep(c(1L,0L), c(25,30))
tt <- rexp(60); st <- rbinom(60,1,.7); rk <- rnorm(60)

cs <- list(
  pearson=quote(corr(list(x,y),measure="pearson")), spearman=quote(corr(list(x,y),measure="spearman")),
  tau_b=quote(corr(list(xo,yo),measure="tau_b")),   somers_d=quote(corr(list(xo,yo),measure="somers_d")),
  gk_gamma=quote(corr(list(xo,yo),measure="gk_gamma")), blomqvist=quote(corr(list(x,y),measure="blomqvist")),
  ccc=quote(corr(list(x,y),measure="ccc")),         dcor=quote(corr(list(x,y),measure="dcor")),
  hoeffding_d=quote(corr(list(x,y),measure="hoeffding_d")),
  mcc=quote(corr(tab3,measure="mcc")),              cramers_v=quote(corr(tab3,measure="cramers_v")),
  kappa=quote(corr(tab3,measure="kappa")),          gk_lambda=quote(corr(tab3,measure="gk_lambda")),
  gk_tau=quote(corr(tab3,measure="gk_tau")),        theil_u=quote(corr(tab3,measure="theil_u")),
  yule_q=quote(corr(tab2,measure="yule_q")),        yule_y=quote(corr(tab2,measure="yule_y")),
  tetrachoric=quote(corr(tab2,measure="tetrachoric")), polychoric=quote(corr(list(xo,yo),measure="polychoric")),
  polyserial=quote(corr(list(xo,y),measure="polyserial")),
  point_biserial=quote(corr(list(xb,y),measure="point_biserial")),
  biserial=quote(corr(list(xb,y),measure="biserial")),
  rank_biserial=quote(corr(list(xb,y),measure="rank_biserial")),
  eta_sq=quote(corr(list(y,g),measure="eta_sq")),   eta=quote(corr(list(y,g),measure="eta")),
  partial_r=quote(corr(list(x,y,z),measure="partial_r")),
  semi_partial_r=quote(corr(list(x,y,z),measure="semi_partial_r")),
  icc=quote(corr(as.data.frame(M),measure="icc")),
  auc_delong=quote(corr(list(sc,lb),measure="auc_delong")),
  harrell_c=quote(corr(list(tt,st,rk),measure="harrell_c")),
  uno_c=quote(corr(list(tt,st,rk),measure="uno_c"))
)
cat(sprintf("%-15s %-11s %-11s %-13s %s\n","measure","estimate",".se","method","ci()")); cat(strrep("-",70),"\n")
noSE <- character(); noCI <- character(); err <- character()
for (nm in names(cs)) {
  f <- tryCatch(eval(cs[[nm]]), error=function(e) e)
  if (inherits(f,"error")) { cat(sprintf("%-15s ERROR: %s\n",nm,substr(conditionMessage(f),1,45))); err<-c(err,nm); next }
  se <- suppressWarnings(as.numeric(f$.se)[1])
  cc <- tryCatch({ci(f); "ok"}, error=function(e) "ERROR")
  if (!isTRUE(is.finite(se))) noSE <- c(noSE,nm)
  if (cc=="ERROR") noCI <- c(noCI,nm)
  cat(sprintf("%-15s %-11s %-11s %-13s %s\n",nm,format(f$.estimate,digits=6),
      format(se,digits=6),substr(paste(f$.method,collapse=""),1,12),cc))
}
cat("\n.se is NA under default method='auto':\n  ", paste(noSE,collapse=", "),"\n")
cat("\nci() FAILS under default method='auto':\n  ", if(length(noCI)) paste(noCI,collapse=", ") else "<none>","\n")
cat("\ncall errors:\n  ", if(length(err)) paste(err,collapse=", ") else "<none>","\n")
