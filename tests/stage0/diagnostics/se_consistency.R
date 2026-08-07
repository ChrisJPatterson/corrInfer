suppressWarnings(source("/home/claude/load_pkg.R"))
# ── T2 INTERNAL CONSISTENCY ────────────────────────────────────────────────
# The delta method fixes the relation between .se (raw scale) and .z_se
# (transformed scale) exactly. No external reference needed; a violation is
# unambiguously a package bug.
#   atanh : d/dr atanh(r) = 1/(1-r^2)      =>  .z_se = .se / (1 - est^2)
#   logit : d/dp logit(p) = 1/(p(1-p))     =>  .z_se = .se / (est(1-est))
dfun <- function(tr, e) switch(tr,
  atanh = 1/(1 - e^2), logit = 1/(e*(1-e)), none = 1, NA_real_)

set.seed(20260730)
x <- rnorm(80); y <- 0.7*x + sqrt(1-.49)*rnorm(80); z <- rnorm(80)
xo <- as.integer(cut(x,4)); yo <- as.integer(cut(y,5)); xb <- as.integer(x>0)
g <- as.integer(cut(x,3)); s <- rnorm(40); M <- as.data.frame(matrix(s,40,3)+matrix(rnorm(120,0,.6),40,3))
tt <- rexp(80); st <- rep(1L,80); rk <- rnorm(80)+0.8*log(tt)
tab3 <- matrix(c(25,5,2, 6,18,4, 3,7,20),3,3,byrow=TRUE)
tab2 <- matrix(c(20,5,10,15),2,2,byrow=TRUE)

cs <- list(
 pearson=quote(corr(list(x,y),measure="pearson")), blomqvist=quote(corr(list(x,y),measure="blomqvist")),
 ccc=quote(corr(list(x,y),measure="ccc")), dcor=quote(corr(list(x,y),measure="dcor")),
 hoeffding_d=quote(corr(list(x,y),measure="hoeffding_d")),
 spearman=quote(corr(list(x,y),measure="spearman",method="Hawkins")),
 tau_b=quote(corr(list(xo,yo),measure="tau_b",method="delta")),
 somers_d=quote(corr(list(xo,yo),measure="somers_d",method="delta")),
 polychoric=quote(corr(list(xo,yo),measure="polychoric")),
 polyserial=quote(corr(list(xo,y),measure="polyserial")),
 point_biserial=quote(corr(list(xb,y),measure="point_biserial")),
 biserial=quote(corr(list(xb,y),measure="biserial")),
 rank_biserial=quote(corr(list(xb,y),measure="rank_biserial")),
 eta_sq=quote(corr(list(y,g),measure="eta_sq")), eta=quote(corr(list(y,g),measure="eta")),
 partial_r=quote(corr(list(x,y,z),measure="partial_r")),
 semi_partial_r=quote(corr(list(x,y,z),measure="semi_partial_r")),
 icc=quote(corr(M,measure="icc")),
 mcc=quote(corr(conf_mat=tab3,measure="mcc")),
 kappa=quote(corr(tab=tab3,measure="kappa",method="delta")),
 yule_q=quote(corr(tab=tab2,measure="yule_q")), yule_y=quote(corr(tab=tab2,measure="yule_y")),
 auc_delong=quote(corr(list(tt,st,rk),measure="auc_delong")),
 harrell_c=quote(corr(list(tt,st,rk),measure="harrell_c")),
 uno_c=quote(corr(list(tt,st,rk),measure="uno_c")))

cat(sprintf("%-15s %-7s %-11s %-11s %-11s %-7s %s\n",
    "measure","transf",".se",".z_se","expected .z_se","ratio","verdict")); cat(strrep("-",84),"\n")
bad <- character()
for (nm in names(cs)) {
  f <- tryCatch(eval(cs[[nm]]), error=function(e) e)
  if (inherits(f,"error")) { cat(sprintf("%-15s call error\n",nm)); next }
  e <- f$.estimate; tr <- f$.z_transform
  se <- suppressWarnings(as.numeric(f$.se)[1]); zse <- suppressWarnings(as.numeric(f$.z_se)[1])
  if (!isTRUE(is.finite(se)) || !isTRUE(is.finite(zse))) {
    cat(sprintf("%-15s %-7s %-11s %-11s %-11s %-7s %s\n",nm,tr,format(se),format(zse),"-","-","SE not materialised")); next }
  exp_z <- se * dfun(tr, e); ratio <- zse/exp_z
  ok <- isTRUE(abs(ratio-1) < 1e-6)
  if (!ok) bad <- c(bad, sprintf("%s (x%.4f)", nm, ratio))
  cat(sprintf("%-15s %-7s %-11.7f %-11.7f %-11.7f %-7.4f %s\n",
      nm,tr,se,zse,exp_z,ratio, if(ok) "ok" else "*** VIOLATION"))
}
cat("\nDELTA-METHOD IDENTITY VIOLATIONS:\n  ", if(length(bad)) paste(bad,collapse="\n   ") else "<none>","\n")
