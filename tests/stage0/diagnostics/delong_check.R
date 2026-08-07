suppressWarnings(source("/home/claude/load_pkg.R"))

# Independent Harrell's C + U-statistic SE. No package internals used.
# Uncensored case: every pair comparable. Kernel oriented so that a HIGHER
# risk score for the subject who fails EARLIER counts as concordant.
ind_C_and_se <- function(time, risk) {
  n <- length(time)
  psi <- matrix(NA_real_, n, n)
  for (i in 1:n) for (j in 1:n) {
    if (i == j) next
    if (time[i] == time[j]) { psi[i,j] <- 0.5; next }
    early <- if (time[i] < time[j]) i else j
    late  <- if (time[i] < time[j]) j else i
    psi[i,j] <- if (risk[early] > risk[late]) 1 else
                if (risk[early] < risk[late]) 0 else 0.5
  }
  C   <- mean(psi[row(psi) != col(psi)])
  h1  <- rowMeans(psi, na.rm = TRUE)          # Hajek projection
  s1  <- var(h1) * (n-1)/n                    # sigma_1^2
  se_C <- sqrt(4 * s1 / n)                    # degree-2 U-stat variance
  list(C = C, se_C = se_C, se_D = 2 * se_C)   # D = 2C - 1  =>  SE doubles
}

set.seed(101)
cat(sprintf("%-5s %-11s %-11s %-11s %-11s %-11s %s\n",
    "n","pkg .est","ind C","pkg .se","ind se(C)","ind se(2C-1)","pkg.se matches"))
cat(strrep("-", 88), "\n")
for (n in c(60, 120, 300, 600)) {
  tt <- rexp(n); st <- rep(1L, n); rk <- rnorm(n) + 0.8*log(tt)   # some signal
  f  <- corr(list(tt, st, rk), measure = "harrell_c")
  r  <- ind_C_and_se(tt, rk)
  which_scale <- if (abs(f$.se - r$se_C) < abs(f$.se - r$se_D)) "se(C)" else "se(2C-1)"
  ratio <- f$.se / r$se_C
  cat(sprintf("%-5d %-11.7f %-11.7f %-11.7f %-11.7f %-11.7f %s (ratio %.4f)\n",
      n, f$.estimate, r$C, f$.se, r$se_C, r$se_D, which_scale, ratio))
}
