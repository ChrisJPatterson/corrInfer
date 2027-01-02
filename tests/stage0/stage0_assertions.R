# ═══════════════════════════════════════════════════════════════════════════
# stage0_assertions.R — fixtures + assertion definitions
# Run:  Rscript run_stage0.R
# ═══════════════════════════════════════════════════════════════════════════

# ── fixtures (literal or seed-reproducible; never from generate_dgps.R) ────

tr_fixture("tab_2x2_a",   matrix(c(20, 5, 10, 15), 2, 2, byrow = TRUE))
tr_fixture("tab_2x2_indep", matrix(c(30, 20, 30, 20), 2, 2, byrow = TRUE))  # exact independence
tr_fixture("tab_3x3_a",   matrix(c(25, 5, 2,
                                    6,18, 4,
                                    3, 7,20), 3, 3, byrow = TRUE))
tr_fixture("cm_perfect_3", diag(c(30, 25, 20)))
tr_fixture("tab_4x3_a",   matrix(c(12, 3, 1,
                                    4,15, 2,
                                    2, 5,18,
                                    7, 6, 9), 4, 3, byrow = TRUE))

set.seed(20260730)
.x  <- rnorm(40); .y <- 0.7 * .x + sqrt(1 - 0.49) * rnorm(40)
tr_fixture("xy_cont",  list(x = .x, y = .y))
tr_fixture("xy_ord",   list(x = as.integer(cut(.x, 4)), y = as.integer(cut(.y, 5))))
tr_fixture("xy_bin",   list(x = as.integer(.x > 0), y = .y))
tr_fixture("grp_cont", list(y = .y, g = as.integer(cut(.x, 3))))
.z <- rnorm(40)
tr_fixture("xyz_cont", list(x = .x, y = .y, z = .z))
tr_fixture("icc_M", {
  s <- rnorm(30, 0, 1); matrix(s, 30, 3) + matrix(rnorm(90, 0, 0.6), 30, 3)
})
tr_fixture("xy_ccc", list(x = .x, y = .x * 0.9 + 0.3 + rnorm(40, 0, 0.4)))
.u <- rnorm(60); tr_fixture("xy_dcor", list(x = .u, y = .u^2 + rnorm(60, 0, 0.3)))

# helper: pull a fixture as a list of vectors
fx <- function(n) tr_get(n)

# ═══════════════════════════════════════════════════════════════════════════
# TIER 2 — IDENTITY ASSERTIONS
# Exact mathematical relations that must hold. No external source required;
# these cannot be misremembered or mis-cited.
# ═══════════════════════════════════════════════════════════════════════════

# phi identity: for a 2x2 table, MCC == Pearson r on the 0/1 indicators
s0_assert("ID-MCC-PHI", "mcc", "identity", "tab_2x2_a",
  reference = ind_pearson(
    rep(rep(c(0,1), each = 2), times = c(20,5,10,15)),
    rep(c(0,1,0,1),            times = c(20,5,10,15))),
  tolerance = 1e-10, provenance = "identity",
  source_ref = "MCC on a 2x2 equals the phi coefficient (Pearson r on 0/1 indicators)",
  expr = quote(corr(conf_mat = fx("tab_2x2_a"), measure = "mcc")$.estimate))

# Cramer's V on a 2x2 == |phi|
s0_assert("ID-V-PHI", "cramers_v", "identity", "tab_2x2_a",
  reference = abs(ind_mcc(fx("tab_2x2_a"))),
  tolerance = 1e-10, provenance = "identity",
  source_ref = "V on a 2x2 equals |phi|; min(r-1,c-1)=1",
  expr = quote(corr(tab = fx("tab_2x2_a"), measure = "cramers_v")$.estimate))

# Spearman == Pearson on ranks
s0_assert("ID-SPEARMAN-RANK", "spearman", "identity", "xy_cont",
  reference = ind_pearson(rank(fx("xy_cont")$x), rank(fx("xy_cont")$y)),
  tolerance = 1e-10, provenance = "identity",
  source_ref = "Spearman rho is Pearson r applied to ranks",
  expr = quote(corr(list(fx("xy_cont")$x, fx("xy_cont")$y), measure = "spearman")$.estimate))

# point-biserial == Pearson r with 0/1 coding
s0_assert("ID-PBIS-PEARSON", "point_biserial", "identity", "xy_bin",
  reference = ind_pearson(fx("xy_bin")$x, fx("xy_bin")$y),
  tolerance = 1e-10, provenance = "identity",
  source_ref = "point-biserial r is Pearson r with a 0/1 variable",
  expr = quote(corr(list(fx("xy_bin")$x, fx("xy_bin")$y), measure = "point_biserial")$.estimate))

# eta^2 with two groups == point-biserial squared
s0_assert("ID-ETASQ-PBIS", "eta_sq", "identity", "xy_bin",
  reference = ind_pearson(fx("xy_bin")$x, fx("xy_bin")$y)^2,
  tolerance = 1e-10, provenance = "identity",
  source_ref = "eta-squared with 2 groups equals the squared point-biserial r",
  expr = quote(corr(list(fx("xy_bin")$y, fx("xy_bin")$x), measure = "eta_sq")$.estimate))

# perfect prediction: MCC == 1
s0_assert("ID-MCC-PERFECT", "mcc", "identity", "cm_perfect_3",
  reference = 1, tolerance = 1e-10, provenance = "identity",
  source_ref = "MCC of a diagonal confusion matrix is exactly 1",
  expr = quote(corr(conf_mat = fx("cm_perfect_3"), measure = "mcc")$.estimate))

# exact independence: Cramer's V == 0
s0_assert("ID-V-INDEP", "cramers_v", "identity", "tab_2x2_indep",
  reference = 0, tolerance = 1e-10, provenance = "identity",
  source_ref = "V is 0 when the table is exactly independent",
  expr = quote(corr(tab = fx("tab_2x2_indep"), measure = "cramers_v")$.estimate))

# exact independence: kappa == 0
s0_assert("ID-KAPPA-INDEP", "kappa", "identity", "tab_2x2_indep",
  reference = 0, tolerance = 1e-10, provenance = "identity",
  source_ref = "kappa is 0 when observed agreement equals chance agreement",
  expr = quote(corr(tab = fx("tab_2x2_indep"), measure = "kappa")$.estimate))

# dcor(x, x) == 1
s0_assert("ID-DCOR-SELF", "dcor", "identity", "xy_dcor",
  reference = 1, tolerance = 1e-8, provenance = "identity",
  source_ref = "distance correlation of a variable with itself is 1",
  expr = quote(corr(list(fx("xy_dcor")$x, fx("xy_dcor")$x), measure = "dcor")$.estimate))

# partial r with an independent control ~ marginal r (loose: finite-sample)
s0_assert("ID-PARTIAL-SELF", "partial_r", "identity", "xyz_cont",
  reference = ind_pearson(fx("xyz_cont")$x, fx("xyz_cont")$y),
  tolerance = 0.05, provenance = "identity",
  source_ref = "partial r controlling a variable independent of both ~ marginal r",
  expr = quote(corr(list(fx("xyz_cont")$x, fx("xyz_cont")$y, fx("xyz_cont")$z),
                    measure = "partial_r")$.estimate))

# ═══════════════════════════════════════════════════════════════════════════
# TIER 3 — INDEPENDENT-IMPLEMENTATION ASSERTIONS
# Defining formula reimplemented in stage0_reference.R, not reusing package code.
# ═══════════════════════════════════════════════════════════════════════════

s0_assert("IND-PEARSON", "pearson", "estimate", "xy_cont",
  ind_pearson(fx("xy_cont")$x, fx("xy_cont")$y), 1e-10, "independent",
  "r = sum(xy)/sqrt(sum(x^2)sum(y^2)) on centred data",
  quote(corr(list(fx("xy_cont")$x, fx("xy_cont")$y), measure = "pearson")$.estimate))

s0_assert("IND-KAPPA", "kappa", "estimate", "tab_3x3_a",
  ind_kappa(fx("tab_3x3_a")), 1e-10, "independent",
  "(po - pe)/(1 - pe)",
  quote(corr(tab = fx("tab_3x3_a"), measure = "kappa")$.estimate))

s0_assert("IND-CRAMERSV", "cramers_v", "estimate", "tab_4x3_a",
  ind_cramers_v(fx("tab_4x3_a")), 1e-10, "independent",
  "sqrt(X2 / (n * min(r-1, c-1)))",
  quote(corr(tab = fx("tab_4x3_a"), measure = "cramers_v")$.estimate))

s0_assert("IND-MCC-3X3", "mcc", "estimate", "tab_3x3_a",
  ind_mcc(fx("tab_3x3_a")), 1e-10, "independent",
  "Gorodkin 2004 multiclass MCC from the confusion matrix",
  quote(corr(conf_mat = fx("tab_3x3_a"), measure = "mcc")$.estimate))

s0_assert("IND-ETASQ", "eta_sq", "estimate", "grp_cont",
  ind_eta_sq(fx("grp_cont")$y, fx("grp_cont")$g), 1e-10, "independent",
  "SSB / SST",
  quote(corr(list(fx("grp_cont")$y, fx("grp_cont")$g), measure = "eta_sq")$.estimate))

# RESOLVED 2026-07-30: package uses UNBIASED (n-1) moments; Lin (1989) defines
# CCC with biased (1/n) moments. Divergence is O(1/n) -> 1.5e-3 at n=40.
s0_assert("IND-CCC-UNBIASED", "ccc", "estimate", "xy_ccc",
  { x<-fx("xy_ccc")$x; y<-fx("xy_ccc")$y
    2*cov(x,y)/(var(x)+var(y)+(mean(x)-mean(y))^2) }, 1e-10, "independent",
  "2*cov/(var_x + var_y + (mx-my)^2) with n-1 denominators [package convention]",
  quote(corr(list(fx("xy_ccc")$x, fx("xy_ccc")$y), measure = "ccc")$.estimate))

s0_assert("IND-TAUB", "tau_b", "estimate", "xy_ord",
  ind_tau_b(fx("xy_ord")$x, fx("xy_ord")$y), 1e-10, "independent",
  "(C-D)/sqrt((n0-Tx-Txy)(n0-Ty-Txy))",
  quote(corr(list(fx("xy_ord")$x, fx("xy_ord")$y), measure = "tau_b")$.estimate))

s0_assert("IND-GAMMA", "gk_gamma", "estimate", "xy_ord",
  ind_gk_gamma(fx("xy_ord")$x, fx("xy_ord")$y), 1e-10, "independent",
  "(C-D)/(C+D)",
  quote(corr(list(fx("xy_ord")$x, fx("xy_ord")$y), measure = "gk_gamma")$.estimate))

s0_assert("IND-SOMERSD", "somers_d", "estimate", "xy_ord",
  ind_somers_dyx(fx("xy_ord")$x, fx("xy_ord")$y), 1e-10, "independent",
  "D(y|x) = (C-D)/(n0 - Tx - Txy)",
  quote(corr(list(fx("xy_ord")$x, fx("xy_ord")$y), measure = "somers_d")$.estimate))

s0_assert("IND-BLOMQVIST", "blomqvist", "estimate", "xy_cont",
  ind_blomqvist(fx("xy_cont")$x, fx("xy_cont")$y), 1e-10, "independent",
  "Blomqvist 1950 medial correlation: mean sign((x-med x)(y-med y))",
  quote(corr(list(fx("xy_cont")$x, fx("xy_cont")$y), measure = "blomqvist")$.estimate))

s0_assert("IND-YULEQ", "yule_q", "estimate", "tab_2x2_a",
  ind_yule_q(fx("tab_2x2_a")), 1e-10, "independent",
  "(ad-bc)/(ad+bc)",
  quote(corr(tab = fx("tab_2x2_a"), measure = "yule_q")$.estimate))

s0_assert("IND-YULEY", "yule_y", "estimate", "tab_2x2_a",
  ind_yule_y(fx("tab_2x2_a")), 1e-10, "independent",
  "(sqrt(ad)-sqrt(bc))/(sqrt(ad)+sqrt(bc))",
  quote(corr(tab = fx("tab_2x2_a"), measure = "yule_y")$.estimate))

s0_assert("IND-THEILU", "theil_u", "estimate", "tab_3x3_a",
  ind_theil_u(fx("tab_3x3_a")), 1e-8, "independent",
  "U(y|x) = (H(X)+H(Y)-H(X,Y))/H(Y)",
  quote(corr(tab = fx("tab_3x3_a"), measure = "theil_u")$.estimate))

s0_assert("IND-GKLAMBDA", "gk_lambda", "estimate", "tab_3x3_a",
  ind_gk_lambda_yx(fx("tab_3x3_a")), 1e-10, "independent",
  "lambda(y|x) = (sum_i max_j n_ij - max_j n_.j)/(n - max_j n_.j)",
  quote(corr(tab = fx("tab_3x3_a"), measure = "gk_lambda")$.estimate))

# RESOLVED 2026-07-30: package implements the BIAS-CORRECTED (U-statistic) dCor,
# not the classical V-statistic of Szekely-Rizzo-Bakirov 2007. The U version is
# SIGNED and centred at 0 under independence; 62% of n=50 null samples are negative.
s0_assert("IND-DCOR-USTAT", "dcor", "estimate", "xy_dcor",
  { u<-fx("xy_dcor")$x; v<-fx("xy_dcor")$y; n<-length(u)
    Uc<-function(M){R<-rowSums(M);Cc<-colSums(M);S<-sum(M)
      Z<-M-R[row(M)]/(n-2)-Cc[col(M)]/(n-2)+S/((n-1)*(n-2));diag(Z)<-0;Z}
    A<-Uc(as.matrix(dist(u))); B<-Uc(as.matrix(dist(v)))
    ip<-function(P,Q) sum(P*Q)/(n*(n-3))
    U<-ip(A,B)/sqrt(ip(A,A)*ip(B,B)); sign(U)*sqrt(abs(U)) }, 1e-8, "independent",
  "bias-corrected U-statistic dCor, signed sqrt [package convention]",
  quote(corr(list(fx("xy_dcor")$x, fx("xy_dcor")$y), measure = "dcor")$.estimate))

s0_assert("IND-ICC-3-1", "icc", "estimate", "icc_M",
  ind_icc_3_1(fx("icc_M")), 1e-8, "independent",
  "Shrout-Fleiss ICC(3,1) = (MSR-MSE)/(MSR+(k-1)MSE)",
  quote(corr(fx("icc_M"), measure = "icc", model = "2way", type = "consistency",
             unit = "single")$.estimate))

# ═══════════════════════════════════════════════════════════════════════════
# TIER 4 — PUBLISHED-VALUE ASSERTIONS  (added 0.31.42)
# Reference values taken from a peer-reviewed source, not reimplemented here
# and not derivable from package code. These are the only assertions in Stage 0
# that would catch corrInfer being self-consistently wrong.
# ═══════════════════════════════════════════════════════════════════════════

# Fixture: exact Pearson r = 0.8 at n = 53, the worked example of
# Bonett & Wright (2000) Sec.4. Constructed by orthogonalising the error against
# x and rescaling, so cor(x, y) is 0.8 to machine precision rather than
# approximately -- the published limits are only meaningful at the stated r.
tr_fixture("xy_bw53", {
  set.seed(4); .bx <- rnorm(53); .be <- rnorm(53)
  .be <- resid(lm(.be ~ .bx)); .bx <- scale(.bx)[, 1]; .be <- scale(.be)[, 1]
  list(x = .bx, y = 0.8 * .bx + sqrt(1 - 0.64) * .be)
})

# BW 2000 Sec.4 publishes the Fisher interval for this case as approximately
# (.6758, .880) with width .2042. corrInfer returns (0.675848, 0.880006), width
# 0.204157 -- agreeing to the precision the paper prints. Tolerance is set to
# 5e-5, i.e. half a unit in the last published digit of the lower limit.
s0_assert("PUB-BW2000-CI-LO", "pearson", "ci_lower", "xy_bw53",
  0.6758, 5e-5, "published",
  "Bonett & Wright 2000 Psychometrika 65(1):23-28, Sec.4 worked example",
  quote(ci(corr(list(fx("xy_bw53")$x, fx("xy_bw53")$y),
                measure = "pearson", method = "Fisher_z"), alpha = 0.05)[["lower"]]))

s0_assert("PUB-BW2000-CI-HI", "pearson", "ci_upper", "xy_bw53",
  0.880, 5e-4, "published",
  "Bonett & Wright 2000 Psychometrika 65(1):23-28, Sec.4 worked example",
  quote(ci(corr(list(fx("xy_bw53")$x, fx("xy_bw53")$y),
                measure = "pearson", method = "Fisher_z"), alpha = 0.05)[["upper"]]))

s0_assert("PUB-BW2000-CI-WIDTH", "pearson", "ci_width", "xy_bw53",
  0.2042, 5e-5, "published",
  "Bonett & Wright 2000 Psychometrika 65(1):23-28, Sec.4: w_o ~= .2042",
  quote({ k <- ci(corr(list(fx("xy_bw53")$x, fx("xy_bw53")$y),
                       measure = "pearson", method = "Fisher_z"), alpha = 0.05)
          k[["upper"]] - k[["lower"]] }))

# Literal argument pair for the .bw_se() coefficient checks, registered as a
# fixture so the truth registry has a provenance row for them like everything else.
tr_fixture("bw_c2_args", list(theta = c(0.5, 0.9), n = 200L))

# BW 2000 Eq.3 fixes the Spearman rank-inflation constant at c^2 = 1 + theta^2/2.
# This pins the COEFFICIENT against the paper. It is deliberately an assertion
# and not a comment, because measurement (OPEN-24) shows the true Fisher-scale
# inflation is nearer sqrt(1 + 0.3*theta^2): anyone "correcting" .bw_se() toward
# the measured value would be departing from the cited source, and that must be
# a deliberate, visible act rather than a silent edit.
s0_assert("PUB-BW2000-C2-R05", "spearman", "z_se_coefficient", "bw_c2_args",
  1.125, 1e-12, "published",
  "Bonett & Wright 2000 Eq.3: c^2 = 1 + theta^2/2; at theta = 0.5 this is 1.125",
  quote(corrInfer:::.bw_se(0.5, 200)^2 * (200 - 3)))

s0_assert("PUB-BW2000-C2-R09", "spearman", "z_se_coefficient", "bw_c2_args",
  1.405, 1e-12, "published",
  "Bonett & Wright 2000 Eq.3: c^2 = 1 + theta^2/2; at theta = 0.9 this is 1.405",
  quote(corrInfer:::.bw_se(0.9, 200)^2 * (200 - 3)))

tr_fixture("tab_mcc_open25", matrix(c(40,10,10, 10,40,10, 10,10,70), 3, 3, byrow = TRUE))

# ── OPEN-25 regression guards (0.31.42) ───────────────────────────────────────
# Before 0.31.42 these two were bit-identical at 0.99144536, because
# .compute_power_exact() ignored the variance it was handed. They can now only
# both fail for one reason.
s0_assert("REG-OPEN25-MCC-DELTA", "mcc", "power", "tab_mcc_open25",
  0.99994132, 1e-7, "identity",
  "OPEN-25: power from V = .mcc_var_from_fit(), delta method, Fisher scale",
  quote(power(corr(conf_mat = fx("tab_mcc_open25"), measure = "mcc", method = "delta"),
              n = 200, r0 = 0, r1 = 0.3)$power))

s0_assert("REG-OPEN25-MCC-HAWKINS", "mcc", "power", "tab_mcc_open25",
  0.99271250, 1e-7, "identity",
  "OPEN-25: same table, Hawkins V (74% larger) must give a DIFFERENT power",
  quote(power(corr(conf_mat = fx("tab_mcc_open25"), measure = "mcc", method = "Hawkins"),
              n = 200, r0 = 0, r1 = 0.3)$power))

# ── 0.32.2 / 0.32.3 regression guards ─────────────────────────────────────────
# B-106: ties scored 0 instead of 1/2 until 0.32.3. xy_bin is untied, so nothing
# here could see it. Reference is base R's Mann-Whitney U.
tr_fixture("xy_bin_tied", list(x = rep(0:1, c(25, 20)),
                               y = rep(c(1:5, 1:5), c(9, 7, 5, 3, 1, 3, 4, 5, 5, 3))))
.u_tied <- unname(suppressWarnings(stats::wilcox.test(
  fx("xy_bin_tied")$y[fx("xy_bin_tied")$x == 1],
  fx("xy_bin_tied")$y[fx("xy_bin_tied")$x == 0])$statistic)) / (25 * 20)

s0_assert("IND-RANKBIS-TIED", "rank_biserial", "estimate", "xy_bin_tied",
  2 * .u_tied - 1, 1e-12, "independent",
  "2U/(n1 n0) - 1 with half credit for ties; stats::wilcox.test",
  quote(corr(list(fx("xy_bin_tied")$x, fx("xy_bin_tied")$y),
             measure = "rank_biserial")$.estimate))

s0_assert("IND-AUC-TIED", "auc_delong", "estimate", "xy_bin_tied",
  .u_tied, 1e-12, "independent",
  "U/(n1 n0) with half credit for ties; stats::wilcox.test",
  quote(corr_auc(fx("xy_bin_tied")$y, fx("xy_bin_tied")$x)$.estimate))

# B-108: on equal uniform margins tau_b, tau_c and D plan identically, and the
# hybrid closed form is short enough to restate here.
.plan55 <- local({
  v0 <- 4/9 * ((1 - 1/25) / (1 - 1/5))^2; v1 <- v0 * (1 - 0.3^2); z <- qnorm(.975)
  n <- 4; while (pnorm((.3 - z*sqrt(v0/n))/sqrt(v1/n)) +
                 pnorm((-.3 - z*sqrt(v0/n))/sqrt(v1/n)) < .8) n <- n + 1; n })
for (.m in c("tau_b", "tau_c", "somers_d"))
  s0_assert(paste0("REG-B108-SIZE-", toupper(.m)), .m, "size", "xy_ord",
    .plan55, 1e-9, "independent",
    "B-108 hybrid planning variance, uniform 5-point margins, r1 = .3, 80%",
    bquote(size(corr(list(fx("xy_ord")$x, fx("xy_ord")$y), measure = .(.m)),
                r1 = 0.3, margins = rep(0.2, 5))$n))

# ── 0.32.4 wrong estimates and SEs (B-113 to B-120) ───────────────────────────
# Every reference below comes from outside the package: a printed table, a
# closed form restated here, or a numerical answer that needs no package code.

# B-114. Cohen (1960) Table 2 counts. SE = the Fleiss, Cohen & Everitt (1969)
# large-sample formula, restated here from the table alone.
tr_fixture("tab_cohen60", matrix(c(88,14,18, 10,40,10, 2,6,12), 3, 3, byrow = TRUE))
.fce_se <- function(tab, W) {
  N <- sum(tab); P <- tab/N; r <- rowSums(P); c <- colSums(P)
  pe <- sum(W*outer(r, c)); k <- (sum(W*P) - pe)/(1 - pe)
  B <- W - outer(as.numeric(W %*% c), as.numeric(t(W) %*% r), "+")*(1 - k)
  sqrt((sum(P*B^2) - (k - pe*(1 - k))^2)/(N*(1 - pe)^2)) }
for (.m in c("delta", "Fleiss")) {
  s0_assert(paste0("PUB-KAPPA-SE-", toupper(.m)), "kappa", "se", "tab_cohen60",
    .fce_se(fx("tab_cohen60"), diag(3)), 1e-10, "published",
    "Fleiss, Cohen & Everitt 1969 large-sample SE on Cohen 1960 Table 2",
    bquote(corr_kappa(tab = fx("tab_cohen60"), method = .(.m))$.se))
  s0_assert(paste0("PUB-KAPPA-QUAD-SE-", toupper(.m)), "kappa", "se", "tab_cohen60",
    .fce_se(fx("tab_cohen60"), 1 - outer(1:3, 1:3, "-")^2/4), 1e-10, "published",
    "Fleiss, Cohen & Everitt 1969 large-sample SE, quadratic weights",
    bquote(corr_kappa(tab = fx("tab_cohen60"), estimand = "quadratic",
                      method = .(.m))$.se))
}

# B-115. Shrout & Fleiss (1979) Table 2 ratings, eq. (7).
tr_fixture("mat_sf79", matrix(c(9,2,5,8, 6,1,3,2, 8,4,6,8, 7,1,2,6, 10,5,6,9, 6,2,4,7),
                              6, 4, byrow = TRUE))
.sf7 <- local({
  Y <- fx("mat_sf79"); n <- 6; k <- 4; m <- mean(Y)
  B <- k*sum((rowMeans(Y) - m)^2)/(n - 1); J <- n*sum((colMeans(Y) - m)^2)/(k - 1)
  E <- (sum((Y - m)^2) - (n - 1)*B - (k - 1)*J)/((n - 1)*(k - 1))
  r <- (B - E)/(B + (k - 1)*E + k*(J - E)/n); a <- k*r*J/E
  b <- n*(1 + (k - 1)*r) - k*r
  v <- (k - 1)*(n - 1)*(a + b)^2/((n - 1)*a^2 + b^2); D <- k*J + (k*n - k - n)*E
  F1 <- qf(.975, n - 1, v); F2 <- qf(.975, v, n - 1)
  c(n*(B - F1*E)/(F1*D + n*B), n*(F2*B - E)/(D + n*F2*B)) })
for (.i in 1:2)
  s0_assert(paste0("PUB-ICC21-CI-", c("LO", "HI")[.i]), "icc", c("ci_lower", "ci_upper")[.i],
    "mat_sf79", .sf7[.i], 1e-9, "published",
    "Shrout & Fleiss 1979 eq. (7) on their Table 2 ratings",
    bquote(corr_icc(fx("mat_sf79"), model = "2way", type = "agreement",
                    unit = "single")[[.(c(".ci_lower", ".ci_upper")[.i])]]))

# B-120. The 2x2 tetrachoric table is saturated, so the fitted rho must return
# the observed cell. Reference: independent quadrature of the bivariate normal.
tr_fixture("tab_tetra_nearequal", matrix(c(135,36, 36,93), 2, 2, byrow = TRUE))
.tet <- local({ h <- qnorm(171/300)
  uniroot(function(r) integrate(function(x) pnorm((h - r*x)/sqrt(1 - r^2))*dnorm(x),
                                -Inf, h, rel.tol = 1e-11)$value - 135/300,
          c(0, .99), tol = 1e-12)$root })
s0_assert("IND-TETRA-NEAREQUAL", "tetrachoric", "estimate", "tab_tetra_nearequal",
  .tet, 1e-6, "independent",
  "root of Phi2(h,k;rho) = a/n by separate quadrature; 0.32.3 returned about -1",
  quote(corr_tetrachoric(tab = fx("tab_tetra_nearequal"))$.estimate))
s0_assert("IND-TETRA-INDEP-SE", "tetrachoric", "se", "tab_2x2_a",
  pi/(2*sqrt(200)), 1e-6, "independent",
  "median split, independence: SE(rho) = (pi/2)/sqrt(n)",
  quote(corr_tetrachoric(tab = matrix(50, 2, 2))$.se))

# B-117/B-118. Jackknife-free closed forms on fixed data.
s0_assert("IND-CCC-SE", "ccc", "z_se", "xy_cont",
  local({ x <- fx("xy_cont")$x; y <- fx("xy_cont")$y; n <- length(x); r <- cor(x, y)
          u2 <- (mean(x) - mean(y))^2/(sd(x)*sd(y))
          p <- 2*cov(x, y)/(var(x) + var(y) + (mean(x) - mean(y))^2)
          sqrt(((1 - r^2)*p^2/((1 - p^2)*r^2) + 2*p^3*(1 - p)*u2/(r*(1 - p^2)^2) -
                p^4*u2^2/(2*r^2*(1 - p^2)^2))/(n - 2)) }),
  1e-10, "independent", "Lin 1989 variance with the last two coefficients 2 and 1/2",
  quote(corr_ccc(fx("xy_cont")$x, fx("xy_cont")$y)$.z_se))
.bis_if <- local({ x <- fx("xy_bin")$x; y <- fx("xy_bin")$y; n <- length(x)
  x <- as.integer(x == max(x)); p <- mean(x)
  zx <- (x - p)/sqrt(p*(1 - p)); zy <- (y - mean(y))/sqrt(mean((y - mean(y))^2))
  r <- mean(zx*zy); i <- zx*zy - r*(zx^2 + zy^2)/2
  g <- function(p) sqrt(p*(1 - p))/dnorm(qnorm(p))
  gp <- (g(p + 1e-6) - g(p - 1e-6))/2e-6; j <- g(p)*i + r*gp*(x - p)
  c(sqrt(mean(i^2)/(n - 3)), sqrt(mean(j^2)/(n - 3))) })
s0_assert("IND-PBIS-SE", "point_biserial", "se", "xy_bin", .bis_if[1], 1e-10, "independent",
  "influence function of Pearson r with a 0/1 variable",
  quote(corr_point_biserial(fx("xy_bin")$x, fx("xy_bin")$y)$.se))
s0_assert("IND-BIS-SE", "biserial", "se", "xy_bin", .bis_if[2], 1e-8, "independent",
  "influence function of r_pb g(p), g' by finite difference",
  quote(corr_biserial(fx("xy_bin")$x, fx("xy_bin")$y)$.se))

# B-119. Numerical gradient of lambda(Y|X) through the multinomial variance.
s0_assert("IND-LAMBDA-SE", "gk_lambda", "se", "tab_cohen60",
  local({ L <- function(q) { M <- matrix(q, 3, byrow = TRUE); s <- max(colSums(M))
                             (sum(apply(M, 1, max)) - s)/(1 - s) }
          p <- c(t(fx("tab_cohen60")))/200
          g <- vapply(1:9, function(i) { e <- replace(numeric(9), i, 1e-7)
                                         (L(p + e) - L(p - e))/2e-7 }, 0)
          sqrt((sum(p*g^2) - sum(p*g)^2)/200) }),
  1e-7, "independent", "finite-difference gradient, multinomial delta method",
  quote(corr_gk_lambda(tab = fx("tab_cohen60"), method = "delta", direction = "row")$.se))

# B-113. Null variance of tau_b by listing all 5,040 orderings at n = 7.
tr_fixture("xy_ties7", list(x = c(1,1,2,2,2,3,4), y = c(1,2,2,3,3,3,5)))
s0_assert("IND-TAUB-NULLVAR", "tau_b", "null_variance", "xy_ties7",
  local({ pm <- function(v) if (length(v) == 1) matrix(v, 1) else
            do.call(rbind, lapply(seq_along(v), function(i) cbind(v[i], pm(v[-i]))))
          x <- fx("xy_ties7")$x; y <- fx("xy_ties7")$y; ij <- which(upper.tri(diag(7)), TRUE)
          sx <- sign(x[ij[,1]] - x[ij[,2]]); d <- sum(sx^2)*sum(sign(y[ij[,1]] - y[ij[,2]])^2)
          mean(apply(pm(1:7), 1, function(p) { yy <- y[p]
            sum(sx*sign(yy[ij[,1]] - yy[ij[,2]])) })^2)/d }),
  1e-12, "independent", "full enumeration of the permutation distribution, n = 7",
  quote(corrInfer:::.var_taub_null(fx("xy_ties7")$x, fx("xy_ties7")$y)))

# ── 0.32.5 paired compare() and three gradients (B-121 to B-124) ──────────────
# Numerical multinomial SE of any function of a table: no package gradient used.
.num_se <- function(tab, f) { r <- nrow(tab); C <- ncol(tab); N <- sum(tab)
  p <- c(t(tab))/N; g <- function(q) f(matrix(q/sum(q), r, byrow = TRUE))
  d <- vapply(seq_along(p), function(i) { e <- replace(0*p, i, 1e-6)
              (g(p + e) - g(p - e))/2e-6 }, 0)
  sqrt((sum(p*d^2) - sum(p*d)^2)/N) }
tr_fixture("tab_2x4_skew", matrix(c(60, 5, 10, 25, 4, 30, 8, 78), 2, 4, byrow = TRUE))
.V   <- function(M) { E <- outer(rowSums(M), colSums(M))
                      sqrt(sum((M - E)^2/E)/(min(dim(M)) - 1)) }
.tXY <- function(M) { M <- t(M); q <- sum(colSums(M)^2)
                      (sum(rowSums(M^2)/rowSums(M)) - q)/(1 - q) }
.lS  <- function(M) { a <- max(colSums(M)); b <- max(rowSums(M))
                      (sum(apply(M, 1, max)) + sum(apply(M, 2, max)) - a - b)/(2 - a - b) }
s0_assert("IND-V-SE", "cramers_v", "se", "tab_2x4_skew",
  .num_se(fx("tab_2x4_skew"), .V), 1e-6, "independent",
  "finite-difference gradient, multinomial delta method",
  quote(corr_cramers_v(tab = fx("tab_2x4_skew"), method = "delta")$.se))
s0_assert("IND-GKTAU-COL-SE", "gk_tau", "se", "tab_2x4_skew",
  .num_se(fx("tab_2x4_skew"), .tXY), 1e-6, "independent",
  "finite-difference gradient, multinomial delta method, direction = col",
  quote(corr_gk_tau(tab = fx("tab_2x4_skew"), direction = "col", method = "delta")$.se))
s0_assert("IND-LAMBDA-SYM-SE", "gk_lambda", "se", "tab_2x4_skew",
  .num_se(fx("tab_2x4_skew"), .lS), 1e-6, "independent",
  "finite-difference gradient, multinomial delta method, direction = sym",
  quote(corr_gk_lambda(tab = fx("tab_2x4_skew"), direction = "sym", method = "delta")$.se))

# B-121. Two predictors rated on the same subjects. The SE of the difference has
# a second route that never looks at a gradient: leave out one subject at a time
# and take the jackknife SE of the difference itself. The two agree as n grows;
# here the tolerance is 3%, against an error of 74-96% before 0.32.5.
tr_fixture("df_paired3", local({
  k <- 1:600; a <- (k %% 3) + 1
  b <- ifelse(k %% 5 == 0, (a %% 3) + 1, a); c <- ifelse(k %% 7 < 2, (a %% 3) + 1, a)
  data.frame(a = a, b = b, c = ifelse(k %% 10 == 0, b, c)) }))
.jk_diff <- function(d, f) { n <- nrow(d); T3 <- function(x, y) table(factor(x, 1:3), factor(y, 1:3))
  B <- T3(d$a, d$b); C <- T3(d$a, d$c); g <- function(M) f(unclass(M)/sum(M))
  j <- vapply(seq_len(n), function(i) { b <- B; c <- C
    b[d$a[i], d$b[i]] <- b[d$a[i], d$b[i]] - 1; c[d$a[i], d$c[i]] <- c[d$a[i], d$c[i]] - 1
    g(b) - g(c) }, 0)
  sqrt((n - 1)^2/n*var(j)) }
.kap <- function(M) { e <- sum(rowSums(M)*colSums(M)); (sum(diag(M)) - e)/(1 - e) }
.mcc <- function(M) { r <- rowSums(M); c <- colSums(M)
  (sum(diag(M)) - sum(r*c))/sqrt((1 - sum(r^2))*(1 - sum(c^2))) }
.pd <- function(e) bquote({ d <- fx("df_paired3")
  compare(.(e[[1]]), .(e[[2]]), design = "paired")$.se })
s0_assert("IND-PAIRED-MCC-SE", "mcc", "paired_se_ratio", "df_paired3", 1, 0.03, "independent",
  "compare() SE over the jackknife SE of the difference, default methods",
  bquote(.(.pd(list(quote(corr_mcc(data = d, truth = "a", pred = "b")),
                    quote(corr_mcc(data = d, truth = "a", pred = "c"))))) /
         .(.jk_diff(fx("df_paired3"), .mcc))))
s0_assert("IND-PAIRED-KAPPA-SE", "kappa", "paired_se_ratio", "df_paired3", 1, 0.03, "independent",
  "compare() SE over the jackknife SE of the difference, default methods",
  bquote(.(.pd(list(quote(corr_kappa(data = d, rater1 = "a", rater2 = "b")),
                    quote(corr_kappa(data = d, rater1 = "a", rater2 = "c"))))) /
         .(.jk_diff(fx("df_paired3"), .kap))))
s0_assert("IND-PAIRED-V-SE", "cramers_v", "paired_se_ratio", "df_paired3", 1, 0.03, "independent",
  "compare() SE over the jackknife SE of the difference, default methods",
  bquote(.(.pd(list(quote(corr_cramers_v(data = d, row_var = "a", col_var = "b")),
                    quote(corr_cramers_v(data = d, row_var = "a", col_var = "c"))))) /
         .(.jk_diff(fx("df_paired3"), .V))))

# ── 0.32.6 test of tau_b = 0 (B-112) ──────────────────────────────────────────
# Two fixtures, one for each test being the binding one. "x_shape": tau_b = .04
# by cancellation, so the independence SE is too small. "lopsided": 85/15 split,
# where the Hawkins SE is too small.
tr_fixture("xy_xshape", { k <- 1:60
  list(x = (k %% 5) + 1, y = ifelse(k %% 3 == 0, 5 - (k %% 5), (k %% 5) + 1)) })
tr_fixture("xy_lopsided", list(x = rep(0:1, c(17, 3)),
  y = c(1,2,3,4,5,1,2,3,4,5,1,2,3,4,1,2,3, 4,5,4)))
.hawk <- function(x, y) { n <- length(x)
  sx <- sign(outer(x, x, "-")); sy <- sign(outer(y, y, "-"))
  a <- rowSums(sx*sy)/(n - 1); u <- rowSums(sx^2)/(n - 1); v <- rowSums(sy^2)/(n - 1)
  t <- mean(a)/sqrt(mean(u)*mean(v))
  i <- a/sqrt(mean(u)*mean(v)) - t/2*(u/mean(u) + v/mean(v))
  2*pt(-abs(t/sqrt(4/n*var(i))), n - 2) }
.kind <- function(x, y) suppressWarnings(stats::cor.test(x, y, method = "kendall",
                                          exact = FALSE, continuity = FALSE)$p.value)
for (.f in c("xy_xshape", "xy_lopsided")) {
  .x <- fx(.f)$x; .y <- fx(.f)$y; .u <- toupper(sub("xy_", "", .f))
  .call <- function(nt) bquote(corr_tau_b(fx(.(.f))$x, fx(.(.f))$y,
                                          null_test = .(nt))$.p_value)
  s0_assert(paste0("IND-TAUB-INDEP-", .u), "tau_b", "p_value", .f, .kind(.x, .y),
    1e-9, "independent", "stats::cor.test(kendall, exact = FALSE), ties included",
    .call("independence"))
  s0_assert(paste0("IND-TAUB-HAWKINS-", .u), "tau_b", "p_value", .f, .hawk(.x, .y),
    1e-9, "independent", "Hawkins SE restated from sign matrices, t(n-2)",
    .call("Hawkins"))
  s0_assert(paste0("IND-TAUB-ZERO-", .u), "tau_b", "p_value", .f,
    max(.kind(.x, .y), .hawk(.x, .y)), 1e-9, "independent",
    "default test: the larger of the two p-values above",
    bquote(corr_tau_b(fx(.(.f))$x, fx(.(.f))$y)$.p_value))
}

# ── 0.32.7 corr_auc(score, label) (B-103, B-128, OPEN-22) ─────────────────────
# References are written from pair counts, with no ranks and no package code.
tr_fixture("auc_pair", { k <- 1:60; y <- as.integer(k %% 3 == 0)
  list(y = y, s1 = (k * 7) %% 11 + 4 * y, s2 = (k * 5) %% 13 + 2 * y) })
.auc_ref <- function(s, y) {
  P <- outer(s[y == 1], s[y == 0], function(a, b) (a > b) + 0.5 * (a == b))
  list(A = mean(P), v1 = rowMeans(P), v0 = colMeans(P)) }
.a1 <- with(fx("auc_pair"), .auc_ref(s1, y)); .a2 <- with(fx("auc_pair"), .auc_ref(s2, y))
s0_assert("IND-AUC-SE", "auc_delong", "se", "auc_pair",
  sqrt(var(.a1$v1)/20 + var(.a1$v0)/40), 1e-12, "independent",
  "DeLong, DeLong & Clarke-Pearson 1988 SE from the full matrix of pairs",
  quote(corr_auc(fx("auc_pair")$s1, fx("auc_pair")$y)$.se))
s0_assert("IND-AUC-PAIRED-SE", "auc_delong", "paired_se", "auc_pair",
  sqrt(var(.a1$v1 - .a2$v1)/20 + var(.a1$v0 - .a2$v0)/40), 1e-12, "independent",
  "DeLong paired SE from the full matrix of pairs; 0.32.6 gave twice this",
  quote(compare(corr_auc(fx("auc_pair")$s1, fx("auc_pair")$y),
                corr_auc(fx("auc_pair")$s2, fx("auc_pair")$y), design = "paired")$.se))
s0_assert("IND-AUC-TEST", "auc_delong", "p_value", "auc_pair",
  2*pnorm(-abs(qlogis(.a1$A)*.a1$A*(1 - .a1$A)/sqrt(var(.a1$v1)/20 + var(.a1$v0)/40))),
  1e-12, "independent", "logit Wald test of AUC = 0.5; test() default null (OPEN-22)",
  quote(test(corr_auc(fx("auc_pair")$s1, fx("auc_pair")$y))$p_value))
# Hanley & McNeil's exact variance needs Q = P(two cases both beat one control).
# Under two equal-variance normals Q is a bivariate normal probability with
# correlation 1/2, written here as a one-factor integral.
.size_auc <- local({ A <- 0.7; m <- qnorm(A)
  Q <- integrate(function(u) pnorm((m - sqrt(.5)*u)/sqrt(.5))^2*dnorm(u), -Inf, Inf,
                 rel.tol = 1e-10)$value
  pw <- function(n) { a <- round(n/2); b <- n - a
    k <- qlogis(A)*A*(1 - A)/sqrt((A*(1 - A) + (n - 2)*(Q - A^2))/(a*b))
    pnorm(k - qnorm(.975)) + pnorm(-k - qnorm(.975)) }
  n <- 8; while (pw(n) < .8) n <- n + 1; n })
s0_assert("IND-AUC-SIZE", "auc_delong", "n", "auc_pair", .size_auc, 0.5, "independent",
  "n for AUC .7 against .5, equal groups, 80% power; 0.32.6 said 14",
  quote(size(corr_auc(fx("auc_pair")$s1, fx("auc_pair")$y), r1 = 0.7, prop = 0.5)$n))

# B-129: paired Harrell's C and Uno's C, and half credit for tied scores in
# Uno's C. References are written from the full matrix of pairs. The same values
# come from survival::concordance() 3.8-9 (timewt = "n/G2" for Uno).
tr_fixture("surv_pair", { k <- 1:60
  list(t = ((k * 37) %% 61) / 10, s = as.integer(k %% 3 != 0),
       r1 = (k * 7) %% 11 - (k * 37) %% 61 / 10, r2 = round((k * 5) %% 13 / 3 - (k * 37) %% 61 / 30)) })
.conc_ref <- function(d, r, uno) {
  # censoring curve: an event at u comes before a censoring at u (B-130)
  cu <- sort(unique(d$t[d$s == 0]))
  st <- vapply(cu, function(u) 1 - sum(d$t == u & d$s == 0) /
                                   (sum(d$t > u) + sum(d$t == u & d$s == 0)), 0)
  G <- vapply(d$t, function(u) prod(st[cu < u]), 0)
  tau <- if (uno) quantile(d$t, .75) else Inf
  U <- outer(d$t, d$t, "<") | (outer(d$t, d$t, "==") & rep(d$s == 0, each = length(d$t)))
  W <- U * (d$s == 1 & d$t <= tau) * (if (uno) 1/G^2 else 1)
  P <- W * outer(r, r, function(a, b) (a > b) + 0.5 * (a == b))
  C <- sum(P) / sum(W); E <- P - C * W
  list(C = C, psi = (rowSums(E) + colSums(E)) / sum(W)) }
.cr <- function(r, uno) .conc_ref(fx("surv_pair"), fx("surv_pair")[[r]], uno)
s0_assert("IND-UNO-TIED", "uno_c", "estimate", "surv_pair",
  .cr("r2", TRUE)$C, 1e-12, "independent",
  "Uno's C with half credit for tied scores; 0.32.7 gave none (B-129)",
  quote(with(fx("surv_pair"), corr_uno(t, s, r2))$.estimate))
s0_assert("IND-HARRELL-PAIRED-SE", "harrell_c", "paired_se", "surv_pair",
  sqrt(sum((.cr("r1", FALSE)$psi - .cr("r2", FALSE)$psi)^2)), 1e-12, "independent",
  "influence of a difference of two ratios of pair counts (B-129)",
  quote(with(fx("surv_pair"), compare(corr_harrell(t, s, r1), corr_harrell(t, s, r2),
                                      design = "paired"))$.se))
s0_assert("IND-UNO-PAIRED-SE", "uno_c", "paired_se", "surv_pair",
  sqrt(sum((.cr("r1", TRUE)$psi - .cr("r2", TRUE)$psi)^2)), 1e-12, "independent",
  "influence of a difference of two weighted ratios; 0.32.7 was sqrt(n) too small (B-129)",
  quote(with(fx("surv_pair"), compare(corr_uno(t, s, r1), corr_uno(t, s, r2),
                                      design = "paired"))$.se))

# B-130: the same data with times rounded up, so that many subjects share one.
tr_fixture("surv_tied", { d <- fx("surv_pair"); d$t <- ceiling(d$t); d })
.ct <- function(r, uno) .conc_ref(fx("surv_tied"), fx("surv_tied")[[r]], uno)
s0_assert("IND-HARRELL-TIME-TIED", "harrell_c", "estimate", "surv_tied",
  .ct("r1", FALSE)$C, 1e-12, "independent",
  "a subject censored at t outlives an event at t, as in survival::concordance() (B-130)",
  quote(with(fx("surv_tied"), corr_harrell(t, s, r1))$.estimate))
s0_assert("IND-UNO-TIME-TIED", "uno_c", "estimate", "surv_tied",
  .ct("r1", TRUE)$C, 1e-12, "independent",
  "as above, with the censoring curve stepped once per distinct time (B-130)",
  quote(with(fx("surv_tied"), corr_uno(t, s, r1))$.estimate))
s0_assert("IND-UNO-TIME-TIED-SE", "uno_c", "se", "surv_tied",
  sqrt(sum(.ct("r1", TRUE)$psi^2)), 1e-12, "independent",
  "influence SE with tied times; survival::concordance() gives the same (B-130)",
  quote(with(fx("surv_tied"), corr_uno(t, s, r1))$.se))
s0_assert("IND-UNO-ROW-ORDER", "uno_c", "estimate", "surv_tied",
  .ct("r1", TRUE)$C, 1e-12, "independent",
  "the same data with rows reversed; 0.32.8 gave a different answer (B-130)",
  quote(with(fx("surv_tied"), corr_uno(rev(t), rev(s), rev(r1)))$.estimate))

# B-99, B-105: Hand-Till M. Estimates are written from the definition, pair of
# classes by pair of classes. SEs are the delete-one jackknife within classes,
# which uses no U-statistic algebra and is exact for a linear combination of
# two-sample U-statistics.
tr_fixture("ht_4", { i <- 1:80; k <- c(rep(1L, 26), rep(2L, 22), rep(3L, 18), rep(4L, 14))
  mk <- function(a, m, w) { S <- sapply(1:4, function(j) round(((i * a[j]) %% m)/m + w*(k == j), 1))
                            colnames(S) <- 1:4; S }
  list(k = k, S1 = mk(c(7, 11, 13, 17), 19, .5), S2 = mk(c(5, 8, 9, 14), 23, .3),
       s1 = round(k/2 + (i * 7) %% 11 / 5), s2 = round(k/3 + (i * 5) %% 13 / 5)) })
.ht_ref <- function(S, k) {
  auc <- function(hi, lo) mean(outer(hi, lo, function(a, b) (a > b) + 0.5 * (a == b)))
  P <- combn(sort(unique(k)), 2)
  mean(apply(P, 2, function(p) if (is.matrix(S))
    (auc(S[k == p[2], p[2]], S[k == p[1], p[2]]) + auc(S[k == p[1], p[1]], S[k == p[2], p[1]]))/2
    else auc(S[k == p[2]], S[k == p[1]]))) }
.ht_jack <- function(f, k) { j <- vapply(seq_along(k), f, 0)
  sqrt(sum(tapply(j, k, function(u) (length(u) - 1)/length(u) * sum((u - mean(u))^2)))) }
.hd <- fx("ht_4")
.drop <- function(S, i) if (is.matrix(S)) S[-i, ] else S[-i]
.htM <- function(S) .ht_jack(function(i) .ht_ref(.drop(S, i), .hd$k[-i]), .hd$k)
.htD <- function(S, U) .ht_jack(function(i) .ht_ref(.drop(S, i), .hd$k[-i]) -
                                            .ht_ref(.drop(U, i), .hd$k[-i]), .hd$k)
.hq <- function(s, ty) bquote(corr_auc(fx("ht_4")[[.(s)]], fx("ht_4")$k,
                                       estimand = "Hand-Till", score_type = .(ty)))
.hp <- function(s, u, ty) bquote(compare(.(.hq(s, ty)), .(.hq(u, ty)), design = "paired")$.se)
s0_assert("IND-HT-CLASS", "auc_delong", "estimate", "ht_4", .ht_ref(.hd$S1, .hd$k), 1e-12,
  "independent", "Hand & Till 2001: mean of pairwise AUCs, one score per class",
  bquote(.(.hq("S1", "class"))$.estimate))
s0_assert("IND-HT-SHARED", "auc_delong", "estimate", "ht_4", .ht_ref(.hd$s1, .hd$k), 1e-12,
  "independent", "mean of pairwise AUCs, one shared score and ordered classes",
  bquote(.(.hq("s1", "shared"))$.estimate))
s0_assert("IND-HT-CLASS-SE", "auc_delong", "se", "ht_4", .htM(.hd$S1), 1e-10,
  "independent", "delete-one jackknife within classes", bquote(.(.hq("S1", "class"))$.se))
s0_assert("IND-HT-SHARED-SE", "auc_delong", "se", "ht_4", .htM(.hd$s1), 1e-10,
  "independent", "delete-one jackknife within classes", bquote(.(.hq("s1", "shared"))$.se))
s0_assert("IND-HT-CLASS-PAIRED-SE", "auc_delong", "paired_se", "ht_4",
  .htD(.hd$S1, .hd$S2), 1e-10, "independent", "jackknife of the difference",
  .hp("S1", "S2", "class"))
s0_assert("IND-HT-SHARED-PAIRED-SE", "auc_delong", "paired_se", "ht_4",
  .htD(.hd$s1, .hd$s2), 1e-10, "independent", "jackknife of the difference",
  .hp("s1", "s2", "shared"))

# B-131: t cutoff for Hand-Till M with three or more classes. Each class's share
# of the variance comes from the same jackknife; df is Satterthwaite's formula.
.ht_jv <- function(f, k) tapply(vapply(seq_along(k), f, 0), k,
  function(u) (length(u) - 1)/length(u) * sum((u - mean(u))^2))
.ht_df <- function(v, k) sum(v)^2 / sum(v^2 / (tabulate(k) - 1))
.v1 <- .ht_jv(function(i) .ht_ref(.drop(.hd$S1, i), .hd$k[-i]), .hd$k)
.vd <- .ht_jv(function(i) .ht_ref(.drop(.hd$S1, i), .hd$k[-i]) -
                          .ht_ref(.drop(.hd$S2, i), .hd$k[-i]), .hd$k)
.m1 <- .ht_ref(.hd$S1, .hd$k); .dm <- .m1 - .ht_ref(.hd$S2, .hd$k)
.z1 <- sqrt(sum(.v1)) / (.m1 * (1 - .m1)); .dfd <- .ht_df(.vd, .hd$k)
s0_assert("IND-HT-CI-LOWER", "auc_delong", "ci_lower", "ht_4",
  plogis(qlogis(.m1) - qt(.975, .ht_df(.v1, .hd$k)) * .z1), 1e-10, "independent",
  "logit interval, t cutoff with Satterthwaite df from jackknife variances (B-131)",
  bquote(.(.hq("S1", "class"))$.ci_lower))
s0_assert("IND-HT-CONFINT-80", "auc_delong", "ci_upper", "ht_4",
  plogis(qlogis(.m1) + qt(.90, .ht_df(.v1, .hd$k)) * .z1), 1e-10, "independent",
  "the same at another level, through confint()",
  bquote(unname(confint(.(.hq("S1", "class")), level = 0.80)[1, 2])))
s0_assert("IND-HT-TEST-P", "auc_delong", "test_p", "ht_4",
  2 * pt(-abs(qlogis(.m1) - qlogis(.85)) / .z1, .ht_df(.v1, .hd$k)), 1e-10, "independent",
  "test() of M = 0.85 with the same t cutoff",
  bquote(test(.(.hq("S1", "class")), null = 0.85)$p_value))
s0_assert("IND-HT-PAIRED-P", "auc_delong", "p_value", "ht_4",
  2 * pt(-abs(atanh(.dm)) * (1 - .dm^2) / sqrt(sum(.vd)), .dfd), 1e-10, "independent",
  "paired difference, t cutoff with df from the difference's own variances",
  bquote(compare(.(.hq("S1", "class")), .(.hq("S2", "class")), design = "paired")$.p_value))

# B-133: two-class AUC uses the t cutoff when one group is at least 3 times the
# other. 15 against 45 is exactly at the switch; 16 against 45 is just below it.
tr_fixture("auc_uneq", { i <- 1:60; y <- as.integer(i <= 15)
  list(y = y, s1 = round(((i * 7) %% 19)/19 + .35*y, 1),
              s2 = round(((i * 11) %% 23)/23 + .2*y, 1)) })
.ud <- fx("auc_uneq"); .uy <- .ud$y + 1L
.ujv <- function(f) .ht_jv(f, .uy)
.uv1 <- .ujv(function(i) .ht_ref(.ud$s1[-i], .uy[-i]))
.uvd <- .ujv(function(i) .ht_ref(.ud$s1[-i], .uy[-i]) - .ht_ref(.ud$s2[-i], .uy[-i]))
.ua <- .ht_ref(.ud$s1, .uy); .udm <- .ua - .ht_ref(.ud$s2, .uy)
.uz <- sqrt(sum(.uv1)) / (.ua * (1 - .ua))
s0_assert("IND-AUC-UNEQ-CI", "auc_delong", "ci_lower", "auc_uneq",
  plogis(qlogis(.ua) - qt(.975, .ht_df(.uv1, .uy)) * .uz), 1e-10, "independent",
  "15 against 45: t cutoff, Satterthwaite df from jackknife variances (B-133)",
  quote(with(fx("auc_uneq"), corr_auc(s1, y))$.ci_lower))
s0_assert("IND-AUC-UNEQ-PAIRED-P", "auc_delong", "p_value", "auc_uneq",
  2 * pt(-abs(atanh(.udm)) * (1 - .udm^2) / sqrt(sum(.uvd)), .ht_df(.uvd, .uy)), 1e-10,
  "independent", "paired difference, same rule",
  quote(with(fx("auc_uneq"), compare(corr_auc(s1, y), corr_auc(s2, y),
                                     design = "paired"))$.p_value))
.ud2 <- list(y = c(.ud$y, 1L), s1 = c(.ud$s1, .7)); .uy2 <- .ud2$y + 1L
.ua2 <- .ht_ref(.ud2$s1, .uy2)
.uv2 <- .ht_jv(function(i) .ht_ref(.ud2$s1[-i], .uy2[-i]), .uy2)
s0_assert("IND-AUC-NEAR-EQUAL-CI", "auc_delong", "ci_lower", "auc_uneq",
  plogis(qlogis(.ua2) - qnorm(.975) * sqrt(sum(.uv2)) / (.ua2 * (1 - .ua2))), 1e-10,
  "independent", "16 against 45: still the normal cutoff",
  quote(with(fx("auc_uneq"), corr_auc(c(s1, .7), c(y, 1L)))$.ci_lower))
s0_assert("IND-HT-BOOT-DF", "auc_delong", "t_df", "ht_4", .ht_df(.v1, .hd$k), 1e-8,
  "independent", "a bootstrap fit takes the same df (B-134)",
  quote(corr_auc(fx("ht_4")$S1, fx("ht_4")$k, estimand = "Hand-Till", score_type = "class",
                 method = "bootstrap", n_boot = 20)$.t_df))

# B-99, B-24: HUM, one shared score and ordered classes. The reference lists every
# set of one subject per class. In order counts 1, m tied classes count 1/m!, and
# anything else 0 (Nakas & Yiannoutsos 2004, p. 3440). SEs are the jackknife again.
.hum_ref <- function(s, k) {
  g <- as.matrix(expand.grid(split(s, k)))
  up <- rowSums(g[, -1, drop = FALSE] < g[, -ncol(g), drop = FALSE]) == 0
  w <- apply(g[up, , drop = FALSE], 1, function(r) 1/prod(factorial(rle(r)$lengths)))
  sum(w) / nrow(g) }
tr_fixture("hum_3", { i <- 1:36; k <- c(rep(1L, 15), rep(2L, 11), rep(3L, 10))
  list(k = k, s1 = round(((i * 7) %% 17)/17 + .3*k, 1),
              s2 = round(((i * 5) %% 19)/19 + .15*k, 1)) })
.ud3 <- fx("hum_3"); .uk <- .ud3$k
.uj <- function(s) .ht_jv(function(i) .hum_ref(s[-i], .uk[-i]), .uk)
.u1 <- .hum_ref(.ud3$s1, .uk); .uj1 <- .uj(.ud3$s1); .u1z <- sqrt(sum(.uj1)) / (.u1 * (1 - .u1))
.udj <- .ht_jv(function(i) .hum_ref(.ud3$s1[-i], .uk[-i]) - .hum_ref(.ud3$s2[-i], .uk[-i]), .uk)
.ud0 <- .u1 - .hum_ref(.ud3$s2, .uk)
.uq <- function(s) bquote(with(fx("hum_3"), corr_auc(.(as.name(s)), k, estimand = "HUM")))
s0_assert("IND-HUM", "auc_delong", "estimate", "hum_3", .u1, 1e-12, "independent",
  "Nakas & Yiannoutsos 2004, eq. 3 with their tie rule, by listing every triple",
  bquote(.(.uq("s1"))$.estimate))
s0_assert("IND-HUM-SE", "auc_delong", "se", "hum_3", sqrt(sum(.uj1)), 1e-10, "independent",
  "delete-one jackknife within classes", bquote(.(.uq("s1"))$.se))
s0_assert("IND-HUM-CI", "auc_delong", "ci_lower", "hum_3",
  plogis(qlogis(.u1) - qt(.975, .ht_df(.uj1, .uk)) * .u1z), 1e-10, "independent",
  "logit interval, t cutoff with jackknife df", bquote(.(.uq("s1"))$.ci_lower))
s0_assert("IND-HUM-P", "auc_delong", "p_value", "hum_3",
  2 * pt(-abs(qlogis(.u1) - qlogis(1/6)) / .u1z, .ht_df(.uj1, .uk)), 1e-10, "independent",
  "the null is 1/3!, not 1/2", bquote(.(.uq("s1"))$.p_value))
s0_assert("IND-HUM-TEST-P", "auc_delong", "test_p", "hum_3",
  2 * pt(-abs(qlogis(.u1) - qlogis(1/6)) / .u1z, .ht_df(.uj1, .uk)), 1e-10, "independent",
  "test() with no null given also uses 1/3!", bquote(test(.(.uq("s1")))$p_value))
s0_assert("IND-HUM-PAIRED-SE", "auc_delong", "paired_se", "hum_3", sqrt(sum(.udj)), 1e-10,
  "independent", "jackknife of the difference",
  bquote(compare(.(.uq("s1")), .(.uq("s2")), design = "paired")$.se))
s0_assert("IND-HUM-PAIRED-P", "auc_delong", "p_value", "hum_3",
  2 * pt(-abs(atanh(.ud0)) * (1 - .ud0^2) / sqrt(sum(.udj)), .ht_df(.udj, .uk)), 1e-10,
  "independent", "paired difference, t cutoff with the difference's own df",
  bquote(compare(.(.uq("s1")), .(.uq("s2")), design = "paired")$.p_value))
s0_assert("IND-HUM-K2", "auc_delong", "estimate", "auc_uneq", .ua, 1e-12, "independent",
  "with two classes HUM is the AUC, ties included",
  quote(with(fx("auc_uneq"), corr_auc(s1, y, estimand = "HUM"))$.estimate))
s0_assert("IND-HUM-ALL-TIED", "auc_delong", "estimate", "ht_4", 1/24, 1e-12, "independent",
  "a constant score gives chance, 1/K!",
  quote(corr_auc(rep(1, 80), fx("ht_4")$k, estimand = "HUM")$.estimate))

# B-138: several records per person. Obuchowski (1997), Biometrics 53(2), Table 3:
# 65 carotid arteries of 36 patients, two readers. Rows: left and right artery for
# Reader 1, then for Reader 2; NA where one artery had no result.
tr_fixture("mra_1997", { N <- NA
  m <- matrix(c(87,79,87,83, 88,95,94,93, 100,68,100,79, 65,89,61,91, 97,100,97,100,
    100,89,99,88,  77,N,77,N, 94,45,89,44, 89,-11,92,-17, 95,30,91,14, 95,10,95,-122,
    100,19,100,-3,  N,75,N,75, 70,70,73,81, 26,86,27,93, 0,65,8,70, 6,100,23,100,
    76,96,79,95, 44,100,55,100, 73,97,67,94, N,85,N,86, 58,100,60,99, -2,100,-2,100,
    -3,0,-14,-11, 47,-94,-3,-90, -16,75,17,85, 5,-1,-22,-14, -6,N,-52,N, 37,47,38,35,
    42,4,40,6, 55,55,23,45, 4,-13,-87,-65, 49,35,24,9, N,53,N,66, 2,N,-15,N,
    -48,N,-78,N), ncol = 4, byrow = TRUE)
  g <- rep(1:4, c(6, 6, 11, 13))                 # diseased: both, left, right, neither
  d <- data.frame(id = rep(1:36, 2), r1 = c(m[, 1:2]), r2 = c(m[, 3:4]),
                  y = as.integer(c(g %in% c(1, 2), g %in% c(1, 3))))
  d[!is.na(d$r1), ] })
# Equations (4) to (6) for any number of classes. ref(s, k) is the plain estimator;
# a record's component is ref() with that record alone in its class.
.cl_comp <- function(s, k, ref) vapply(seq_along(s), function(i) {
  j <- k != k[i] | seq_along(s) == i; ref(s[j], k[j]) }, 0)
.cl_var <- function(s, k, id, ref, s2 = NULL) {
  e <- .cl_comp(s, k, ref) - ref(s, k)
  if (!is.null(s2)) e <- e - (.cl_comp(s2, k, ref) - ref(s2, k))
  P <- unique(id); cls <- sort(unique(k)); v <- 0
  T <- sapply(cls, function(a) sapply(P, function(p) sum(e[id == p & k == a]) / sum(k == a)))
  for (a in seq_along(cls)) { n <- length(unique(id[k == cls[a]])); v <- v + n/(n-1) * sum(T[, a]^2) }
  for (a in seq_along(cls)) for (b in seq_along(cls)) if (a != b)
    v <- v + length(P)/(length(P)-1) * sum(T[, a] * T[, b])
  n <- sapply(cls, function(a) length(unique(id[k == a]))); w <- n/(n-1) * colSums(T^2)
  c(se = sqrt(v), df = min(sum(w)^2 / sum(w^2/(n-1)), length(P) - 1)) }
.md <- fx("mra_1997"); .mk <- .md$y + 1L
.mq <- function(r) bquote(corr_auc(.(r), "y", data = fx("mra_1997"), id = "id"))
for (.r in list(c("r1", .984, .011), c("r2", .985, .010))) {
  s0_assert(paste0("PUB-CLUST-AUC-", .r[1]), "auc_delong", "estimate", "mra_1997",
    as.numeric(.r[2]), 5.01e-4, "published", "Obuchowski 1997 p. 574, to three decimals",
    bquote(.(.mq(.r[1]))$.estimate))
  s0_assert(paste0("PUB-CLUST-SE-", .r[1]), "auc_delong", "se", "mra_1997",
    as.numeric(.r[3]), 5.01e-4, "published", "Obuchowski 1997 p. 574, to three decimals",
    bquote(.(.mq(.r[1]))$.se)) }
s0_assert("PUB-CLUST-PAIRED-SE", "auc_delong", "paired_se", "mra_1997", .007, 5.01e-4,
  "published", "Obuchowski 1997 p. 574, difference between readers",
  bquote(compare(.(.mq("r1")), .(.mq("r2")), design = "paired")$.se))
.mv <- .cl_var(.md$r1, .mk, .md$id, .ht_ref); .ma <- .ht_ref(.md$r1, .mk)
s0_assert("IND-CLUST-SE", "auc_delong", "se", "mra_1997", .mv[["se"]], 1e-10,
  "independent", "equation (4) coded with plain loops", bquote(.(.mq("r1"))$.se))
s0_assert("IND-CLUST-CI", "auc_delong", "ci_lower", "mra_1997",
  plogis(qlogis(.ma) - qt(.975, .mv[["df"]]) * .mv[["se"]] / (.ma * (1 - .ma))), 1e-10,
  "independent", "logit interval, t cutoff, df at most people - 1",
  bquote(.(.mq("r1"))$.ci_lower))
s0_assert("IND-CLUST-PAIRED-SE", "auc_delong", "paired_se", "mra_1997",
  .cl_var(.md$r1, .mk, .md$id, .ht_ref, .md$r2)[["se"]], 1e-10, "independent",
  "equation (6) coded with plain loops",
  bquote(compare(.(.mq("r1")), .(.mq("r2")), design = "paired")$.se))
.cid <- ((seq_along(.uk) * 5) %% 13) + 1L        # 13 people, records in several classes
s0_assert("IND-CLUST-HUM-SE", "auc_delong", "se", "hum_3",
  .cl_var(.ud3$s1, .uk, .cid, .hum_ref)[["se"]], 1e-10, "independent",
  "equation (4) with three classes, HUM",
  bquote(corr_auc(fx("hum_3")$s1, fx("hum_3")$k, estimand = "HUM", id = .(.cid))$.se))
s0_assert("IND-CLUST-HT-SE", "auc_delong", "se", "hum_3",
  .cl_var(.ud3$s1, .uk, .cid, .ht_ref)[["se"]], 1e-10, "independent",
  "equation (4) with three classes, Hand-Till",
  bquote(corr_auc(fx("hum_3")$s1, fx("hum_3")$k, estimand = "Hand-Till",
                  score_type = "shared", id = .(.cid))$.se))


## == [0.32.15] Several records per person: within, between, means ============
## Data: Bland & Altman 1995, BMJ 310:446, table I (pH and Paco2, 8 subjects).
tr_fixture("ba_1995", data.frame(
  id = rep(1:8, c(4, 4, 9, 5, 8, 6, 3, 8)),
  ph = c(6.68,6.53,6.43,6.33, 6.85,7.06,7.13,7.17, 7.40,7.42,7.41,7.37,7.34,7.35,7.28,
    7.30,7.34, 7.36,7.33,7.29,7.30,7.35, 7.35,7.30,7.30,7.37,7.27,7.28,7.32,7.32,
    7.38,7.30,7.29,7.33,7.31,7.33, 6.86,6.94,6.92, 7.19,7.29,7.21,7.25,7.20,7.19,6.77,6.82),
  co = c(3.97,4.12,4.09,3.97, 5.27,5.37,5.41,5.44, 5.67,3.64,4.32,4.73,4.96,5.04,5.22,
    4.82,5.07, 5.67,5.10,5.53,4.75,5.51, 4.28,4.44,4.32,3.23,4.46,4.72,4.75,4.99,
    4.78,4.73,5.12,4.93,5.03,4.93, 6.85,6.44,6.52, 5.28,4.56,4.34,4.32,4.41,3.69,6.09,5.58)))
.bd <- fx("ba_1995")
.bq <- function(e) bquote(corr_repeated("ph", "co", "id", data = fx("ba_1995"),
                                        estimand = .(e)))
# Reference estimates: linear models and plain covariance components.
.rep_ref <- function(d, e) { g <- factor(d$id); n <- tabulate(g); mx <- tapply(d$ph, g, mean)
  my <- tapply(d$co, g, mean)
  if (e == "within") { j <- n[g] > 1; a <- anova(lm(ph ~ g + co, d[j, ])); s <- a[["Sum Sq"]]
    return(sign(coef(lm(ph ~ co + g, d))[["co"]]) * sqrt(s[2] / (s[2] + s[3]))) }
  if (e == "means") return(cov.wt(cbind(mx, my), n / sum(n), cor = TRUE)$cor[1, 2])
  B <- cov.wt(cbind(mx, my), n / sum(n), method = "ML")$cov * sum(n) / (nlevels(g) - 1)
  R <- cbind(d$ph - mx[g], d$co - my[g]); cov2cor(B - crossprod(R) / (sum(n) - nlevels(g)))[1, 2] }
.rep_loo <- function(e) { r <- .rep_ref(.bd, e)
  z <- sapply(1:8, function(i) atanh(.rep_ref(.bd[.bd$id != i, ], e)))
  c(est = r, z_se = sqrt(7 / 8 * sum((z - mean(z))^2))) }
s0_assert("PUB-REP-WITHIN", "repeated_r", "estimate", "ba_1995", -.51, 5.01e-3,
  "published", "Bland & Altman 1995 p. 446", bquote(.(.bq("within"))$.estimate))
s0_assert("PUB-REP-WITHIN-F", "repeated_r", "F", "ba_1995", 13.1, .05,
  "published", "Bland & Altman 1995 table II, F on 1 and 38 df: r^2 df / (1 - r^2)",
  bquote(local({ r <- .(.bq("within"))$.estimate; r^2 * 38 / (1 - r^2) })))
# Their 0.08 comes from means rounded to two decimals, as printed in their table; the
# unrounded data give 0.070.
s0_assert("PUB-REP-MEANS", "repeated_r", "estimate", "ba_1995", .08, 5.01e-3,
  "published", "Bland & Altman 1995, BMJ 310:633, from the means in their table",
  quote(local({ m <- c(4, 4, 9, 5, 8, 6, 3, 8)
    corr_repeated(rep(c(6.49, 7.05, 7.36, 7.33, 7.31, 7.32, 6.91, 7.12), m),
                  rep(c(4.04, 5.37, 4.83, 5.31, 4.40, 4.92, 6.60, 4.78), m),
                  rep(1:8, m), estimand = "means")$.estimate })))
for (.e in c("within", "between", "means")) { .v <- .rep_loo(.e)
  s0_assert(paste0("IND-REP-EST-", toupper(.e)), "repeated_r", "estimate", "ba_1995",
    .v[["est"]], 1e-10, "independent", "linear models and covariance components",
    bquote(.(.bq(.e))$.estimate))
  s0_assert(paste0("IND-REP-ZSE-", toupper(.e)), "repeated_r", "z_se", "ba_1995",
    .v[["z_se"]], 1e-9, "independent", "refitted with each person left out",
    bquote(.(.bq(.e))$.z_se)) }
s0_assert("IND-REP-DELTA-CI", "repeated_r", "ci_upper", "ba_1995",
  tanh(atanh(.rep_ref(.bd, "within")) + qnorm(.975) / sqrt(47 - 8 - 2)), 1e-10,
  "independent", "rmcorr interval: Fisher z with df 38, SE 1/sqrt(df - 1)",
  bquote(corr_repeated("ph", "co", "id", data = fx("ba_1995"), method = "delta")$.ci_upper))
s0_assert("ID-REP-UNITS", "repeated_r", "paired_estimate", "ba_1995", 0, 1e-12,
  "identity", "correlation does not depend on units",
  quote(local({ d <- fx("ba_1995")
    corr_repeated(d$ph, d$co, d$id)$.estimate -
      corr_repeated(3 * d$ph + 2, d$co / 7, d$id)$.estimate })))
s0_assert("IND-REP-PAIRED-SE", "repeated_r", "paired_se", "ba_1995", {
  .bd2 <- transform(.bd, ph = ph + .05 * sin(seq_along(ph))); .z <- function(d) sapply(1:8,
    function(i) atanh(.rep_ref(d[d$id != i, ], "within")))
  .u <- (1 - .rep_ref(.bd, "within")^2) * scale(.z(.bd), scale = FALSE) -
        (1 - .rep_ref(.bd2, "within")^2) * scale(.z(.bd2), scale = FALSE)
  sqrt(7 / 8 * sum(.u^2)) }, 1e-9, "independent", "refitted with each person left out",
  quote(local({ d <- fx("ba_1995"); p2 <- d$ph + .05 * sin(seq_along(d$ph))
    compare(corr_repeated(d$ph, d$co, d$id), corr_repeated(p2, d$co, d$id),
            design = "paired")$.se })))
# Within-person AUC: a plain mean of each person's AUC, and its standard error.
.wa <- sapply(split(.md, .md$id), function(d) if (length(unique(d$y)) < 2) NA else
  mean(outer(d$r1[d$y == 1], d$r1[d$y == 0], ">")) +
  mean(outer(d$r1[d$y == 1], d$r1[d$y == 0], "==")) / 2)
.wu <- (.ud3$k[.ud3$k < 3] == 2) + 0; .wd <- data.frame(s = .ud3$s1[.ud3$k < 3], y = .wu,
  id = (seq_along(.wu) * 5) %% 7)
.wb <- na.omit(sapply(split(.wd, .wd$id), function(d) if (length(unique(d$y)) < 2) NA else
  .ht_ref(d$s, d$y + 1L)))
s0_assert("IND-WITHIN-AUC", "auc_delong", "estimate", "mra_1997", mean(.wa, na.rm = TRUE),
  1e-12, "independent", "mean of each person's AUC, coded with outer()",
  quote(suppressWarnings(corr_auc("r1", "y", data = fx("mra_1997"), id = "id",
                                  estimand = "within"))$.estimate))
s0_assert("IND-WITHIN-AUC-SE", "auc_delong", "se", "hum_3", sd(.wb) / sqrt(length(.wb)),
  1e-12, "independent", "sd / sqrt(people) of each person's AUC",
  bquote(suppressWarnings(corr_auc(.(.wd$s), .(.wd$y), id = .(.wd$id),
                                   estimand = "within"))$.se))


## == [0.32.16] One-vs-rest averages ==========================================
tr_fixture("ovr_4", list(k = c(1, 2, 4, 1, 1, 3, 2, 3, 4, 1, 1, 2, 1, 2, 1, 1, 1, 3, 2, 3, 3, 3, 1, 1, 1, 2, 2, 4,
    1, 4, 2, 1, 1, 1, 1, 2, 2, 2, 1, 1, 3, 1, 3, 2, 4, 2, 3, 1, 3, 2, 1, 2, 4, 4, 4, 1,
    1, 1, 1, 1),
  S = cbind(`1` = c(0.31, 0.38, 0.57, 0.63, 0.69, 0.2, 0.09, 0.01, 0.03, 0.38, 0.9, 0.02, 0.19, 0.43,
    0.49, 0.56, 0.36, 0.16, 0.16, 0.14, 0.72, 0.1, 0.34, 0.45, 0.57, 0.03, 0.19, 0.21,
    0.36, 0.11, 0.02, 0.63, 0.3, 0.38, 0.26, 0.13, 0.03, 0.07, 0.22, 0.5, 0.08, 0.48,
    0.3, 0.17, 0.31, 0.09, 0.25, 0.62, 0.18, 0.08, 0.74, 0.04, 0.12, 0.18, 0.28, 0.11,
    0.85, 0.3, 0.69, 0.34),
  `2` = c(0.21, 0.11, 0.11, 0.17, 0.15, 0.11, 0.5, 0.04, 0.13, 0.14, 0.01, 0.44, 0.16, 0.21,
    0.27, 0.28, 0.27, 0.04, 0.39, 0.59, 0.06, 0.42, 0.62, 0.33, 0.06, 0.42, 0.05, 0.39,
    0.16, 0.07, 0.46, 0.23, 0.06, 0.02, 0.64, 0.65, 0.41, 0.8, 0.07, 0.06, 0.34, 0.03,
    0.07, 0.43, 0.42, 0.49, 0.13, 0.07, 0.28, 0.51, 0.07, 0.57, 0.41, 0.48, 0.1, 0.05,
    0.03, 0.15, 0.07, 0.14),
  `3` = c(0.21, 0.28, 0.04, 0.16, 0.03, 0.65, 0.18, 0.65, 0.11, 0.19, 0, 0.48, 0.09, 0.32,
    0.18, 0.06, 0.32, 0.65, 0.32, 0.26, 0.11, 0.25, 0.01, 0.05, 0.23, 0.09, 0.42, 0.08,
    0.36, 0.05, 0.46, 0.05, 0.45, 0.23, 0.06, 0.13, 0.19, 0.06, 0.61, 0.07, 0.51, 0.32,
    0.36, 0.29, 0.17, 0.4, 0.57, 0.23, 0.2, 0.28, 0.15, 0.16, 0.12, 0.08, 0.19, 0.12,
    0.05, 0.44, 0.19, 0.42),
  `4` = c(0.28, 0.23, 0.28, 0.04, 0.13, 0.05, 0.22, 0.29, 0.73, 0.28, 0.08, 0.05, 0.57, 0.04,
    0.06, 0.1, 0.05, 0.16, 0.13, 0, 0.11, 0.23, 0.03, 0.17, 0.14, 0.46, 0.34, 0.32,
    0.11, 0.78, 0.07, 0.09, 0.18, 0.38, 0.05, 0.09, 0.37, 0.07, 0.09, 0.37, 0.07, 0.16,
    0.27, 0.12, 0.09, 0.02, 0.05, 0.08, 0.34, 0.14, 0.04, 0.23, 0.34, 0.26, 0.42, 0.72,
    0.06, 0.11, 0.06, 0.1))))
.ov <- fx("ovr_4"); .on <- length(.ov$k); .owin <- function(x, y) (x > y) + (x == y) / 2
.oq <- function(e) bquote(suppressWarnings(corr_auc(fx("ovr_4")$S, fx("ovr_4")$k,
                                                    estimand = .(paste0(e, "-OVR")))))
# Per-subject influence with plain loops: how far subject i's own comparisons sit from
# the average, as a case and as a control.
.ovr_ref <- function(S, k, e) { n <- length(k); K <- ncol(S); nk <- tabulate(k)
  A <- sapply(1:K, function(a) mean(outer(S[k == a, a], S[k != a, a], .owin)))
  if (e == "micro") { own <- S[cbind(1:n, k)]
    P <- sapply(1:n, function(i) sapply(1:n, function(j) mean(.owin(own[i], S[j, -k[j]]))))
    M <- mean(P); return(sqrt(sum((rowMeans(P) + colMeans(P) - 2 * M)^2) / (n * (n - 1)))) }
  w <- if (e == "macro") rep(1 / K, K) else nk / n; M <- sum(w * A)
  psi <- sapply(1:n, function(i) sum(sapply(1:K, function(a) { r <- n - nk[a]
    if (k[i] == a) w[a] * (mean(.owin(S[i, a], S[k != a, a])) - A[a]) / sqrt(nk[a] * (nk[a] - 1))
    else w[a] * (mean(.owin(S[k == a, a], S[i, a])) - A[a]) / sqrt(r * (r - 1)) })) +
    if (e == "weighted") (A[k[i]] - M) / sqrt(n * (n - 1)) else 0)
  sqrt(sum(psi^2)) }
for (.r in list(c("macro", 0.835417333053), c("weighted", 0.849022727273),
                c("micro", 0.846898148148))) {
  s0_assert(paste0("IND-OVR-", toupper(.r[1])), "auc_delong", "estimate", "ovr_4",
    as.numeric(.r[2]), 1e-11, "independent",
    "scikit-learn 1.9.1 roc_auc_score on the indicator matrix", bquote(.(.oq(.r[1]))$.estimate))
  s0_assert(paste0("IND-OVR-SE-", toupper(.r[1])), "auc_delong", "se", "ovr_4",
    .ovr_ref(.ov$S, .ov$k, .r[1]), 1e-10, "independent", "influence coded with plain loops",
    bquote(.(.oq(.r[1]))$.se)) }
# Chance for micro: every subject's label moved to every other subject's scores, and the
# negatives likewise, averaged over all pairs of different draws.
s0_assert("IND-OVR-CHANCE", "auc_delong", "null", "ovr_4", {
  .p <- tabulate(.ov$k) / .on; .c <- 0
  for (a in 1:4) for (b in 1:4) .c <- .c + .p[a] * (1 - .p[b]) / 3 *
    (if (a == b) 0.5 else mean(outer(.ov$S[, a], .ov$S[, b], .owin))); .c },
  1e-12, "independent", "class frequencies and pairs of score columns, coded directly",
  bquote(.(.oq("micro"))$.null))
tr_fixture("ovr_const", list(k = rep(1:3, c(70, 20, 10)),
  S = matrix(c(.7, .2, .1), 100, 3, byrow = TRUE, dimnames = list(NULL, 1:3))))
s0_assert("IND-OVR-CHANCE-CONSTANT", "auc_delong", "estimate", "ovr_const", {
  .q <- c(.7, .2, .1); .w <- (1 - .q) / 2
  sum(outer(1:3, 1:3, function(a, b) .q[a] * .w[b] * .owin(.q[a], .q[b]))) }, 1e-12,
  "independent", "everyone predicted the class frequencies .7, .2, .1: chance is not .5",
  quote(suppressWarnings(corr_auc(fx("ovr_const")$S, fx("ovr_const")$k,
                                  estimand = "micro-OVR"))$.estimate))
s0_assert("ID-OVR-K2", "auc_delong", "se", "ovr_4", 0, 1e-12, "identity",
  "with two classes, macro one-vs-rest is Hand-Till",
  quote(local({ o <- fx("ovr_4"); i <- o$k < 3; S <- o$S[i, 1:2]
    corr_auc(S, o$k[i], estimand = "macro-OVR")$.se -
      corr_auc(S, o$k[i], estimand = "Hand-Till", score_type = "class")$.se })))


## == [0.32.17] Brier score ===================================================
# Brier 1950, table 1: ten forecasts of rain, and rain on occasions 2, 3 and 4. His score
# sums over both classes, which is twice ours for two classes.
tr_fixture("brier_1950", list(p = c(.7, .9, .8, .4, .2, 0, 0, 0, 0, .1),
                              y = c(0, 1, 1, 1, 0, 0, 0, 0, 0, 0)))
.br <- function(p) bquote(2 * suppressWarnings(corr_brier(.(p), fx("brier_1950")$y,
                                                          estimand = "score"))$.estimate)
s0_assert("PUB-BRIER-T1", "brier", "estimate", "brier_1950", 0.19, 1e-12, "published",
  "Brier 1950 p.2, table 1", .br(quote(fx("brier_1950")$p)))
s0_assert("PUB-BRIER-CLIM", "brier", "estimate", "brier_1950", 0.44, 1e-12, "published",
  "Brier 1950 p.2, .2 on every occasion", .br(rep(.2, 10)))
s0_assert("PUB-BRIER-REF", "brier", "null", "brier_1950", 0.42, 1e-12, "published",
  "Brier 1950 p.2 eq (4), the best constant forecast",
  quote(2 * corr_brier(fx("brier_1950")$p, fx("brier_1950")$y)$.brier$reference))
# Four classes: refit without each subject, from the definition.
.b4 <- function(S, k) { P <- S / rowSums(S); p <- table(k) / length(k)
  c(mean(sapply(seq_along(k), function(i) sum((P[i, ] - (1:4 == k[i]))^2))), 1 - sum(p^2)) }
.bv <- .b4(.ov$S, .ov$k); .bn <- length(.ov$k)
.bl <- sapply(1:.bn, function(i) log(.b4(.ov$S[-i, ], .ov$k[-i])))
.jse <- function(v) sqrt((length(v) - 1) / length(v) * sum((v - mean(v))^2))
.bq <- function(...) as.call(c(quote(corr_brier),
  quote(fx("ovr_4")$S / rowSums(fx("ovr_4")$S)), quote(fx("ovr_4")$k), list(...)))
s0_assert("IND-BRIER-SKILL", "brier", "estimate", "ovr_4", 1 - .bv[1] / .bv[2], 1e-12,
  "independent", "definition coded with loops", bquote(.(.bq())$.estimate))
s0_assert("IND-BRIER-SKILL-SE", "brier", "se", "ovr_4", .jse(.bl[1, ] - .bl[2, ]), 1e-10,
  "independent", "log(1 - skill), refitted without each subject", bquote(.(.bq())$.z_se))
s0_assert("IND-BRIER-SCORE-SE", "brier", "se", "ovr_4", .jse(.bl[1, ]), 1e-10,
  "independent", "log(score), refitted without each subject",
  bquote(.(.bq(estimand = "score"))$.z_se))
.bi <- rep(1:20, 3)
s0_assert("IND-BRIER-ID-SE", "brier", "se", "ovr_4", {
  .l <- sapply(1:20, function(g) diff(log(.b4(.ov$S[.bi != g, ], .ov$k[.bi != g]))))
  .jse(.l) }, 1e-10, "independent", "20 people, 3 records each, refitted without each person",
  bquote(.(.bq(id = .bi))$.z_se))
# Survival. s is a Cox model's prediction for time 2; times are rounded, so there are ties.
tr_fixture("brier_surv", list(
  t = c(2.75, 2.25, 0.75, 1.5, 0.5, 1.25, 0.25, 2.25, 2.75, 4.25, 0.75, 1, 0.75, 3.25,
    0.75, 1.5, 0.25, 1, 7.25, 1.75, 0.25, 0.25, 2.5, 1.5, 1.75, 1.25, 8.75, 1, 3.5, 4,
    2.25, 2, 1.25, 1, 0.5, 2, 0.25, 0.75, 3.5, 3.5, 1.25, 2.25, 0.5, 1, 0.25, 1.75,
    4.75, 0.25, 1.5, 2, 0.25, 3.75, 3, 0.25, 3.75, 0.75, 0.75, 0.75, 0.5, 1),
  d = c(0, 1, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 0, 0, 1,
    0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 1, 1, 0, 1, 1, 0, 1,
    0, 1, 0, 1),
  s = c(0.6397542727, 0.4486578100, 0.8304137557, 0.8056588376, 0.0934196714, 0.7231421227,
    0.0668553569, 0.2470745363, 0.4755634975, 0.7382716297, 0.7003295951, 0.5711437377,
    0.8333018875, 0.5434995272, 0.7684197864, 0.4554267609, 0.5309091204, 0.1647307746,
    0.6397542727, 0.6582709601, 0.6634336043, 0.4655286474, 0.5977760324, 0.3383046883,
    0.4350456195, 0.4554267609, 0.5213507250, 0.6859578108, 0.5309091204, 0.7340187754,
    0.7587092229, 0.7253455178, 0.2277634284, 0.8389460638, 0.7096250692, 0.2937111436,
    0.5213507250, 0.0347198363, 0.6451154995, 0.5711437377, 0.8470895716, 0.4520455730,
    0.1647307746, 0.7096250692, 0.1647307746, 0.5681208068, 0.9059296409, 0.1675428075,
    0.2151719111, 0.3833656004, 0.1937567898, 0.5340735127, 0.6979700579, 0.2869394406,
    0.4041271781, 0.2734938853, 0.5116975975, 0.3073381862, 0.0417694403, 0.4384573675)))
.bs <- fx("brier_surv")
.sq <- function(...) as.call(c(quote(corr_brier_surv), quote(fx("brier_surv")$t),
  quote(fx("brier_surv")$d), quote(fx("brier_surv")$s), at = 2, list(...)))
s0_assert("IND-BRIER-SURV", "brier", "estimate", "brier_surv", 0.2129988663, 1e-9,
  "independent", "survival::brier() 3.8-9", bquote(.(.sq(estimand = "score"))$.estimate))
s0_assert("IND-BRIER-SURV-R2", "brier", "estimate", "brier_surv", 0.1476398780, 1e-9,
  "independent", "survival::brier() 3.8-9, rsquared", bquote(.(.sq())$.estimate))
.bsr <- function(t, d, s) {                # Kaplan-Meier products written out
  G <- function(u) prod(as.numeric(sapply(unique(t[d == 0 & t < u]), function(z)
    1 - sum(t == z & d == 0) / sum(t > z | (t == z & d == 0)))))
  S <- prod(sapply(unique(t[d == 1 & t <= 2]), function(z)
    1 - sum(t == z & d == 1) / sum(t >= z)))
  L <- sapply(seq_along(t), function(i)
    if (t[i] > 2 || (t[i] == 2 && !d[i])) (1 - s[i])^2 / G(2)
    else if (d[i]) s[i]^2 / G(t[i]) else 0)
  log(c(mean(L), S * (1 - S))) }
.bsl <- sapply(seq_along(.bs$t), function(i) .bsr(.bs$t[-i], .bs$d[-i], .bs$s[-i]))
s0_assert("IND-BRIER-SURV-SE", "brier", "se", "brier_surv", .jse(.bsl[1, ] - .bsl[2, ]),
  1e-10, "independent", "log(1 - skill), refitted without each person",
  bquote(.(.sq())$.z_se))
s0_assert("ID-BRIER-SURV-K2", "brier", "se", "brier_1950", 0, 1e-12, "identity",
  "nobody censored: the survival score is the two-class score",
  quote(local({ b <- fx("brier_1950")
    corr_brier_surv(ifelse(b$y == 1, 3, 1), rep(1, 10), b$p, at = 2,
                    estimand = "score")$.z_se -
      corr_brier(b$p, b$y, estimand = "score")$.z_se })))


## == [0.32.18] Golden vectors ================================================
# Computed 2026-12-05 in Python from the formulas in the theory document (Sec.8.1), apart
# from the package. The stored SEs divide by n and the package by n - 1, hence .gv_f().
tr_fixture("gv_A", rbind(c(20, 10, 5), c(8, 25, 7), c(2, 8, 15)))
tr_fixture("gv_B", rbind(c(60, 8, 2), c(10, 9, 3), c(3, 2, 3)))
tr_fixture("gv_C", rbind(c(30, 5, 3, 2), c(4, 18, 4, 2), c(2, 3, 12, 3), c(1, 2, 2, 7)))
# X1 by X2 within each level of Y
tr_fixture("gv_paired", array(c(12, 3, 5, 1,  4, 5, 6, 7,  1, 4, 2, 10), c(2, 2, 3)))
tr_fixture("gv_high", array(c(52, 6, 1, 5, 4, 1, 1, 1, 1,   6, 5, 1, 3, 40, 4, 1, 5, 7,
                              1, 2, 1, 1, 6, 6, 0, 3, 36), c(3, 3, 3)))
.gv_d <- function(M) { i <- which(M > 0, arr.ind = TRUE)
                       i[rep(seq_len(nrow(i)), M[i]), , drop = FALSE] }
.gv_f <- function(n) sqrt(n / (n - 1))
.gv <- list(gv_A = c(0.44186147876768833, 0.08309043819731542,
                     0.47625026487565053, 0.08823100734494532),
            gv_B = c(0.43263274885785574, 0.09521792676076783,
                     0.4517616256503996, 0.0992969209316639),
            gv_C = c(0.585939690724698, 0.0739784708208617,
                     0.6374979890981672, 0.07748111478316541))
for (.f in names(.gv)) for (.k in 1:4) local({
  tau <- .k <= 2
  s0_assert(paste0("GOLD-", if (tau) "TAUB" else "RHO", if (.k %% 2) "-" else "-SE-",
                   sub("gv_", "", .f)),
    if (tau) "tau_b" else "spearman", if (.k %% 2) "estimate" else "se", .f,
    .gv[[.f]][.k] * if (.k %% 2) 1 else .gv_f(100), 1e-12, "independent",
    "golden_vectors.json",
    bquote(local({ d <- .gv_d(fx(.(.f)))
      .(as.name(if (tau) "corr_tau_b" else "corr_spearman"))(d[, 1], d[, 2],
        method = "Hawkins")[[.(if (.k %% 2) ".estimate" else ".se")]] })))
})
s0_assert("GOLD-MCC-C", "mcc", "estimate", "gv_C", 0.5388852604944162, 1e-12, "independent",
  "golden_vectors.json", quote(corr_mcc(conf_mat = fx("gv_C"))$.estimate))
# The paired SEs. An independent comparison of gv_high gives 0.0618 where the answer is
# 0.0436, so GOLD-PAIR-gv_high fails if the pairing is ever dropped.
.gv_p <- list(gv_paired = c(60, 0.15423187284082068, 0.3195893155876026),
              gv_high = c(200, 0.04607690539067533, 0.09468230035458472))
for (.f in names(.gv_p)) local({
  v <- .gv_p[[.f]]
  cmp <- function(what, design) bquote(local({ d <- .gv_d(fx(.(.f)))
    compare(corr_tau_b(d[, 1], d[, 3]), corr_tau_b(d[, 2], d[, 3]),
            design = .(design))[[.(what)]] }))
  s0_assert(paste0("GOLD-DELTA-", .f), "tau_b", "compare_estimate", .f, v[2], 1e-12,
    "independent", "golden_vectors.json", cmp(".estimate", "paired"))
  s0_assert(paste0("GOLD-PAIR-", .f), "tau_b", "compare_se", .f, 2 * sqrt(v[3] / (v[1] - 1)),
    1e-12, "independent", "golden_vectors.json", cmp(".se", "paired"))
})
s0_assert("GOLD-INDEP-gv_high", "tau_b", "compare_se", "gv_high",
  0.061654968600107884 * .gv_f(200), 1e-12, "independent", "golden_vectors.json",
  quote(local({ d <- .gv_d(fx("gv_high"))
    compare(corr_tau_b(d[, 1], d[, 3]), corr_tau_b(d[, 2], d[, 3]),
            design = "independent")$.se })))


## == [0.32.19] Which SE the default Spearman interval uses ====================
# Lower 95% limits. gv_A: Hawkins with a t cutoff, from the golden estimate and SE.
# The 2x2 tables have 88% of both variables at one value, so the wider of the two
# intervals is used; there rho is phi, and the Bonett-Wright limit is a closed form.
tr_fixture("sp_bw", rbind(c(77, 11), c(11, 1)))
tr_fixture("sp_hawk", rbind(c(85, 3), c(3, 9)))
.sp_lo <- function(r, z_se, crit) tanh(atanh(r) - crit * z_se)
.sp_fit <- function(f, what) bquote(local({ d <- .gv_d(fx(.(f)))
  corr_spearman(d[, 1], d[, 2])[[.(what)]] }))
s0_assert("SPEAR-AUTO-T", "spearman", "ci_lower", "gv_A",
  .sp_lo(.gv$gv_A[3], .gv$gv_A[4] * .gv_f(100) / (1 - .gv$gv_A[3]^2), qt(.975, 98)),
  1e-12, "independent", "golden_vectors.json", .sp_fit("gv_A", ".ci_lower"))
.phi <- (77 * 1 - 11 * 11) / (88 * 12)
s0_assert("SPEAR-AUTO-BW", "spearman", "ci_lower", "sp_bw",
  .sp_lo(.phi, sqrt((1 + .phi^2 / 2) / 97), qnorm(.975)), 1e-12, "identity",
  "one value holds over 70%: the wider interval, here Bonett & Wright 2000",
  .sp_fit("sp_bw", ".ci_lower"))
s0_assert("SPEAR-AUTO-WIDER", "spearman", "se", "sp_hawk", 1, 1e-12, "identity",
  "one value holds over 70%: the wider interval, here Hawkins",
  quote(local({ d <- .gv_d(fx("sp_hawk")); f <- function(m) corr_spearman(d[, 1], d[, 2], method = m)
    w <- function(a) a$.ci_upper - a$.ci_lower; a <- f("auto")
    as.numeric(a$.method == "Hawkins" && w(a) > w(f("BW")) && w(a) == w(f("Hawkins"))) })))


## == [0.32.20] ICC tests, micro MCC, polychoric SE, Hoeffding's D =============
# ICC. Shrout & Fleiss (1979) data: F = MSB / MSW on 5 and 18 df, MSB / MSE on 5 and 15.
.sf_p <- function(err, df2) { s <- .icc_ms(fx("mat_sf79"))
  2 * pf(s$MSR / s[[err]], 5, df2, lower.tail = FALSE) }
s0_assert("ICC-P-1", "icc", "p_value", "mat_sf79", .sf_p("MSW", 18), 1e-12, "independent",
  "F test, McGraw & Wong 1996 Table 8",
  quote(corr_icc(fx("mat_sf79"), model = "1way")$.p_value))
s0_assert("ICC-P-2K", "icc", "p_value", "mat_sf79", .sf_p("MSE", 15), 1e-12, "independent",
  "average ratings have the same test as single ones",
  quote(corr_icc(fx("mat_sf79"), unit = "average")$.p_value))
s0_assert("ICC-TEST-CI", "icc", "p_value", "mat_sf79", 0.05, 1e-10, "identity",
  "testing the lower 95% limit gives p = .05",
  quote(local({ f <- corr_icc(fx("mat_sf79"), type = "consistency")
    test(f, null = f$.ci_lower)$p_value })))
s0_assert("ICC-CI-90", "icc", "ci_lower", "mat_sf79", 0.10, 1e-10, "identity",
  "ci() at another level is still the F interval",
  quote(local({ f <- corr_icc(fx("mat_sf79"), type = "consistency")
    test(f, null = ci(f, level = .9)[["lower"]])$p_value })))
# ICC .2 with k raters: MSB / MSW is (1 + .2 (k - 1)) / .8 times an F.
.icc_pw <- function(n, k) { cr <- qf(c(.025, .975), n - 1, n * (k - 1)) * .8 / (1 + .2 * (k - 1))
  pf(cr[1], n - 1, n * (k - 1)) + pf(cr[2], n - 1, n * (k - 1), lower.tail = FALSE) }
.icc_n <- function(k) { n <- 3; while (.icc_pw(n, k) < .8) n <- n + 1; n }
for (.k in c(2, 5, 10)) s0_assert(paste0("ICC-SIZE-", .k), "icc", "size", "mat_sf79",
  .icc_n(.k), 1e-9, "independent", "F test, one-way model, ICC .2, 80% power",
  bquote(size(corr_icc(fx("mat_sf79"), model = "1way"), r1 = .2, n_r = .(.k))$n))

# Micro MCC. Its z against chance equals kappa's under independence:
# Fleiss, Cohen & Everitt (1969), eq. (14).
tr_fixture("tab_mim", rbind(c(60, 8, 12), c(9, 6, 2), c(10, 3, 5)))
.mim_z <- local({ P <- fx("tab_mim") / 115; a <- rowSums(P); b <- colSums(P); pe <- sum(a * b)
  (sum(diag(P)) - pe) / sqrt((pe + pe^2 - sum(a * b * (a + b))) / 115) })
s0_assert("MIM-CHANCE-P", "mcc", "p_value", "tab_mim", 2 * pnorm(-abs(.mim_z)), 1e-12,
  "independent", "Fleiss, Cohen & Everitt 1969 eq. (14)",
  quote(corr_mcc(conf_mat = fx("tab_mim"), estimand = "miM", warn = FALSE)$.p_value))
s0_assert("MIM-TEST", "mcc", "p_value", "tab_mim", 2 * pnorm(-abs(.mim_z)), 1e-12,
  "independent", "test() uses the chance value by default",
  quote(test(corr_mcc(conf_mat = fx("tab_mim"), estimand = "miM", warn = FALSE))$p_value))
# Three even classes: the lowest value is at predicted margins 2/3, 1/3, 0.
tr_fixture("tab_even3", rbind(c(0, 10, 0), c(10, 0, 0), c(5, 5, 0)))
s0_assert("MCC-NORM-MIN", "mcc", "min_mcc", "tab_even3", -(1 / 3) / sqrt(2 / 3 * 4 / 9),
  1e-6, "independent", "closed form for even classes",
  quote(corr_mcc(conf_mat = fx("tab_even3"), normalize = TRUE, warn = FALSE)$.min_mcc))

# Polychoric. 2x2: the two-step estimate is ML, so its SE is the tetrachoric one.
s0_assert("POLY-SE-2X2", "polychoric", "se", "tab_2x2_a",
  corr_tetrachoric(tab = fx("tab_2x2_a"))$.se, 1e-5, "identity", "equals corr_tetrachoric()",
  quote(corr_polychoric(tab = fx("tab_2x2_a"))$.se))
# 5x5, latent rho .7, cells at their expected counts. Reference: the influence of each cell,
# by adding a little to it and refitting, which uses no formula for the SE.
.poly_tab <- local({ cp <- qnorm(1:4 / 5); b <- c(-Inf, cp, Inf)
  1000 * t(vapply(1:5, function(i) vapply(1:5, function(j) integrate(function(u) dnorm(u) *
    (pnorm((b[j + 1] - .7 * u) / sqrt(.51)) - pnorm((b[j] - .7 * u) / sqrt(.51))),
    b[i], b[i + 1], rel.tol = 1e-11)$value, 0), numeric(5))) })
tr_fixture("tab_poly5", .poly_tab)
.poly_ref <- local({ r <- function(m) corr_polychoric(tab = m)$.estimate
  h <- vapply(1:25, function(k) { u <- d <- .poly_tab; u[k] <- u[k] + .5; d[k] <- d[k] - .5
    1000 * (r(u) - r(d)) }, 0)
  sqrt(sum(.poly_tab * h^2)) / 1000 })
s0_assert("POLY-SE-THRESH", "polychoric", "se", "tab_poly5", .poly_ref, 2e-5, "independent",
  "numeric influence of each cell; the SE with thresholds fixed is 12% smaller",
  quote(corr_polychoric(tab = fx("tab_poly5"))$.se))
tr_fixture("ps_xy", local({ x <- qnorm((1:120 - .5) / 120)
  e <- qnorm((((1:120) * 50) %% 121) / 121)
  cbind(x, findInterval(.7 * x + .7 * e, c(-1, -.3, .3, 1))) }))
s0_assert("POLYSERIAL-SE", "polyserial", "se", "ps_xy", 1, 0.03, "independent",
  "ratio to the jackknife SE",
  quote(local({ x <- fx("ps_xy")[, 1]; y <- fx("ps_xy")[, 2]; n <- length(x)
    f <- corr_polyserial(x, y)
    j <- vapply(seq_len(n), function(i) corr_polyserial(x[-i], y[-i])$.estimate, 0)
    f$.se / sqrt((n - 1) / n * sum((j - mean(j))^2)) })))

tr_fixture("hoeff_x", matrix(1:12))
# Planning at the fit's own n and estimate uses the fit's own SE: expected counts make
# the two exact for polychoric.
s0_assert("POLY-POWER", "polychoric", "power", "tab_poly5",
  local({ f <- corr_polychoric(tab = .poly_tab); z <- atanh(f$.estimate) / f$.z_se / sqrt(100)
    pnorm(z - qnorm(.975)) + pnorm(-z - qnorm(.975)) }), 1e-6, "identity",
  "power at n = 10 of 1000, from the SE in the fit",
  quote(power(corr_polychoric(tab = fx("tab_poly5")), n = 10)$power))

# Hoeffding's D. 5% and 1% points of (pi^4 / 2) n D / 30 for continuous data.
for (.q in list(c(2.844, .05), c(4.230, .01))) s0_assert(
  paste0("HOEFF-BKR-", .q[2]), "hoeffding_d", "p_value", "hoeff_x", .q[2], 5e-5, "published",
  "Blum, Kiefer & Rosenblatt 1961, Table II",
  bquote(local({ l <- sort(as.vector(outer(1 / (pi * 1:80)^2, 1 / (pi * 1:80)^2)), TRUE)
    corrInfer:::.pchisq_mix(.(.q[1]) * 2 / pi^4 - (1 / 36 - sum(l)), l) })))
s0_assert("HOEFF-U-MONO", "hoeffding_d", "estimate", "hoeff_x", 1, 1e-12, "published",
  "Hoeffding 1948: the unbiased D is 1/30 for a strictly increasing relation",
  quote(corr_hoeffding(1:12, (1:12)^3, estimator = "unbiased", n_boot = 2L)$.estimate))
s0_assert("HOEFF-TEST", "hoeffding_d", "p_value", "hoeff_x", 1, 1e-9, "identity",
  "test() of D = 0 is the p-value in the fit",
  quote(local({ f <- corr_hoeffding(1:300, sin(1:300), n_boot = 5L)
    as.numeric(identical(test(f)$p_value, f$.p_value)) })))


## == [0.32.21] logit differences, Spearman planning, covariance, published examples ==

# Lindeberg 1926, section 2: 23 untied pairs. He prints P = 50 tau = +21.9 and
# eps(P) = 7.1. His eq. (7) is the finite-sample variance, so the package's SE is put
# on that footing: (n - 2)/n * se^2 + 2(1 - tau^2)/(n(n - 1)).
tr_fixture("lindeberg_1926", cbind(x = 1:23, y = c(3, 5, 9, 8, 4, 15, 6, 10, 17, 13, 2, 18,
  11, 21, 7, 22, 12, 14, 1, 16, 20, 19, 23)))
s0_assert("PUB-LINDEBERG-P", "tau_b", "estimate", "lindeberg_1926", 21.9, 0.05, "published",
  "Lindeberg 1926: P = +21.9",
  quote(50 * corr_tau_b(fx("lindeberg_1926")[, 1], fx("lindeberg_1926")[, 2])$.estimate))
s0_assert("PUB-LINDEBERG-EPS", "tau_b", "se", "lindeberg_1926", 7.1, 0.0501, "published",
  "Lindeberg 1926 eq. (7): eps(P) = 7.1",
  quote(local({ f <- corr_tau_b(fx("lindeberg_1926")[, 1], fx("lindeberg_1926")[, 2],
                                method = "Hawkins")
    50 * sqrt(21 / 23 * f$.se^2 + 2 * (1 - f$.estimate^2) / (23 * 22)) })))

# Goodman & Kruskal 1963, p. 319: n = 50, printed to four places.
tr_fixture("gk1963_p319", matrix(c(8, 5, 3, 3, 0, 8, 1, 0, 0, 4, 14, 4), 3, byrow = TRUE))
for (.q in list(c("row", "estimate", .3750), c("row", "ci_lower", .1584),
                c("row", "ci_upper", .5916), c("sym", "estimate", .4000),
                c("sym", "ci_lower", .1821), c("sym", "ci_upper", .6179))) s0_assert(
  paste0("PUB-GK1963-LAMBDA-", toupper(.q[1]), "-", .q[2]), "gk_lambda",
  if (.q[2] == "estimate") "estimate" else "ci", "gk1963_p319", as.numeric(.q[3]), 1e-4,
  "published", "Goodman & Kruskal 1963, p. 319",
  bquote(corr_gk_lambda(tab = fx("gk1963_p319"), direction = .(.q[1]),
                        transform = "none")[[.(paste0(".", .q[2]))]]))
.gk_gamma <- quote(local({ m <- fx("gk1963_p319")
  corr_gk_gamma(rep(row(m), m), rep(col(m), m)) }))
s0_assert("PUB-GK1963-GAMMA", "gk_gamma", "estimate", "gk1963_p319", .6122, 5e-5, "published",
  "Goodman & Kruskal 1963, p. 319", bquote(.(.gk_gamma)$.estimate))
s0_assert("PUB-GK1963-GAMMA-SE", "gk_gamma", "se", "gk1963_p319", .15104, 5e-5, "published",
  "Goodman & Kruskal 1963, p. 319; the paper divides by n, the package by n - 1",
  bquote(.(.gk_gamma)$.se * sqrt(49 / 50)))

# The difference of two AUCs on the logit scale, rebuilt by hand from the two SEs.
tr_fixture("auc_pair", list(a = list(c(1:20, 11:30) + 0, rep(0:1, each = 20)),
                            b = list(c(1:20, 5:24) + 0, rep(0:1, each = 20))))
.two_auc <- quote({ f <- corr_auc(fx("auc_pair")$a[[1]], fx("auc_pair")$a[[2]])
  g <- corr_auc(fx("auc_pair")$b[[1]], fx("auc_pair")$b[[2]]) })
for (.m in c("auto", "delta")) s0_assert(
  paste0("LOGIT-DIFF-CI-", .m), "auc_delong", "ci", "auc_pair", 0, 1e-9, "identity",
  "Zou 2007 interval from the two logit intervals; it must hold the difference",
  bquote(local({ .(.two_auc)
    d <- compare(f, g, design = "independent", transform = "logit", method = .(.m))
    v <- c(f$.estimate, g$.estimate); s <- c(f$.se, g$.se) / (v * (1 - v))
    lo <- plogis(qlogis(v) - qnorm(.975) * s); hi <- plogis(qlogis(v) + qnorm(.975) * s)
    abs(d$.ci_lower - (v[1] - v[2] - sqrt((v[1] - lo[1])^2 + (hi[2] - v[2])^2))) +
      abs(d$.ci_upper - (v[1] - v[2] + sqrt((hi[1] - v[1])^2 + (v[2] - lo[2])^2))) +
      as.numeric(d$.ci_lower > d$.estimate || d$.ci_upper < d$.estimate) })))
s0_assert("LOGIT-DIFF-REFUSED", "pearson", "ci", "xy_se", 1, 1e-12, "identity",
  "a measure that can be negative has no logit",
  quote(local({ f <- corr_pearson(1:20 + sin(1:20), 1:20)
    as.numeric(inherits(try(compare(f, f, design = "independent", transform = "logit"),
                            silent = TRUE), "try-error")) })))

# Spearman: size() inverts power(), and both follow the fitted method.
.sp_fit <- function(m) bquote(corr_spearman(fx("ps_xy")[, 1], fx("ps_xy")[, 2], method = .(m)))
for (.m in c("auto", "BW")) s0_assert(
  paste0("SPEARMAN-SIZE-", .m), "spearman", "size", "ps_xy", 1, 1e-12, "identity",
  "power at n reaches 80%, power at n - 1 does not",
  bquote(local({ f <- .(.sp_fit(.m)); n <- size(f, r1 = .3)$n
    as.numeric(power(f, n = n, r1 = .3)$power >= .8 && power(f, n = n - 1, r1 = .3)$power < .8) })))
s0_assert("SPEARMAN-SIZE-BW-N", "spearman", "size", "ps_xy",
  ceiling(uniroot(function(n) { z <- atanh(.3) / sqrt((1 + .3^2 / 2) / (n - 3))
    pnorm(z - qnorm(.975)) + pnorm(-z - qnorm(.975)) - .8 }, c(10, 1000), tol = 1e-9)$root),
  1e-9, "independent", "Bonett & Wright 2000 variance solved for n at rho = .3",
  bquote(size(.(.sp_fit("BW")), r1 = .3)$n))
s0_assert("SPEARMAN-POWER-SE", "spearman", "power", "ps_xy", 0, 1e-9, "identity",
  "at the fit's own n and estimate, planning uses the fit's own SE",
  bquote(local({ f <- .(.sp_fit("Hawkins")); z <- atanh(f$.estimate) / f$.z_se
    k <- qt(.975, 118); q <- power(f, n = 120)$power
    q - (pnorm(z - k) + pnorm(-z - k)) })))
s0_assert("POWER-CURVE", "eta", "power", "ps_xy", 0, 1e-12, "identity",
  "the curve is power() at each n, and it prints",
  quote(local({ f <- corr_eta(fx("ps_xy")[, 1], fx("ps_xy")[, 2])
    k <- power_curve(f, n_seq = c(20L, 40L), r1 = .4)
    utils::capture.output(print(k))
    sum(abs(k$power - c(power(f, n = 20, r1 = .4)$power, power(f, n = 40, r1 = .4)$power))) })))
s0_assert("POWER-SCALE-ARG", "pearson", "power", "ps_xy", 0, 1e-12, "identity",
  "naming the default scale changes nothing; it stopped with an error until 0.32.20",
  quote(local({ f <- corr_pearson(fx("ps_xy")[, 1], fx("ps_xy")[, 2])
    power(f, n = 30, r1 = .3)$power - power(f, n = 30, r1 = .3, scale = "Fisher")$power })))

# Covariance of several estimates on the same subjects.
s0_assert("VCOV-LIST", "tau_b", "vcov", "ps_xy", 0, 1e-9, "identity",
  "gives back each SE, and the SE of the paired difference",
  quote(local({ x <- fx("ps_xy")[, 1]; y <- fx("ps_xy")[, 2]; z <- y + sin(seq_along(x))
    L <- list(a = corr_tau_b(x, y), b = corr_tau_b(x, z)); V <- vcov_profile(L)
    abs(sqrt(V[1, 1]) - L$a$.se) + abs(sqrt(V[2, 2]) - L$b$.se) +
      abs(sqrt(V[1, 1] + V[2, 2] - 2 * V[1, 2]) -
            compare(L$a, L$b, design = "paired")$.se) })))
tr_fixture("mcc_strata", local({ m <- matrix(c(40, 9, 3, 8, 30, 11, 2, 7, 50), 3, byrow = TRUE)
  data.frame(t = factor(rep(row(m), m)), p = factor(rep(col(m), m))) }))
s0_assert("VCOV-STRATA", "mcc", "vcov", "mcc_strata", 0, 0.01, "independent",
  "largest gap between the one-vs-all correlations and their jackknife values",
  quote(local({ d <- fx("mcc_strata")
    e <- function(d) vapply(1:3, function(k) cor(d$t == k, d$p == k), 0)
    J <- t(vapply(seq_len(nrow(d)), function(i) e(d[-i, ]), numeric(3)))
    V <- vcov(breakdown(corr_mcc(d, "t", "p"), type = "one_vs_all"))
    max(abs(cov2cor(V) - cor(J))) })))


## == [0.32.22] tests against a non-zero value, two SEs (B-98) =================

tr_fixture("nt_tab", matrix(c(30, 9, 4, 8, 22, 7, 3, 10, 27), 3, byrow = TRUE))
.nt_xy <- quote({ m <- fx("nt_tab"); x <- rep(row(m), m); y <- rep(col(m), m) })
# Tested at its own estimate, the SE is the one in the fit.
for (.q in list(c("tau_b", "corr_tau_b"), c("somers_d", "corr_somers_d"),
                c("gk_gamma", "corr_gk_gamma"), c("spearman", "corr_spearman"))) s0_assert(
  paste0("NULL-SE-AT-EST-", .q[1]), .q[1], "se", "nt_tab", 0, 1e-7, "identity",
  "testing the estimate itself gives the fit's own SE",
  bquote(local({ .(.nt_xy); f <- .(as.name(.q[2]))(x, y)
    test(f, null = f$.estimate, null_test = "score")$se - f$.se })))
# Rebuilt from whole fits of a reweighted table: numerical influence, own root search.
.nt_ref <- function(fit, null) { P <- fx("nt_tab") / sum(fx("nt_tab"))
  v <- function(P) fit(P)$.estimate
  h <- vapply(1:9, function(k) { u <- d <- P; u[k] <- u[k] + 1e-5; d[k] <- d[k] - 1e-5
    (v(u / sum(u)) - v(d / sum(d))) / 2e-5 }, 0)
  g <- function(l) { Q <- P * exp(l * h); Q / sum(Q) }
  fit(g(uniroot(function(l) v(g(l)) - null, c(-5, 5), tol = 1e-10)$root))$.se }
.nt_fit <- list(mcc = quote(function(P) corr_mcc(conf_mat = P, n = 120, warn = FALSE)),
                kappa = quote(function(P) corr_kappa(tab = P, n = 120)))
for (.m in names(.nt_fit)) for (.v in c(.3, .7)) s0_assert(
  paste0("NULL-SE-REFIT-", .m, "-", .v), .m, "se", "nt_tab",
  .nt_ref(eval(.nt_fit[[.m]]), .v) * sqrt(120 / 119), 2e-5, "independent",
  "SE of a fit to the table reweighted until the measure has the tested value",
  bquote(test((.(.nt_fit[[.m]]))(fx("nt_tab") / 120), null = .(.v), null_test = "score")$se))
s0_assert("NULL-TEST-WALD", "tau_b", "p_value", "nt_tab", 0, 1e-12, "identity",
  "null_test = 'Wald' is the Fisher z test used until 0.32.21",
  bquote(local({ .(.nt_xy); f <- corr_tau_b(x, y)
    test(f, null = .3, null_test = "Wald")$p_value -
      2 * pnorm(-abs(atanh(f$.estimate) - atanh(.3)) / f$.z_se) })))
s0_assert("NULL-TEST-BOTH", "spearman", "p_value", "nt_tab", 0, 1e-12, "identity",
  "the default reports the larger p-value of the two",
  bquote(local({ .(.nt_xy); f <- corr_spearman(x, y)
    sum(vapply(c(-.2, .2, .4, .7, .85), function(v) { p <- function(k)
      test(f, null = v, null_test = k)$p_value
      abs(test(f, null = v)$p_value - max(p("score"), p("Wald"))) }, 0)) })))
s0_assert("NULL-TEST-GAMMA", "gk_gamma", "p_value", "nt_tab", 0, 1e-12, "identity",
  "gamma keeps the Wald test by default",
  bquote(local({ .(.nt_xy); f <- corr_gk_gamma(x, y)
    test(f, null = .4)$p_value - test(f, null = .4, null_test = "Wald")$p_value })))
s0_assert("NULL-TEST-ZERO-SAME", "<all>", "p_value", "nt_tab", 0, 1e-12, "identity",
  "the default test against 0 is still the p-value in the fit",
  bquote(local({ .(.nt_xy); d <- data.frame(x = factor(x), y = factor(y))
    L <- list(corr_tau_b(x, y), corr_tau_c(x, y), corr_somers_d(x, y), corr_gk_gamma(x, y),
              corr_spearman(x, y), corr_mcc(d, "x", "y"), corr_kappa(d, "x", "y"))
    max(vapply(L, function(f) abs(test(f)$p_value - f$.p_value), 0)) })))
s0_assert("NULL-TEST-PERFECT", "tau_b", "p_value", "nt_tab", 1, 1e-12, "identity",
  "a perfect sample can be tested against a value below 1",
  quote(local({ p <- test(corr_tau_b(1:20, 1:20), null = .9)$p_value
    as.numeric(is.finite(p) && p > 0 && p < 1) })))
