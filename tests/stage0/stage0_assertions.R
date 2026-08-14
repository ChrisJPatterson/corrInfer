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
