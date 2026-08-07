# ═══════════════════════════════════════════════════════════════════════════
# stage0_reference.R — analytic verification, zero Monte Carlo
#
# Asserts corrInfer point estimates (and, where derivable, standard errors)
# against reference values that do NOT come from the package. Runs in seconds;
# no cluster, no manifest, no margin decisions.
#
# WHY THIS RUNS FIRST
#   A coverage failure is equally consistent with a point-estimate bug, an SE
#   bug, an interval bug, or a truth bug. None of the 40,025 Monte Carlo cells
#   can tell those apart. Stage 0 can, at zero compute.
#
# The independent implementations below are written from the defining formulas
# and deliberately do not call package internals.
# ═══════════════════════════════════════════════════════════════════════════

# NOTE: truth_registry.R is sourced by run_stage0.R via an absolute path.
# Do NOT add a bare source("truth_registry.R") here -- the build script runs
# this from the package root, not from tests/stage0, so a relative path fails.

# ── independent implementations (T3) ───────────────────────────────────────

ind_pearson <- function(x, y) {
  x <- x - mean(x); y <- y - mean(y)
  sum(x * y) / sqrt(sum(x^2) * sum(y^2))
}

ind_spearman <- function(x, y) ind_pearson(rank(x), rank(y))

ind_kappa <- function(tab) {
  n  <- sum(tab); po <- sum(diag(tab)) / n
  pe <- sum(rowSums(tab) * colSums(tab)) / n^2
  (po - pe) / (1 - pe)
}

ind_cramers_v <- function(tab) {
  n <- sum(tab)
  E <- outer(rowSums(tab), colSums(tab)) / n
  X2 <- sum((tab - E)^2 / E)
  sqrt(X2 / (n * min(nrow(tab) - 1L, ncol(tab) - 1L)))
}

# Gorodkin (2004) multiclass MCC, computed from the confusion matrix
ind_mcc <- function(cm) {
  s <- sum(cm); c_ <- sum(diag(cm))
  t_ <- rowSums(cm); p_ <- colSums(cm)
  (c_ * s - sum(t_ * p_)) /
    sqrt((s^2 - sum(p_^2)) * (s^2 - sum(t_^2)))
}

ind_eta_sq <- function(y, g) {
  g <- as.factor(g); gm <- mean(y)
  ssb <- sum(tapply(y, g, function(v) length(v) * (mean(v) - gm)^2))
  ssb / sum((y - gm)^2)
}

# Lin (1989) concordance correlation coefficient, biased (1/n) moments
ind_ccc <- function(x, y) {
  n <- length(x); mx <- mean(x); my <- mean(y)
  vx <- sum((x - mx)^2) / n; vy <- sum((y - my)^2) / n
  cxy <- sum((x - mx) * (y - my)) / n
  2 * cxy / (vx + vy + (mx - my)^2)
}

# concordant / discordant / tie counts for ordinal measures
.cd_counts <- function(x, y) {
  n <- length(x); C <- D <- Tx <- Ty <- Txy <- 0
  for (i in seq_len(n - 1L)) for (j in (i + 1L):n) {
    dx <- sign(x[i] - x[j]); dy <- sign(y[i] - y[j])
    if (dx == 0 && dy == 0)      Txy <- Txy + 1
    else if (dx == 0)            Tx  <- Tx  + 1
    else if (dy == 0)            Ty  <- Ty  + 1
    else if (dx * dy > 0)        C   <- C   + 1
    else                         D   <- D   + 1
  }
  list(C = C, D = D, Tx = Tx, Ty = Ty, Txy = Txy, n = n)
}

ind_tau_b <- function(x, y) {
  k <- .cd_counts(x, y); n0 <- k$n * (k$n - 1) / 2
  (k$C - k$D) / sqrt((n0 - k$Tx - k$Txy) * (n0 - k$Ty - k$Txy))
}

ind_gk_gamma <- function(x, y) {
  k <- .cd_counts(x, y); (k$C - k$D) / (k$C + k$D)
}

# Somers' D(y|x): ties on x excluded from the denominator
ind_somers_dyx <- function(x, y) {
  k <- .cd_counts(x, y); n0 <- k$n * (k$n - 1) / 2
  (k$C - k$D) / (n0 - k$Tx - k$Txy)
}

# Blomqvist (1950) medial correlation
ind_blomqvist <- function(x, y) {
  mx <- median(x); my <- median(y)
  s  <- sign((x - mx) * (y - my)); s <- s[s != 0]
  mean(s)
}

ind_yule_q <- function(tab) {
  a <- tab[1,1]; b <- tab[1,2]; c <- tab[2,1]; d <- tab[2,2]
  (a*d - b*c) / (a*d + b*c)
}

ind_yule_y <- function(tab) {
  a <- tab[1,1]; b <- tab[1,2]; c <- tab[2,1]; d <- tab[2,2]
  (sqrt(a*d) - sqrt(b*c)) / (sqrt(a*d) + sqrt(b*c))
}

# Theil's U(y|x): uncertainty coefficient, proportion of H(Y) explained by X
ind_theil_u <- function(tab) {
  n <- sum(tab); p <- tab / n
  px <- rowSums(p); py <- colSums(p)
  H  <- function(v) { v <- v[v > 0]; -sum(v * log(v)) }
  Hy  <- H(py); Hxy <- H(as.vector(p)); Hx <- H(px)
  (Hx + Hy - Hxy) / Hy
}

# Goodman-Kruskal lambda(y|x)
ind_gk_lambda_yx <- function(tab) {
  n <- sum(tab)
  (sum(apply(tab, 1, max)) - max(colSums(tab))) / (n - max(colSums(tab)))
}

# Shrout & Fleiss (1979) ICC from the two-way ANOVA mean squares
.icc_ms <- function(M) {           # M: subjects x raters
  n <- nrow(M); k <- ncol(M)
  gm <- mean(M)
  MSR <- k * sum((rowMeans(M) - gm)^2) / (n - 1)          # between subjects
  MSC <- n * sum((colMeans(M) - gm)^2) / (k - 1)          # between raters
  SST <- sum((M - gm)^2)
  SSE <- SST - k*sum((rowMeans(M)-gm)^2) - n*sum((colMeans(M)-gm)^2)
  MSE <- SSE / ((n - 1) * (k - 1))
  MSW <- (SST - k*sum((rowMeans(M)-gm)^2)) / (n * (k - 1))
  list(MSR = MSR, MSC = MSC, MSE = MSE, MSW = MSW, n = n, k = k)
}
ind_icc_1_1 <- function(M) { s <- .icc_ms(M); (s$MSR - s$MSW)/(s$MSR + (s$k-1)*s$MSW) }
ind_icc_3_1 <- function(M) { s <- .icc_ms(M); (s$MSR - s$MSE)/(s$MSR + (s$k-1)*s$MSE) }
ind_icc_2_1 <- function(M) {
  s <- .icc_ms(M)
  (s$MSR - s$MSE) / (s$MSR + (s$k-1)*s$MSE + s$k*(s$MSC - s$MSE)/s$n)
}

# Szekely-Rizzo distance correlation, direct double-centering
ind_dcor <- function(x, y) {
  A <- as.matrix(dist(x)); B <- as.matrix(dist(y))
  dc <- function(M) M - rowMeans(M)[row(M)] - colMeans(M)[col(M)] + mean(M)
  A <- dc(A); B <- dc(B)
  dcov2 <- mean(A * B); dvx <- mean(A * A); dvy <- mean(B * B)
  if (dvx * dvy <= 0) return(0)
  sqrt(max(dcov2, 0)) / sqrt(sqrt(dvx * dvy))
}

# ── assertion harness ──────────────────────────────────────────────────────

.S0 <- list()

s0_assert <- function(id, measure, quantity, fixture, reference, tolerance,
                      provenance, source_ref, expr) {
  raw <- tryCatch(eval(expr), error = function(e) structure(NA_real_,
                    msg = conditionMessage(e)))
  msg <- attr(raw, "msg")
  got <- suppressWarnings(as.numeric(raw)[1])
  if (length(got) != 1L || is.null(got)) got <- NA_real_
  if (is.null(msg) && (is.null(raw) || length(raw) == 0L))
    msg <- "call returned NULL / zero-length"
  err <- if (isTRUE(is.finite(got)) && isTRUE(is.finite(reference)))
           abs(got - reference) else NA_real_
  status <- if (!isTRUE(is.finite(got))) "error"
            else if (!isTRUE(is.finite(reference))) "no-reference"
            else if (err <= tolerance) "pass" else "FAIL"
  .S0[[id]] <<- data.frame(
    assertion_id = id, measure = measure, quantity = quantity,
    fixture = fixture, provenance = provenance, source_ref = source_ref,
    reference = reference, observed = got, abs_error = err,
    tolerance = tolerance, status = status,
    note = if (!isTRUE(is.finite(got))) as.character(if (is.null(msg)) "non-finite" else msg) else NA_character_,
    stringsAsFactors = FALSE)
  invisible(status)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

s0_report <- function() {
  out <- do.call(rbind, .S0); rownames(out) <- NULL; out
}

s0_summary <- function() {
  r <- s0_report()
  cat("\n══ STAGE 0 REFERENCE CHECK ══════════════════════════════════════\n")
  cat("assertions :", nrow(r), "\n")
  print(table(r$status))
  cat("\nby provenance tier:\n"); print(table(r$provenance, r$status))
  f <- r[r$status %in% c("FAIL", "error"), ]
  if (nrow(f)) {
    cat("\n── FAILURES / ERRORS ──────────────────────────────────────────\n")
    print(f[, c("assertion_id","measure","reference","observed","abs_error","status","note")],
          row.names = FALSE)
  } else {
    # Do not claim a clean sweep while registered failures are outstanding.
    # "All assertions passed" next to 7 xfails is the kind of summary line
    # people quote later without re-reading the table underneath it.
    nx <- sum(r$status %in% c("xfail", "xdrift"))
    if (nx) cat(sprintf("\nNo unregistered failures. %d expected failure(s) outstanding - see register below.\n", nx))
    else    cat("\nAll assertions passed.\n")
  }
  cat("\nmeasures covered :", length(unique(r$measure)), "\n")
  invisible(r)
}
