#!/usr/bin/env Rscript
# ═══════════════════════════════════════════════════════════════════════════
# test_xfail.R — self-test for the expected-failure register
#
# Verifies that stage0_xfail.R's gate behaves correctly on all seven paths,
# by building deliberately broken registers and checking the exit code and
# resulting status vocabulary. Exits 0 only if every path behaves as
# specified, so it can be re-run after any edit to the register logic.
#
# This is a DIAGNOSTIC, not part of the build gate. It runs the assertion
# suite several times in a throwaway store and writes nothing to disk.
#
# Usage, from anywhere:
#     Rscript test_xfail.R [--lib=/path/to/Rlibs] [--suite=/path/to/stage0]
#
# By default it looks for the suite in this file's directory, then one and
# two levels up -- the normal layout being
#     tests/stage0/diagnostics/test_xfail.R
# with the suite in tests/stage0/.
#
# Exit codes:  0 all paths correct   1 a path misbehaved   2 setup problem
# ═══════════════════════════════════════════════════════════════════════════

allargs <- commandArgs(trailingOnly = FALSE)
getarg  <- function(flag, default = NULL) {
  a <- commandArgs(trailingOnly = TRUE)
  h <- grep(paste0("^", flag, "="), a, value = TRUE)
  if (length(h)) sub(paste0("^", flag, "="), "", h[1]) else default
}

HERE <- tryCatch(
  dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", allargs, value = TRUE)[1]))),
  error = function(e) getwd())

SUITE_FILES <- c("truth_registry.R", "stage0_reference.R",
                 "stage0_assertions.R", "stage0_se_assertions.R",
                 "stage0_xfail.R")

SUITE <- local({
  cand <- Filter(Negate(is.null),
                 c(getarg("--suite"), HERE,
                   file.path(HERE, ".."), file.path(HERE, "..", "..")))
  for (d in cand)
    if (all(file.exists(file.path(d, SUITE_FILES)))) return(normalizePath(d))
  NULL
})

if (is.null(SUITE)) {
  cat("ERROR: could not locate the Stage 0 suite.\n")
  cat("  Looked in:", HERE, "and its parents.\n")
  cat("  Need all of:", paste(SUITE_FILES, collapse = ", "), "\n")
  cat("  Pass --suite=/path/to/tests/stage0 to override.\n")
  quit(status = 2L)
}

LIB <- getarg("--lib", Sys.getenv("R_LIBS_USER", .libPaths()[1]))
if (nzchar(LIB) && dir.exists(LIB)) .libPaths(c(LIB, .libPaths()))
if (!requireNamespace("corrInfer", quietly = TRUE)) {
  cat("ERROR: corrInfer not installed in:", LIB, "\n")
  cat("Build and install before running this diagnostic.\n")
  quit(status = 2L)
}
suppressPackageStartupMessages(library(corrInfer))

quiet <- function(expr) capture.output(suppressMessages(suppressWarnings(expr)))

# Reload the whole suite into a clean store before each scenario:
# s0_apply_xfail() rewrites statuses in place, so scenarios must not share one.
load_suite <- function() {
  assign(".S0", list(), envir = globalenv())
  for (f in SUITE_FILES) quiet(suppressWarnings(source(file.path(SUITE, f))))
}

cat("── expected-failure register self-test ─────────────────────────\n")
cat("  suite   :", SUITE, "\n")
cat("  package : corrInfer", as.character(utils::packageVersion("corrInfer")), "\n")

load_suite()
r0      <- s0_report()
N_ASS   <- nrow(r0)
N_MES   <- length(unique(r0$measure))
N_REG   <- length(S0_XFAIL)
passing <- r0$assertion_id[r0$status == "pass"]

if (!N_REG)           { cat("\nERROR: register is empty; nothing to test.\n"); quit(status = 2L) }
if (!length(passing)) { cat("\nERROR: no passing assertion available for the XPASS path.\n"); quit(status = 2L) }

cat(sprintf("  suite   : %d assertions, %d measures, %d register entries\n\n",
            N_ASS, N_MES, N_REG))

results  <- list()
scenario <- function(label, reg, expect_code, expect_status = NULL,
                     min_a = N_ASS, min_m = N_MES) {
  load_suite()
  ap  <- s0_apply_xfail(reg)
  out <- quiet(code <- s0_gate(min_a, min_m, ap, reg))
  st  <- table(s0_report()$status)
  ok  <- identical(as.integer(code), as.integer(expect_code))
  if (ok && !is.null(expect_status))
    ok <- isTRUE(expect_status %in% names(st)) && isTRUE(st[[expect_status]] >= 1L)
  results[[length(results) + 1L]] <<-
    data.frame(scenario = label, expected = expect_code, got = as.integer(code),
               wanted_status = if (is.null(expect_status)) NA_character_ else expect_status,
               ok = ok, stringsAsFactors = FALSE)
  cat(sprintf("  [%s] %-42s exit=%d (want %d)  %s\n",
              if (ok) "PASS" else "FAIL", label, code, expect_code,
              paste(sprintf("%s:%d", names(st), as.integer(st)), collapse = " ")))
  invisible(ok)
}

# 1 — the register as it actually stands. Every entry should name a genuinely
#     failing assertion, so the gate clears with expected failures outstanding.
scenario("register as written", S0_XFAIL, 0L)

# 2 — XPASS. An entry naming an assertion that passes must gate: a register
#     asserting something is broken when it is not has stopped being a record.
reg <- S0_XFAIL
reg[[passing[1]]] <- list(
  reason    = "deliberately incorrect entry, exercising the XPASS gate path",
  open_item = "OPEN-13", observed = 0.5, since = "self-test")
scenario("XPASS: entry for a passing assertion", reg, 1L, "XPASS")

# 3 — drift. Reported prominently, deliberately does not gate.
reg <- S0_XFAIL; reg[[1]]$observed <- reg[[1]]$observed + 0.5
scenario("xdrift: recorded value has moved", reg, 0L, "xdrift")

# 4 — stale entry naming an assertion that no longer exists.
reg <- S0_XFAIL
reg[["SE-ID-DOES-NOT-EXIST"]] <- list(
  reason    = "entry naming an assertion that has since been deleted",
  open_item = "OPEN-13", observed = 1, since = "self-test")
scenario("stale: unknown assertion_id", reg, 1L)

# 5/6 — malformed entries must suppress NOTHING, not partially apply.
reg <- S0_XFAIL; reg[[1]]$open_item <- NULL
scenario("malformed: missing open_item", reg, 1L, "FAIL")

reg <- S0_XFAIL; reg[[1]]$reason <- "broken"
scenario("malformed: reason too short", reg, 1L, "FAIL")

# 7 — fail-closed against a truncated suite.
scenario("suite smaller than the floor", S0_XFAIL, 2L, min_a = N_ASS + 1L)

res  <- do.call(rbind, results)
nbad <- sum(!res$ok)
cat("\n────────────────────────────────────────────────────────────────\n")
if (nbad) {
  cat(sprintf("REGISTER SELF-TEST FAILED: %d of %d gate path(s) misbehaved.\n",
              nbad, nrow(res)))
  print(res[!res$ok, c("scenario", "expected", "got", "wanted_status")],
        row.names = FALSE)
  quit(status = 1L)
}
cat(sprintf("Register self-test clean: %d/%d gate paths correct.\n",
            nrow(res), nrow(res)))
quit(status = 0L)
