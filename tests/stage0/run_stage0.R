#!/usr/bin/env Rscript
# SHIP-STAMP: 20260812-r4
# ═══════════════════════════════════════════════════════════════════════════
# run_stage0.R — Stage 0 entry point (deployment version)
#
# Tests the INSTALLED corrInfer package, never sourced files. Testing sourced
# R/ files would let Stage 0 pass against source while the installed library in
# Rlibs/ is stale — the same partial-deployment failure this suite exists to
# catch. If you need to test uninstalled changes, rebuild and reinstall first.
#
# Usage:
#   Rscript run_stage0.R                     # test installed package
#   Rscript run_stage0.R --lib /path/Rlibs   # explicit library path
#   Rscript run_stage0.R --out results/stage0
# ═══════════════════════════════════════════════════════════════════════════

args    <- commandArgs(trailingOnly = TRUE)
getarg  <- function(flag, default) {
  i <- match(flag, args); if (is.na(i) || i == length(args)) default else args[i + 1L]
}
# [0.32.13] Without --lib, use the copy that R itself would load. R_LIBS_USER alone
# missed a package installed in the main library, as on a default Mac install.
LIB <- getarg("--lib", NULL)
if (is.null(LIB)) {
  found <- find.package("corrInfer", lib.loc = .libPaths(), quiet = TRUE)
  if (!length(found)) stop("corrInfer not installed in any of:\n  ",
      paste(.libPaths(), collapse = "\n  "),
      "\nBuild and install before running Stage 0.", call. = FALSE)
  LIB <- dirname(found[1L])
}
OUT <- getarg("--out", "results/stage0")
HERE <- tryCatch(dirname(normalizePath(sub("^--file=", "", grep("^--file=",
          commandArgs(FALSE), value = TRUE)[1]))), error = function(e) ".")

# ── load the INSTALLED package ─────────────────────────────────────────────
suppressPackageStartupMessages(
  ok <- require(corrInfer, lib.loc = LIB, quietly = TRUE, character.only = FALSE))
if (!ok) stop("corrInfer not installed in: ", LIB,
              "\nBuild and install before running Stage 0.", call. = FALSE)

PKG_VERSION <- as.character(utils::packageVersion("corrInfer", lib.loc = LIB))
PKG_PATH    <- dirname(system.file("DESCRIPTION", package = "corrInfer"))
PKG_MTIME   <- format(file.info(system.file("DESCRIPTION",
                 package = "corrInfer"))$mtime, tz = "UTC", usetz = TRUE)

cat("── Stage 0 ─────────────────────────────────────────────────────\n")
cat("  package  : corrInfer", PKG_VERSION, "\n")
cat("  libpath  :", PKG_PATH, "\n")
cat("  installed:", PKG_MTIME, "\n")
cat("  host     :", Sys.info()[["nodename"]], "\n")
cat("  R        :", R.version.string, "\n\n")

# ── staleness guard ────────────────────────────────────────────────────────
# Warn loudly if any R/ source file in a sibling corrInfer/ tree is newer than
# the installed package. Catches "edited but not rebuilt" before it wastes a run.
src_dir <- file.path(HERE, "..", "..", "R")
if (dir.exists(src_dir)) {
  srcs <- list.files(src_dir, pattern = "\\.R$", full.names = TRUE)
  if (length(srcs)) {
    newest <- max(file.info(srcs)$mtime)
    inst   <- file.info(system.file("DESCRIPTION", package = "corrInfer"))$mtime
    if (isTRUE(newest > inst)) {
      cat("!! WARNING: source files in", normalizePath(src_dir), "\n")
      cat("!! are NEWER than the installed package. Stage 0 is testing STALE code.\n")
      cat("!! newest source:", format(newest, tz = "UTC", usetz = TRUE), "\n")
      cat("!! installed    :", format(inst,   tz = "UTC", usetz = TRUE), "\n\n")
    }
  }
}

# ── run the suite ──────────────────────────────────────────────────────────
# Resolve OUT to absolute BEFORE changing directory, then work from HERE so
# that any relative path inside the sourced files resolves against the suite
# directory rather than whatever CWD the caller happened to have.
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
OUT <- normalizePath(OUT, mustWork = TRUE)
.oldwd <- getwd(); on.exit(setwd(.oldwd), add = TRUE)
setwd(HERE)

for (f in c("truth_registry.R", "stage0_reference.R", "stage0_assertions.R",
            "stage0_se_assertions.R", "stage0_xfail.R")) {
  if (!file.exists(f))
    stop("Stage 0 suite file missing: ", file.path(HERE, f),
         "\nAll four suite files must live in the same directory.", call. = FALSE)
}
source(file.path(HERE, "truth_registry.R"))
source(file.path(HERE, "stage0_reference.R"))
source(file.path(HERE, "stage0_assertions.R"))
source(file.path(HERE, "stage0_se_assertions.R"))
source(file.path(HERE, "stage0_test_assertions.R"))
source(file.path(HERE, "stage0_xfail.R"))

# ── apply the expected-failure register BEFORE summarising ─────────────────
# Order matters. s0_summary() and the registry refresh both branch on
# status, so the register has to be applied first or an xfail would be
# listed as a failure and, worse, a suppressed assertion could be written
# into truth_registry.tsv as a verified truth.
applied <- s0_apply_xfail()

r <- s0_summary()
s0_xfail_report(applied)

# provenance stamped onto every row
r$corrInfer_version <- PKG_VERSION
r$hostname          <- Sys.info()[["nodename"]]
r$run_at            <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S", tz = "UTC")

stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
path  <- file.path(OUT, sprintf("stage0_report_%s_%s.tsv", PKG_VERSION, stamp))
write.table(r, path, sep = "\t", row.names = FALSE, quote = FALSE)
write.table(r, file.path(OUT, "stage0_report_latest.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nreport written:", path, "\n")

# ── refresh the shipped registry from passing assertions ───────────────────
for (i in seq_len(nrow(r))) if (r$status[i] == "pass")
  tr_register(r$assertion_id[i], r$measure[i], r$quantity[i], r$fixture[i],
              r$reference[i], r$tolerance[i], r$provenance[i], r$source_ref[i])
v <- tr_validate()
# [0.31.32] A registry problem now GATES, where it previously printed a
# warning and let the build proceed.
#
# Found the hard way at 0.31.31: DEFAULT-PATH-ALL-MEASURES cited a fixture
# ("sweep") that was never registered, tr_validate() correctly refused to
# write, and the run still reported "Stage 0 clean -- cleared for campaign
# use" and exited 0. The registry sat silently STALE at 78 entries while
# Stage 0 reported 84 assertions, and only a hand-read of the log caught it.
#
# That is a worse failure mode than a malformed xfail register, which already
# gates: the xfail case is loud, this one is silent, and the registry is the
# artefact a later reader consults to learn what was actually verified. Same
# principle, applied consistently -- a register that cannot be written must
# not certify.
REGISTRY_OK <- (length(v$problems) == 0L)
if (length(v$problems)) {
  cat("\nREGISTRY PROBLEMS:\n"); cat(paste0("  - ", v$problems, collapse = "\n"), "\n")
  cat("  The registry was NOT written and is now stale. This gates the build.\n")
} else {
  reg <- file.path(HERE, "..", "..", "inst", "extdata", "truth_registry.tsv")
  dir.create(dirname(reg), recursive = TRUE, showWarnings = FALSE)
  tr_write(reg)
  cat("registry updated:", normalizePath(reg, mustWork = FALSE),
      sprintf("(%d entries)\n", v$n_entries))
}


# A registry that could not be written gates, exactly as a malformed xfail
# register does.
if (!REGISTRY_OK) {
  cat("\n*** Stage 0 BLOCKED: the truth registry could not be written.\n")
  cat("    Every assertion may have passed, but the provenance record\n")
  cat("    would be silently stale. Fix the registry, then re-run.\n")
  quit(status = 2L)
}
# ── exit status gates the pipeline ─────────────────────────────────────────
# FAIL-CLOSED: a gate that passes while running zero checks is worse than no
# gate. Require a minimum assertion count and a minimum measure count, so a
# silently-empty assertions file halts the build instead of clearing it.
MIN_ASSERTIONS <- 100L   # raised from 86 at 0.31.42 (+5 published, +2 OPEN-25 regression)
MIN_MEASURES   <- 23L

# All gating logic lives in s0_gate() so there is exactly one definition of
# what fails a build. It returns:
#   0  clear (expected failures may be outstanding)
#   1  unregistered FAIL/error, XPASS, stale or malformed register
#   2  suite too small
#
# XPASS gates deliberately: a registered failure that starts passing means
# the register is now lying about the state of the code, and a lying
# register is worse than no register. Deleting the entry is the fix.
quit(status = s0_gate(MIN_ASSERTIONS, MIN_MEASURES, applied))
