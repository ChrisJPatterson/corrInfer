#!/usr/bin/env Rscript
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
LIB <- getarg("--lib", Sys.getenv("R_LIBS_USER", .libPaths()[1]))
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

for (f in c("truth_registry.R", "stage0_reference.R", "stage0_assertions.R")) {
  if (!file.exists(f))
    stop("Stage 0 suite file missing: ", file.path(HERE, f),
         "\nAll four suite files must live in the same directory.", call. = FALSE)
}
source(file.path(HERE, "truth_registry.R"))
source(file.path(HERE, "stage0_reference.R"))
source(file.path(HERE, "stage0_assertions.R"))

r <- s0_summary()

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
if (length(v$problems)) {
  cat("\nREGISTRY PROBLEMS:\n"); cat(paste0("  - ", v$problems, collapse = "\n"), "\n")
} else {
  reg <- file.path(HERE, "..", "..", "inst", "extdata", "truth_registry.tsv")
  dir.create(dirname(reg), recursive = TRUE, showWarnings = FALSE)
  tr_write(reg)
  cat("registry updated:", normalizePath(reg, mustWork = FALSE),
      sprintf("(%d entries)\n", v$n_entries))
}

# ── exit status gates the pipeline ─────────────────────────────────────────
# FAIL-CLOSED: a gate that passes while running zero checks is worse than no
# gate. Require a minimum assertion count and a minimum measure count, so a
# silently-empty assertions file halts the build instead of clearing it.
MIN_ASSERTIONS <- 26L
MIN_MEASURES   <- 19L
n_ass <- nrow(r)
n_mes <- length(unique(r$measure))
if (n_ass < MIN_ASSERTIONS || n_mes < MIN_MEASURES) {
  cat("\nStage 0 ABORTED: suite did not run to full size.\n")
  cat("  assertions ran :", n_ass, "(require >=", MIN_ASSERTIONS, ")\n")
  cat("  measures ran   :", n_mes, "(require >=", MIN_MEASURES, ")\n")
  cat("  A shrinking suite means assertions were silently dropped, not that\n")
  cat("  the package got better. Raise the minimums only when adding coverage.\n")
  quit(status = 2L)
}

nbad <- sum(r$status %in% c("FAIL", "error"))
if (nbad > 0L) {
  cat("\nStage 0 FAILED:", nbad, "assertion(s). Stages 1-3 must not run.\n")
  quit(status = 1L)
}
cat("\nStage 0 clean. Cleared to proceed.\n")
quit(status = 0L)
