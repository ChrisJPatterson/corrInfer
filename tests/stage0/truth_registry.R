# ═══════════════════════════════════════════════════════════════════════════
# truth_registry.R — reference values as a first-class, separately-tested artifact
#
# RATIONALE
#   At least four confirmed bugs in this project (gk_gamma, eta_sq, somers_d,
#   cramers_V_bc) were DGP/truth errors rather than inference errors. All were
#   structurally invisible because truth is computed inside generate_dgps.R,
#   where nothing tests it independently. This file decouples truth from the
#   generator and gives it its own provenance and verification status.
#
# PROVENANCE TIERS  (strongest first)
#   T1  published   value taken from a published worked example.
#                   Strongest: fully external to this codebase.
#   T2  identity    an exact mathematical relation that MUST hold
#                   (e.g. spearman(x,y) == pearson(rank x, rank y)).
#                   Needs no external source and cannot be misremembered.
#   T3  independent independent implementation of the defining formula,
#                   written here and deliberately NOT reusing package internals.
#                   Differential test: catches implementation bugs, but shares
#                   risk of a conceptual error with the package.
#   T4  pilot       high-precision Monte Carlo estimate (n large, single run).
#                   Carries its own MCSE; see PILOT RULE below.
#
# PILOT RULE
#   A T4 entry may never certify a cell whose CI half-width is smaller than
#   10 x pilot_mcse. assess.R enforces this; the registry only records it.
#
# NO base-R dependencies beyond stats/utils.
# ═══════════════════════════════════════════════════════════════════════════

TR_SCHEMA <- c(
  "entry_id",       # unique key
  "measure",        # corr() measure name
  "quantity",       # "estimate" | "se" | "identity"
  "fixture",        # name of the data fixture in the fixture store
  "reference",      # the reference value (numeric, or NA for identity checks)
  "tolerance",      # absolute tolerance for the assertion
  "provenance",     # "published" | "identity" | "independent" | "pilot"
  "source_ref",     # citation key or the defining expression
  "pilot_n",        # T4 only
  "pilot_mcse",     # T4 only
  "verified_by",    # Stage 0 assertion id that covers this entry
  "verified_on",    # ISO timestamp of last successful assertion
  "status"          # "pass" | "fail" | "pending" | "no-reference"
)

# ── fixture store ──────────────────────────────────────────────────────────
# Deterministic data fixtures. Every fixture is either literal (hand-typed,
# hand-checkable) or seed-reproducible. Nothing here calls generate_dgps.R.

.TR_FIXTURES <- new.env(parent = emptyenv())

tr_fixture <- function(name, value) {
  assign(name, value, envir = .TR_FIXTURES)
  invisible(name)
}

tr_get <- function(name) {
  if (!exists(name, envir = .TR_FIXTURES, inherits = FALSE))
    stop("Unknown fixture: ", name, call. = FALSE)
  get(name, envir = .TR_FIXTURES, inherits = FALSE)
}

tr_fixtures <- function() sort(ls(envir = .TR_FIXTURES))

# ── registry construction ──────────────────────────────────────────────────

.TR_ROWS <- list()

tr_register <- function(entry_id, measure, quantity, fixture, reference,
                        tolerance, provenance, source_ref,
                        pilot_n = NA_real_, pilot_mcse = NA_real_) {
  stopifnot(provenance %in% c("published", "identity", "independent", "pilot"))
  if (provenance == "pilot" && (is.na(pilot_n) || is.na(pilot_mcse)))
    stop("pilot entries require pilot_n and pilot_mcse: ", entry_id, call. = FALSE)
  if (!is.na(reference) && !is.finite(reference))
    stop("non-finite reference: ", entry_id, call. = FALSE)
  .TR_ROWS[[entry_id]] <<- data.frame(
    entry_id = entry_id, measure = measure, quantity = quantity,
    fixture = fixture, reference = reference, tolerance = tolerance,
    provenance = provenance, source_ref = source_ref,
    pilot_n = pilot_n, pilot_mcse = pilot_mcse,
    verified_by = NA_character_, verified_on = NA_character_,
    status = "pending", stringsAsFactors = FALSE
  )
  invisible(entry_id)
}

tr_registry <- function() {
  if (!length(.TR_ROWS)) return(
    setNames(data.frame(matrix(ncol = length(TR_SCHEMA), nrow = 0)), TR_SCHEMA))
  out <- do.call(rbind, .TR_ROWS)
  rownames(out) <- NULL
  out[, TR_SCHEMA, drop = FALSE]
}

tr_write <- function(path = "truth_registry.tsv") {
  write.table(tr_registry(), path, sep = "\t", row.names = FALSE, quote = FALSE)
  invisible(path)
}

# ── validation ─────────────────────────────────────────────────────────────
# Structural checks on the registry itself, independent of any assertion run.

tr_validate <- function() {
  r <- tr_registry(); p <- character()
  if (anyDuplicated(r$entry_id)) p <- c(p, "duplicate entry_id")
  miss <- setdiff(r$fixture, tr_fixtures())
  if (length(miss)) p <- c(p, paste("missing fixtures:", paste(miss, collapse = ", ")))
  if (any(r$tolerance <= 0, na.rm = TRUE)) p <- c(p, "non-positive tolerance")
  pil <- r$provenance == "pilot"
  if (any(pil & !is.finite(r$pilot_mcse))) p <- c(p, "pilot entry without mcse")
  # coverage: which measures have no reference at all
  list(problems = p, n_entries = nrow(r),
       by_provenance = table(r$provenance),
       measures_covered = sort(unique(r$measure)))
}
