# ═══════════════════════════════════════════════════════════════════════════
# SHIP-STAMP: 20260812-r4
# stage0_xfail.R — the expected-failure register
#
# WHAT THIS IS FOR
#   Stage 0 is fail-closed: any non-pass fails the build. That is correct,
#   and it means a newly-written assertion that exposes a real, known bug
#   would block every build until the bug is fixed. The wrong response is to
#   not write the assertion. This is the right one: the assertion stays in
#   the suite and keeps running, and its failure is allowed ONLY while an
#   explicit entry here names it, states why, and names the OPEN item that
#   owns the fix.
#
#   Suppression is therefore never implicit. The register is a short, plain
#   file that can be read in one sitting and reviewed like any other list of
#   outstanding debts.
#
# THE THREE WAYS A REGISTER ROTS, AND WHAT STOPS EACH
#
#   1. The bug gets fixed and nobody notices.
#      -> An entry whose assertion PASSES is reported XPASS and FAILS THE
#         BUILD. Being wrong about something still being broken is as much a
#         defect as being wrong about it working. The fix is one line: delete
#         the entry. The build refuses until someone does.
#
#   2. The failure quietly changes character.
#      An entry says "ratio is 0.25, factor of 4". Later the assertion still
#      fails, but now at 0.71, or by erroring outright. The entry has stopped
#      describing reality while continuing to authorise the suppression.
#      -> Each entry records the value observed when it was written. A
#         material change is reported as xdrift.
#
#   3. Entries outlive the assertions they refer to.
#      -> An entry naming an assertion_id that no longer exists FAILS THE
#         BUILD. Stale authorisations are removed, not accumulated.
#
# WHY DRIFT DOES NOT FAIL THE BUILD
#   Observed values are deterministic here (fixtures are seeded), so drift is
#   real signal. But it can also come from a legitimate environment change --
#   LONI runs R 4.5.0, development has run 4.3.3 -- and a build that refuses
#   on an R upgrade would train people to widen tolerances. Drift is loud and
#   non-gating; XPASS and unknown-id are silent-rot risks and do gate.
#
# STATUS VOCABULARY (after s0_apply_xfail)
#   pass    assertion passed, not registered            gates: no
#   FAIL    assertion failed, NOT registered            gates: YES
#   error   non-finite/threw, NOT registered            gates: YES
#   xfail   failed as registered, value as recorded     gates: no
#   xdrift  failed as registered, value has moved       gates: no  (reported)
#   XPASS   registered as failing but PASSED            gates: YES
# ═══════════════════════════════════════════════════════════════════════════


# ── the register ───────────────────────────────────────────────────────────
# Every entry MUST supply: reason, open_item, observed, since.
# `observed` is the value seen when the entry was written, for drift checks.
# `drift_tol` is optional (default .S0_DRIFT_TOL).

.S0_DRIFT_TOL <- 1e-3

S0_XFAIL <- list(

  # ── OPEN-22 · test() divides an atanh numerator by a logit SE ─────────────
  "TEST-NULL05-SCALE-LOGIT-HARRELL" = list(
    reason    = paste("harrell_c, uno_c and auc_delong declare",
                      ".z_transform = 'logit' and store genuine logit",
                      "arithmetic in .z_se: for harrell_c, .se/(p(1-p))",
                      "reproduces .z_se to twelve digits (ratio",
                      "1.000000000000) while the atanh derivative is off by",
                      "a factor of 2.58. test() nevertheless forms an atanh",
                      "numerator over that logit denominator, because the",
                      "branch is gated on BOUNDED_01, a hardcoded literal",
                      "c('gk_lambda','gk_tau','theil_u') that omits them.",
                      "MEASURED at null=0.5, the natural null for a",
                      "concordance measure: p = 7.06e-02 where the",
                      "scale-consistent logit statistic gives 5.83e-07 --",
                      "five orders of magnitude, in the anti-conservative",
                      "direction, so a real effect is reported as null.",
                      "NOT FIXED IN 0.31.40 because that version is a pure",
                      "refactor: three definitions of test.corr_fit became",
                      "one, proven bit-identical over 153 cells. Merging and",
                      "correcting in one commit would leave any numeric",
                      "difference with two candidate causes. The fix also",
                      "needs BOUNDED_01 derived from .z_transform and the",
                      "estimand bounds rather than enumerated -- eta and",
                      "eta_sq are [0,1], declare logit, and escape only",
                      "because their .z_se is NA."),
    open_item = "OPEN-22", observed = 0, since = "0.31.40"),

  # SE-ID-DCOR was removed at 0.31.28. Its ratio was never a clean factor
  # (0.3423 at estimate 0.5204, 0.3805 at 0.614) and that was the clue: the
  # ratio is e/(1+e), so it VARIES with the estimate. A varying ratio means a
  # wrong transform FAMILY, not a wrong constant. dcor's .z_se was atanh
  # arithmetic under a "logit" label -- the same defect as the survival
  # measures. Relabelled, identity now 1.0000000, intervals unchanged.
  #
  # ── OPEN-16 · mcc influence scores are not centred ────────────────────────
  "H1-CENTERED-MCC" = list(
    reason    = paste("mcc's .h1_A has mean 0.745 (scaled 1.63) where every",
                      "other measure's is centred at 0: pearson 5.9e-17,",
                      "spearman 3.0e-19, rank_biserial 7.1e-17. It is neither",
                      "0 nor the estimate (0.562, difference 0.183), and it is",
                      "per-observation (length 226 = n), so it is not a",
                      "different indexing convention either.",
                      "MATTERS BECAUSE compare()'s PAIRED path estimates its",
                      "covariance term from .h1_A. Nothing reads .h1_A in",
                      "ci(), so Stage P.1.A will not exercise it and this",
                      "would first surface at P.1.D -- attributed to the",
                      "covariance estimator rather than to the scores.",
                      "Registered rather than fixed blind: the correct",
                      "convention for the MCC influence function needs",
                      "deriving, and .paired_harrell()/.paired_uno() are",
                      "already suspected of the related one-sided-projection",
                      "defect."),
    open_item = "OPEN-16", observed = 1.578376, since = "0.31.29")

  # ── OPEN-13 · delta-method identity ───────────────────────────────────────
  # harrell_c, uno_c and auc_delong CLOSED at 0.31.23: the survival measures
  # transformed on atanh(2*theta-1) while declaring "logit", giving a ratio of
  # exactly 0.5. Since atanh(2t-1) == 0.5*logit(t), the fix was to say "logit"
  # and mean it -- z_se doubled, interval built with qlogis/plogis, endpoints
  # unchanged to 5.6e-17. All three now assert at ratio 1.000000 and their
  # entries have been DELETED rather than left as permanently-satisfied
  # suppressions. dcor remains, and is a different mechanism.



  # OPEN-12 entries CLOSED at 0.31.30. All four measures now resolve "auto":
  #   spearman -> BW        (Bonett-Wright corrects rank dependence)
  #   tau_b    -> delta
  #   somers_d -> delta
  #   gk_gamma -> Hawkins   (gamma has no closed-form SE; delta was already
  #                          being overridden to Hawkins internally)
  # Phase P could not have found this: .fit_method_guard() forced all four to
  # delta, so the harness never called them by their documented default.



)


# ── register validation ────────────────────────────────────────────────────
# Run before anything else. A malformed register is a build failure: an entry
# that cannot be audited cannot be allowed to authorise a suppression.
s0_validate_xfail <- function(register = S0_XFAIL) {
  req  <- c("reason", "open_item", "observed", "since")
  errs <- character()
  if (length(register) && is.null(names(register)))
    return("register entries must be named by assertion_id")
  dup <- names(register)[duplicated(names(register))]
  if (length(dup)) errs <- c(errs, paste("duplicate entries:", paste(dup, collapse = ", ")))
  for (id in names(register)) {
    e <- register[[id]]
    if (!is.list(e)) { errs <- c(errs, sprintf("%s: not a list", id)); next }
    miss <- setdiff(req, names(e))
    if (length(miss)) errs <- c(errs, sprintf("%s: missing %s", id, paste(miss, collapse = ", ")))
    if (!is.null(e$open_item) && !grepl("^OPEN-[0-9]+$", e$open_item))
      errs <- c(errs, sprintf("%s: open_item '%s' is not an OPEN-n reference", id, e$open_item))
    if (!is.null(e$reason) && nchar(trimws(e$reason)) < 20)
      errs <- c(errs, sprintf("%s: reason too short to be auditable", id))
  }
  errs
}


# ── apply the register to the assertion store ──────────────────────────────
# Rewrites statuses in .S0 in place so s0_summary() and every downstream
# consumer see the adjusted vocabulary. Returns a data.frame of adjustments.
s0_apply_xfail <- function(register = S0_XFAIL, drift_tol = .S0_DRIFT_TOL) {
  # Validate BEFORE touching anything. A malformed entry must not be allowed
  # to half-apply: suppressing some assertions and then erroring out would
  # leave the store in a state no one could reason about. Refuse wholesale
  # and let s0_gate() report it.
  bad <- s0_validate_xfail(register)
  if (length(bad))
    return(list(adjusted = data.frame(assertion_id = character(), was = character(),
                                      now = character(), open_item = character(),
                                      stringsAsFactors = FALSE),
                unknown = character(), invalid = bad))

  store <- get(".S0", envir = globalenv())
  ids   <- names(store)
  adj   <- list()

  unknown <- setdiff(names(register), ids)

  for (id in intersect(names(register), ids)) {
    e   <- register[[id]]
    row <- store[[id]]
    old <- row$status
    tol <- if (!is.null(e$drift_tol)) e$drift_tol else drift_tol

    if (identical(old, "pass")) {
      new  <- "XPASS"
      note <- sprintf("registered as failing under %s but PASSED - fix the code or delete the entry",
                      e$open_item)
    } else {
      drifted <- !isTRUE(is.finite(row$observed)) || !isTRUE(is.finite(e$observed)) ||
                 abs(row$observed - e$observed) > tol
      new  <- if (drifted) "xdrift" else "xfail"
      note <- if (drifted)
                sprintf("%s: registered observed=%s, now %s - entry no longer describes the failure",
                        e$open_item, format(e$observed, digits = 7),
                        format(row$observed, digits = 7))
              else sprintf("%s (expected, since %s)", e$open_item, e$since)
    }
    store[[id]]$status <- new
    store[[id]]$note   <- note
    adj[[length(adj) + 1L]] <- data.frame(assertion_id = id, was = old, now = new,
                                          open_item = e$open_item,
                                          stringsAsFactors = FALSE)
  }
  assign(".S0", store, envir = globalenv())

  list(adjusted = if (length(adj)) do.call(rbind, adj) else
         data.frame(assertion_id = character(), was = character(),
                    now = character(), open_item = character()),
       unknown = unknown, invalid = character())
}


# ── reporting ──────────────────────────────────────────────────────────────
s0_xfail_report <- function(applied, register = S0_XFAIL) {
  a <- applied$adjusted
  cat("\n══ EXPECTED-FAILURE REGISTER ════════════════════════════════════\n")
  cat("entries :", length(register), "\n")
  if (nrow(a)) {
    by_item <- table(a$open_item, a$now)
    cat("\nby owning OPEN item:\n"); print(by_item)
    for (st in c("XPASS", "xdrift")) {
      s <- a[a$now == st, ]
      if (nrow(s)) {
        cat(sprintf("\n── %s ──\n", st))
        store <- get(".S0", envir = globalenv())
        for (i in seq_len(nrow(s)))
          cat(sprintf("  %-22s %s\n", s$assertion_id[i], store[[s$assertion_id[i]]]$note))
      }
    }
  }
  if (length(applied$unknown)) {
    cat("\n── STALE ENTRIES (no such assertion) ──\n")
    for (u in applied$unknown) cat("  ", u, "\n")
  }
  invisible(a)
}


# ── the gate ───────────────────────────────────────────────────────────────
# Single source of truth for what fails a build. Returns an exit code.
#   0  clear
#   1  assertion failures, XPASS, or a stale/malformed register
#   2  suite too small (fail-closed against an empty or truncated suite)
s0_gate <- function(min_assertions, min_measures, applied, register = S0_XFAIL) {
  r <- s0_report()
  bad_reg <- if (length(applied$invalid)) applied$invalid else s0_validate_xfail(register)
  if (length(bad_reg)) {
    cat("\n✗ EXPECTED-FAILURE REGISTER IS MALFORMED\n")
    for (e in bad_reg) cat("   ", e, "\n")
    return(1L)
  }
  n_ass <- nrow(r); n_mes <- length(unique(r$measure))
  if (n_ass < min_assertions || n_mes < min_measures) {
    cat("\n✗ STAGE 0 SUITE TOO SMALL - refusing to certify\n")
    cat("  assertions ran :", n_ass, "(require >=", min_assertions, ")\n")
    cat("  measures ran   :", n_mes, "(require >=", min_measures, ")\n")
    return(2L)
  }
  if (length(applied$unknown)) {
    cat("\n✗ REGISTER REFERENCES ASSERTIONS THAT DO NOT EXIST\n")
    cat("  Remove these entries:", paste(applied$unknown, collapse = ", "), "\n")
    return(1L)
  }
  xp <- sum(r$status == "XPASS")
  if (xp) {
    cat("\n✗", xp, "REGISTERED FAILURE(S) NOW PASS\n")
    cat("  A fixed bug must not stay registered. Delete the entry.\n")
    return(1L)
  }
  nbad <- sum(r$status %in% c("FAIL", "error"))
  if (nbad) { cat("\n✗ STAGE 0 FAILED -", nbad, "unregistered failure(s).\n"); return(1L) }
  nx <- sum(r$status %in% c("xfail", "xdrift"))
  cat("\nStage 0 clean.", if (nx) sprintf("(%d expected failure(s) outstanding.)", nx) else "",
      "Cleared to proceed.\n")
  0L
}
