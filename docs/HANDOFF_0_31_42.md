# HANDOFF — corrInfer 0.31.42 / corrInferMC 0.31.42

**Session date:** 2026-08-13 · **Read this first.**
**Pushed:** `corrInfer` `13898f4` tag `v0.31.42`; `corrInferMC` `d02434d` tag `v0.31.42`.
Both verified by fresh clone from GitHub, not just by the push output.

---

## 1. Where things stand

Stage 0 is at **107 assertions, 105 pass, 2 xfail** (OPEN-16, OPEN-22) on LONI
R 4.5.0 — identity 80, independent 20, **published 5**. `MIN_ASSERTIONS` is 100.
Truth registry has 105 entries, LONI-generated.

**P.1.F is unblocked.** OPEN-24's dispatch defect and OPEN-25 are both fixed. What
still blocks the campaign is nothing from this session; the next gate is P.1.A
execution itself.

---

## 2. What was fixed, and one ordering constraint that matters

**OPEN-24 — dispatch.** `power.corr_fit` had ten definitions; six were plain
top-level assignments that destroy everything before them. Four measures returned
the bit-identical `0.99144536` under four different `variance_src` labels.
`R/04c_corrInfer_power_dispatch.R` restores `spearman` and `somers_d` as
decorators. **Placement is the fix, not the decorator form**: `04_corrInfer_spearman.R`
collates before `04_corrInfer_tau.R`, so a decorator there is still bulldozed. The
new file is collated *after* tau. If you add another measure-specific `power`
handler, put it in 04c or later — not in the measure's own file.

**OPEN-25 — mcc.** Three defects concealing each other: `.mcc_var_from_fit()`
returns a scalar while the caller indexed `vv$V_simple`; that never raised because
`.compute_power_exact()` is a stub that never forces its arguments; and the label
was a tautology on its own guard. **Fixed contract-first — fixing the stub alone
makes `power()` error on every mcc fit.** Remember that ordering if any of the
dead callers (`spearman:645`, `cramers_v:592/670`, `somers:909`) are ever revived.

**A defect I introduced and caught.** My first mcc fix routed through
`.compute_power_from_V()`, which divides an `atanh()` numerator by an
original-scale SE with no `(1−r²)` Jacobian — OPEN-22's shape. It gave
`0.99999521` where hand computation said `0.99994132`. `.mcc_power_from_V()` in
04c has the Jacobian. **`.compute_power_from_V()` still carries the mismatch and
is now unused by live code.** Do not reuse it.

---

## 3. Stage 0 has a new tier, and why it exists

Every prior assertion was **identity** or **independent-reimplementation**. Both
check corrInfer against corrInfer's own understanding; **neither can catch the
package being self-consistently wrong.** Reading Bonett & Wright (2000) supplied
the first reference values from outside the project.

corrInfer reproduces BW's Sec.4 published Fisher interval for r = 0.8 at n = 53 —
`(0.67584827, 0.88000573)` against the published `(.6758, .880)` — to every digit
the paper prints, on LONI as well as in the sandbox.

Two assertions pin BW's `c² = 1 + θ²/2`. **This is deliberate and will fire if
anyone "improves" `.bw_se()`.** Measurement says the true coefficient is nearer
0.27–0.35, not 0.5. Departing from the cited source should be a visible act.

**Any new paper read should be mined for this tier.** It is the only kind of
assertion that tests the package against the world.

---

## 4. What was measured (all bit-identical sandbox R 4.3.3 ↔ LONI R 4.5.0)

Full argument in `corrInfer/docs/REPORT_spearman_variance_literature_20260813.md`.
Four scripts in `corrInferMC/scratch/`.

- **OPEN-24 arbitration.** Size is *not* nominal (0.0427/0.0465/0.0478 at
  n = 30/80/200), which was pre-registered as the falsifier that invalidates a
  power comparison. `02b:189` struck from the candidate list entirely: it
  back-calculates V from the fitted sample, so five pilots at one design give
  0.99449–0.99748. Not a formula.
- **z_se calibration, ρ_S 0 → 0.9.** Measured inflation 1.00013 / 1.01316 /
  1.03317 / 1.07426 / 1.10083 / 1.13341 against BW's 1.000 / 1.022 / 1.061 /
  1.116 / 1.149 / 1.185. BW plateaus ~4.4% too large. Stable in n from 30 to 500,
  so **asymptotic, not finite-sample**. Nobody in the literature reports SD
  directly — these are new numbers.
- **Caruso & Cliff.** Twice as accurate as BW below ρ_S = 0.5, crosses to liberal
  between 0.5 and 0.7, 3.2% understated at 0.9. Best in the middle of the grid it
  was fitted to, degrading at both edges — an in-sample-fit signature, which the
  provenance predicts: `f(n) = 6n + 4√n` was **searched, not derived**, against
  15 cells at B = 2,000 reported to two decimal places.
- **Ordinal.** The registered prediction (spearman under-covers on ordinal data)
  is **REFUTED**: 16/16 certify, pooled 0.95585 against the continuous grid's
  0.951–0.958, and the ρ effect runs the *wrong way* for the prediction.

**Decision recorded: BW stays.** Not because it is accurate — CC is more accurate
below 0.5 — but on certifiability (CC's minimum margin to the 0.940 floor is
+0.2pp against BW's +1.0pp), provenance, and the measured crossover.

---

## 5. The most important thing on the horizon

**The ordinal refutation is narrow and must not be over-read.** The test
discretised a bivariate normal at **equal-probability cuts** — uniform marginals
over a normal copula, the most benign corner of Ruscio's design space.
`generate_dgps.R:283` offers three styles:

```
balanced    = qnorm(seq_len(K-1)/K)                    <- tested, sound
mild_skew   = qnorm(seq(0.1, 0.9, length.out = K-1))   <- UNTESTED
severe_skew = qnorm(c(0.60, seq(0.65, 0.90, ...)))     <- UNTESTED
```

**The campaign runs all three.** Ruscio's finding — Bonett-Wright worst of three
analytic formulas on ordinal data, 56% of cells within control limits — concerns
asymmetric marginals, which is exactly what remains unmeasured. Extend
`check_spearman_ordinal_coverage.R` across `thresh_style` **before P.1.A's ordinal
cells are read as certified.** This is the single highest-value experiment left.

Also on the horizon, in rough priority order:

1. **OPEN-26 into `STAGE_P1_DESIGN.md` Sec.7.** The acceptance region (0.940,
   0.980) has midpoint **0.960, not 0.950**. A cell over-covering by 2pp certifies
   more easily than a perfectly calibrated one (0.914 vs 0.560 at B = 2,500), and a
   *correct* cell escalates 44% of the time at the screening tier. The B tiers
   should be set against the operating-characteristic table, and the write-up must
   say that CERTIFIED does not imply calibrated.
2. **Un-alias `method = "Fieller"`.** Three sources treat F and BW as competing
   estimators; `04_corrInfer_spearman.R:212,309` collapses them.
3. **Kendall.** BW p.23 cite Fieller at `σ²_ζ ≈ 0.437/(n−4)`; corrInfer's `tau_b`
   uses Noether with Jacobian — 0.04958 against 0.04722, a 4.8% difference. Same
   F-vs-BW situation one measure over, unmeasured. Deserves an OPEN item.
4. **`.prMat` is never assigned anywhere in `R/`** — only read, at two sites. Path
   A of `.mcc_var_from_fit()` has never executed and cannot.
5. **CHANGELOG gap at 0.31.36.** Pre-existing (0.31.35 → 0.31.37 at `HEAD` before
   this session) and **not** in the known-gaps block, which is why `git_round.sh`
   warns every round. Diagnose whether the version was skipped or the entry lost,
   then document it so the guard goes quiet for the right reason.
6. **David & Mallows (1961)**, "The variance of Spearman's rho in normal samples" —
   the exact non-null variance that all three estimators approximate. Not yet
   obtained. The implied `c` in `sqrt(1+c·ρ²)` runs 0.294/0.270/0.314/0.331/0.351,
   non-monotone, so **the functional form is wrong, not just the constant**. Do
   not fit another curve; get the closed form.

---

## 6. Housekeeping and cautions

- **Project knowledge was cleaned this session.** The two MCC "PDFs" were ZIP
  archives of JPEG scans with no text layer, 68% of the folder; they are now real
  arXiv PDFs. Eight papers are in the folder. `caruso_cliff_1997_OCR.txt` is a
  **search index, not a citable source** — equations did not survive OCR.
  `corrInfer_bibliography_tracker.html` tracks all 59 references with links.
- **Do not put the OCR transcript in the repo.** It is a full verbatim transcript
  of a copyrighted SAGE article and `corrInfer` is public.
- **`git_round.sh` reads messages from `$(dirname $0)/..`**, i.e. `$M/`, the parent
  of both work trees. Invoke it at its real mount path — running a copy from
  `~/Downloads` sets `MSG_DIR` to `~` and it fails.
- **Two stale-`~/Downloads` incidents today**, both silent. Delete the target
  before copying, and verify against more than one marker.
- **`build_corrInfer.sh` now reads its default version from `DESCRIPTION`.** The old
  hardcoded `0.31.14` had gone 28 versions stale.
- The sandbox (R 4.3.3) and LONI (R 4.5.0) agreed **bit-identically on every run
  this session**, five times. That is now established well enough to prototype in
  the sandbox freely — but keep re-running on LONI before citing.

---

## 7. Method notes worth keeping

- **State the prediction and name the falsifier before running.** It worked
  repeatedly this session, including twice when the falsifier fired and told us the
  experiment was invalid rather than the hypothesis confirmed.
- **Two of my confident claims were refuted by primary sources.** The `0.9880772`
  "arithmetic error" was Fieller's variance computed correctly; the "BW is a
  sample-size paper repurposed" hypothesis was wrong — it is explicitly an
  inference-SE paper. Reading the source beat reasoning about it, both times.
- **Compute analytic truths where possible rather than reference-simulating.** The
  ordinal script derives the grade correlation of the discretised table from the
  bivariate normal CDF and asserts it against a 2,000,000-draw simulation before
  running anything. Discretising moves the population Spearman (0.3846 → 0.3474 at
  K = 4); the continuous value is the wrong target and would have looked like
  under-coverage.
