# Stage P.1 — Design Specification
<!-- SHIP-STAMP: 20260812-r5 -->

**Version:** draft 12 · 2026-08-12 · against corrInfer 0.31.40
**Title note:** this document now specifies the whole `P.<phase>.<generic>`
grid (1.2), not Stage P.1 alone. The filename is kept for continuity.
**Draft 12:** adds the `role` column (§5), without which a clean sweep is
unfalsifiable; adds `auto`-selection-from-results as the campaign's terminal
deliverable (§5.3); records the pairing-precision statistic P.1.D must report
(§5.4); reclassifies **P.1.B from "empty" to BLOCKED** (§2) on OPEN-22/23;
adds `exact` to the P.1.A Pearson vocabulary and to Stage 0 as the first
analytic CI anchor at rho != 0 (§4); and adds **OPEN-24**, a load-order defect
that silently substitutes one measure's power formula for another's, blocking
P.1.F (§2). Corrects §7.3: independent N1 != N2 is not an open question, it is
UNIMPLEMENTED.
**Draft 11:** the schedule becomes a two-axis grid `P.<phase>.<generic>`
(1.2), superseding the bare "Stage P.4": phases and generics were being
numbered on one axis, so `power()` had no boundary screen. P.2 is decided
per-cell by mechanism; P.3 is conditional on P.2, not schedulable.
**Draft 10:** `P.8` becomes **Stage P.4**, a stage of its own gated on
P.1.A, rather than a sub-stage letter of P.1.
**Draft 9:** sub-stages become six letters (1.A-1.F): the three compare()
flavours STACK rather than being variants, so each gates the next.
**Draft 8:** adds 1.0, disambiguating Phase P SESSION labels from STAGE
labels, and records that P.8 (power) is assigned to no stage -- which is how
its three stale methods went unnoticed.
**Draft 7:** reference rule raised to 150n after 100n proved to sit exactly
on the gate (§2); n-scaling validated, so P.1.A cells certify at ~2,500 reps.
**Draft 6:** B becomes ADAPTIVE rather than fixed (§7.2) — the cost of
certifying explodes near the margin, and which cells are near it is unknowable
in advance. Adds the reference-scaling rule `k*n_ref >= 100n` (§2).
**Draft 5:** resolves B from the TOST margins (§7.2: >= 2,200/cell).
**Draft 4:** adds the truth-precision requirement (§2), which invalidated a
round of survival coverage results before it was noticed.
**Draft 3 corrections:** Layer-3 aliases are single-measure, so P.1.A needs
its own dedupe (§1.1); `mcc`+`Tamura` is not a blocker (§2); P.6 n-ratio axis
resolved (§7.3).
**Change from draft 1:** P.1 split into **P.1.A** (single-measure) and
**P.1.C/D/E** (comparison), all gated on P.1.A. Rationale in §1.1, grid in §1.2.
**Supersedes:** Phase P (40,025 cells), by decision 2026-07-31
**Status:** design only — nothing generated, nothing submitted

---

## 1. What P.1 is for, and what it deliberately is not for

Phase P asked one question of every cell: *does this configuration achieve
nominal coverage?* That conflates two questions that need different
experimental designs, and the conflation is why 40,025 cells produced so little
usable evidence.

| | question | design that answers it |
|---|---|---|
| **verification** | does the inference machinery work *at all* where asymptotics should hold? | few cells, large n, high B, tight tolerance |
| **characterisation** | *where* does it break as n shrinks and conditions harden? | many cells, small n, adaptive placement |

P.1 answers only the first. A measure that fails at large n is broken, not
merely small-sample-limited, and there is no point mapping the boundary of a
region that is wrong throughout. **P.1 is a gate on P.2, not a survey.**

This is the same logic as Stage 0 gating the build, one level up: cheap
analytic checks before expensive empirical ones, and each stage refuses to run
the next until it is clean.

### 1.0 Terminology — two schemes, and "P.1" means different things in each

Flagged 2026-08-05 after a status note conflated them in a single sentence.

**Phase P SESSION labels** (`P.1`-`P.8`) are what `generate_manifest.R` writes
into the manifest's `session` column. They come from the original Phase P
design and describe *what kind of cell it is*.

**Stage labels** (`P.1.A`-`P.1.F`, `P.2`, `P.3`) are this document's, and
describe *when it runs and what gates it*.

| Stage | scope | Phase P sessions |
|---|---|---|
| **P.1.A** | single-measure CI coverage | `P.1`-`P.4` |
| **P.1.C / D / E** | independent / paired / cross-measure `compare()` | `P.6` / `P.5` / `P.7` |
| **P.1.B** | `test()` | **none exist** |
| **P.2** | boundary screen at small n | (re-runs P.1.A cells) |
| **P.3** | frontier bisection | (re-runs selected cells) |
| **P.1.F** | power curves & sample-size validation (was "Stage P.4"; see 1.2) | `P.8` |

**`P.8` is generic F in the grid at 1.2** (revised 2026-08-06, superseding a
same-day decision that made it a bare "Stage P.4"). That earlier call was
argued on the grounds that `power()` should not sit under a letter reserved
for `compare()` -- an argument against B-E, not against a letter of its own.
A bare Stage P.4 would also have sat OUTSIDE the phase axis, so `power()`
would have had no boundary screen: the same invisibility that produced the
`P.8` defects in the first place. Gated on P.1.A, since `power()` reads `.se`
and never `.z_se`.

*Leaving it unassigned produced TWO defects, both from the same cause --
cleanups reached P.1-P.4 and stopped.*

**(i) `transform = "MT"` on a single measure.** `generate_manifest.R`'s own
header states `"MT" (single) -> INVALID for single CI; removed`. MT is the
atanh-equivalent for COMPARISONS: the difference of two measures on (-1,1)
has range (-2,2), which is what MT handles. A power curve is individual
significance, not a comparison. It was removed from P.1-P.4 and left on
`mcc_miM_star` in P.8. Now `atanh`, matching the other (-1,1) measures in
that same list, and an MT stratum in any single-measure session is now an
ERROR rather than a silent drop -- it means a spec list is wrong.

**(ii) Three methods that no longer exist -- `pearson` "delta" and `rank_biserial` "delta" both ERROR
against the current package, and `mcc` "delta_quad" is the Stage 0 reference
implementation dropped from campaign strata at 0.31.17. Nothing owned it, so
nothing checked it.*

- [x] ~~Assign `P.8` to a stage~~ — it is **generic F** in the 1.2 grid, gated on P.1.A

### 1.2 The schedule is a TWO-AXIS GRID: `P.<phase>.<generic>`

**Supersedes the "P.8 is Stage P.4" decision recorded in 1.0.** That call was
argued on the grounds that `power()` should not sit under a letter reserved
for `compare()` -- which is an argument against B-E specifically, not against
`power()` having a letter of its own. As peer letter **F** it is fine, and it
gains the phase axis that a bare "Stage P.4" permanently lacked.

The earlier numbering conflated two orthogonal things. `P.2` and `P.3` are
INVESTIGATION PHASES; `P.1` and the old `P.4` are GENERICS. Mixing them meant
the phase axis silently applied to `P.1.A` alone, so `power()` had no boundary
screen and neither did B-E -- the same shape of invisibility that let the
Phase P session `P.8` defects sit unnoticed (1.0).

| | **A** `ci()` | **B** `test()` | **C** ind. compare | **D** paired compare | **E** cross-measure | **F** power/size |
|---|---|---|---|---|---|---|
| **P.1** anchor, large n | **168** | **0** | 47 | 47 | 3 | 6 |
| **P.2** boundary, small n | yes | yes | **no** | yes | yes | yes |
| **P.3** bisection | conditional on P.2 | | | | | |

Row P.1 gives STRATA counts -- distinct (measure, method, transform) triples,
which is the right denominator for "what is being certified". Job counts
differ because the DGP/n/condition grid varies by session: 24,930 / 0 / 1,128 /
2,256 / 216 / 432, total 28,962.

**Phase P session map** (see 1.0 for why the two label schemes must never be
mixed in prose):

| generic | Phase P sessions |
|---|---|
| A `ci()` | `P.1`-`P.4` |
| B `test()` | **none exist** |
| C independent `compare()` | `P.6` |
| D paired `compare()` | `P.5` |
| E cross-measure `compare()` | `P.7` |
| F `power()` / `size()` | `P.8` |

#### Why the letters are ordered this way

By what each generic ADDS that the previous did not certify. The dependencies
run through FIELDS on the `corr_fit`, not through function calls -- measured:

| generic | reads | gated on |
|---|---|---|
| A `ci()` | `.z_se` + `.z_transform`; `.se` when `scale = "none"` | -- |
| B `test()` | `.z_se`, `.z_transform`, `.se`, `.method` | A |
| C independent | `sqrt(SE1^2 + SE2^2)` | A |
| D paired | adds `-2*Cov` from `.h1_A` (Hawkins/Zou/delta paths) | C |
| E cross-measure | adds scale reconciliation between measures | D |
| F `power()`/`size()` | `.se`, `.estimate`, `.n`, `.n_eff`, `.alpha` -- **never `.z_se`** | A |

`power()` never touches the transformed scale, so it is NOT downstream of
`test()`; it is downstream of `.se`. B, C and F are all gated only on A and can
run in parallel.

**The three `compare()` flavours are separate letters because they STACK.**
From `08_corrInfer_compare.R`: independent is `sqrt(SE1^2 + SE2^2)`, needing
only what A certifies. Paired adds the covariance term. The code treats
independent as the floor -- where the joint covariance is unavailable it falls
back to the independent bound, commented *"conservative (upper-bounds the true
paired SE)"*. So a paired failure with C already certified **isolates the
covariance term**, which is the A/B argument one level down.

#### P.2 is per-cell, not blanket

Decided by MECHANISM, not by symmetry:

| cell | run at small n? | why |
|---|---|---|
| **P.2.A** | yes | demonstrated: influence-function SEs ran 0.917 at n = 80, 1.000 by n = 250 |
| **P.2.B** | yes | `BOUNDED_01` routes to ORIGINAL-scale Wald, exactly what degrades near a boundary at small n |
| **P.2.C** | **no** | `sqrt(SE1^2+SE2^2)` inherits its n-sensitivity entirely from the SEs that P.2.A screens; adds no new small-n mechanism |
| **P.2.D** | yes | the covariance comes from `.h1_A`, and influence-score ESTIMATES are precisely what degrade at small n. Also where least is known |
| **P.2.E** | yes | sits on top of D |
| **P.2.F** | yes | **by construction** -- sample-size validation is about small n. This is the cell the old "Stage P.4" numbering made unaskable |

**P.2.C is a RECORDED ASSUMPTION WITH A TRIGGER, not a finding.** Skipping it
requires predicting which machinery is n-sensitive, and that prediction has
been wrong in both directions this series: `rank_biserial`'s jackknife was
expected to fail and did not (1.0020), `blomqvist`'s was not expected to and
did (1.4749). **If anything downstream of C shows n-sensitivity, C comes
back.**

#### P.3 is not a schedulable row

Bisection locates the n-frontier where coverage crosses a margin, so its cells
are GENERATED BY P.2 OUTCOMES rather than enumerated in advance. There is no
"P.3.A-E, undesigned" to design: it is a procedure conditional on P.2, and
writing it as a to-do would imply otherwise.

#### Two gaps this grid makes visible

**P.1.B is EMPTY.** Phase P never enumerated `test()` cells at all. So B is not
under-covered, it is UNDESIGNED -- a decision to make, not a gap to fill
mechanically.

**P.1.E is 3 strata on 1 measure**, against 47 for each of C and D.
Cross-measure comparison is barely covered. **P.1.F is 6 strata on 6
measures** -- one apiece, no method or transform axis, against 168 for A.

- [ ] Decide whether `test()` (B) gets a session, and at what scope
- [ ] Decide whether E's 3 strata and F's 6 are adequate or deliberately thin

### 1.1 Why anything is gated on P.1.A at all

*Letters updated 2026-08-06: this section originally split P.1 into just A and
B, with B being all of `compare()`. The grid at 1.2 refines that -- `compare()`
is now C (independent), D (paired) and E (cross-measure), and B is `test()`.
The ARGUMENT below is unchanged and is why the grid gates everything on A.*

| stage | scope | Phase P sessions |
|---|---|---|
| **P.1.A** | single-measure CI coverage | `P.1`–`P.4` |
| **P.1.C / D / E** | independent / paired / cross-measure `compare()` | `P.6` / `P.5` / `P.7` |

**The argument is interpretability, not cost.** `compare()` consumes the same
fit objects the single-measure path produces. If `corr_harrell_c()`'s SE is
wrong by a factor of 4, every paired comparison involving it is also wrong —
and a C/D/E failure would be indistinguishable from a genuine defect in the
comparison machinery. Running them together guarantees that the failures are
confounded; running A first guarantees that a C/D/E failure is *about*
`compare()`.

*This same argument, applied one level down, is why C, D and E are separate
letters rather than one: independent is the floor, paired adds the covariance
term, so a D failure with C certified isolates that term (1.2).*

The audit of 2026-08-01 makes this concrete. Of the defects it found, the two
most serious live in `compare()` and not in the fit path: `pearson` +
`Hawkins` crashes with `non-conformable arguments`, and `mcc_miM_star` + `Zou`
returns an SE 10.5x narrower than `delta`. Neither is a statement about
`pearson` or `mcc`.

**Second consequence: the manifest work splits too — but not cleanly.**
Layers 1 and 2 are compare-side: `.fit_method_guard()` exists to police the
P.5–P.7 method-by-measure combinations, and Layer 2 is about what `compare()`
does with a method `.fit_measure()` never passed on. Those are C/D/E problems.

**Layer 3 is not.** Every in-function alias found by `audit_all_methods.R`
[A] is a single-measure one: `gk_gamma` (`delta` = `Hawkins`), `cramers_v`
(`ncp` = `delta`), `theil_u` (`bootstrap` = `delta`) in P.1, and `spearman`
(`BW` = `Fieller`) in P.2. So P.1.A needs its own dedupe — narrower than the
full three-layer job, and independent of it, but real. An earlier draft of
this document claimed single-measure enumeration barely touched the alias
layers; that was wrong and is corrected here.

### Explicit non-goals

- **Not** a coverage map. No heatmaps, no n-trajectories, no interaction plots.
- **Not** a method comparison. Comparing delta against Zou is meaningless until
  both are known to work, and — per OPEN-11 — several such comparisons are
  vacuous by construction anyway.
- **Not** a source of publishable coverage numbers. P.1 certifies or refuses.

---

## 2. What must land before each stage generates anything

P.1's value is that a failure means something. Every item below would produce
failures that mean nothing, so each is a hard precondition for its stage.

### Blocking every stage: the truth must have a stated precision

Discovered 2026-08-04 while validating the survival variance fix, and it
invalidated a round of coverage results.

Coverage is measured against a truth. If that truth is itself an estimate, its
sampling error propagates directly into the coverage number. Measured for
`uno_c` at 25% censoring: a **single** n = 2500 reference has SD **0.006644**,
while a 20-sample reference mean has SE 0.001486. An effect of 0.0107 was
attributed to estimator bias when it was 1.6 reference SDs — indistinguishable
from reference noise. Moving the reference from n = 4000 to n = 6000 shifted
the "truth" by 0.0096, which was the tell.

Against an estimator SE of ~0.033, a 0.2 SE reference offset costs roughly a
point of coverage. With `delta_under = 0.01` that is the whole margin.

**Requirement.** For every cell, the truth is either derived analytically or
estimated as a mean over many independent large samples, and its SE is
recorded alongside it. A cell may only be certified if the reference SE is
small relative to `delta_under` — otherwise the cell reports "reference too
imprecise", not pass or fail.

**The requirement tightens as cell n grows, and the rule is derivable.**
`sigma_est ~ c/sqrt(n)` while a reference built from k samples of size n_ref
has `sigma_ref ~ c/sqrt(k*n_ref)`. So

```
    sigma_ref / sigma_est = sqrt( n / (k * n_ref) )  <=  0.10
      =>   k * n_ref  >=  100 * n        (bare minimum)
      =>   k * n_ref  >=  150 * n        (ADOPTED -- ratio 0.082, has headroom)
```

The 150x figure is not padding. At exactly 100n the predicted ratio is 0.100,
i.e. sitting on the ceiling: round 12 used 40 x 2500 = 100,000 for an n = 1000
cell and the observed ratio came in at **0.109**, tripping the gate. 150n puts
it at 0.082.

**Total reference observations must be at least 100x the cell's n.** A
reference adequate for an n = 120 cell (12,000 observations) is *not* adequate
for an n = 1000 cell (100,000). Verified empirically: with k*n_ref = 22,500 the
predicted ratios sqrt(n/22500) = 0.073 / 0.105 / 0.149 at n = 120 / 250 / 500
tracked the observed 0.056 / 0.086 / 0.129, and only the n = 500 cells tripped
the gate.

For P.1.A at n = 1000 and 5000 this means references of 100,000 and 500,000
observations per condition. With O(n^2) estimators that is a real cost and it
belongs in the budget, not in a footnote — but it is *shared across every cell
at that condition*, so it amortises over the method and transform axes.

*A single large sample is not a truth. It is one more draw.*

### Blocking P.1.A

| # | item | why blocking |
|---|---|---|
| 0 | **Censoring must be a competing time process** | A generator that flags `status = 0` at random without shortening the observed time is not right-censoring. Under it, mean observed time stayed 0.997 at every censoring level and censored subjects' times matched everyone else's; under `T_obs = min(T, C)` it falls to 0.748 at 25% and 0.548 at 45%. Uno's IPCW weights assume the real process, so every censoring-indexed survival result before 2026-08-04 was measured against a DGP that violated their assumption. |
| 1 | **OPEN-14** — `.h_norm()` normalises by occupied classes, not K | `h_norm_achieved` is the field P.1 records and analysis prefers. A degenerate cell is currently labelled perfectly balanced. |
| 2 | **Layer-3 dedupe for P.1–P.4** | Four single-measure aliases (`gk_gamma`, `cramers_v`, `theil_u`, `spearman`) are enumerated as distinct strata but are one computation each. Under IUT that inflates one result into two certifications. |
| 3 | **Single-measure stratum enumeration verified** | Confirm emitted strata equal distinct computations across the P.1–P.4 measure/method space, after (2). |

*Not blocking, contrary to draft 2: `mcc` + `Tamura`. It is declared in the
package's `match.arg()` choices and errors on call, but `grep` finds no
reference to it anywhere in `generate_manifest.R`, `generate_manifest_additions.R`,
`sim_functions.R` or `run_cell.R` — it cannot reach a cell. Package-side
cleanup, not a campaign precondition.*

### Blocking P.1.B — the stage is BLOCKED, not empty

Draft 11 recorded P.1.B as "genuinely empty": Phase P never enumerated
`test()` cells. That is true and is no longer the operative fact. Two defects
measured at 0.31.40 mean that enumerating P.1.B now would certify the defect.

| # | item | why blocking |
|---|---|---|
| B1 | **OPEN-23** — `pearson`'s null test is a Wald z on Fisher z | The standard test of `H0: rho = 0` is Student's t on `n-2` df. `test()` is bit-identical to the hand Wald construction and diverges from `cor.test` by a factor of 67 at n=30 and **twenty orders of magnitude at n=500**. The defect GROWS WITH n, and P.1's whole design is large-n verification, so this is worst exactly where P.1.B would look. |
| B2 | **OPEN-22** — the statistic's scale does not match the SE's scale | `auc_delong`, `harrell_c`, `uno_c` store genuine logit arithmetic in `.z_se` (`.se/(p(1-p))` reproduces it to twelve digits) but `test()` forms an atanh numerator over it. At `null = 0.5`, `harrell_c` gives `p = 7.06e-02` where the scale-consistent statistic gives `5.83e-07`. Anti-conservative by five orders of magnitude, and it crosses 0.05. |

**Neither blocks P.1.A.** Verified, not assumed: `ci.corr_fit` contains no call
to `test()` in any of its definitions, so no confidence interval routes through
the defective statistic. P.1.A may proceed while P.1.B waits.

### Blocking P.1.F (power) — OPEN-24

| # | item | why blocking |
|---|---|---|
| F1 | **OPEN-24** — load order silently substitutes one measure's power formula for another's | `power.corr_fit` has ten definitions. Six are destroyed by a later top-level assignment; only `04_corrInfer_tau.R:1457` plus three decorators survive. `04_corrInfer_spearman.R:532` — at 5669 characters the largest power implementation in the package — never runs, nor do the `cramers_v` and `somers_d` versions, nor `02b_corrInfer_power.R:189` in the file named for power. MEASURED at `n=200, r0=0, r1=0.3`: `spearman` returns `0.99144536`, **bit-identical to `pearson`** and to the hand-computed unadjusted Fisher z. The Bonett-Wright rank inflation is dropped; the correct value is `0.9880772`. Power is overstated, so studies are under-sized. `mcc` returns the same `0.99144536` while reporting `variance_src = "exact"` — the label names arithmetic that did not run. `size.corr_fit` has the identical structure, 6 of 10 destroyed. |

Certifying P.1.F today would certify **Pearson's formula wearing four
different labels**, and the per-cell provenance field would record the labels,
not the arithmetic. This is the same discriminator as every other
silent-substitution class in this project: **numerical, not nominal.**

*Draft 11 §1.0 noted that power "is assigned to no stage -- which is how its
three stale methods went unnoticed." The mechanism is now identified. It was
not neglect: it was filename sort order, in a package that had no `Collate:`
field until 0.31.40.*

### A note on load order, now that `Collate:` exists

0.31.40 added a `Collate:` field listing all 29 files **in the order R was
already using**, so no behaviour changed. What changed is that the order is now
stated rather than implied by filenames, and adding a file can no longer
silently reassign which definition serves the package.

Across the tree, **35 definitions are destroyed by load order** spanning 15
generics. Most are harmless superseded generations -- `tidy.corr_fit` loses ten
of eleven, but the survivor is a general implementation that emits
measure-specific columns for every measure, so nothing is lost; `ci.corr_fit`
loses two of three and the survivor is the correct one. The distinction that
matters is between a **decorator** (captures the previous definition, handles
its own measure, delegates the rest -- `print.corr_fit` does this correctly
across eleven files) and a **plain top-level assignment**, which destroys
everything before it. `tidy.corr_fit` is written as the latter in the same
files where `print.corr_fit` is written as the former.

Only OPEN-24 is a confirmed live defect. The campaign-relevant point is that
until 0.31.40 the package's behaviour was determined by an ordering nobody had
written down, and a stage certifying `power()` would have inherited it.

### Blocking P.1.C / D / E (in addition to P.1.A certifying)

| # | item | why blocking |
|---|---|---|
| 4 | **OPEN-11 in full** — dedupe against all **three** alias layers | IUT treats each cell as independent evidence; a duplicated cell inflates one computation into several apparent successes. This is where all three layers actually bite. |
| 5 | **`pearson` + `Hawkins` crashes in `compare()`** | Cells that die produce invalid, not evidence. Fix or exclude. |
| 6 | **`mcc_miM_star` + `Zou` SE 10.5x narrower than `delta`** | Certifying either without settling which is right certifies a bug. |

**Not blocking either stage:** OPEN-12. `auto` is excluded from the P.1
vocabulary (§4), so its unresolved state cannot affect a cell. Stage 0 already
asserts it.

**Not blocking either stage:** OPEN-13. The logit SE fault is real, but the
three affected measures (`harrell_c`, `uno_c`, `dcor`) can enter P.1.A with
their failures *predicted in advance*. That is a stronger test than excluding
them: if P.1.A's coverage failure for `harrell_c` matches the factor-of-4
prediction, Stage 0 and P.1.A have independently corroborated each other. If it
does not, one of them is wrong and we learn that too.

## 3. Per-replicate storage — the one irreversible decision

**This cannot be retrofitted.** Every other design choice here can be revised
by reorganising the manifest and re-analysing. This one cannot: if P.1 writes
cell summaries, the replicate-level data never existed and the only way to
recover it is another cluster run.

Questions that are free with per-replicate storage and cost a resubmission
without it:

- switching Wilson to Clopper–Pearson, or changing the confidence level
- changing the certification margins (delta_under, delta_over)
- unconditional versus survival-conditional coverage (**OPEN-10**)
- interval *width* analysis — never recoverable from a coverage proportion
- one-sided miss decomposition (which mattered for `dcor`: misses were
  entirely one-sided, invisible in a two-sided coverage number)
- diagnosing a failure without re-running the cell that produced it

### Schema

One row per replicate. Estimated ~50 bytes/row compressed.

| field | purpose |
|---|---|
| `cell_id`, `rep_id` | join key back to the manifest; `rep_id` reproduces the seed |
| `estimate`, `se`, `z_se` | **both SE scales** — this is what makes the OPEN-13 identity checkable per replicate rather than only at Stage 0 |
| `ci_lower`, `ci_upper` | not just a covered flag |
| `covered`, `miss_low`, `miss_high` | one-sided decomposition, not derivable later from `covered` alone |
| `truth` | the achieved value, not the target |
| `converged`, `failure_reason` | `$.failure_reason` already exists on `corr_fit` (0.31.7) |
| `elapsed` | for P.2 budgeting |

At 816 cells x 5,000 replicates that is ~4.1M rows, ~200 MB compressed. This is
not a large dataset and the storage argument against it does not hold.

---

## 4. Cell space — P.1.A

**Deliberately small.** The target is roughly 800 cells, and the shape is
"every measure once, under conditions where it should work," not a grid.

**Axes fixed at their easiest setting** — because P.1 asks whether the
machinery works, not where it breaks:

- **n**: large. Two levels only (e.g. 1000, 5000). Two rather than one so that
  a failure that *worsens* with n is visible — that signature has already
  caught three bugs in this project (`hoeffding_D`, `somers_d`,
  `cramers_V` bootstrap) and it is the cheapest diagnostic available.
- **conditions**: benign only. Well-separated, balanced, no severe skew, no
  sparse tables.
- **dependence strength**: two levels, at least one nonzero — several bugs were
  invisible at the null and only appeared away from it.
- **B**: high (>= 5,000). P.1 has few cells, so it can afford precision; a
  tolerance of +/-1% needs it.

**Measures.** All 32, including the five previously absent:

- `yule_q`, `yule_y` — non-functional before 0.31.14, absent from all 40,025
  Phase P cells, verified working and now Stage-0 asserted
- `harrell_c`, `uno_c`, `auc_delong` — all three verified working at 0.31.15;
  the reported ~100x CI-width collapse does **not** reproduce (`width x sqrt(n)`
  is stable at 0.88 / 0.78 / 2.5 across n = 60/200/600). Note `auc_delong` is a
  *survival* measure taking `list(time, status, risk)`, not two-sample ROC.

**Methods.** Only methods that survive all three alias layers as distinct
computations. `auto` excluded from P.1: it is unresolved for 9 of 10 measures
that declare it, and P.1 should not spend cells rediscovering OPEN-12, which
Stage 0 already asserts.

**The vocabulary is DERIVED, so new methods enter the cell space by
themselves.** `generate_manifest.R` queries the installed package rather than
carrying a spec grid (0.31.29 for the fit axes, 0.31.39 for compare). The
consequence for planning: building a method in the package IS adding it to the
manifest. No hand edit, and no opportunity for the grid to drift from the
package in either direction, which it had done simultaneously in both by
0.31.38.

**`exact` for `pearson`.** Fisher's 1915 density, inverted by `uniroot` on the
exact CDF. `student_t + none` only -- `atanh` destroys the exactness, so the
transform axis is inert here by construction rather than by the OPEN-20
accident. It matters to P.1 for two reasons beyond being one more method:

1. **It is a reference, not a control.** `Fisher_z` is expected to certify
   across most of the (n, |rho|) grid; the exact interval makes *where it stops
   holding* measurable against an analytic answer instead of only against Monte
   Carlo truth. Measured at 0.31.40: at `n=10, r=0.80` the Fisher lower bound
   is `+0.343288` against the exact `+0.323079` -- **0.020 too high** -- and the
   two agree to three decimals by `n=200`. That is the P.2 boundary, visible
   analytically and at zero Monte Carlo cost.
2. **It is the first Stage 0 CI anchor at `rho != 0`.** Stage 0's identity tier
   currently pins SEs and the SE/CI relation, but no *interval* has an analytic
   reference away from the null. `exact` supplies one for the continuous
   family.

Validated three ways before adoption: the exact CDF equals `pt(df = n-2)` at
`rho = 0` to ~1e-16; it matches Monte Carlo at 200,000 draws across eight
(n, rho, q) combinations with every z-score under 1.5; and the 2F1 term agrees
with an independent implementation to 5.5e-13. The `hypergeo` dependency
(`hypergeo` -> `elliptic` + `deSolve` -> `MASS`) is approved and installed on
LONI; an independent series implementation is retained as a Stage 0 cross-check
so the two verify each other every build.

---

## 5. Certification

Per cell, an **asymmetric TOST** on the coverage proportion:

- `delta_under = 0.01` — under-coverage is a validity failure; intervals that
  lie about their level are the failure mode that matters.
- `delta_over = 0.03` — over-coverage is a conservatism cost, undesirable but
  not invalid. Asymmetry encodes that they are not the same defect.

Interval on the coverage proportion: **Wilson or Clopper–Pearson, never Wald**
(Brown, Cai & DasGupta 2001). Wald on a proportion near 0.95 with the sample
sizes involved is exactly the regime BCD show it fails, and using it to
certify interval methods would be self-undermining.

Multiplicity across cells by **intersection–union** (Berger 1982): every cell
must certify for the measure to certify. This is why OPEN-11 is a precondition
rather than a cleanup — IUT treats each cell as independent evidence, so a
duplicated cell inflates a single computation into several apparent successes.

**Expected failures declared in advance.** P.1 adopts the Stage 0 register
pattern: the prediction is recorded before the run. A predicted failure that
arrives as predicted is corroboration; one that does not is new information.
Neither is available if the prediction is written afterwards.

*Draft 12 correction:* draft 11 named `harrell_c`, `uno_c` and `dcor` as
expected OPEN-13 failures. That is stale. OPEN-13 closed at 0.31.23 for the
survival measures and `dcor` was relabelled at 0.31.28 (its `.z_se` was atanh
arithmetic under a `logit` label; the delta identity is now 1.0000000). Their
**stored SEs are correct**. What is still wrong is `test()`'s USE of them
(OPEN-22) -- which is a P.1.B concern, not a P.1.A one. The register must be
rewritten from the current Stage 0 xfail file, not carried forward.

### 5.2 The `role` column — without it, a clean sweep is unfalsifiable

Every method in the campaign is currently expected to pass. A campaign in which
every cell is predicted to succeed cannot be surprised by success, and a clean
sweep is then indistinguishable from a harness that certifies everything.

Each `(measure, method)` therefore carries a **`role`**:

| role | meaning | a FAILURE means | a PASS means |
|---|---|---|---|
| `certified` | claimed correct; the campaign's subject | package defect, blocks downstream | the claim holds at this cell |
| `control` | known or expected to be inadequate | **the campaign is working** | the harness cannot discriminate, or the control is better than believed -- either is a finding |

A control that fails is a **pass for the campaign**. A control that passes is
the informative case: it means either the DGP is too benign to expose a known
inadequacy, or the received wisdom about the estimator is wrong. Both are
results; neither is available without the column.

**The control list is a BUILD list, not a labelling exercise.** Derived from
the package at 0.31.40 by reading `method=` off each constructor's formals
rather than from any prose table:

| measure | control | in the package? | expected failure mode |
|---|---|---|---|
| `cramers_v` | `delta` at small n | **yes** (`delta ncp bootstrap`) | non-normal in sparse tables |
| `mcc_miM` | estimand, not a method | **yes** | linear in the diagonal sum, so grad phi is constant and data-independent: accuracy in disguise, and it lacks a -1 bound |
| `pearson` | `student_t` | **no** | exact only at rho = 0 |
| `mcc` | Fisher `1/sqrt(n-3)` | **no** | ignores the multinomial structure; Tamura/Itaya's own baseline |
| `spearman` | `1/sqrt(n-3)` on atanh | **no** | ignores ties |
| `tau_b` | `1/sqrt(n-3)` on atanh | **no** | ignores ties |
| `somers_d` | `1/sqrt(n-3)` on atanh | **no** | ignores ties, and asymmetric |

Five of seven do not exist. Because the manifest vocabulary is derived (§4),
building them is the whole of the work: the cells follow.

`Fisher_z` on `pearson` is **not** a control. It is expected to certify across
most of the grid; `exact` gives it a reference rather than demoting it.

### 5.3 `auto` selected from Stage P results — the terminal deliverable

`auto` is excluded from the P.1 vocabulary (§4) because it is unresolved.
The campaign's purpose is to resolve it: a certified coverage map keyed on
`(measure, n, |estimate|)` is exactly the table `auto` needs to dispatch on.
This is what makes Stage P **actionable rather than descriptive** -- the
difference between a report saying which cells covered and a package that
picks the right method because the campaign measured which one does.

Two prerequisites, neither yet built:

1. **Point-estimate-only entry points**, so `auto` can compute the measure and
   `n` cheaply before committing to a method. Today resolving `auto` requires
   the fit it is supposed to be choosing for.
2. **A lookup keyed on (measure, n, |estimate|)**, shipped as a package
   artefact, with an explicit fallback where the campaign returned
   INCONCLUSIVE. INCONCLUSIVE is a legitimate certification outcome (§7.2) and
   must map to a defined choice, not to a gap.

### 5.4 P.1.D must report what pairing buys

Paired comparison exists to exploit the covariance between two fits on the same
subjects, and the campaign should report whether it does. `.h1_A` stores
per-subject influence scores; because both fits cover the same subjects the
scores are differenced **per subject before squaring**, and
`sum((h1a-h1b)^2)/(n(n-1))` **equals** `V1 + V2 - 2*Cov` identically -- the
covariance is never estimated separately. Verified on a shared-truth fixture:
`SE_paired = 0.0309` against `SE_independent = 0.0371`, so **pairing buys ~17%
precision**.

P.1.D records the ratio `SE_paired / SE_independent` per cell. A cell where it
is 1.0 is a cell where the pairing did not happen, whatever the method label
says -- the same numerical-not-nominal discriminator as everywhere else. Note
`Hawkins` is the only compare method that estimates `corr12` at all; measured
`corr12` is +0.1040 for `pearson` and `ccc`, +0.0560 for `rank_biserial`,
+0.0413 for `blomqvist`, and 0 or NA for every other path.

**Paired `mcc` delta remains underivable from the current inputs.** The
derivation exists over a K^3 joint multinomial, but `corr()` accepts one KxK
`conf_mat` per fit, so two fits are two *marginal* tables and the joint is gone
before `compare()` runs. `.paired_delta` substitutes `sqrt(SE1^2 + SE2^2)` and
says so in its own comment. The fix is a new input path
(`compare(..., joint = <KxKxK>)`), not a change to the estimator. Until then,
paired `mcc` under `delta` is a `control`, not a `certified` stratum.

---

## 6. The handoff chain

| stage outcome | consequence |
|---|---|
| certifies | proceeds to the next stage |
| fails, unpredicted | package defect. Root-cause first; downstream blocked |
| fails, predicted | corroborates the known defect; blocked pending the fix |
| crashes | infrastructure defect, not statistical evidence |

**P.1.A → P.1.C/D/E.** A measure must certify in P.1.A before any `compare()`
stratum involving it runs. A measure that fails P.1.A is simply withheld from
C/D/E rather than blocking the whole stage — `compare()` strata
not involving it can still proceed.

**P.1.C/D/E → P.2.** P.2 screens the certified strata at small n and hard
conditions; P.3 bisects only where P.2 shows a transition. Cells are spent
where the answer is uncertain, which is the property Phase P's fixed grid
lacked.

## 7. Open design questions

1. **Exact n levels.** 1000/5000 is a proposal. The constraint is that both
   sit clearly inside the asymptotic regime for every measure — the survival
   measures and `dcor` may need larger.
2. **B — RESOLVED: at least 2,200 per cell, and 3,000 for headroom.** Derived
   from the margins rather than chosen by habit. To CERTIFY, the Wilson
   interval on the coverage proportion must sit inside
   `[0.95 - delta_under, 0.95 + delta_over] = [0.940, 0.980]`. Assuming true
   coverage 0.95:

   | reps | Wilson at p = 0.95 | can certify |
   |---|---|---|
   | 500 | [0.9272, 0.9659] | no |
   | 1000 | [0.9347, 0.9619] | no |
   | 2000 | [0.9396, 0.9587] | no — lower bound still under 0.940 |
   | **2200** | — | **yes, threshold** |
   | 3000 | [0.9416, 0.9572] | yes |
   | 5000 | [0.9436, 0.9557] | yes, comfortable |

   **FIXED B IS THE WRONG SHAPE, and this is the more important consequence.**
   The replicate cost to certify explodes as true coverage approaches the
   margin:

   | true coverage | reps to certify |
   |---|---|
   | 0.955 | 1,000 |
   | 0.950 | 2,500 |
   | 0.948 | 3,500 |
   | 0.946 | 6,500 |
   | 0.944 | 14,000 |
   | 0.942 | **55,000** |
   | 0.940 | unattainable |

   Measured round 11: four of five survival cells sat at ~0.942, i.e. ~55,000
   replicates each. Across ~816 cells that is tens of millions. A single B
   chosen in advance either wastes compute on cells far from the margin —
   which certify at 1,000 — or fails on cells near it, and **which is which
   cannot be known until the cell is measured.**

   **Adaptive allocation instead**, the same tiered logic as P.1/P.2/P.3 one
   level down:

   1. **Screen** every cell at B = 2,500. Cells whose Wilson interval already
      sits inside the margins CERTIFY and stop.
   2. **Escalate** only cells whose interval straddles a margin, to
      B = 10,000.
   3. **Cap** at B = 25,000 and report **INCONCLUSIVE** — a legitimate
      recorded outcome, not a budget failure.

   The cap matters because of the corollary below: some cells are undecidable
   at any B, and without a cap they consume the entire budget proving it.

   **A corollary worth knowing before it is discovered mid-campaign:** a true
   coverage of exactly `0.95 - delta_under` can never be declared FAIL-UNDER
   at any B, because the interval is centred on the boundary. That is correct
   TOST behaviour — an effect exactly at a margin is undecidable — but it
   means INCONCLUSIVE is sometimes the honest permanent answer rather than a
   sign of too few replicates. A cell budget cannot fix it; only moving the
   margin can.
3. **Independent comparison (P.6) needs an n-ratio axis — NOT an open
   question: it is UNIMPLEMENTED.** *Corrected in draft 12.* Draft 11 recorded
   this as resolved-in-principle. It is not merely undecided — the axis does
   not exist in the harness. `sim_functions.R:676-677` calls
   `.independent_sample(n, ...)` **twice with the same `n`**, and `equal_n` is
   a hardcoded flag rather than an axis. **Every independent-compare cell ever
   run was N1 = N2**, which is precisely the configuration under which a
   pooled or single-`n` variance is exactly correct. The screen could not have
   detected the defect it was meant to detect.

   Agreed plan: full crossing on **one measure per family** —
   `mcc_miM_star` (nominal, K fixed at 3), `tau_b` (ordinal), `pearson`
   (continuous) — to earn a fractional design elsewhere. Note the imbalance
   axis **differs by family**: `h_norm` for nominal, `thresh_style` for
   ordinal, and **none** for continuous. So "h1 x h2 has no interaction" is not
   even well-formed for a continuous measure, which is why one calibration
   measure cannot license the reduction everywhere. Paired (P.1.D) needs its
   own grid: shared `h_norm` by construction, and no N1/N2 axis at all.

   *Superseded text (draft 11), retained for the reasoning:*
   For two independent samples, `Var(theta1 - theta2) = Var1 + Var2` with
   distinct n1, n2. An implementation that pools, divides by a single `n`, or
   reuses one sample's variance for both is **exactly correct when
   n1 = n2** and wrong otherwise — the same shape as the documented Uno's C
   defect dividing by `n` rather than `n_ev`. An equal-n screen would
   therefore certify a broken SE. Proposal: ratios 1:1, 1:2, 1:5, with 1:1 as
   the control rather than the condition. Paired comparison (P.5) has a
   single n by construction and takes no such axis.
4. **Does P.1.D need its own n levels?** A paired comparison's effective
   information is not the same as its components'; the n at which `compare()`
   is safely asymptotic may be larger than for the underlying measures.
5. **Cross-measure strata (P.7 = generic E).** `.fit_measure_xy()` takes no
   `method` argument at all, and `.fit_method_guard()` never fires for
   composite names like `tau_b_vs_cramers_v`. Cross-measure comparison may
   warrant separating from same-measure comparison. *Partly answered in
   draft 11: E IS separate from C and D, and its 3 strata on 1 measure are
   flagged as possibly too thin (1.2).*
6. **`h_norm_achieved` recorded per cell** — resolved in principle (yes, always
   prefer achieved over target), pending OPEN-14.

*Resolved in draft 2: whether `compare()` belongs in P.1 (no — it is C/D/E,
gated on P.1.A).*

---

## 8. What draft 12 changed, and what it did not

**Changed.** The `role` column (§5.2) and `auto`-from-results (§5.3) were both
listed in the previous handoff as "agreed but not built"; they are now
specified. P.1.B moved from empty to blocked (§2). P.1.F acquired a blocker it
did not have (§2, OPEN-24). `exact` entered the P.1.A vocabulary and Stage 0's
anchor tier (§4). §7.3 was corrected from "resolved" to "unimplemented".

**Not changed, and worth stating so it is not mistaken for an omission.** The
cell-space shape (§4), the TOST margins and the Wilson/Clopper-Pearson rule
(§5), the adaptive-B ladder and the INCONCLUSIVE cap (§7.2), the
intersection-union multiplicity treatment, and the per-replicate storage
schema (§3) all stand as written in draft 11. Nothing measured since has bought
against them.

**Still open after draft 12.** The exact n levels (§7.1); whether P.1.D needs
its own n levels (§7.4); cross-measure strata thinness (§7.5); and
`h_norm_achieved` pending OPEN-14 (§7.6).

**Status.** Design only. P.1.A is unblocked for generation once the control
methods of §5.2 are built, since the derived vocabulary means building them is
what adds their cells. P.1.B is blocked on OPEN-22/23. P.1.F is blocked on
OPEN-24. P.1.C/D/E remain gated on P.1.A certifying.
