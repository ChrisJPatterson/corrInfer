# corrInfer — Session Handoff Brief

**Written:** 2026-07-31 · **Package:** corrInfer 0.31.14 · **Campaign:** Phase P
**For:** the next conversation picking this up

---

## Read this first

You are continuing work that spans several prior conversations. You do not have
memory of them. Treat this as reviewing someone else's project.

**The immediately preceding conversation is the authoritative record** for
everything below — the reasoning, the empirical checks, the numbers, and the
places where a conclusion was retracted after testing. Where this brief and that
conversation disagree, the conversation wins. Ask Chris to point you to it if it
is not already in your project.

The single most important habit from that session: **Chris requires empirical
verification, not theoretical argument.** Several confident-sounding conclusions
in that conversation turned out to be wrong and were caught only by running
code. Two examples worth internalising:

- A method-alias audit was built, produced a clean-looking "23 of 31 measures
  affected" result, and was then **discarded** because a negative-control probe
  gave contradictory answers between runs. The number was never reported as
  fact.
- A claim that `dcor` coverage failure came from an analytic asymptotic SE was
  **corrected** after discovering the call had been silently aliased to
  bootstrap. The measurement stood; the mechanism attribution did not.

If you cannot verify something by running it, say so and label it as unverified.

---

## What this project is

`corrInfer` is an R package providing statistical inference (SEs, CIs, p-values)
across 32 correlation and association measures, accessible through a `corr()`
dispatcher. It supersedes an earlier standalone `MCC_Functions.R`.

**Phase P** is a Monte Carlo coverage-probability campaign: 40,025 manifest cells
run as SGE job arrays on the LONI cluster, testing whether each
`(measure, method, transform, condition, n)` combination produces confidence
intervals that actually attain their nominal 95% coverage.

The statistical foundation is Itaya et al. (2025) and Tamura et al. (2025) on
MCC inference, plus Hawkins' U-statistic theory. Chris is at USC's Imaging
Genomics Center.

---

## The strategic picture

Phase P was fusing two different goals into one 40,025-cell submission:

| | Goal 1 — verification | Goal 2 — characterization |
|---|---|---|
| Question | Does this method work *anywhere*? | *Where* does it work? |
| Design | Screening | Response surface |
| Conditions | Few, extreme | Dense, graded |
| Runs | Many fast iterations | One pass |

Running them together means every bug-fix round costs a full overnight array.
The agreed redesign (Scenario 1, clean-slate on the framework, **no package code
changes**) restructures Goal 1 into tiers:

```
Layer 0   truth_registry.R     truth as a separately-tested artifact
Stage 0   analytic verification, zero Monte Carlo          [BUILT, WORKING]
Stage 1   anchor screen    ~816 cells, n=2000, B=5000      [not started]
Stage 2   boundary screen  ~816 cells, n=50,   B=5000      [not started]
Stage 3   frontier bisection, subset only                  [not started]
Layer A   assess.R — MCSE / Wilson / TOST / IUT            [not started]
```

Goal 1 closes at ~2,000–4,000 cells, not 40,025, because verification never
needed the factorial.

Two statistical frameworks underpin the assessment layer, and you should be
comfortable with both before touching it:

- **TOST** (Schuirmann 1987) for per-cell certification — two one-sided tests,
  asymmetric margins (δ_under = 0.01, δ_over = 0.03, because undercoverage
  misleads users while overcoverage only costs power).
- **Intersection–union tests** (Berger 1982) for region certification — a region
  certifies only if *every* cell certifies. Level α with **no multiplicity
  correction and no independence assumption**, but region power ≈ ∏ per-cell
  power, so B must stay high. Certification needs no correction; failure
  *detection* is an ordinary union of nulls and does need BH.

Also relevant: Brown, Cai & DasGupta (2001) — the Wald interval's own coverage is
chaotic near p ≈ 0.95, so the interval placed around the *coverage proportion*
must be Wilson or Clopper–Pearson, never Wald.

---

## What was completed in the last session

**Stage 0 built, deployed, verified.** 26 assertions across 19 of 32 measures,
running green on LONI against the *installed* package. Two provenance tiers in
use: T2 exact identities (10 assertions — e.g. MCC on a 2×2 equals φ, Spearman is
Pearson on ranks; these cannot be mis-cited) and T3 independent reimplementations
(16). It gates `build_corrInfer.sh` with a non-zero exit and a fail-closed
minimum-assertion guard. `verify_gate.sh` proves the gate propagates (9/9).

**Four findings, all from Stage 0's first run or the git review:**

1. **`yule_q`/`yule_y` were unconditionally broken** — three functions called
   `.post_process_fit(..., test_assumptions_arg = test_assumptions)` but only
   `corr_tetrachoric()` declared the argument. Every call errored, for every
   input. **Fixed and verified.** Critically: these measures appear *nowhere* in
   the 40,025-cell manifest, so no amount of coverage simulation could have found
   it. That is the argument for Stage 0 existing.
2. **`ccc` uses unbiased (n−1) moments** where Lin (1989) specifies biased (1/n).
   Not a bug — a convention, now pinned in the truth registry.
3. **`dcor` implements the bias-corrected U-statistic**, which is *signed*: 62%
   of n=50 null samples are negative, estimates span [−0.212, 0.431]. Every
   `dcor` manifest cell sits at `dependency=independence`, exactly where this
   matters. Measured coverage 90.5% vs nominal 95%, miss entirely one-sided.
4. **`h_norm` generator was wrong at K ≥ 3** — closed-form approximation
   overshot badly (K=3 target 0.2 achieved 0.880; K=10 → 0.341). **Fixed** by
   generalising the K=2 `uniroot` inversion; now exact to ~1e-13 at all K.
   **This invalidates 7,680 manifest cells (19.2%)** — their DGPs materially
   changed (at K=3, h=0.2 the rarest class goes 20.8% → 2.3%).

**Both trees put under version control**, with GitHub remotes.

---

## Where the last session stopped, and why

**OPEN-11 (method aliasing) was root-caused at the very end.** The finding is
solid and empirically verified, but the *fix* was deliberately not started
because it belongs in a fresh context.

The collapse is **not in the package**. It is in the harness, it is deliberate,
and it is documented in comments:

- `sim_functions.R:839` `.fit_method_guard()` redirects **Hawkins → delta** and
  **Zou → delta** for `tau_b`, `spearman`, `somers_d`, `cramers_V_raw`. Verified
  by running the actual function.
- `sim_functions.R:868` `.fit_measure()` fits `pearson`, `ccc`, `rank_biserial`,
  `blomqvist_beta` with **no `method=` at all**. `compare()` still receives the
  method but produces byte-identical output for delta and Zou. Verified.

**These guards are statistically correct** — Zou's interval genuinely isn't
defined for [0,1] measures; Hawkins isn't implemented for ordinal. The defect is
that `generate_manifest.R` enumerates the redirected methods as separate strata
anyway.

**Accounting for P.5/P.6/P.7:** 50 nominal strata → **26 distinct computations**.
24 redundant (48%). 1,728 of 3,600 cells carry a method label that is not what
ran. Under the IUT framework those 24 would read as independent certifications
drawn from computations already counted elsewhere, and any method comparison
among them is vacuous — including for the open `blomqvist_beta` and `ccc`
failures, where "delta fails but Zou passes" is impossible by construction.

**The fix:** `generate_manifest.R` should call `.fit_method_guard()` when
building the grid and emit only distinct `(measure, effective_method)` pairs.
This is a real change to the manifest generator and needs its own verification.

---

## Immediate next steps, in order

1. **Update `OPEN_ITEMS.md`** with the OPEN-11 root cause (not yet written down
   anywhere but the conversation).
2. **Fix `generate_manifest.R`** to consult `.fit_method_guard()`. Verify the
   emitted strata count matches the distinct-computation count.
3. **Promote `audit_all_methods.R`** — it is Chris's own script, predates the
   investigation, and its part [B] is exactly the right instrument. Keep it at
   top level. **Discard `audit_method_aliases.R`** (written last session, probes
   `corr()` instead of `.fit_measure()`, negative control unreliable).
4. **OPEN-4 — SE assertions in Stage 0.** Highest-value remaining work. Stage 0
   currently pins only point estimates, so an SE bug and an estimator bug both
   surface identically as a coverage failure. Start with closed-form SEs:
   Fisher z, Fleiss κ, DeLong AUC.
5. **OPEN-3** — extend Stage 0 to the 13 uncovered measures. `auc_delong` has an
   exact Mann–Whitney identity (AUC = U/(n₁n₂)) that belongs in T2.
6. **OPEN-2 — `dcor`** — blocked; settle the estimand and the method set before
   any dcor DGP expansion.

**A strategic decision is waiting.** With 7,680 cells invalidated by the h_norm
fix and 48% of P.5–P.7 strata redundant, "re-run Phase P as-is" and "replace it
with the tiered Stage 1/2/3 design" have diverged. Phase P's 40,025 cells were
never 40,025 pieces of evidence. Worth settling with Chris before either happens.

---

## Environment and paths

### LONI cluster (compute; no GitHub egress)

```
/ifs/loni/faculty/thompson/four_d/cpatterson/
├── corrInfer/                    package source
│   ├── R/                        00_ through 09_ numbered prefix convention
│   ├── tests/stage0/             run_stage0.R, truth_registry.R,
│   │                             stage0_reference.R, stage0_assertions.R
│   ├── inst/extdata/truth_registry.tsv
│   ├── build_corrInfer.sh        builds, installs, THEN gates on Stage 0
│   └── verify_gate.sh            9 checks that the gate propagates
├── corrInferMC/                  campaign harness
│   ├── generate_dgps.R           DGPs + truth functions
│   ├── generate_manifest.R       28,154 cells
│   ├── generate_manifest_additions.R   11,871 cells  (28,154+11,871 = 40,025)
│   ├── sim_functions.R           .fit_method_guard() at :839, .fit_measure() at :850
│   ├── run_cell.R, run_cell_wrapper.sh, submit_phaseP.sh
│   ├── collate_results.R         ~960 lines of hand-built classifiers
│   ├── audit_all_methods.R       Chris's method audit — the right instrument
│   ├── scratch/                  56 one-off debug scripts + README
│   ├── results/  logs/  manifest/  truth_cache/  dgps/    (all gitignored)
│   └── results/stage0/           Stage 0 reports land here
├── Rlibs/                        personal R library
└── .corrInfer_backups/           timestamped backups, outside both trees
```

R 4.5.0 on LONI. Build: `bash build_corrInfer.sh <version>` from the package
root. SGE arrays via `qsub`; `submit_phaseP.sh` caps concurrency at 400.

### iMac (git only)

Same filesystem, mounted over SMB at
`/Volumes/faculty/thompson/four_d/cpatterson/`.

**Git directories are on local disk, not the mount** — git's `mmap` SIGBUSes
("Bus error: 10") over macOS `smbfs`:

- `~/git-repos/corrInfer.git`
- `~/git-repos/corrInferMC.git`

Each working tree has a `.git` **file** containing a `gitdir:` pointer. Git
commands from LONI will fail by design; LONI has no GitHub egress anyway. Builds
and Stage 0 do not touch git.

### GitHub

- `github.com/ChrisJPatterson/corrInfer` — tagged `v0.31.14`
- `github.com/ChrisJPatterson/corrInferMC` — private; three commits:
  root (pre-h_norm-fix), scratch reorg, h_norm fix

---

## Documents to read

In the project knowledge / outputs:

| document | what it is |
|---|---|
| `corrInfer_goal1_redesign.md` | the full Scenario 1 architecture |
| `OPEN_ITEMS.md` | 11 tracked items; OPEN-1 and OPEN-7 now closed |
| `STAGE0_FINDINGS.md` | first-run findings memo |
| `CHANGELOG_0.31.14_entry.md` | needs prepending to `CHANGELOG_corrInfer.md` |
| `corrInfer_bibliography.md` | NLM format; **[V]** = verified this session, **[U]** = unverified, check before manuscript use |
| `phase_p_purpose_summary.md` | the campaign's original stated purpose |

---

## Skills and tools you will need

- **R**, strongly — base R preferred for package internals; `ggplot2` for
  diagnostics. You will read and modify ~1,000-line R files.
- **Bash / shell scripting** — build and deploy scripts, SGE submission.
- **Statistical inference** — coverage probability, delta method, U-statistics,
  bootstrap/jackknife, Fisher z and other variance-stabilising transforms.
- **Equivalence testing and multiplicity** — TOST, intersection–union tests, BH.
- **Git**, including separate-git-dir setups and why they exist here.
- **Simulation study methodology** — the ADEMP framework (Morris, White &
  Crowther 2019) and the convention that coverage is always reported with its
  Monte Carlo standard error.

You have a Linux sandbox with R installable via
`apt-get install -y r-base-core`. The full package sources cleanly from
`/mnt/project` (27 files, load order matters: core → inference → mcc → compare,
with `08_corrInfer_profile.R` before `06_corrInfer_polychoric.R` before
`06_corrInfer_polyserial.R`). **A sandbox `load_pkg.R` exists for this purpose
but must never be deployed** — Stage 0 on LONI must test the installed package,
never sourced files.

---

## Working conventions Chris expects

- **Single-instruction execution.** Chris gives one instruction and expects
  autonomous completion without check-ins. Repeated prompts should trigger a
  completion check before re-executing.
- **Root cause over circumstantial explanation.** Surface fixes that paper over
  open questions are not acceptable.
- **Distinguish confirmed from open.** "Documented" has a precise meaning: a
  `known_limitation` is present. Not any failure classifier.
- **Verify deployment, not just the edit.** Partial deployments — file copied but
  not rebuilt, rebuilt from the wrong source — are a recurring trap. Check
  timestamps timezone-aware.
- **Functional tests, not syntax checks.** Run the code before delivering it.
- **CHANGELOG discipline.** Newest entry first, version correctly labelled.
- **DGP/truth bugs are distinct from inference bugs.** Four confirmed bugs
  (`gk_gamma`, `eta_sq`, `somers_d`, `cramers_V_bc`) were truth-function errors,
  not CI-formula errors. They need different fixes, and if an estimand changes
  the truth function must change in lockstep.
- **Small-sample boundary behaviour is real.** Not every coverage failure is a
  bug; some are genuine finite-sample properties and should be documented as
  such.
- **Do not describe UI elements or interface details without verification.**
  Ask what Chris sees rather than guessing.

One more, learned the hard way last session: **when you flag a problem and hand
over a code snippet, actually apply it.** A backup-location fix was described
clearly enough to read as done, and wasn't — it surfaced two turns later only
because Chris asked. If you propose a change, either make it or say explicitly
that it is unapplied.
