# corrInfer Verification Framework — Clean-Slate Redesign for Goal 1

**Scope:** simulation framework only. No package (`R/*.R`) changes.
**Purpose:** close Goal 1 (verification) as a finite, auditable task, and hand Goal 2
(characterization) a framework built for it rather than one retrofitted to it.

---

## 0. The structural diagnosis

Goal 1 and Goal 2 are currently fused into one 40,025-cell submission, which means
**verification is being run at characterization's price.**

They are different problems and want opposite designs:

| | Goal 1 — verification | Goal 2 — characterization |
|---|---|---|
| Question | Does this method work *anywhere*? | *Where* does it work? |
| Design type | Screening | Response surface |
| Conditions | Few, extreme | Dense, graded |
| Precision | High (B large) | Moderate |
| Runs | Many iterations | One pass |
| Success | Every cell has a terminal state | Frontier located |

The binding cost is not CPU — it is **iteration latency**. A debug cascade of five
rounds against a 40k array is five nights. Against an 816-cell screen it is one
afternoon. Every design choice below follows from that.

---

## 1. Architecture

```
Layer 0   truth_registry.R        truth values as a first-class, separately-tested artifact
Stage 0   stage0_reference.R      analytic verification against published values — zero MC
Stage 1   anchor screen           formula bugs           (~816 cells)
Stage 2   boundary screen         small-sample properties (~816 cells)
Stage 3   frontier bisection      only where S1/S2 disagree
Layer A   assess.R                MCSE / Wilson / TOST / IUT — no hand-written classifiers
```

Goal 1 closes at roughly **2,000–4,000 cells**, not 40,025, because verification never
needed the factorial.

---

## 2. Layer 0 — Truth registry

**Rationale.** At least four confirmed bugs in this project (`gk_gamma`, `eta_sq`,
`somers_d`, `cramers_V_bc`) were DGP/truth errors, not inference errors. All were
structurally invisible because truth is computed inside `generate_dgps.R`, where
nothing tests it independently.

**Design.** A standalone table, `truth_registry.tsv`:

| field | meaning |
|---|---|
| `measure`, `cond_key` | key |
| `truth` | population value |
| `provenance` | `closed_form` / `pilot` / `published` |
| `source_ref` | citation key, or the closed-form expression |
| `pilot_n`, `pilot_mcse` | for `pilot` entries only |
| `verified_by` | which Stage 0 assertion covers it |
| `verified_on` | timestamp |

**Rules.**
1. `generate_dgps.R` *consumes* the registry; it does not compute truth.
2. Every `pilot` entry carries its own MCSE, and the assessment layer refuses to
   certify any cell where `pilot_mcse > 0.1 × CI half-width`.
3. `test_truth_registry.R` asserts closed forms against published worked examples
   and cross-checks each closed form against its own pilot.

This makes truth errors *loud* instead of silent.

---

## 3. Stage 0 — Analytic verification, zero Monte Carlo

The highest-value single addition, and nothing in the current framework does it.

**Principle:** certified reference values beat simulation. This is the NIST StRD
philosophy and it is what rOpenSci's statistical software standards ask for.

**Implementation.** For each of the 38 measures, assert the point estimate *and* the
SE against a published worked example with a known answer, to a stated tolerance:

```r
expect_reference(
  measure   = "icc_2_1",
  data      = shrout_fleiss_1979_table1,
  estimate  = 0.290,   tol_est = 5e-4,
  se        = 0.1746,  tol_se  = 5e-4,
  source    = "Shrout & Fleiss 1979, Table 1"
)
```

**Output:** `stage0_report.tsv` — one row per (measure, quantity), pass/fail/no-reference.

**Why this comes first:** it separates *point-estimate* bugs from *SE* bugs from
*interval* bugs, at zero compute, in a day. None of the current 40,025 cells can make
that distinction — a coverage failure is consistent with all three. Several of the
remaining open failures (`ccc`, `mcc_maM`, `blomqvist_beta`) may resolve here.

Measures with no published reference value get flagged `no-reference` and go to the
pilot path rather than being silently skipped.

---

## 4. Stages 1–3 — Tiered Monte Carlo

### Stage 1: asymptotic anchor screen

Four conditions per stratum:

| condition | purpose |
|---|---|
| `null` | truth at or near 0 |
| `moderate` | truth mid-range, balanced |
| `extreme` | truth near the parameter-space boundary |
| `adversarial` | worst nuisance structure (max imbalance, largest K, most skew) |

At **n = 2000**, **B = 5000**. 204 strata × 4 ≈ **816 cells**.

*n = 5000 instead of 2000* only for the slow-converging measures: `tetrachoric`,
`polychoric`, `polyserial`, high-K `mcc_*`.

**Interpretation is unambiguous.** Every asymptotic method claims correctness as
n → ∞. A failure here is a formula bug; there is no small-sample defence available.
This is the single most diagnostic cell type in the whole design, and it is why
n = 5000 must never be dropped entirely.

Iterate Stage 1 to clean before anything else runs.

### Stage 2: small-sample boundary screen

Same four conditions at **n = 50**, **B = 5000**, only for strata that cleared Stage 1.
Another ~816 cells, and cheap (n = 50).

**The bug/property discrimination is now automatic:**

| Stage 1 | Stage 2 | verdict |
|---|---|---|
| pass | pass | certified across the range |
| pass | fail | **small-sample property** → Stage 3 |
| fail | — | **formula bug** → fix, re-run Stage 1 |
| fail | pass | investigate: likely truth error or estimand mismatch |

That last row is worth watching for — it is the signature of a wrong truth function,
because a genuine formula error cannot improve with n.

### Stage 3: frontier bisection

Only for stratum-conditions that passed S1 and failed S2. Bisect n over [50, 2000]:
~7 evaluations to locate the crossing, versus a pre-tiled ladder. Output is the
validity frontier — which is also Goal 2's first deliverable.

---

## 5. Layer A — Assessment

Replaces the ~960-line hand-built classifier chain in `collate_results.R`. Those
classifiers were the right instrument for a bug hunt and are the wrong one for
certification: they encode conclusions rather than deriving them, and every new
finding requires another hand-written branch.

### Per-cell output (standard row)

`coverage`, `mcse`, `ci_lo`, `ci_hi`, `p_under`, `p_over`, `verdict`,
`coverage_unconditional`, `failure_code_table`, `mean_width`, `median_width`

- **MCSE** = √(p(1−p)/B), reported always.
- **Interval:** Wilson, or Clopper–Pearson where guaranteed conservatism is wanted.
  *Not Wald* — coverage estimates sit at p̂ ≈ 0.95–0.99, precisely where Brown, Cai
  & DasGupta showed Wald's own coverage is chaotic. Using Wald here would be an
  unfortunate recursion.
- **Unconditional coverage** counts structural failures as non-coverage, alongside the
  conditional (survivors-only) figure. Without this, a cell can look well-calibrated
  *because* the replicates that would have failed were dropped — the `mcc_maM`
  situation at 47% `A_estimate_na`.

### Per-cell verdict — asymmetric TOST

Two one-sided tests (Schuirmann's TOST, which is Berger's IUT with two components):

- H₀₁: coverage ≤ 0.95 − δ_under  → rejecting means *not materially anti-conservative*
- H₀₂: coverage ≥ 0.95 + δ_over   → rejecting means *not materially conservative*

**Margins are deliberately asymmetric: δ_under = 0.01, δ_over = 0.03.** Undercoverage
misleads users; overcoverage only costs them power. This encodes the `kappa`-family
finding (flat ≈ 0.99) as a lower-severity class than a 0.90 undercoverage, which the
current classifier chain has no formal way to express.

| reject H₀₁ | reject H₀₂ | verdict | terminal state |
|---|---|---|---|
| ✓ | ✓ | calibrated | **Certified** |
| ✓ | ✗ | overcovers | **Documented property** (efficiency) |
| ✗ | ✓ | undercovers | **Needs fix** (validity) |
| ✗ | ✗ | can't tell | **Indeterminate — insufficient B** |

The fourth state occurs only when B is too small; badly-off coverage in either
direction rejects the opposite test. Insufficient reps is therefore *diagnosed*,
not assumed.

### Region certification — IUT

A region R is certified iff **every** cell in R certifies. This is an
intersection–union test: the null is a union ("at least one cell in R is
miscalibrated"), so rejecting it requires rejecting every component, and the test is
level α **with no multiplicity correction and no independence assumption**.

Two consequences:

1. **Certification needs no correction; flagging does.** The failure-detection
   direction is an ordinary union of nulls → Benjamini–Hochberg, family = measure.
2. **Level is free, power is not.** Region power ≈ ∏ per-cell power, so per-cell power
   must be near 1. This is why B stays high and margins stay generous — and why
   regions should be tested as **pre-specified nested sets** (n ≥ 50, ≥ 100, ≥ 200,
   ≥ 500), largest-first, stopping at the first that certifies. A fixed-sequence
   procedure controls FWER; defining the region post hoc as "whichever cells passed"
   forfeits the guarantee entirely.

### Terminal states — the stopping rule

Goal 1 closes when every cell holds exactly one terminal state and none is `unknown`:

1. **Certified**
2. **Fixed and re-verified**
3. **Documented property** — mechanism named, `known_limitation` present
4. **Structurally inestimable** — excluded with a stated reason
5. **Indeterminate — insufficient B**

The closure unit is the **stratum**, not the cell: 204 strata, not 40,025 cells. Cells
inherit their stratum's mechanism verdict. Tracked metric is **explained fraction** —
share of flagged cells mapped to a named mechanism — and Goal 1 stops at 100%.

---

## 6. Storage and reproducibility

**Per-replicate storage, not per-cell summaries.** Persist
`(cell_id, rep, estimate, ci_lo, ci_hi, code, elapsed)`.

The cell summary becomes *derived*. Changing δ, switching Wilson → Clopper–Pearson,
computing unconditional coverage, or analysing interval widths then costs nothing
instead of a full resubmission. On a campaign this long that is the difference between
an analysis and a re-run, and it is the single change that cannot be retrofitted by
reorganizing the manifest.

**Seed = hash(cond_key, rep).** Any individual replicate reproducible in isolation —
essential for debugging one failing draw without re-running its cell.

**Common random numbers across method × transform within a condition.** Same data,
different intervals. Makes method comparisons paired at no cost, and does not threaten
IUT validity, which requires no independence across cells.

**Provenance:** keep the existing `corrInfer_version` + `hostname` fields; add
`truth_registry_hash` so a run can be tied to the exact truth values it used.

---

## 7. Fixes to carry into the rebuild

### 7.1 Generalize the h_norm inversion to K ≥ 3 (verified)

`generate_dgps.R` lines 152–156 still use the old closed-form heuristic for K ≥ 3.
Achieved vs target: K=3 target 0.2 → **0.880**; K=5 → **0.604**; K=10 → **0.341**.
Ordering is monotone, so within-K comparisons remain ordinally valid, but the label is
wrong and cross-K comparability is destroyed — "h_norm = 0.2" means 0.88 at K=3 and
0.34 at K=10, which voids any K × imbalance interaction.

The same `uniroot` inversion already used at K=2 generalizes directly (verified exact
to machine precision at K = 2, 3, 5, 10 across h ∈ {0.05, 0.2, 0.5, 0.8, 1.0}):

```r
.gen_class_dist_mixture <- function(K, h_norm) {
  if (K == 1L) return(1.0)
  if (h_norm >= 1 - 1e-6) return(rep(1/K, K))
  if (h_norm <= 1e-6)     return(c(1 - 1e-6, rep(1e-6/(K-1), K-1)))
  hmix <- function(pd) {
    pm <- (1 - pd) / (K - 1)
    -(pd*log(pd) + (K-1)*pm*log(pm)) / log(K)
  }
  pd <- uniroot(function(p) hmix(p) - h_norm,
                lower = 1/K + 1e-12, upper = 1 - 1e-12, tol = 1e-12)$root
  c(pd, rep((1 - pd)/(K - 1), K - 1))
}
```

Regardless, **key all imbalance analyses on `h_norm_achieved`, never the target.**

### 7.2 The `mcc_maM` degeneracy estimand

`maM` returns `NA` when any one-vs-rest binarization degenerates. Governing quantity:

  P(≥1 NA) ≈ 1 − ∏ₖ[1 − (1−pₖ)ⁿ],   (1−pₖ)ⁿ ≈ e^(−n·pₖ)

so the scaling variable is **n · p_min**, and the failure rate *rises* with K — the
opposite of global MCC, whose degeneracy needs total collapse (≈ p_max ⁿ).

**Do not use `na.rm = TRUE`.** It is asymptotically harmless and therefore does nothing
where the problem is; where it does bite, the dropped classes are precisely the rare
ones with systematically lower MCCₖ, so it induces *upward selection bias* — converting
a loud `A_estimate_na` into a silent wrong answer. It also invalidates the
delta/Hawkins variance, which is derived for a fixed-K smooth functional.

Decide empirically, locally, no cluster needed: fix one high-degeneracy condition with
known truth and compare mean estimate against truth under (i) `na.rm`, (ii) MCCₖ := 0
on degeneracy, (iii) Haldane–Anscombe +0.5, (iv) drop-whole-replicate. Whichever is
adopted, **the truth function must change in lockstep** or you reproduce the
`gk_gamma` / `eta_sq` / `V_bc` bug class.

### 7.3 n ladder

Current `[50, 100, 500, 1000, 5000]` has log₁₀ gaps `0.30, 0.70, 0.30, 0.70`. The
100 → 500 hole sits where the frontier lives.

- **Add n = 200** (+6.5% budget). Fills the gap that matters.
- **Skip n = 2000** (+44.2% budget, lands where everything already passes).
- **Keep n = 5000 but trim to ~25% of conditions** (−39.9% budget). It is the only
  bug/property discriminator; it does not need the factorial to be one.

Net ≈ **−33% budget** while gaining the level actually needed.

### 7.4 `dcor` / `hoeffding_D`

Every current cell is `dependency=independence` — truth = 0, one condition, **no
dependence-strength axis at all**. Both are continuous × continuous, but unlike
Pearson/Spearman/Kendall they measure *general* dependence, so their condition space
is two-dimensional: **strength × type**.

- Add a Gaussian ρ ladder {0.1, 0.3, 0.5, 0.7, 0.9}; closed-form dCor for the bivariate
  normal is in Székely & Rizzo (2009). Verify numerically against a pilot before use.
- Add non-monotone families (quadratic, sinusoidal, circular) × 3 noise levels, truth
  by high-precision pilot with reported MCSE.
- Cost: ~14 → ~300 cells, i.e. **+1% of the manifest**. Cell count is not the
  constraint; truth functions and O(n²) compute are.
- Cap: asymptotic to n = 1000, permutation to n = 500 (permutation at n = 5000 is
  ~1.25 × 10¹³ distance ops per cell).

**Check first:** permutation is a *test*, not naturally a CI method. A permutation CI
requires inverting the test over a grid of null values, which for dCor means permuting
under a non-independence null — not well defined. If the harness is treating a
permutation p-value as though it produced an interval, that alone could explain the
coverage collapse, and it is a harness bug rather than anything about dCor.

---

## 8. Sequencing

| Step | Cost | Gate |
|---|---|---|
| Build truth registry + Stage 0 assertions | days, no cluster | Stage 0 report clean |
| Deploy h_norm K≥3 fix, verify achieved == target | minutes | exactness check |
| Stage 1 anchor screen | ~816 cells | iterate to clean |
| Stage 2 boundary screen | ~816 cells | bug/property split assigned |
| Stage 3 bisection | subset | frontier located |
| Freeze Goal 1; hand frontier to Goal 2 | — | explained fraction = 100% |

**Start with Stage 0.** It needs no cluster, no manifest, and no decisions about
margins — and it will tell you within a day whether any remaining open failure is a
point-estimate bug rather than an interval bug, which is a distinction none of the
current 40,025 cells can make.
