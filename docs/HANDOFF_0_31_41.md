# corrInfer — handoff at 0.31.41
<!-- SHIP-STAMP: 20260812-r7 -->

**Session of 2026-08-12.** Package `corrInfer` 0.31.41 (built, Stage 0 clean on
LONI R 4.5.0, host `c2001`, 100 assertions / 98 pass / 2 xfail). Harness
`corrInferMC` unchanged at 0.31.39.

**Two versions of package work are on the mount and NOT committed.** GitHub is
at `b068788` = 0.31.39. See §6 before doing anything else.

**No Stage P cell has been run.** Not P.1.A, not C–E, not F. This session was
entirely package-level precondition work. If anything below reads like a stage
completed, it did not.

---

## 0. START HERE — get the authoritative trees

Do **not** work from the project-knowledge snapshot. It is stale in a *mixed*
way, which is worse than uniformly stale: this session its `DESCRIPTION.txt`
read **0.31.14** and its CHANGELOG topped out at 0.31.13 — 25 versions behind —
while the session files (`HANDOFF_*.md`, `manifest_vocabulary.R`, `git_round.sh`)
were current. Nothing in a file tells you which category it is in.

- **`corrInfer` — clone it.** `github.com` is reachable from the sandbox:
  `git clone https://github.com/ChrisJPatterson/corrInfer.git`
- **`corrInferMC` — ask for a bundle.** Private, no credentials.
  `cd ~/git-repos/corrInferMC.git && git bundle create ~/Downloads/corrInferMC.bundle --all`
  then Chris uploads it. Verify the commit before using it — the first bundle
  this session was a stale re-upload and `git ls-remote` on the file caught it.

**R in the sandbox.** `apt-get install -y r-base-core` gives R 4.3.3 (LONI runs
4.5.0, so sandbox results are provisional). CRAN is **not** reachable; install
from `codeload.github.com/cran/<pkg>`. `digest` is needed or paired
auto-detection is disabled. Export `R_LIBS` — `library(lib.loc=)` alone is not
enough for the package's internal `requireNamespace()`.

**Calling convention.** `corr()` takes data FIRST and indexes `data[[1L]]`,
`data[[2L]]`. `corr(x = x, y = y, measure = "pearson")` does not error usefully
— it sends `NULL` into `corr_pearson`'s `data` and `alpha` slots and dies in
`.post_process_fit` with `missing value where TRUE/FALSE needed`. Use
`corr(data.frame(x = x, y = y), measure = "pearson")` or `corr(list(x, y), ...)`.
Table measures want their own constructor: `corrInfer:::corr_cramers_v(tab = t)`,
`corrInfer:::corr_mcc(conf_mat = t)`, `corrInfer:::corr_harrell(time, status, risk)`.

---

## 1. The two-terminal rhythm

Unchanged from 0.31.39, and still correct. Two blocks, never merged.

```
iMac (SMB)  /Volumes/faculty/thompson/four_d/cpatterson
LONI        /ifs/loni/faculty/thompson/four_d/cpatterson
```

**Box 1** is `rm` of the target filenames in `~/Downloads`, alone. **Box 2**
copies and verifies. **Box 3** runs on LONI. Every shipped file carries
`SHIP-STAMP: <date>-<round>` on line 2 and every block greps for it twice.

**NEW — write blocks as one command per line.** No brace groups, no `||`
fallbacks, no backslash continuations, ASCII only. A block containing
`grep ... || { echo "..."; }` was garbled on paste this session, leaving the
shell in an unterminated-quote continuation. Nothing ran, but recovering it
cost a round. Assignments like `G="git --git-dir=..."` paste fine and are worth
using to keep lines short.

**Markdown files can't carry a `#` stamp** without polluting the artefact. Use
`<!-- SHIP-STAMP: ... -->` and strip it on insertion (`grep -v 'SHIP-STAMP'`).
`DESCRIPTION` can't carry one at all — it is DCF and a stray line breaks it;
verify it by content (`grep '^Collate:'`, `grep '^Version:'`) instead.

---

## 2. Tooling — the previous handoff was wrong about this

§2 of the 0.31.39 handoff stated that `emit_copy_block.sh`, `git_round.sh` and
`fingerprint_project.sh` "are **gitignored**". **They were not.**
`corrInferMC/.gitignore` had no pattern matching them, and `git status` showed
them as `??` — untracked *and unignored*, which `git add -A` stages. The next
`--commit` would have committed all three, silently, contrary to the stated
intent. The justification was wrong too: `build_corrInfer.sh` is **tracked** in
the package repo, so it was never the precedent claimed.

Fixed at 0.31.39: they are now listed in `corrInferMC/.gitignore`, so the
sentence is finally true.

### `git_round.sh` — patched, stamp `20260812-r2`

Two defects, both hit live:

1. **Message paths resolved in two different contexts.** `MSG_PKG` was
   `./commit_msg_pkg.txt`. The guard `[ -f "$m" ]` is evaluated by the shell
   (cwd = parent, file present) but git is invoked with `--work-tree`, and git
   resolves a relative `-F` path against the **work tree** (file absent). The
   guard passed and the commit failed. Same defect class as the `cd`-into-gitdir
   bug in the script's own header. Now `MSG_DIR=$(cd "$(dirname "$0")/.." && pwd)`,
   absolute, derived from the script's location.
2. **A failed commit still tagged and pushed.** `commit -F ... && echo` did not
   guard the subsequent `tag`/`push`, so `v0.31.39` was created on both repos
   **pointing at the 0.31.37 commit** and pushed to GitHub. Now
   `if ! git commit; then return 1; fi`.

A clean repo returns early at `diff --cached --quiet` ("nothing staged") before
reaching the guard, so an unchanged harness is skipped, not blocked.

### SIGBUS on the SMB work tree

`git commit` raised `Bus error: 10` mid-operation on the mount. The commit
object was written and git still returned non-zero. The git *dirs* are on local
disk; the *work trees* are on SMB, and git mmaps work-tree files too.

**For message-only rewrites use plumbing, which never touches the mount:**

```
D=$HOME/git-repos/corrInfer.git
T=$(git --git-dir=$D rev-parse 'HEAD^{tree}')
P=$(git --git-dir=$D rev-parse HEAD^)
N=$(git --git-dir=$D commit-tree $T -p $P -F $PWD/commit_msg_pkg.txt)
git --git-dir=$D update-ref refs/heads/main $N
```

Print `$T` and `rev-parse $N^{tree}` and require them equal — that proves only
the message moved.

---

## 3. What this session established

### 0.31.40 — `test.corr_fit`: three definitions became one

There were three, and **no `Collate:` field**, so R sourced `R/` alphabetically
and `03_corrInfer_cramers_v.R` won. The previous handoff described them as
"three successive generations, each a superset of the last." The character
counts support that (772 → 1981 → 3191). **The behaviour does not.**

Measured on identical fitted objects — same fit, three bodies:

| measure group | 01_core | 02_infer | 03 (live) |
|---|---|---|---|
| 10 of 14 measures | — | — | all identical |
| `cramers_v`, `gk_lambda`, `gk_tau`, `theil_u` @ null=0 | finite but meaningless | **p ≡ 0.0** | correct |
| `auc_delong`, `harrell_c`, `uno_c` @ null=0.5 | wrong | **correct** | wrong |

02 computes `(logit(V) − logit(0))/z_se`; `logit(0) = −Inf`, so the p-value is
*exactly* zero at the null Stage P exists to certify. 03 forms an `atanh`
numerator over a **logit** `.z_se` for the concordance measures.

So the package did not work "by luck" in the benign sense. **The only
definition that is not catastrophically wrong at the null happened to win, and
it is wrong elsewhere.** Neither file holds the union of correct behaviour.

03's body survives **verbatim**; `Collate:` lists all 29 files in the order R
already used. Proven behaviour-neutral: pre- and post-merge trees installed
side by side, **153 cells bit-identical**.

### 0.31.41 — `exact` for `pearson`

Fisher (1915) density inverted by `uniroot`. **Dependency-free.** `hypergeo`
was approved by Chris and attempted on LONI, where it failed: R 4.5.0's
`etc/Makeconf` hardcodes `/usr/bin/gcc` and `/usr/bin/gfortran`, which do not
exist on the compute nodes (toolchain is `/opt/ohpc/pub/compiler/gcc/14.2.0/`).
CRAN *was* reachable and `elliptic` installed fine; only the compiled packages
failed. The kernel is the special case `a = b = 1/2`, so a short power series
suffices.

Validated three ways: `scipy.special.hyp2f1` to **5.5e-13**; `hypergeo` 1.2.14
(installed in the sandbox) agreeing on full intervals to **1.1e-16 or exactly
0**; Monte Carlo at 200,000 draws, every z-score below 1.5. End to end, the
exact `.p_value` matches `cor.test` to **1e-15**.

Two traps recorded in the source: `integrate()` over a fixed `[-1, q]` returns
**exactly 0** where the truth is ~1 when `|rho| → 1` (boundary spike, no error
raised) — always integrate the mode-excluding tail. And `.method` previously
reported anything outside `bootstrap`/`jackknife` as `"Fisher_z"`, one line from
repeating OPEN-17.

New `.ci_method` field: `exact` replaces the interval and the p-value and
**not** the SE, because no standard error reproduces an asymmetric interval.

### New open items

- **OPEN-22** — `test()` divides an `atanh` numerator by a `logit` SE for
  `auc_delong`/`harrell_c`/`uno_c`. `.se/(p(1-p))` reproduces `.z_se` to twelve
  digits, so the SE is genuinely logit. Registered xfail. **Blocks P.1.B.**
- **OPEN-23** — `pearson`'s null test is a Wald z on Fisher z, not Student's t.
  Diverges from `cor.test` by 67× at n=30 and **20 orders of magnitude at
  n=500**; the defect *grows with n*, and P.1's design is large-n verification.
  Chris approved changing it **outright**, not behind an option. **Blocks P.1.B.**
- **OPEN-24** — load order substitutes one measure's power formula for
  another's. **Blocks P.1.F.** See §4.

**Neither OPEN-22 nor OPEN-23 blocks P.1.A** — verified, not assumed:
`ci.corr_fit` contains no call to `test()` in any of its definitions.

### The load-order scan

`Collate` order walked programmatically: **35 definitions are destroyed by a
later top-level assignment**, across 15 generics. The package uses a decorator
pattern (a top-level block captures the previous definition as
`.power_corr_fit_pre_icc` etc., handles its own measure, delegates the rest) and
`print.corr_fit` uses it correctly across eleven files. `tidy.corr_fit` does
not — 10 of 11 destroyed, in the same files.

**Most of the 35 are harmless.** `tidy`'s survivor is a general implementation
emitting measure-specific columns for every measure; `ci.corr_fit` loses 2 of 3
and the survivor is the correct one (`01`'s dead version returns
`[-0.42892, +0.72091]` for `gk_tau` — a [0,1] measure). OPEN-24 is the one
confirmed live defect.

`Collate:` now freezes the winners, so nothing shifts underneath a fix.

---

## 4. Verified findings not yet acted on

### OPEN-24 is NOT the mechanical refactor it first appeared to be

The obvious fix — convert the measure-specific implementations to decorators —
is the easy half. The hard half is that **nobody has established which formula
is correct**, and load order has been standing in for that decision.

`power(n=200, r0=0, r1=0.3)` for `spearman`, by definition:

| definition | spearman | tau_b | cramers_v |
|---|---|---|---|
| `01_corrInfer_core.R:944` | 0.99144536 | 0.99144536 | 0.99144536 |
| `02b_corrInfer_power.R:189` | **0.99948921** | 0.99999678 | 0.99144536 |
| `04_corrInfer_spearman.R:532` | **0.98898307** | 0.99996302 | 0.99945491 |
| `04_corrInfer_tau.R:1457` (live) | **0.99144536** | 0.99996302 | 0.99945491 |
| naive Fisher z, by hand | 0.99144536 | — | — |
| Bonett–Wright hand-calc (1.06 inflation) | 0.98807719 | — | — |

Four implementations, four answers. `02b` — the file *named* for power — is
**not** the general base: it returns *higher* than naive for `spearman`, the
wrong direction for a tie correction, and has no χ² branch for `cramers_v`.
`04_corrInfer_spearman.R` gives 0.98898307, near but not equal to the 1.06
hand-calculation, so their inflation is something else and **the "correct
value" in the OPEN-24 entry is itself an assumption.**

`mcc` returns `0.99144536` while reporting `variance_src = "exact"` — the label
naming arithmetic that did not run, the same class as OPEN-17.

**Proposed arbitration — power is directly measurable.** Simulate at n=200 from
a bivariate distribution whose *population* Spearman is 0.3, run the test at
α=0.05, count rejections. The empirical rejection rate arbitrates between
0.98808 / 0.98898 / 0.99144 / 0.99949 exactly as coverage arbitrates between CI
methods, and the candidates are far enough apart to separate with a feasible B.
This is a small P.1.F-shaped experiment that **decides** OPEN-24 rather than
describing it. Do this before restructuring five files.

### Also standing

- `02b_corrInfer_power.R:189`, `04_corrInfer_spearman.R:532` (5669 chars, the
  largest power implementation in the package), `03_corrInfer_cramers_v.R:549`
  and `04_corrInfer_somers.R:819` have never run. `04_corrInfer_tau.R:444` is
  clobbered by `04_corrInfer_tau.R:1457` **in the same file**.
- `size.corr_fit` has the identical structure, 6 of 10 destroyed. Unmeasured.
- `somers_d`'s power is affected and unmeasured.
- `BOUNDED_01 <- c("gk_lambda","gk_tau","theil_u")` in the surviving
  `test.corr_fit` is a hardcoded literal — the drift-prone pattern already
  removed from the manifest. `eta`/`eta_sq` are [0,1] and declare `logit` and
  are absent from it; they escape only because their `.z_se` is `NA`.
- Every one of the 85+ rows in `truth_registry.tsv` has `status = pending`. The
  column has never taken another value, so it is a check that cannot fail.

---

## 5. Agreed but not built

- **The five missing control methods** (draft 12 §5.2): `student_t` (pearson),
  Fisher `1/√(n−3)` (mcc), and `1/√(n−3)` on atanh for `spearman`, `tau_b`,
  `somers_d`. Only `cramers_v`'s `delta` and `mcc_miM` exist. Because the
  manifest vocabulary is **derived**, building them is the whole of the work —
  the cells follow with no hand edit.
- **`role` column** (`certified` / `control`) in manifest and collation.
  Specified in draft 12 §5.2, not implemented.
- **Manifest rebuild.** `exact` is in the package and in **no** cell. Nothing
  has been regenerated since it landed, and it has never run through
  `run_cell.R`.
- **`auto` from Stage P results** (draft 12 §5.3) — the campaign's terminal
  deliverable. Needs point-estimate-only entry points and a lookup keyed on
  `(measure, n, |estimate|)` with a defined fallback for INCONCLUSIVE.
- **Duplicate-definition detector in the build gate.** The behavioural
  fingerprint in `stage0_test_assertions.R` catches *this* collision, not the
  next one in a different generic. The check belongs *before* install, where
  duplicates are still visible — an installed S3 method has one binding whether
  the source defined it once or eleven times. Needs `build_corrInfer.sh` or
  `verify_gate.sh`, which are untracked and were never in the sandbox.
- **`hypergeo` as `Suggests`** for a cross-check assertion, once the LONI
  toolchain is fixed. It agrees with the series to 1.1e-16; the decision was
  deployment cost, not numerics.
- **LONI ticket** (low priority): R 4.5.0's `Makeconf` points at
  `/usr/bin/gcc`, absent on compute nodes. Affects every user installing any
  compiled package. Ask for a rebuild against the OHPC toolchain or a site-wide
  `Makevars.site`. Not a network problem — CRAN is reachable.

---

## 6. PENDING PUSH — do this first

GitHub `corrInfer` is at `b068788` (0.31.39). **0.31.40 and 0.31.41 are on the
mount only.** Both were built and Stage 0 confirmed on LONI, so the work is
verified — it is just not in git.

Also: **both CHANGELOG entry files were shipped to `corrInfer/` but never
inserted.** `git_round.sh` requires `## [0.31.41]` to be present in
`CHANGELOG_corrInfer.md` and will refuse otherwise. Insert 0.31.40 first, then
0.31.41, so the order ends up 41 / 40 / 39.

`commit_msg_pkg.txt` covering both versions ships with this handoff.
`commit_msg_mc.txt` on the mount is stale (0.31.38 text) but the harness has no
changes, so `git_round` returns "nothing staged" for it before reading the
message. The harness will **not** be tagged `v0.31.41`, which is correct.

```
cd /Volumes/faculty/thompson/four_d/cpatterson/corrInfer
L=$(grep -n -m1 '^## \[' CHANGELOG_corrInfer.md | cut -d: -f1)
head -n $((L-1)) CHANGELOG_corrInfer.md > /tmp/cl.new
grep -v 'SHIP-STAMP' CHANGELOG_0_31_40_entry.md >> /tmp/cl.new
tail -n +$L CHANGELOG_corrInfer.md >> /tmp/cl.new
mv /tmp/cl.new CHANGELOG_corrInfer.md
L=$(grep -n -m1 '^## \[' CHANGELOG_corrInfer.md | cut -d: -f1)
head -n $((L-1)) CHANGELOG_corrInfer.md > /tmp/cl.new
grep -v 'SHIP-STAMP' CHANGELOG_0_31_41_entry.md >> /tmp/cl.new
tail -n +$L CHANGELOG_corrInfer.md >> /tmp/cl.new
mv /tmp/cl.new CHANGELOG_corrInfer.md
rm CHANGELOG_0_31_40_entry.md
rm CHANGELOG_0_31_41_entry.md
grep -E '^## \[' CHANGELOG_corrInfer.md | head -4
grep -c 'SHIP-STAMP' CHANGELOG_corrInfer.md
cd /Volumes/faculty/thompson/four_d/cpatterson
bash corrInferMC/git_round.sh 0.31.41
```

Expect `[0.31.41] [0.31.40] [0.31.39] [0.31.38]`, SHIP-STAMP count **0**, and a
dry run warning only about the pre-existing 0.31.36 gap. Then
`--commit --push`, and confirm `✓ committed` appears **before** `✓ tagged`.

`STAGE_P1_DESIGN.md` draft 12 was downloaded but may not be on the mount yet —
check `corrInfer/docs/` and copy it in before the push if it is missing.

---

## 7. Suggested order

1. **The push (§6).** Two versions of verified work exist in one place.
2. **Arbitrate OPEN-24 by simulation (§4)** before touching the five files.
   The refactor without the measurement just promotes a different unverified
   formula.
3. **OPEN-23** — change `pearson`'s null test to Student's t outright. Chris
   approved this. Note `exact` already produces the correct p-value at ρ=0 and
   matches `cor.test` to 1e-15, so it is a working reference for the fix.
4. **OPEN-22** — derive the bounded-measure set from `.z_transform` and the
   estimand's bounds instead of `BOUNDED_01`. Must decide the `null = 0` case,
   which is why the naive dispatch is wrong; the failing xfail is written.
5. **The five control methods (§5)**, then regenerate the manifest — `exact`
   and the controls enter the cell space together.
6. **OPEN-14** (`.h_norm()`) is flagged in `OPEN_ITEMS.md` as
   "must land before Stage P.1 generates" and is still open.

---

## 8. How to work here

**Verify the artefact, not the code that should have produced it.** Every real
finding this session came from running something and reading output. Every
error I made came from reasoning about source instead: I predicted the
`atanh`-over-`logit` mismatch from reading `test.corr_fit`, failed to find it
because I had not fitted the affected measures, and only found it when Chris
asked a question that made me fit them.

**Check the name AND the contents.** I confirmed `commit_msg_pkg.txt` *existed*
and stopped there. It held a stale message, and two commits went in with the
wrong text and had to be rewritten. Existence is not identity.

**Probes leak.** My `who serves this generic` probe sourced each file with the
installed namespace as parent, so a decorator captured the *live* function and
trivially matched it. I reported "the ICC file serves every measure" on that
basis. It was an artefact of the probe. When a result is surprising, suspect the
instrument first.

**Make the test discriminate.** I compared p-values with `all.equal()` and it
reported `1.5e-11` and `9.8e-10` as equal — it falls back to *absolute*
difference at tiny magnitudes. Compare on the log scale, or the check silently
cannot fail.

**State the falsifier before running.** Naming what the output must be turns a
paste into a check. It also works in reverse: the `stage0_report_0.31.38_`
filename proved a Stage 0 run had tested the wrong binary, and I only noticed
because I had said what the version string should be.

**Correct yourself out loud and early.** I overstated three times — the
`hypergeo` cost (my sandbox lacked `MASS`, which said nothing about LONI), the
ICC power claim, and the scope of the 35 dead definitions. Chris pushed back
on the first two and was right both times.

**Chris is a domain expert.** He predicted that the [0,1] measures which avoid
the `logit` divergence are the ones whose null is 0.5 — correct, and that
prediction is what uncovered OPEN-22. He also caught that `exact` existing does
not demote `Fisher_z` to a control. When he questions a framing, re-examine the
framing.

**Scope discipline.** He asked for merge-only with the Pearson fix "outright."
Those look contradictory and are not: refactor and behaviour change go in
separate commits, so a numeric difference has one candidate cause. 0.31.40 is
proven bit-identical *because* nothing else rode along with it.

**Leave nothing verified but unrecorded.**
