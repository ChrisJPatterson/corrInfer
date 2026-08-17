# HANDOFF SUPPLEMENT — bibliography, sources and reference equations

**Session of 2026-08-13/16.** This supplements, and does not replace, `HANDOFF_0_31_42.md`.
It covers only the bibliography and source-acquisition work. Nothing in the R code was
changed this session; the two code-level defects listed in §1 are **still open**.

---

## 1. Open code defects found this session

Neither has been fixed. Both are one-line changes and both are in the repo now.

- **`R/00_corrInfer_package.R`, lines 55–56 — wrong author and a citation to a work that
  does not exist.** The references block reads:

  > Hawkins DM (1989). A U-statistic approach to multivariate cluster analysis.
  > In Fisher NI (ed.), *Statistics and Computing*. Springer, Berlin.

  The author is **D.L. Hawkins**, not D.M., and the correct reference is:

  > Hawkins DL (1989). Using U statistics to derive the asymptotic distribution of
  > Fisher's Z statistic. *The American Statistician*, 43(4), 235–237.

  See §2 for how this was established. The same wrong citation was in
  `docs/corrInfer_bibliography.md` as entry 5 and **has** been fixed there, so the
  package file and the bibliography now disagree. Fix the package file.

- **The Bradley coverage band is uncited.** `STAGE_P1_DESIGN.md` quotes 0.925–0.975 as the
  liberal robustness criterion and attributes it to Bradley (1978). That paper is
  paywalled with no USC access, so the band is currently asserted on trust. Either obtain
  the paper or state the band as a project convention rather than a citation. This is the
  only unretrieved reference with live methodological weight.

---

## 2. Reference 5 was a confabulated citation — how it was caught, and the general lesson

The entry above survived at least one prior session and had propagated into the package
documentation. It is fiction, assembled from real fragments around a real gap.

`Single case.R` in `github.com/yukiitaya/MCC` carries the comment *"method following the
U-statistic theory proposed by Hawkins (1989)"* — surname and year, nothing else. That is
the entire provenance. Everything downstream of it was invented:

| fragment | origin |
|---|---|
| Hawkins, 1989 | correct, from Itaya's comment |
| "U-statistic approach to…" | correct method, wrong application |
| "…multivariate cluster analysis" | **D.M.** Hawkins, a different statistician, works on clustering |
| "In: Fisher NI, editor" | appears to be a corruption of *Fisher's Z* into an editor's name |
| "Statistics and Computing" | a real Springer journal — founded 1991, two years after the cited date |

**The identification of the true source is not a guess.** Itaya's `var_U` line

```r
var_U <- 1/(4*(1-MCC^2)^2) *
         ((m40 + 2*m22 + m04)*MCC^2 - 4*(m31 + m13)*MCC + 4*m22) / n[j]
```

is eq. (3.1) of the American Statistician paper, term for term. The paper is now in the
project folder as a genuine PDF.

**The lesson generalises.** A citation with an author, a year, a title, a venue and a
publisher looks more verified than a bare surname and a year — but here the extra detail
was pure invention and the bare comment was the only trustworthy part. Confidence in a
citation should track the provenance of its *least* supported field, not its most. This
is the same failure mode as the silent collisions and the stale `~/Downloads` copies: the
artefact looked right, so nobody checked it.

**A free test falls out of this.** Under bivariate normality $m_{22} = 1+2\rho^2$,
$m_{40} = m_{04} = 3$, $m_{31} = m_{13} = 3\rho$, and eq. (3.1) collapses to
$\tau_F^2 = 1$ regardless of $\rho$. So on BVN data the Hawkins estimator **must** agree
with the Fisher-z SE. That is an analytic Stage 0 assertion costing no simulation, and it
exercises the `Hawkins` path that OPEN-17 and the 0.31.38 method-aliasing bug both touched.

---

## 3. State of the bibliography

`docs/corrInfer_bibliography.md` was patched in place, not regenerated — every pre-existing
italic annotation and the "Notes on use" section survive. It now runs 1–59 with no gaps
(section 8 adds the seven Spearman/gamma-family sources that previously existed only in the
tracker).

- **54 of 59 verified** against a retrieved copy of the work itself.
- **Five remain `[U]`:** 5 is now resolved but the entry should be re-checked against the
  real paper; 18 (Bradley, paywalled), 33 (Cohen 1960, SAGE paywall), 40 (Cramér, a book),
  46 (Olsson polychoric — paper copy in USC stacks, scannable).
- Entries 6, 7, 26, 27, 28 are repositories and web resources, verified and accessible.

**Version traps.** Six entries are the right work in the wrong version, and each now carries
an italic note. Page and equation numbers taken from these copies will not match the version
of record: 3 (arXiv preprint, not *Stat Med*), 19 (Collected Papers reprint, reprint
pagination 205–235), 50 (NIH-PA author manuscript), 57 (NC State Mimeo 2288 preprint), 13
(main article only, pp. 101–117 — the discussion to p. 133 is absent). Entries 12 and 22
were in this category and have since been **resolved** by genuine PDFs uploaded 2026-08-14:
12 is *Multivar Behav Res* 2026;61(2):271–94, and 22 is the real *Technometrics* article.

**Three citations were wrong, not merely unverified,** and are corrected: 12 (was a
placeholder), 29 (authorship was wrong — it is Tak, Kelly and Morris, *J Stat Softw*
2017;78(5), not "Kelly, Sedransk et al."), 56 (page range is 416–34, not 417–36).

---

## 4. Source files — format trap

The 51 papers uploaded on 2026-08-13 are **not PDFs**. Every one is a ZIP archive of
per-page JPEGs plus a per-page `.txt` and a `manifest.json` — the same shape the two MCC
papers took in the previous session. `pdftotext` and `pdfplumber` fail on all of them;
`zipfile` reads all of them. Whether a paper "has text" is a property of those `.txt`
members, not of a PDF text layer.

The three papers uploaded on 2026-08-14 (Hawkins, Berger, Gilbert & Miratrix) **are**
genuine PDFs. Check the magic bytes before choosing a reader; do not assume either way.

Six archives had no usable text and were OCR'd with tesseract. The OCR output and the
markdown editions built from it live **outside the repo** and must stay there — they are
verbatim reproductions of copyrighted articles and `corrInfer` is public. See §5 for what
may be committed.

Housekeeping: `Rgbp_An_R_tions_.pdf` in the old project folder was a textually identical
duplicate of Székely, Rizzo & Bakirov 2007 under a name suggesting the Rgbp paper. It
misled the tracker once. `Multiparameter_Hypothesis_Testing_and_Acceptance_Sampling.pdf`
in its earlier form was a DTIC microfiche scan with a third-party advertising banner
stamped down the right margin — now superseded.

---

## 5. `docs/reference_equations.md` — new, and deliberately unfinished

A transcription worksheet listing every equation locatable in the held sources: **774 rows
across 50 sources** — 495 numbered equations from the 45 sources with a text layer, 279
image regions from the five without.

**This file is safe to commit and the OCR transcripts are not.** Mathematical expressions
are not copyrightable subject matter; an author's prose is. The worksheet contains
formulae, citations and our own annotations, and no source prose.

Two fields govern trust and they are not the same field. `transcribed:` the LaTeX has been
written. `verified:` it has been checked character by character **against the page image**.
Four equations currently carry `verified: yes` (Brown–Cai–DasGupta eq. 5 and the expected-
length sum; Agresti–Coull's Clopper–Pearson defining pair and eq. 2). Everything else is
`no`, **including the Hawkins (3.1) transcription in the worked example** — that one was
read off a text layer and corroborated against Itaya's code, which is two degraded sources
agreeing, not verification.

Priorities P1–P5 are assigned automatically from the words surrounding each expression.
P1 means unreadable *and* contextually marked as an SE, variance or interval. Treat this as
triage, not judgement: of the 19 initial P1s, two were misclassified and have been
demoted by eye (a numeric table and a one-line expectation), which is roughly the error
rate to expect.

**Caveat that matters more than the counts.** The 495 figure is a lower bound, not a
census. It counts equation *tags* found in a text layer, and several papers carry display
maths the layer omits entirely. Sources showing few or no labels are flagged as needing a
visual pass. The one that should bother you most is **[35] Fleiss, Cohen & Everitt — the
large-sample SE of kappa — which reports zero equations.** [39] Lin (CCC) shows one, [51]
Haldane and [14] Wilson show none. These are not papers with few equations.

Each row also carries a **priority**, P1 (highest) to P5. P1 means the expression is
unreadable *and* the surrounding text marks it as an SE, variance, covariance or
interval — the formulae the package depends on that currently cannot be checked at all.
The distribution is P1 17, P2 115, P3 324, P4 292, P5 29. Priorities are assigned
automatically from surrounding words, so they are triage rather than judgement: of the
19 initial P1s, two were misclassified and demoted by eye after inspection. Assume a
comparable error rate elsewhere.

**Do not treat the region inventory as a census of display equations.** The omega
expression on archive p.9 of Brown, Cai and DasGupta was transcribed by Chris from the
full-page scan; it is not among the 67 regions the detector found for that paper. The
crops are an index, not a checklist. Anyone working the remaining papers should read
from the full-page scans and use the crops to navigate.

The `Implements` field is unfilled on all 774 rows by design; mapping them to functions is
a separate task.

### Transcription state as of 2026-08-16

**[13] Brown, Cai and DasGupta is done** — 36 equations transcribed to LaTeX by Chris,
reviewed against the page images, and corrected. Notation recovered by hand where OCR had
dropped it (lambda read as A, gamma as Y, kappa as a guillemet), and two spliced columns
reordered. Review found six defects, all since fixed: two unbalanced delimiters, a sign
error in eq. (12) where both interval endpoints read minus, a missing `^` in eq. (13)
rendering `e^lambda` as a product, three duplicate `\label`s, and a lowercase `x` for `X`
in the Clopper-Pearson interval. Two items remained at last check: a paste artifact
leaving eq. (12) ending `...\hat{V}^{1/2}]\hat{V}^{1/2}]`, and a surviving duplicate
label `brown_9_r05` across eq. (7) and eq. (9).

The transcription is being consolidated into a standalone `.tex` file. That file belongs
in `docs/` — an equations-only artefact carries no source prose and no copyright problem.
Note the current `.md` wraps `\begin{equation}` inside `$$...$$`, which is double-wrapped
display maths; neither target accepts both. Strip `$$` for the `.tex`, strip the
environments for the `.md`.

**Next paper: [44] Blomqvist 1950.** Not the most-cited and not the largest — the choice
is driven by an intersection. `STAGE_P1_DESIGN.md` records that `blomqvist`'s jackknife
was not expected to be n-sensitive and was (ratio 1.4749 against a true sampling SD of
0.05799 at n = 250), and `R/07_corrInfer_ccc.R` acts on it by removing `jackknife` from
`corr_blomqvist`'s `match.arg`. That leaves `Bernoulli_SE` as the default, which computes
a binomial SE for the concordance count **conditional on the observed medians**:
`2*sqrt(P_c*(1-P_c)/n_used)` with `P_c = (1+beta)/2`. Blomqvist's own derivation does not
condition on the medians — they are estimated. So the one analytic SE that survived the
jackknife cull has never been checked against the paper deriving it, because that paper
has no text layer. A ratio of 1.0020 at n = 250 says the approximation holds where the
median is well determined; it says nothing about small n, which is exactly where P.2's
boundary screen goes. It is also the smallest remaining job: 36 regions, 8 pages.

Ranked after it: [32] Hoeffding (non-obvious content, `hoeffding_d` implemented, no
measured anomaly), [19] Fisher 1921 (backs 24 of 30 R files, but Var(z) = 1/(n-3) is not
in dispute and OPEN-22 is a scale-mismatch code defect that transcription will not fix;
also the largest at 77 regions), and [16] Agresti-Coull last — `wilson`, `agresti` and
`arcsine` appear nowhere in `R/`, and its key intervals were already captured from [13].

---

## 6. `docs/REPORT_bibliography_acquisition_audit_20260813.md`

The evidence behind every `[V]` in the bibliography: which artefact backs which entry,
whether it carried a text layer, and what was wrong with it. Revised 2026-08-16 for the
three PDFs that arrived on the 14th — the 8-13 version says 49 of 59 in hand, 9 missing,
and lists 5, 12 and 22 as unresolved, all of which would have contradicted the
bibliography sitting beside it. Current figures are 52 of 59 and 7 missing. Section 7 of
that report records the confabulated-citation finding; section 8 states what the document
is for.

Committing it matters because the bibliography asserts 54 of 59 verified and nothing else
carries the provenance for that claim. Re-deriving it means re-opening 52 papers.

## 7. Method notes worth keeping

- **Run the thing.** The equation-region detector was built on a stated prediction with a
  named falsifier. The falsifier fired twice — two-column layout broke the column model,
  and paragraph-final lines scored as equations — and both were found by *looking at the
  cropped images*, not by reading the scoring code. The same session then produced a
  console summary claiming 48 bibliography keys had flipped when the true number was 45,
  because the check compared `'U'` against `'[U]'`. That error was caught by diffing actual
  before/after states rather than trusting the summary. Summaries of a process are not
  evidence about the process.
- **Confidence should track the least-supported field.** See §2.
- **Look for the file before generating a replacement for it.** `corrInfer_bibliography.md`
  was declared unreachable and regenerated from scratch, which would have destroyed every
  annotation in it. The clone instructions were in `HANDOFF_0_31_39.md` the whole time.
- **Give a check in the units of the command you asked for.** A copy block told Chris to
  diff his working tree against the incoming bibliography and "expect 88 insertions / 39
  deletions". That figure came from `git diff --stat`; the command given was plain `diff`,
  which prints `<`/`>` blocks and no summary. The real change is 77 insertions and 38
  deletions, 173 to 222 lines, 127 lines touched — correct, bounded, and alarming-looking
  in a format that offers nothing to compare against. Work stopped on a false alarm. A
  content assertion would have survived the confusion: `grep -c '\*\*\[U\]\*\*'` gives 41
  before and 6 after, regardless of diff format.
- **A relative destination is only as good as the working directory.** In the same
  session, `cp ~/Downloads/REPORT_... ./docs` was run from `~/Downloads` rather than the
  work tree. `cp` reports nothing in either outcome: if `~/Downloads/docs` exists the file
  lands there, and if it does not, `cp` creates a *file* named `docs`. The repo never
  received it and nothing said so. Copy blocks must open with an absolute `cd` and the
  file list must be verified at the destination afterwards, not assumed from a silent
  `cp`.
