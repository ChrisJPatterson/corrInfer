# corrInfer — bibliography acquisition audit

**13 August 2026; revised 16 August 2026.** 51 files were uploaded to the project folder. Every one was opened, its page images and text layer inspected, and its citation checked against the artefact itself rather than against working knowledge.

## Headline

| | count |
|---|---|
| Files uploaded 2026-08-13 | 51 |
| Further PDFs uploaded 2026-08-14 | 3 (refs 5, 12, 22) |
| Files matching a wanted reference | 50 |
| Files that are neither (duplicate under a wrong name) | 1 |
| References now in hand | **52 of 59** |
| — citation confirmed exactly as written | 42 |
| — citation corrected against the artefact | 3 |
| — correct work, but a different version than cited | 4 |
| — **wrong document in the folder** | 1 |
| References still missing | 7 (5 of them are repos/web resources) |
| Archives with an extractable text layer | 42 |
| Archives that were image-only and needed OCR | 8 |

### A note on the file format

None of the 51 files is a PDF. Every one is a ZIP archive containing per-page JPEGs, a per-page `.txt`, and a `manifest.json` — the same shape the Tamura and Itaya papers took. `pdftotext` and `pdfplumber` fail on all of them; `zipfile` reads them all. Whether a paper "has text" is therefore not a property of a PDF text layer but of whether those per-page `.txt` members are populated.

---

## 1. Papers that need OCR

Six archives arrived as page images with no usable text. Five have been OCR'd and the text files are attached; the sixth was already covered.

| ref | paper | pages | text found | status |
|---|---|---|---|---|
| #13 | Brown, Cai & DasGupta 2001 | 18 | 1,577 chars — JSTOR cover page only | `brown_cai_dasgupta_2001_OCR.txt` |
| #16 | Agresti & Coull 1998 | 8 | none | `agresti_coull_1998_OCR.txt` |
| #19 | Fisher 1921 | 31 | 36 chars | `fisher_1921_OCR.txt` |
| #32 | Hoeffding 1948 | 12 | none | `hoeffding_1948_OCR.txt` |
| #44 | Blomqvist 1950 | 8 | none | `blomqvist_1950_OCR.txt` |
| #55 | Caruso & Cliff 1997 | 18 | 62 chars | already covered by `caruso_cliff_1997_OCR.txt` |

A seventh, **#22 Berger 1980/1982**, has a text layer, but it was produced from a DTIC microfiche scan and the front matter is close to unreadable. The body pages are usable. It is listed separately because re-OCR would not improve it — the underlying scan is the limit.

OCR quality caveat: tesseract handles running prose well and mathematics badly. Every OCR file carries a header saying so. Do not lift a formula out of one without checking it against the page image.

---

## 2. Four things to fix

### #33 — Wrong document

> Cohen J. A coefficient of agreement for nominal scales. Educ Psychol Meas. 1960;20(1):37–46.

WRONG ITEM. The archive is a single page: the Citation Classic commentary Cohen wrote ABOUT the 1960 paper (Current Contents), not the paper itself. It carries the header 'Educ. Psychol. Meas. 20:37-46, 1960' which is what makes it look right. The actual 10-page article is still needed.

### #30 — Duplicate file

> Székely GJ, Rizzo ML, Bakirov NK. Measuring and testing dependence by correlation of distances. Ann Stat. 2007;35(6):2769–94.

Ann Statist 2007;35(6):2769–2794 confirmed. NOTE: a byte-different but textually identical second copy of this same paper is in the folder under the misleading name Rgbp_An_R_tions_.pdf — delete it.

### #29 — Wrong authorship

> Tak H, Kelly J, Morris C. Rgbp: an R package for Gaussian, Poisson, and binomial random effects models with frequency coverage evaluations. J Stat Softw. 2017;78(5):1–33. doi:10.18637/jss.v078.i05

The old entry's authorship was wrong. Actual authors are Hyungsuk Tak, Joseph Kelly and Carl Morris; the venue is Journal of Statistical Software 78(5), June 2017. 'Sedransk' does not appear.

### #56 — Wrong page range

> Ruscio J. Constructing confidence intervals for Spearman's rank correlation with ordinal data: a simulation study comparing analytic and bootstrap methods. J Mod Appl Stat Methods. 2008;7(2):416–34. — head-to-head of F, CC and BW.

PAGE RANGE CORRECTED. The article's own running head reads 'November 2008, Vol. 7, No. 2, 416-434'; the entry said 417–36. DigitalCommons indexes it as Volume 7, Issue 2, Article 7.

### #12 — Placeholder resolved (and since fully confirmed)

> Gilbert JB, Miratrix LW. Multilevel metamodels: enhancing inference, interpretability, and generalizability in Monte Carlo simulation studies. arXiv:2401.07294v4 [stat.ME]. 2025 Apr 9.

Placeholder resolved. Authors are Gilbert & Miratrix (Harvard GSE). The artefact is the arXiv preprint; the Multivariate Behavioral Research placement asserted in the old entry is NOT supported by the artefact — confirm the journal version separately before citing it as published.

---

## 3. Correct work, different version

These are the right papers, but the artefact is not the version the citation points at. That matters the moment a page number or equation number is quoted.

| ref | cited as | what is actually in the folder |
|---|---|---|
| #3 | Stat Med 2025;44(1–2):e10303 | arXiv:2405.12622v1, 21 May 2024 |
| #19 | Metron 1921;1:3–32 | Collected Papers reprint, reprint pagination 205–235, 1950 author's note prepended |
| ~~#22~~ | Technometrics 1982;24(4):295–300 | **RESOLVED 2026-08-14** — the genuine journal PDF is now held. |
| #50 | Stat Med 2011;30(10):1105–17 | NIH-PA author manuscript from PMC, not the typeset article |
| #57 | Birkhäuser chapter, 1997 | NC State Mimeo Series 2288, September 1996 preprint |
| #13 | Stat Sci 2001;16(2):101–33 | main article only, pp. 101–117; discussion not included |

---

## 4. Still missing

**Reference 5 is no longer missing — it never existed as cited.** See §7.

| ref | citation | note |
|---|---|---|
| #18 | Bradley JV. Robustness? Br J Math Stat Psychol. 1978;31(2):144–52.… | Source of the liberal/stringent coverage bands used in the certification framework. |
| #33 | Cohen J. A coefficient of agreement for nominal scales. Educ Psychol Meas. 1960;20(1):37–46.… | The folder holds the Citation Classic commentary instead — see §2. |
| #40 | Cramér H. Mathematical Methods of Statistics. Princeton (NJ): Princeton University Press; 1946.… | A book. Unlikely ever to arrive as a PDF; cite from the monograph. |
| #46 | Olsson U. Maximum likelihood estimation of the polychoric correlation coefficient. Psychometrik… | Distinct from #47. #47 (polyserial) is held; this one (polychoric) is not. |

Entries **#6, #7** (GitHub repositories) and **#26, #27, #28** (NIST StRD, rOpenSci standards, R Validation Hub) are not papers and were never expected as files.

---

## 5. Full accounting — all 59 references

| # | in hand | text | citation | file |
|---|---|---|---|---|
| 1 | yes | text | Gorodkin J. Comparing two K-category assignments by a K-category correlation coefficient. Comput Biol … | `Comparing_two_Kcategory_assignments_by_a_Kcategory_correlation_coefficient.pdf` |
| 2 | yes | text | Grandini M, Bagli E, Visani G. Metrics for multi-class classification: an overview. arXiv:2008.05756 [… | `METRICS_FOR_MULTICLASS_CLASSIFICATION_AN_OVERVIEW.pdf` |
| 3 | variant | text | Itaya Y, Tamura J, Hayashi K, Yamamoto K. Asymptotic properties of Matthews correlation coefficient. S… | `Asymptotic_Properties_of_Matthews_Correlation_Coefficient.pdf` |
| 4 | yes | text | Tamura J, Itaya Y, Hayashi K, Yamamoto K. Statistical inference of the Matthews correlation coefficien… | `Statistical_Inference_of_the_Matthews_Correlation_COefficient_for_Multiclass_Classification.pdf` |
| 5 | corrected | text | Hawkins DL. Using U statistics to derive the asymptotic distribution of Fisher's Z statistic. Am Stat. 1989;43(4):235-7. | `Using_U_Statistics_to_Derive_the_Asymptotic_Distribution_of_Fishers_Z_Statistic.pdf` |
| 6 | n/a — repo/web | — | Itaya Y. MCC [software repository]. GitHub. |  |
| 7 | n/a — repo/web | — | Tamura J. tamuraj [software repositories]. GitHub. |  |
| 8 | yes | text | Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. Stat Med. … | `Using_simulation_studies_to_evaluate_statistical_methods.pdf` |
| 9 | yes | text | Burton A, Altman DG, Royston P, Holder RL. The design of simulation studies in medical statistics. Sta… | `The_design_of_simulation_studies_in_medical_statistics.pdf` |
| 10 | yes | text | Skrondal A. Design and analysis of Monte Carlo experiments: attacking the conventional wisdom. Multiva… | `Design_and_Analysis_of_Monte_Carlo_Experiments_Attacking_the_Conventional_Wisdom.pdf` |
| 11 | yes | text | Chalmers RP, Adkins MC. Writing effective and reliable Monte Carlo simulations with the SimDesign pack… | `Writing_effective_and_reliable_Monte_Carlo_simulations_with_the_simDesign_package.pdf` |
| 12 | yes | text | Gilbert JB, Miratrix LW. Multilevel metamodels: enhancing inference, interpretability, and generalizab… | `Multilevel_Metamodels_Enhancing_Inference_Interpretability_and_Generalizability_in_Monte_Carlo_Simulation_Studies.pdf` |
| 13 | yes | OCR | Brown LD, Cai TT, DasGupta A. Interval estimation for a binomial proportion. Stat Sci. 2001;16(2):101–… | `Interval_Estimation_for_a_Binomial_Proportion.pdf` |
| 14 | yes | text | Wilson EB. Probable inference, the law of succession, and statistical inference. J Am Stat Assoc. 1927… | `Probable_Inference_the_Law_of_Succession_and_Statistical_Inference.pdf` |
| 15 | yes | text | Clopper CJ, Pearson ES. The use of confidence or fiducial limits illustrated in the case of the binomi… | `The_Use_of_Confidence_or_Fiducial_Limits_Illustrated_in_the_case_of_the_Binomial.pdf` |
| 16 | yes | OCR | Agresti A, Coull BA. Approximate is better than "exact" for interval estimation of binomial proportion… | `Approximate_is_Better_than_Exact_for_Interval_Estimation_of_Binomial_Proportions.pdf` |
| 17 | yes | text | Newcombe RG. Two-sided confidence intervals for the single proportion: comparison of seven methods. St… | `Two_sided_confidence_intervals_for_the_single_proportion_comparison_of_seven.pdf` |
| 18 | no | — | Bradley JV. Robustness? Br J Math Stat Psychol. 1978;31(2):144–52. |  |
| 19 | variant | OCR | Fisher RA. On the "probable error" of a coefficient of correlation deduced from a small sample. Metron… | `On_the_Probable_Error_of_a_Coefficient_of_Correlation_Deduced_from_a_Small_Sample.pdf` |
| 20 | yes | text | Zou GY. Toward using confidence intervals to compare correlations. Psychol Methods. 2007;12(4):399–413. | `Toward_Using_Confidence_Intervals_to_Compare_Correlations.pdf` |
| 21 | yes | text | Bonett DG, Wright TA. Sample size requirements for estimating Pearson, Kendall and Spearman correlatio… | `Sample_size_requirements_for_Pearson_Kendall_and_Spearman_correlations.pdf` |
| 22 | yes | text | Berger RL. Multiparameter hypothesis testing and acceptance sampling. Technometrics. 1982;24(4):295–300. | `Multiparameter_Hypothesis_Testing_and_Acceptance_Sampling.pdf` |
| 23 | yes | text | Berger RL, Hsu JC. Bioequivalence trials, intersection-union tests and equivalence confidence sets (wi… | `Bioequivalence_Trials_Intersection_Union_Tests_and_Equivalence_Confidence_Sets.pdf` |
| 24 | yes | text | Schuirmann DJ. A comparison of the two one-sided tests procedure and the power approach for assessing … | `A_comparisbility.pdf` |
| 25 | yes | text | Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to mu… | `Controlliung_the_False_Discovery_Ratea_Practical_and_Powerful_Approach_to_Multiple_Testing.pdf` |
| 26 | n/a — repo/web | — | National Institute of Standards and Technology. Statistical Reference Datasets (StRD). |  |
| 27 | n/a — repo/web | — | rOpenSci. Statistical software standards. |  |
| 28 | n/a — repo/web | — | R Validation Hub. A risk-based approach for assessing R package accuracy within a validated infrastruc… |  |
| 29 | corrected | text | Tak H, Kelly J, Morris C. Rgbp: an R package for Gaussian, Poisson, and binomial random effects models… | `Rgbp_An_R_Package_for_Gaussian_Poisson_and_Binomial_Random_Effects_Models_with_Frequency_Coverage_Evaluations_.pdf` |
| 30 | yes | text | Székely GJ, Rizzo ML, Bakirov NK. Measuring and testing dependence by correlation of distances. Ann St… | `Measuring_andd_Testing_Dependence_by_Correlation_of_Distances.pdf` |
| 31 | yes | text | Székely GJ, Rizzo ML. Brownian distance covariance. Ann Appl Stat. 2009;3(4):1236–65. | `Brownian_distance_covariance.pdf` |
| 32 | yes | OCR | Hoeffding W. A non-parametric test of independence. Ann Math Stat. 1948;19(4):546–57. | `A_NonParamtric_Test_of_Independence.pdf` |
| 33 | **wrong item** | scan | Cohen J. A coefficient of agreement for nominal scales. Educ Psychol Meas. 1960;20(1):37–46. | `A_Coefficient_of_Agreement_for_Nominal_Scales.pdf` |
| 34 | yes | text | Cohen J. Weighted kappa: nominal scale agreement with provision for scaled disagreement or partial cre… | `WEighted_Kappa_Nominal_Scale_Agreement_with_Provision_for_Scaled_Disagreement_or_Partial_Credit.pdf` |
| 35 | yes | text | Fleiss JL, Cohen J, Everitt BS. Large sample standard errors of kappa and weighted kappa. Psychol Bull… | `Large_Sample_Standard_Errors_of_Kappa_and_Weighted_Kappa.pdf` |
| 36 | yes | text | Landis JR, Koch GG. The measurement of observer agreement for categorical data. Biometrics. 1977;33(1)… | `The_MEasurement_of_Oberserver_Agreement_for_Categorical_Data.pdf` |
| 37 | yes | text | Shrout PE, Fleiss JL. Intraclass correlations: uses in assessing rater reliability. Psychol Bull. 1979… | `Intraclass_Correlation__Uses_in_Assessing_Rater_Reliability.pdf` |
| 38 | yes | text | McGraw KO, Wong SP. Forming inferences about some intraclass correlation coefficients. Psychol Methods… | `Forming_Inferences_About_Some_Intraclass_Correlation_Coefficients.pdf` |
| 39 | yes | text | Lin LI. A concordance correlation coefficient to evaluate reproducibility. Biometrics. 1989;45(1):255–… | `A_Concordance_Correlation_Coefficient_to_Evaluate_Reproducibility.pdf` |
| 40 | no | — | Cramér H. Mathematical Methods of Statistics. Princeton (NJ): Princeton University Press; 1946. |  |
| 41 | yes | text | Goodman LA, Kruskal WH. Measures of association for cross classifications. J Am Stat Assoc. 1954;49(26… | `Measures_of_Association_for_Cross_Classifications.pdf` |
| 42 | yes | text | Somers RH. A new asymmetric measure of association for ordinal variables. Am Sociol Rev. 1962;27(6):79… | `A_New_Asymmetric_Measure_of_Association_for_Ordinal_Variables.pdf` |
| 43 | yes | text | Kendall MG. A new measure of rank correlation. Biometrika. 1938;30(1–2):81–93. | `A_New_Measure_of_Rank_Correlation.pdf` |
| 44 | yes | OCR | Blomqvist N. On a measure of dependence between two random variables. Ann Math Stat. 1950;21(4):593–600. | `On_a_measure_of_dependence_between_two_random_variables.pdf` |
| 45 | yes | text | Cochran WG. Some methods for strengthening the common χ² tests. Biometrics. 1954;10(4):417–51. | `Some_methods_for_strengthening_the_common_Chisq_tests.pdf` |
| 46 | no | — | Olsson U. Maximum likelihood estimation of the polychoric correlation coefficient. Psychometrika. 1979… |  |
| 47 | yes | text | Olsson U, Drasgow F, Dorans NJ. The polyserial correlation coefficient. Psychometrika. 1982;47(3):337–… | `The_Polyserial_Correlation_Coefficient.pdf` |
| 48 | yes | text | DeLong ER, DeLong DM, Clarke-Pearson DL. Comparing the areas under two or more correlated ROC curves: … | `Comparing_the_Areas_under_Two_or_More_Correlated_Receiver_Operating_Characteristic_Curves_A_Nonparametric_Approach.pdf` |
| 49 | yes | text | Harrell FE Jr, Lee KL, Mark DB. Multivariable prognostic models. Stat Med. 1996;15(4):361–87. | `MULTIVARIAERRORS.pdf` |
| 50 | yes | text | Uno H, Cai T, Pencina MJ, D'Agostino RB, Wei LJ. On the C-statistics for evaluating overall adequacy o… | `On_the_Cstatistics_for_Evaluating_Overall_Adequacy_of_Risk_Prediction_Procedures_with_Censored_Survival_Data.pdf` |
| 51 | yes | text | Haldane JBS. The estimation and significance of the logarithm of a ratio of frequencies. Ann Hum Genet… | `The_estimation_and_significance_of_the_logarithm_of_a_ratio_of_frequencies.pdf` |
| 52 | yes | text | Anscombe FJ. On estimating binomial response relations. Biometrika. 1956;43(3–4):461–4. | `On_estimating_binomial_response_relations.pdf` |
| 53 | yes | text | Fieller EC, Hartley HO, Pearson ES. Tests for rank correlation coefficients. I. Biometrika. 1957;44(3–… | `Tests_for_Rank_Correlation_COefficients_I.pdf` |
| 54 | yes | text | Fieller EC, Pearson ES. Tests for rank correlation coefficients. II. Biometrika. 1961;48(1–2):29–40. | `Tests_for_Rank_Correlation_Coefficients_II.pdf` |
| 55 | yes | OCR | Caruso JC, Cliff N. Empirical size, coverage, and power of confidence intervals for Spearman's rho. Ed… | `Emperical_Size_Coverage_and_Power_of_Confidence_Intervals_for_Spearmans_Rho.pdf` |
| 56 | corrected | text | Ruscio J. Constructing confidence intervals for Spearman's rank correlation with ordinal data: a simul… | `Constructing_Confidence_Intervals_for_Spearman_s_Rank_Correlation.pdf` |
| 57 | variant | text | Berger RL. Likelihood ratio tests and intersection-union tests. In: Panchapakesan S, Balakrishnan N, e… | `Likelihood_Ratio_Tests_and_IntersectionUnion_Tests.pdf` |
| 58 | yes | text | Woods CM. Confidence intervals for gamma-family measures of ordinal association. Psychol Methods. 2007… | `Confidence_Intervals_for_GammaFamily_Measures_of_Ordinal_Association.pdf` |
| 59 | yes | text | David FN, Mallows CL. The variance of Spearman's rho in normal samples. Biometrika. 1961;48(1–2):19–28. | `The_variance_of_Spearmans_rho_in_normal_samples.pdf` |

---

## 6. Housekeeping suggestions

- Delete `Rgbp_An_R_tions_.pdf` — it is a second copy of Székely, Rizzo & Bakirov 2007 under a name that says otherwise. The name has already misled the tracker once.
- Rename for legibility: `A_comparisbility.pdf` → Schuirmann 1987; `MULTIVARIAERRORS.pdf` → Harrell 1996.
- Fix typos in `The_MEasurement_of_Oberserver_...`, `Emperical_Size_Coverage_...`, `A_NonParamtric_Test_of_Independence.pdf`, `Controlliung_the_False_Discovery_...`.
- `Multiparameter_Hypothesis_Testing_and_Acceptance_Sampling.pdf` page 1 carries a third-party advertising banner and URL stamped down the right margin by whichever aggregator served the scan. It is not part of the document and not a source. Worth replacing that copy with the Technometrics article if USC has access.
- Woods 2007 (#58) carries a publisher's correction notice dated 11 Feb 2008 on its last page. Read it before using any standard error from that paper.

---

## 7. Reference 5 was a confabulated citation

Recorded here because it changes what §4 says, and because the identification is
evidential rather than inferred.

The entry read:

> Hawkins DM. A U-statistic approach to multivariate cluster analysis.
> In: Fisher NI, editor. *Statistics and Computing*. Berlin: Springer; 1989.

No such work exists. The sole provenance is a comment in `Single case.R` in
`github.com/yukiitaya/MCC` — *"method following the U-statistic theory proposed by
Hawkins (1989)"* — which gives a surname and a year and nothing else. The title
belongs to the subject area of **D.M.** Hawkins, a different statistician; "Fisher
NI (ed.)" appears to be a corruption of *Fisher's Z*; and *Statistics and Computing*
is a Springer journal founded in 1991.

The true source is **Hawkins DL. Using U statistics to derive the asymptotic
distribution of Fisher's Z statistic. Am Stat. 1989;43(4):235-7**, now held as a
genuine PDF. Itaya's `var_U` line is eq. (3.1) of that paper term for term:

```r
var_U <- 1/(4*(1-MCC^2)^2) *
         ((m40 + 2*m22 + m04)*MCC^2 - 4*(m31 + m13)*MCC + 4*m22) / n[j]
```

`R/00_corrInfer_package.R` still carries the wrong author initials and the invented
title. That fix is logged in `HANDOFF_SUPPLEMENT_bibliography_20260814.md` §1.

**The lesson, since this is the audit trail for every `[V]` in the bibliography:**
confidence in a citation should track the provenance of its *least* supported field,
not its most. Five fields of plausible detail were built on two fields of evidence,
and the result looked better sourced than the bare comment it came from.

---

## 8. What this report is for

`corrInfer_bibliography.md` asserts that 54 of 59 entries are verified. This document
is the evidence behind that assertion: which artefact backs which entry, whether it
carried a text layer, and what was wrong with it. Without it, the `[V]` marks are an
unsupported claim.

Equation-level follow-through is tracked separately in `docs/reference_equations.md`.
