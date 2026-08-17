# corrInfer — Bibliography

**Format:** NLM (National Library of Medicine) citation style.
**Compiled:** 2026-07-30 · **Audited against retrieved sources:** 2026-08-13

**Verification key**

- **[V]** — bibliographic details confirmed against a source retrieved in this session.
- **[U]** — cited from working knowledge; volume/issue/page details **not yet
  confirmed** and must be checked before use in a manuscript. Confirming these is part
  of Stage 0.

On 2026-08-13 every entry below was checked against a retrieved copy of the work itself
rather than against working knowledge. Where the copy obtained is a preprint, technical
report, author manuscript or partial reprint rather than the version of record, the entry
carries an italic note saying so — the citation still points at the version of record, but
page and equation numbers taken from the retrieved copy will not match it.

Section 6 lists candidate sources of *certified reference values* for Stage 0
(analytic verification with zero Monte Carlo). Entries there are the works expected to
carry a hand-computable worked example; whether each actually supplies usable numbers
is itself a Stage 0 finding, recorded in `stage0_report.tsv`.

---

## 1. Project foundation — MCC theory and inference

1. Gorodkin J. Comparing two K-category assignments by a K-category correlation coefficient. Comput Biol Chem. 2004;28(5–6):367–74. **[V]**

2. Grandini M, Bagli E, Visani G. Metrics for multi-class classification: an overview. arXiv:2008.05756 [stat.ML]. 2020. **[V]**

3. Itaya Y, Tamura J, Hayashi K, Yamamoto K. Asymptotic properties of Matthews correlation coefficient. Stat Med. 2025;44(1–2):e10303. **[V]**

4. Tamura J, Itaya Y, Hayashi K, Yamamoto K. Statistical inference of the Matthews correlation coefficient for multiclass classification. arXiv:2503.06450 [stat.ME]. 2025 Mar 9. **[V]**

5. Hawkins DM. A U-statistic approach to multivariate cluster analysis. In: Fisher NI, editor. Statistics and Computing. Berlin: Springer; 1989. **[U]**

**Reference implementations**

6. Itaya Y. MCC [software repository]. GitHub. Available from: https://github.com/yukiitaya/MCC

7. Tamura J. tamuraj [software repositories]. GitHub. Available from: https://github.com/tamuraj

---

## 2. Simulation study design, reporting, and analysis

8. Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. Stat Med. 2019;38(11):2074–102. **[V]**
   *Source of the ADEMP framework (Aims, Data-generating mechanisms, Estimands, Methods, Performance measures) and the requirement to report Monte Carlo standard error alongside every performance measure.*

9. Burton A, Altman DG, Royston P, Holder RL. The design of simulation studies in medical statistics. Stat Med. 2006;25(24):4279–92. **[V]**

10. Skrondal A. Design and analysis of Monte Carlo experiments: attacking the conventional wisdom. Multivariate Behav Res. 2000;35(2):137–67. **[V]**
    *Formalizes treating a simulation study as a designed experiment and fitting a metamodel to the performance measures.*

11. Chalmers RP, Adkins MC. Writing effective and reliable Monte Carlo simulations with the SimDesign package. Quant Method Psychol. 2020;16(4):248–80. **[V]**

12. Gilbert JB, Miratrix LW. Multilevel metamodels: enhancing inference, interpretability, and generalizability in Monte Carlo simulation studies. arXiv:2401.07294 [stat.ME]. 2025 Apr 9. **[V]**
   *Retrieved copy is the arXiv preprint. The Multivariate Behavioral Research placement previously assumed here is not supported by the artefact and must be confirmed before citing as published.*

---

## 3. Interval estimation and coverage probability

13. Brown LD, Cai TT, DasGupta A. Interval estimation for a binomial proportion. Stat Sci. 2001;16(2):101–33. **[V]**
   *Retrieved copy is the main article (pp. 101–117); the discussion and rejoinder that carry the cited range to p.133 are not included.*
    *Establishes that Wald-interval coverage for a binomial proportion is erratic and persistently poor, that the oscillation arises from the lattice structure of the binomial rather than from small n alone, and that Wilson/Jeffreys/Agresti–Coull are preferred. Directly relevant twice over: to the discreteness-induced non-monotonicity expected in contingency-table measures, and to the choice of interval placed around the coverage proportion itself.*

14. Wilson EB. Probable inference, the law of succession, and statistical inference. J Am Stat Assoc. 1927;22(158):209–12. **[V]**

15. Clopper CJ, Pearson ES. The use of confidence or fiducial limits illustrated in the case of the binomial. Biometrika. 1934;26(4):404–13. **[V]**

16. Agresti A, Coull BA. Approximate is better than "exact" for interval estimation of binomial proportions. Am Stat. 1998;52(2):119–26. **[V]**

17. Newcombe RG. Two-sided confidence intervals for the single proportion: comparison of seven methods. Stat Med. 1998;17(8):857–72. **[V]**

18. Bradley JV. Robustness? Br J Math Stat Psychol. 1978;31(2):144–52. **[U]**
    *Origin of the liberal robustness criterion (nominal 0.95 coverage acceptable within 0.925–0.975).*

19. Fisher RA. On the "probable error" of a coefficient of correlation deduced from a small sample. Metron. 1921;1:3–32. **[V]**

20. Zou GY. Toward using confidence intervals to compare correlations. Psychol Methods. 2007;12(4):399–413. **[V]**

21. Bonett DG, Wright TA. Sample size requirements for estimating Pearson, Kendall and Spearman correlations. Psychometrika. 2000;65(1):23–8. **[V]**

---

## 4. Equivalence testing and multiplicity

22. Berger RL. Multiparameter hypothesis testing and acceptance sampling. Technometrics. 1982;24(4):295–300. doi:10.2307/1267823 **[V]**
   *Retrieved copy is the antecedent FSU technical report (M555 / AD-A091 607, July 1980), not the journal article; pagination differs.*
    *Foundational treatment of the intersection–union test: test each component individually and accept only if every component passes. Establishes that the procedure attains exactly a prespecified consumer's risk. This is the basis for certifying a validity region without multiplicity correction.*

23. Berger RL, Hsu JC. Bioequivalence trials, intersection-union tests and equivalence confidence sets (with discussion). Stat Sci. 1996;11(4):283–319. **[V]**

24. Schuirmann DJ. A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability. J Pharmacokinet Biopharm. 1987;15(6):657–80. doi:10.1007/BF01068419. PMID: 3450848 **[V]**
    *Canonical TOST reference; the two-component intersection–union test used here for per-cell certification.*

25. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B. 1995;57(1):289–300. **[V]**

---

## 5. Statistical software validation practice

26. National Institute of Standards and Technology. Statistical Reference Datasets (StRD) [Internet]. Gaithersburg (MD): NIST. Available from: https://www.itl.nist.gov/div898/strd/ **[V]**
    *58 datasets with certified values for assessing the numerical accuracy of statistical software. The model for Stage 0.*

27. rOpenSci. Statistical software standards [Internet]. Available from: https://stats-devguide.ropensci.org/ **[V]**
    *Requires that tests use standard datasets with known properties where practicable.*

28. R Validation Hub. A risk-based approach for assessing R package accuracy within a validated infrastructure [Internet]. Available from: https://www.pharmar.org/ **[V]**

29. Tak H, Kelly J, Morris C. Rgbp: an R package for Gaussian, Poisson, and binomial random effects models with frequency coverage evaluations. J Stat Softw. 2017;78(5):1–33. doi:10.18637/jss.v078.i05 **[V]**
   *Previously entered under the wrong authorship; corrected against the article.*
    *Notable as a package that ships a user-facing option to generate synthetic datasets and check whether its interval estimates meet their nominal confidence level.*

---

## 6. Dependence measures — `dcor` and `hoeffding_D`

30. Székely GJ, Rizzo ML, Bakirov NK. Measuring and testing dependence by correlation of distances. Ann Stat. 2007;35(6):2769–94. **[V]**
    *Source of the null limiting distribution of the distance covariance statistic — a quadratic form in Gaussians, not normal. Directly implicated in the observed `dcor` coverage collapse at truth = 0, where the estimand also sits on the boundary of its parameter space.*

31. Székely GJ, Rizzo ML. Brownian distance covariance. Ann Appl Stat. 2009;3(4):1236–65. doi:10.1214/09-AOAS312 **[V]**
    *Includes a results section for the bivariate normal distribution — the closed-form truth needed for a ρ ladder.*

32. Hoeffding W. A non-parametric test of independence. Ann Math Stat. 1948;19(4):546–57. **[V]**

---

## 7. Stage 0 candidate sources of certified reference values

Works expected to supply hand-computable worked examples for point estimates and
standard errors. Each entry's actual usability is a Stage 0 finding.

**Agreement and reliability**

33. Cohen J. A coefficient of agreement for nominal scales. Educ Psychol Meas. 1960;20(1):37–46. **[U]**
   *Not yet retrieved. The copy obtained is the Citation Classic commentary on this paper, not the paper; it carries the same volume and page header, which is what made the substitution hard to see.*
34. Cohen J. Weighted kappa: nominal scale agreement with provision for scaled disagreement or partial credit. Psychol Bull. 1968;70(4):213–20. **[V]**
35. Fleiss JL, Cohen J, Everitt BS. Large sample standard errors of kappa and weighted kappa. Psychol Bull. 1969;72(5):323–7. **[V]**
36. Landis JR, Koch GG. The measurement of observer agreement for categorical data. Biometrics. 1977;33(1):159–74. **[V]**
37. Shrout PE, Fleiss JL. Intraclass correlations: uses in assessing rater reliability. Psychol Bull. 1979;86(2):420–8. **[V]** — *the six ICC forms; Table 1 is the standard worked example.*
38. McGraw KO, Wong SP. Forming inferences about some intraclass correlation coefficients. Psychol Methods. 1996;1(1):30–46. **[V]**
39. Lin LI. A concordance correlation coefficient to evaluate reproducibility. Biometrics. 1989;45(1):255–68. **[V]**

**Categorical and ordinal association**

40. Cramér H. Mathematical Methods of Statistics. Princeton (NJ): Princeton University Press; 1946. **[U]**
41. Goodman LA, Kruskal WH. Measures of association for cross classifications. J Am Stat Assoc. 1954;49(268):732–64. **[V]**
42. Somers RH. A new asymmetric measure of association for ordinal variables. Am Sociol Rev. 1962;27(6):799–811. **[V]**
43. Kendall MG. A new measure of rank correlation. Biometrika. 1938;30(1–2):81–93. **[V]**
44. Blomqvist N. On a measure of dependence between two random variables. Ann Math Stat. 1950;21(4):593–600. **[V]**
45. Cochran WG. Some methods for strengthening the common χ² tests. Biometrics. 1954;10(4):417–51. **[V]** — *origin of the minimum-expected-cell-count rule; the analogue of the n·p_min scaling variable derived for `mcc_maM`.*

**Latent-correlation measures**

46. Olsson U. Maximum likelihood estimation of the polychoric correlation coefficient. Psychometrika. 1979;44(4):443–60. **[U]**
47. Olsson U, Drasgow F, Dorans NJ. The polyserial correlation coefficient. Psychometrika. 1982;47(3):337–47. **[V]**

**Discrimination and survival**

48. DeLong ER, DeLong DM, Clarke-Pearson DL. Comparing the areas under two or more correlated receiver operating characteristic curves: a nonparametric approach. Biometrics. 1988;44(3):837–45. **[V]**
49. Harrell FE Jr, Lee KL, Mark DB. Multivariable prognostic models: issues in developing models, evaluating assumptions and adequacy, and measuring and reducing errors. Stat Med. 1996;15(4):361–87. **[V]**
50. Uno H, Cai T, Pencina MJ, D'Agostino RB, Wei LJ. On the C-statistics for evaluating overall adequacy of risk prediction procedures with censored survival data. Stat Med. 2011;30(10):1105–17. **[V]**

**Sparse-table corrections**

51. Haldane JBS. The estimation and significance of the logarithm of a ratio of frequencies. Ann Hum Genet. 1956;20(4):309–11. **[V]**
52. Anscombe FJ. On estimating binomial response relations. Biometrika. 1956;43(3–4):461–4. **[V]** — *together, the +0.5 continuity correction offered as a `method` variant for degenerate one-vs-rest tables in `mcc_maM`.*

---

## 8. Spearman and gamma-family interval construction

Added 2026-08-13. These seven were retrieved during the Spearman variance review and are
the primary sources behind `REPORT_spearman_variance_literature_20260813.md`.

53. Fieller EC, Hartley HO, Pearson ES. Tests for rank correlation coefficients. I. Biometrika. 1957;44(3–4):470–81. **[V]**
   *Source of the 1.06/(n−3) Spearman variance.*

54. Fieller EC, Pearson ES. Tests for rank correlation coefficients. II. Biometrika. 1961;48(1–2):29–40. **[V]**
   *Part II; cited jointly with Part I for the Spearman SE.*

55. Caruso JC, Cliff N. Empirical size, coverage, and power of confidence intervals for Spearman's rho. Educ Psychol Meas. 1997;57(4):637–54. **[V]**
   *The CC variance estimate. Both authors at USC.*

56. Ruscio J. Constructing confidence intervals for Spearman's rank correlation with ordinal data: a simulation study comparing analytic and bootstrap methods. J Mod Appl Stat Methods. 2008;7(2):416–34. **[V]**
   *Head-to-head of F, CC and BW. Page range corrected from 417–36 against the article's running head.*

57. Berger RL. Likelihood ratio tests and intersection-union tests. In: Panchapakesan S, Balakrishnan N, editors. Advances in Statistical Decision Theory and Applications. Boston: Birkhäuser; 1997. **[V]**
   *Freely available exposition of the IUT result behind #22. Retrieved copy is the NC State
   Mimeo Series 2288 preprint (Sept 1996), not the published chapter; pagination differs.*

58. Woods CM. Confidence intervals for gamma-family measures of ordinal association. Psychol Methods. 2007;12(2):185–204. **[V]**
   *Recommends the t quantile for Spearman CIs; cited by Ruscio. Carries a publisher's
   correction dated 2008-02-11 on its final page — read it before using any SE from this paper.*

59. David FN, Mallows CL. The variance of Spearman's rho in normal samples. Biometrika. 1961;48(1–2):19–28. **[V]**
   *The exact non-null variance; Caruso and Cliff call the formula "about a third of a page".*

---

## Notes on use

- The **[V]** entries in sections 4–6 are the load-bearing methodological citations for
  the redesign: Berger (22) for region certification without multiplicity correction,
  Schuirmann (24) for per-cell TOST, Brown–Cai–DasGupta (13) for the interval placed
  around the coverage proportion, and Székely–Rizzo–Bakirov (30) for the boundary
  behaviour of `dcor` at independence.
- Section 7 is deliberately over-inclusive. A measure with no usable published
  reference value is not a failure of Stage 0 — it is a finding, and routes that
  measure to the high-precision pilot path in the truth registry instead.
- Entries 12 and 29 were incomplete and are now resolved against retrieved copies; entry 29's
  authorship had been wrong, not merely absent.
- Five works remain unretrieved: 5 (Hawkins), 18 (Bradley), 33 (Cohen 1960), 40 (Cramér) and
  46 (Olsson polychoric). Of these, 18 is the one with live methodological weight — it is the
  source of the liberal and stringent coverage bands. Note that 46 (polychoric) is a different
  paper from 47 (polyserial), which is held.
- Scanned copies of several of these works exist outside the repo. They stay outside it: they
  are verbatim reproductions of copyrighted articles and `corrInfer` is public. Mathematical
  content transcribed from them into our own notation is a separate matter and may be committed.
