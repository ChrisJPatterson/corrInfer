# corrInfer — Bibliography

**Format:** NLM (National Library of Medicine) citation style.
**Compiled:** 2026-07-30

**Verification key**

- **[V]** — bibliographic details confirmed against a source retrieved in this session.
- **[U]** — cited from working knowledge; volume/issue/page details **not yet
  confirmed** and must be checked before use in a manuscript. Confirming these is part
  of Stage 0.

Section 6 lists candidate sources of *certified reference values* for Stage 0
(analytic verification with zero Monte Carlo). Entries there are the works expected to
carry a hand-computable worked example; whether each actually supplies usable numbers
is itself a Stage 0 finding, recorded in `stage0_report.tsv`.

---

## 1. Project foundation — MCC theory and inference

1. Gorodkin J. Comparing two K-category assignments by a K-category correlation coefficient. Comput Biol Chem. 2004;28(5–6):367–74. **[U]**

2. Grandini M, Bagli E, Visani G. Metrics for multi-class classification: an overview. arXiv:2008.05756 [stat.ML]. 2020. **[U]**

3. Itaya Y, Tamura J, Hayashi K, Yamamoto K. Asymptotic properties of Matthews correlation coefficient. Stat Med. 2025;44(1–2):e10303. **[U]**

4. Tamura J, Itaya Y, Hayashi K, Yamamoto K. Statistical inference of the Matthews correlation coefficient for multiclass classification. arXiv:2503.06450 [stat.ME]. 2025 Mar 9. **[U]**

5. Hawkins DM. A U-statistic approach to multivariate cluster analysis. In: Fisher NI, editor. Statistics and Computing. Berlin: Springer; 1989. **[U]**

**Reference implementations**

6. Itaya Y. MCC [software repository]. GitHub. Available from: https://github.com/yukiitaya/MCC

7. Tamura J. tamuraj [software repositories]. GitHub. Available from: https://github.com/tamuraj

---

## 2. Simulation study design, reporting, and analysis

8. Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. Stat Med. 2019;38(11):2074–102. **[U]**
   *Source of the ADEMP framework (Aims, Data-generating mechanisms, Estimands, Methods, Performance measures) and the requirement to report Monte Carlo standard error alongside every performance measure.*

9. Burton A, Altman DG, Royston P, Holder RL. The design of simulation studies in medical statistics. Stat Med. 2006;25(24):4279–92. **[U]**

10. Skrondal A. Design and analysis of Monte Carlo experiments: attacking the conventional wisdom. Multivariate Behav Res. 2000;35(2):137–67. **[U]**
    *Formalizes treating a simulation study as a designed experiment and fitting a metamodel to the performance measures.*

11. Chalmers RP, Adkins MC. Writing effective and reliable Monte Carlo simulations with the SimDesign package. Quant Method Psychol. 2020;16(4):248–80. **[U]**

12. [2025 methodological argument for multilevel metamodels over ANOVA in simulation-study analysis, Multivariate Behavioral Research.] **[U — full citation to be retrieved]**

---

## 3. Interval estimation and coverage probability

13. Brown LD, Cai TT, DasGupta A. Interval estimation for a binomial proportion. Stat Sci. 2001;16(2):101–33. **[U]**
    *Establishes that Wald-interval coverage for a binomial proportion is erratic and persistently poor, that the oscillation arises from the lattice structure of the binomial rather than from small n alone, and that Wilson/Jeffreys/Agresti–Coull are preferred. Directly relevant twice over: to the discreteness-induced non-monotonicity expected in contingency-table measures, and to the choice of interval placed around the coverage proportion itself.*

14. Wilson EB. Probable inference, the law of succession, and statistical inference. J Am Stat Assoc. 1927;22(158):209–12. **[U]**

15. Clopper CJ, Pearson ES. The use of confidence or fiducial limits illustrated in the case of the binomial. Biometrika. 1934;26(4):404–13. **[U]**

16. Agresti A, Coull BA. Approximate is better than "exact" for interval estimation of binomial proportions. Am Stat. 1998;52(2):119–26. **[U]**

17. Newcombe RG. Two-sided confidence intervals for the single proportion: comparison of seven methods. Stat Med. 1998;17(8):857–72. **[U]**

18. Bradley JV. Robustness? Br J Math Stat Psychol. 1978;31(2):144–52. **[U]**
    *Origin of the liberal robustness criterion (nominal 0.95 coverage acceptable within 0.925–0.975).*

19. Fisher RA. On the "probable error" of a coefficient of correlation deduced from a small sample. Metron. 1921;1:3–32. **[U]**

20. Zou GY. Toward using confidence intervals to compare correlations. Psychol Methods. 2007;12(4):399–413. **[U]**

21. Bonett DG, Wright TA. Sample size requirements for estimating Pearson, Kendall and Spearman correlations. Psychometrika. 2000;65(1):23–8. **[U]**

---

## 4. Equivalence testing and multiplicity

22. Berger RL. Multiparameter hypothesis testing and acceptance sampling. Technometrics. 1982;24(4):295–300. doi:10.2307/1267823 **[V]**
    *Foundational treatment of the intersection–union test: test each component individually and accept only if every component passes. Establishes that the procedure attains exactly a prespecified consumer's risk. This is the basis for certifying a validity region without multiplicity correction.*

23. Berger RL, Hsu JC. Bioequivalence trials, intersection-union tests and equivalence confidence sets (with discussion). Stat Sci. 1996;11(4):283–319. **[V]**

24. Schuirmann DJ. A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability. J Pharmacokinet Biopharm. 1987;15(6):657–80. doi:10.1007/BF01068419. PMID: 3450848 **[V]**
    *Canonical TOST reference; the two-component intersection–union test used here for per-cell certification.*

25. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B. 1995;57(1):289–300. **[U]**

---

## 5. Statistical software validation practice

26. National Institute of Standards and Technology. Statistical Reference Datasets (StRD) [Internet]. Gaithersburg (MD): NIST. Available from: https://www.itl.nist.gov/div898/strd/ **[V]**
    *58 datasets with certified values for assessing the numerical accuracy of statistical software. The model for Stage 0.*

27. rOpenSci. Statistical software standards [Internet]. Available from: https://stats-devguide.ropensci.org/ **[V]**
    *Requires that tests use standard datasets with known properties where practicable.*

28. R Validation Hub. A risk-based approach for assessing R package accuracy within a validated infrastructure [Internet]. Available from: https://www.pharmar.org/ **[V]**

29. Kelly JE, Sedransk N, et al. Rgbp: an R package for Gaussian, Poisson, and binomial random effects models with frequency method checks [software/article]. **[U — full citation to be retrieved]**
    *Notable as a package that ships a user-facing option to generate synthetic datasets and check whether its interval estimates meet their nominal confidence level.*

---

## 6. Dependence measures — `dcor` and `hoeffding_D`

30. Székely GJ, Rizzo ML, Bakirov NK. Measuring and testing dependence by correlation of distances. Ann Stat. 2007;35(6):2769–94. **[V]**
    *Source of the null limiting distribution of the distance covariance statistic — a quadratic form in Gaussians, not normal. Directly implicated in the observed `dcor` coverage collapse at truth = 0, where the estimand also sits on the boundary of its parameter space.*

31. Székely GJ, Rizzo ML. Brownian distance covariance. Ann Appl Stat. 2009;3(4):1236–65. doi:10.1214/09-AOAS312 **[V]**
    *Includes a results section for the bivariate normal distribution — the closed-form truth needed for a ρ ladder.*

32. Hoeffding W. A non-parametric test of independence. Ann Math Stat. 1948;19(4):546–57. **[U]**

---

## 7. Stage 0 candidate sources of certified reference values

Works expected to supply hand-computable worked examples for point estimates and
standard errors. Each entry's actual usability is a Stage 0 finding.

**Agreement and reliability**

33. Cohen J. A coefficient of agreement for nominal scales. Educ Psychol Meas. 1960;20(1):37–46. **[U]**
34. Cohen J. Weighted kappa: nominal scale agreement with provision for scaled disagreement or partial credit. Psychol Bull. 1968;70(4):213–20. **[U]**
35. Fleiss JL, Cohen J, Everitt BS. Large sample standard errors of kappa and weighted kappa. Psychol Bull. 1969;72(5):323–7. **[U]**
36. Landis JR, Koch GG. The measurement of observer agreement for categorical data. Biometrics. 1977;33(1):159–74. **[U]**
37. Shrout PE, Fleiss JL. Intraclass correlations: uses in assessing rater reliability. Psychol Bull. 1979;86(2):420–8. **[U]** — *the six ICC forms; Table 1 is the standard worked example.*
38. McGraw KO, Wong SP. Forming inferences about some intraclass correlation coefficients. Psychol Methods. 1996;1(1):30–46. **[U]**
39. Lin LI. A concordance correlation coefficient to evaluate reproducibility. Biometrics. 1989;45(1):255–68. **[U]**

**Categorical and ordinal association**

40. Cramér H. Mathematical Methods of Statistics. Princeton (NJ): Princeton University Press; 1946. **[U]**
41. Goodman LA, Kruskal WH. Measures of association for cross classifications. J Am Stat Assoc. 1954;49(268):732–64. **[U]**
42. Somers RH. A new asymmetric measure of association for ordinal variables. Am Sociol Rev. 1962;27(6):799–811. **[U]**
43. Kendall MG. A new measure of rank correlation. Biometrika. 1938;30(1–2):81–93. **[U]**
44. Blomqvist N. On a measure of dependence between two random variables. Ann Math Stat. 1950;21(4):593–600. **[U]**
45. Cochran WG. Some methods for strengthening the common χ² tests. Biometrics. 1954;10(4):417–51. **[U]** — *origin of the minimum-expected-cell-count rule; the analogue of the n·p_min scaling variable derived for `mcc_maM`.*

**Latent-correlation measures**

46. Olsson U. Maximum likelihood estimation of the polychoric correlation coefficient. Psychometrika. 1979;44(4):443–60. **[U]**
47. Olsson U, Drasgow F, Dorans NJ. The polyserial correlation coefficient. Psychometrika. 1982;47(3):337–47. **[U]**

**Discrimination and survival**

48. DeLong ER, DeLong DM, Clarke-Pearson DL. Comparing the areas under two or more correlated receiver operating characteristic curves: a nonparametric approach. Biometrics. 1988;44(3):837–45. **[U]**
49. Harrell FE Jr, Lee KL, Mark DB. Multivariable prognostic models: issues in developing models, evaluating assumptions and adequacy, and measuring and reducing errors. Stat Med. 1996;15(4):361–87. **[U]**
50. Uno H, Cai T, Pencina MJ, D'Agostino RB, Wei LJ. On the C-statistics for evaluating overall adequacy of risk prediction procedures with censored survival data. Stat Med. 2011;30(10):1105–17. **[U]**

**Sparse-table corrections**

51. Haldane JBS. The estimation and significance of the logarithm of a ratio of frequencies. Ann Hum Genet. 1956;20(4):309–11. **[U]**
52. Anscombe FJ. On estimating binomial response relations. Biometrika. 1956;43(3–4):461–4. **[U]** — *together, the +0.5 continuity correction offered as a `method` variant for degenerate one-vs-rest tables in `mcc_maM`.*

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
- Entries 12 and 29 are incomplete and flagged as such rather than guessed at.
