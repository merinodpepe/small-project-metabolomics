# Small Project — Statistical Learning: How Everything Works

2026-09-30 · @Pepe

## Overview

We build a reproducible R pipeline that separates healthy men and women using only their urine metabolites. We also find the metabolites that drive the difference and check them against the original study.

**Team:** Pepe Merino, Oscar Miguel, Yeray De Manuel, Ivan Rodriguez. **Course:** Introduction to Statistical Learning for Health (Prof. Santiago Marco, Universitat de Barcelona), Small Project on Computational Metabolomics. **Underlying study:** Fan S., Yeon A., Shahid M. et al. *Sex-associated differences in baseline urinary metabolites of healthy adults.* Sci Rep 8, 11883 (2018). [doi:10.1038/s41598-018-29592-3](https://doi.org/10.1038/s41598-018-29592-3)

| Deliverable | File | What it is |
| --- | --- | --- |
| Analysis script | `small_project_analysis.R` | The whole pipeline, one commented R script |
| Figures | `output/figures/*.png` | Every plot referenced in this document |
| Tables | `output/tables/*.csv` | Summary stats, univariate tests, VIPs, RFE path, final metrics |
| Plan and log | `PLAN.md` | Task checklist and progress log |
| Quick start | `README.md` | How to run it |
| This document | — | How everything works and what we found |

The R Markdown report lives in `Rmd_report/small_project_report.Rmd`. It does not repeat the pipeline: it loads `output/results.RData`, saved by `small_project_analysis.R`, and shows the corresponding code of the script in each section. It renders to HTML or PDF, with the same numbers as the script.

## Data and exploratory analysis

The dataset has 414 metabolites measured by GC-TOF-MS in 121 urine samples (61 women, 60 men), plus 12 pooled QC injections. Most metabolites are strongly right-skewed, so every model works on log10 data. One male sample (M60_052) is removed as an outlier.

### Where the data comes from

| File | Used for |
| --- | --- |
| `41598_2018_29592_MOESM3_ESM.xlsx` | Raw intensities. An 8-row header (sample label, sex) sits above a table of 414 metabolites × 133 injections. |
| `41598_2018_29592_MOESM2_ESM.xlsx` | The paper's own VIP, QC RSD, Mann-Whitney p and FDR per metabolite. Used only in the final comparison. |

The 414 metabolites split into 143 identified compounds (e.g. succinic acid) and 271 unknowns. We label the unknowns `BB<BinBase id>`. There are no missing values, and only 3 intensities are exactly zero.

### Pre-processing

1. **Zeros** are replaced by half the smallest positive value of that metabolite, so log10 is defined.
2. **mTIC normalisation**, as in the paper: each sample is divided by the summed intensity of its identified metabolites. This removes differences in overall urine concentration. It works sample by sample (the final rescaling by the average sum is one constant for everyone), so it does not leak information between training and test.
3. **log10 transform**, justified by the Gaussianity check below.
4. **Autoscaling** (mean 0, SD 1 per metabolite) happens *inside* every model fit, using only the training rows.

### Quality control

The median relative SD across the 12 pooled QC injections is 26.6% after mTIC normalisation (25.6% before; the paper reports 24.5%). Normalisation does not help the QC pools, and that is expected: they are aliquots of one mixture, so there is no dilution difference for mTIC to correct. Its benefit is on the biological samples. All 12 QC pools were run on the last acquisition day, so this RSD measures within-day noise only. 176 of the 414 metabolites exceed the common 30% acceptance limit. We keep them all, as the paper did, and let the model down-weight noisy features. In the PCA score plot the QC pools are tighter than the biological samples, but they sit off-centre rather than in the middle of the cloud, as a pooled mixture should. They were all injected on one day, and the batch section shows that acquisition day is a strong batch effect (`05_pca_scores_with_qc.png`).

### Is the data Gaussian?

We ran Shapiro-Wilk on each metabolite within each sex. A metabolite counts as normal only if p > 0.05 in both sexes.

| Scale | Normal in both sexes | Median \|skewness\| |
| --- | --- | --- |
| Raw | 10% | 2.05 |
| log10 | 22% | 0.67 |

The log transform cuts skewness by a factor of three and doubles the share of normal metabolites, but most still fail the test. That is why the univariate analysis uses the non-parametric Mann-Whitney U test, as the paper did (it reports 77% non-normal). See `03_skewness_raw_vs_log.png` and `03_example_distribution.png`.

### Outliers

We fit a PCA with 8 components (chosen by the broken-stick rule) and compute two distances for every sample:

- **Hotelling T²**: how extreme the sample is *inside* the model.
- **Q residual (SPE)**: how badly the model reconstructs it.

At the 99% limits, 4 samples exceed T² and 2 exceed Q. Only **M60_052** exceeds both, so it is the only one removed (`04_outlier_map.png`). The other flagged samples are extreme on one axis only and plausibly reflect real biological variation, so they stay.

### PCA

PC1 explains 17.4% of the variance and PC2 6.4%. Reaching 80% of the variance takes 41 PCs, and 90% takes 64. The broken-stick rule keeps 8 PCs. The variance is spread widely, which is typical for metabolomics.

Men and women overlap in the PC1–PC2 plane (`05_pca_scores_sex.png`), so sex is not the main source of variation. The PC most related to sex is PC6 (Mann-Whitney p = 0.0005). Separating the sexes therefore needs a supervised method, PLS-DA.

## Methodology

We lock away 25% of the samples as an external test set before any modelling. Every choice (number of latent variables, which metabolites to keep) is made on the other 75% by repeated k-fold cross-validation. The test set is used exactly once, at the end. In practice the single split was evaluated twice during development (AUC 0.933 on the first split, 0.947 on the current one), so the repeated hold-out, not the single split, is our headline estimate. AUC-ROC is the figure of merit throughout.

*[embedded content]*

Everything inside the dashed zone sees only the 90 training samples. The RFE loop feeds each smaller subset back into CV, and the 30 test samples are used once, at the end.

### 1. Hold-out split, stratified by sex

| Set | Female | Male | Purpose |
| --- | --- | --- | --- |
| Training | 46 | 44 | Univariate tests, model tuning, feature selection |
| External test | 15 | 15 | One final, unbiased evaluation |

The split is drawn separately within each sex, so both sets keep the 50/50 balance. We read the slide's "Macht per sex" as "match per sex" and implement it as this stratified split. The seed is fixed (`set.seed(2023)`), so the split is reproducible and is saved in `06_sample_assignment.csv`.

### 2. Univariate testing (training set only)

For each of the 414 metabolites we compute:

- the **Mann-Whitney U** p-value (non-parametric, because the data is not Gaussian);
- the **AUC** of that single metabolite, i.e. the probability that a random man has a higher value than a random woman (0.5 = useless, 1 or 0 = perfect);
- the **fold change**, median male / median female.

**Primary analysis: Mann-Whitney U with Benjamini-Hochberg correction.** Testing 414 hypotheses at α = 0.05 would produce about 21 false positives by chance. BH keeps the expected share of false discoveries at 5%. **Side columns**, used only as a sensitivity check: a Welch t-test on the log10 data, and the Bonferroni correction (stricter; it controls the chance of *any* false positive).

### 3. PLS-DA and internal k-fold validation

PLS-DA is PLS regression on a dummy response (man = 1, woman = 0). PLS finds a few *latent variables* (LVs): combinations of metabolites that best covary with sex. A predicted score above 0.5 is classified as male. The classes are balanced, so this midpoint is used as is, not tuned.

```
\text{VIP}_j = \sqrt{\frac{p \sum_{a=1}^{A} SSY_a \left( w_{ja} / \lVert w_a \rVert \right)^2}{\sum_{a=1}^{A} SSY_a}}
```

The number of LVs is tuned with **5 × repeated stratified 5-fold CV**, testing 1 to 10 LVs. Autoscaling is recomputed inside each fold from that fold's training rows only, so the validation fold never influences its own preprocessing. We apply the **one-standard-error rule**: the simplest model whose CV AUC is within one SE of the best. This guards against over-fitting the CV estimate itself.

### 4. VIP feature ranking

The VIP (Variable Importance in Projection, formula above) measures how much metabolite *j* contributes to the LVs, weighted by how much of Y each LV explains. The mean of VIP² is 1, so VIP > 1 is the usual "important" threshold. *p* is the number of metabolites, *w* are the PLS weights and *SSY_a* is the Y variance explained by LV *a*.

### 5. Recursive Feature Elimination (RFE)

1. Start with all 414 metabolites.
2. Tune the number of LVs by repeated CV and record the CV AUC.
3. Fit on the whole training set, compute VIPs, and drop the 10% with the lowest VIP.
4. Repeat down to 2 metabolites.
5. Choose the smallest subset whose CV AUC is within one SE of the best (1-SE rule again).

### 6. Final model and external validation

The final PLS-DA model uses the selected metabolites and number of LVs and is fitted on the full training set. It is then applied once to the 30 untouched test samples.

### 7. Figure-of-merit uncertainty

| Method | What it answers |
| --- | --- |
| DeLong CI for test AUC | Analytical 95% CI of the AUC |
| Stratified bootstrap CI (2,000 resamples) | Same, without distribution assumptions |
| Clopper-Pearson CIs | Exact binomial CIs for accuracy, sensitivity, specificity |
| Permutation test (200 label shuffles) | Is the CV AUC better than chance? |
| Repeated hold-out (30 splits, whole pipeline re-run) | How much does the result depend on one lucky or unlucky split? Includes feature-selection stability. |

## Results

The final PLS-DA model uses 73 metabolites and 3 latent variables. On the 30 untouched test samples it reaches **AUC 0.947 (95% CI 0.88–1.00)** and 83.3% accuracy. The single split was evaluated twice during development (AUC 0.933 on the first split, 0.947 on the current one). Re-running the whole pipeline on 30 random splits gives a more realistic **AUC 0.87 ± 0.05**, and that is our headline estimate.

### Univariate tests (training set)

**Primary result (Mann-Whitney + BH):** 84 of 414 metabolites have p < 0.05, against about 21 expected by chance, and 5 remain significant at FDR < 0.05. Four are identified and all are higher in women: succinic acid (p = 2×10⁻⁶), N-acetylaspartic acid, malic acid and glycine. The fifth is an unknown (BB1725). See `07_volcano_training.png` and `07_top12_boxplots.png`.

**Side check:** both Bonferroni hits are inside the BH set. The t-test gives a similar picture: 78 metabolites at p < 0.05, 65 of them shared with Mann-Whitney, and Spearman ρ = 0.88 between the two sets of p-values. The conclusions do not depend on the choice of test.

The p-value histogram rises sharply near zero, well above the flat line expected if nothing differed. Many metabolites carry a weak sex signal that no single test can confirm. That is the case for a multivariate model.

### PLS-DA with all 414 metabolites

CV AUC peaks at 4 LVs (0.84) and then declines slightly. The training fit R²Y keeps climbing towards 1.0 (`08_plsda_lv_selection.png`). That gap is over-fitting in action: extra LVs memorise the training set without predicting better. 168 metabolites have VIP > 1.

### Feature selection (RFE)

Dropping low-VIP metabolites first raises CV AUC from 0.84 (all 414) to a plateau above 0.93 between about 20 and 270 metabolites. Below about 10 it falls back to 0.77–0.84. The peak is 0.970 at 98 metabolites. The 1-SE rule picks the smallest subset within one SE of it: **73 metabolites with 3 LVs** (CV AUC 0.965; `10_rfe_curve.png`). Treat 73 as one point on a plateau, not a sharp optimum. Across the 30 repeated splits the chosen size ranged from 20 to 180 (median 98).

**The CV AUC of 0.965 is not an estimate of performance on new people.** RFE chose the subset using the same training samples that make up the CV folds, so this number is biased upward. The honest estimate is the repeated hold-out (0.87). The single external test (0.947) is one split.

*[embedded content]*

The dashed line is the final model's AUC on the untouched test set. It sits below the CV peak because the peak was chosen on the same CV folds.

| Metabolite (top 12 of 73 by VIP) | VIP | Higher in | Training p (MW) | Single-metabolite AUC |
| --- | --- | --- | --- | --- |
| BB1725 (unknown) | 1.59 | Female | 2.6×10⁻⁴ | 0.28 |
| succinic acid | 1.56 | Female | 2.1×10⁻⁶ | 0.21 |
| N-acetylaspartic acid | 1.39 | Female | 7.3×10⁻⁵ | 0.26 |
| 2-hydroxyglutaric acid | 1.29 | Female | 0.0011 | 0.30 |
| malic acid | 1.20 | Female | 1.7×10⁻⁴ | 0.27 |
| glycine | 1.19 | Female | 3.0×10⁻⁴ | 0.28 |
| BB34152 (unknown) | 1.18 | Female | 0.069 | 0.39 |
| BB7402 (unknown) | 1.08 | Female | 0.0033 | 0.32 |
| BB34027 (unknown) | 1.06 | Female | 0.0011 | 0.30 |
| BB34085 (unknown) | 1.06 | Female | 0.62 | 0.47 |
| BB12046 (unknown) | 1.05 | Male | 0.011 | 0.66 |
| BB34128 (unknown) | 1.05 | Male | 0.0052 | 0.67 |

An AUC below 0.5 means the metabolite is *lower* in men; 0.22 is as discriminative as 0.78. The full list is in `11_final_selected_features.csv`.

### External validation (30 test samples)

| Figure of merit | Estimate | 95% CI |
| --- | --- | --- |
| AUC, DeLong | 0.947 | 0.876–1.000 |
| AUC, stratified bootstrap | 0.947 | 0.858–1.000 |
| Accuracy (25 of 30) | 83.3% | 65.3–94.4% |
| Sensitivity, men detected (13 of 15) | 86.7% | 59.5–98.3% |
| Specificity, women detected (12 of 15) | 80.0% | 51.9–95.7% |
| AUC, model with all 414 metabolites | 0.822 | 0.667–0.977 |

The confusion matrix has 2 men predicted as women and 3 women predicted as men. With only 30 test samples the CIs are wide: accuracy could plausibly be anywhere from 65% to 94%. BB34085 is an example of a metabolite that matters only in combination: it has a high VIP but no univariate difference (p = 0.62).

### How much can we trust the number?

- **Permutation test:** with shuffled sex labels, the CV AUC averages 0.56 over 200 permutations. The real labels give 0.83 (same quick 1-repeat CV). p ≤ 0.005, the smallest value possible with 200 permutations, so the all-metabolite model is not fitting noise. The test covers the all-metabolite PLS-DA model with its LV tuning. RFE is not inside the permutation loop, so this test says nothing about the 73-metabolite model; the repeated hold-out covers that.
- **Selection bias:** the CV AUC of the chosen subset (0.965) is optimistic. RFE picked the subset because it scored well on those same folds.
- **Repeated hold-out:** 30 new random splits with the whole pipeline re-run (split, tuning, RFE, final fit). Test AUC is 0.87 ± 0.05 (2.5–97.5% range 0.78–0.94) for the RFE model and 0.85 ± 0.06 for the all-metabolite model. Our single split (0.947) sits a**bove the 97.5% quantile of that range, so the honest summary is AUC ≈ 0.87. Feature selection gives no clear gain: the paired difference RFE minus all metabolites is 0.027 ± 0.070, and RFE wins in only 17 of 30 splits**.
- **Selection stability:** the metabolites the paper highlights are among the most consistent. Succinic acid, malic acid, 2-hydroxyglutaric acid, N-acetylaspartic acid and pelargonic acid are kept in 100% of splits, glycine and fumaric acid in 97% (`12_selection_stability.png`).

### Agreement with the published study

We re-ran the Mann-Whitney test on all 120 samples, as the paper did. The ranking of the p-values agrees closely (Spearman ρ = 0.98 over 414 metabolites; `13_pvalues_vs_paper.png`). This is a reproduction check, not an independent validation: it is the same test on almost the same data, so close agreement is expected once the import is right. Other things agree less well. We find 40 metabolites at BH-FDR < 0.05 against the paper's 25. Our training VIPs correlate with the paper's VIPs at only ρ = 0.58.

| Metabolite (paper's highlights) | Paper: direction in men | Our all-sample p | Our FC M/F | In final model | Kept in % of 30 splits |
| --- | --- | --- | --- | --- | --- |
| succinic acid | lower (FC 0.40) | 7.3×10⁻⁹ | 0.57 | yes | 100 |
| malic acid | lower (0.43) | 1.5×10⁻⁶ | 0.53 | yes | 100 |
| N-acetylaspartic acid | lower | 6.1×10⁻⁵ | 0.78 | yes | 100 |
| citric acid | lower | 8.1×10⁻⁵ | 0.67 | yes | 87 |
| 2-hydroxyglutaric acid | lower | 1.1×10⁻⁴ | 0.66 | yes | 100 |
| α-ketoglutarate | higher (2.29) | 3.0×10⁻⁴ | 1.89 | yes | 90 |
| glycine | lower (0.40) | 3.4×10⁻⁴ | 0.54 | yes | 97 |
| 4-hydroxybutyric acid | higher (4.41) | 7.5×10⁻⁴ | 1.47 | no | 77 |
| UDP-glucuronic acid | higher | 0.0027 | 1.45 | yes | 57 |
| stearic acid | higher | 0.0065 | 1.18 | yes | 83 |

Every highlighted metabolite points the same way as in the paper. The fold changes differ in size: 4-hydroxybutyric acid is 1.47 here against 4.41 in the paper, and α-ketoglutarate is 1.89 against 2.29. Part of this is probably because we use medians and the paper probably uses means. We did not test the other possible causes (normalisation details, the removed outlier).

### Batch effect: acquisition day

The injections were acquired on three days, and the days differ strongly. All 12 QC pools were run on the last day.

| Day | Women | Men | QC |
| --- | --- | --- | --- |
| 170915 | 30 | 20 | 0 |
| 170916 | 24 | 26 | 0 |
| 170917 | 7 | 14 | 12 |

Of the 414 metabolites, 146 differ between days at p < 0.05, and 111 at BH-FDR < 0.05 (Kruskal-Wallis, 120 biological samples). PC3 is the principal component most associated with day (p ≈ 3×10⁻¹³).

Day is partly confounded with sex: day 170915 has more women and day 170917 more men. We estimate the day offsets on the training set only, adjusting for sex, and remove them before fitting. The conclusions do not change.

| Model | Uncorrected | Day-corrected |
| --- | --- | --- |
| RFE-selected | 0.873 ± 0.046 | 0.854 ± 0.063 |
| All metabolites | 0.847 ± 0.060 | 0.857 ± 0.058 |

Test AUC, mean ± SD over 30 repeated hold-out splits. For the RFE model, the paired difference (corrected minus uncorrected) is −0.019 ± 0.047, which is within split-to-split noise.

The key univariate markers keep their direction. Succinic, malic, N-acetylaspartic and 4-hydroxybutyric acid stay at FDR < 0.05, while glycine and α-ketoglutarate fall to FDR ≈ 0.08–0.10. Of the 19 metabolites selected in at least 90% of splits without correction, 11 keep that frequency after correction. Succinic, malic, fumaric, 2-hydroxyglutaric and N-acetylaspartic acid and glycine are stable with and without the correction. α-ketoglutarate drops out of this group.

## How the code works

Everything lives in one script, `small_project_analysis.R`, split into numbered sections that follow the assignment order. It takes about 3 minutes and writes every figure and table to `output/`. Section 14 adds the batch-effect analysis (acquisition day).

### Running it

```
Rscript -e 'install.packages(c("readxl","pls","pROC","ggplot2","ggrepel","pheatmap","e1071","gridExtra"))'
Rscript small_project_analysis.R > output_log.txt 2>&1
```

Run it from the project folder, next to the two Excel files. The seed is fixed (`set.seed(2023)`), so every number in this document is reproduced exactly.

Run the script first, then render the report, which loads its saved results:

```
cd Rmd_report
Rscript -e 'rmarkdown::render("small_project_report.Rmd")'                                   # HTML
Rscript -e 'rmarkdown::render("small_project_report.Rmd", output_format = "pdf_document")'   # PDF
```

**Reproducibility detail.** `ggrepel` (the non-overlapping labels) draws random numbers when a plot is rendered. Without its own seed, simply drawing a plot would shift the global random stream and change the split. Every `geom_text_repel()` therefore gets `seed = 42`. That keeps the saved results reproducible from run to run.

### Parameters (top of the script)

| Name | Value | Meaning |
| --- | --- | --- |
| `TEST_FRACTION` | 0.25 | Share of each sex held out as external test |
| `K_FOLDS` / `N_REPEATS` | 5 / 5 | Internal CV: 5-fold, repeated 5 times with new folds |
| `MAX_LV` | 10 | Largest number of PLS latent variables tried |
| `RFE_DROP` / `RFE_MIN` | 0.10 / 2 | RFE removes 10% of features per step, down to 2 |
| `N_PERM` | 200 | Label permutations for the significance test |
| `N_BOOT` | 2000 | Bootstrap resamples for the test-AUC CI |
| `N_SPLITS` | 30 | Repeated hold-out runs of the whole pipeline |

### Section by section

| § | Section | Key functions | Main outputs |
| --- | --- | --- | --- |
| 1 | Import | `read_excel`; header rows 4 (label) and 8 (sex) | `X_all` (133 × 414), `group`, `annot` |
| 2 | Pre-processing + QC | zero replacement, mTIC, RSD of pools | `02_qc_rsd_histogram.png` |
| 3 | EDA | `shapiro.test` per sex, `skewness` | `03_*.png`, `03_summary_statistics.csv`, `03_gaussianity.csv` |
| 4–5 | PCA + outliers | `prcomp`, Hotelling T², Q residuals | `05_pca_*.png`, `04_outlier_map.png`, `04_outliers_T2_Q.csv` |
| 6 | Hold-out split | `strat_split()` | `06_split.csv`, `06_sample_assignment.csv` |
| 7 | Univariate | `univariate()`: Mann-Whitney, t-test, AUC, FC, BH, Bonferroni | `07_volcano_training.png`, `07_univariate_training.csv` |
| 8 | PLS-DA + CV | `fit_plsda()`, `predict_plsda()`, `cv_plsda()`, `pick_1se()` | `08_plsda_lv_selection.png/.csv` |
| 9 | VIP | `vip()` | `09_vip_top25.png`, `09_vip_ranking_full_model.csv` |
| 10 | RFE | `run_rfe()` | `10_rfe_curve.png`, `10_rfe_path.csv` |
| 11 | Final model + test | `roc()` | `11_roc_final.png`, `11_prediction_scores.png`, `11_heatmap_selected.png` |
| 12 | Uncertainty | `ci.auc()`, `binom.test`, permutations, repeated hold-out | `12_*.png`, `12_external_validation_metrics.csv` |
| 13 | Paper comparison | merge by BinBase id with MOESM2 | `13_pvalues_vs_paper.png`, `13_*.csv` |

### The helper functions

- **`fit_plsda(X, y, ncomp)`** codes Male = 1 and Female = 0 and calls `pls::plsr(..., scale = TRUE, method = "oscorespls")`. With `scale = TRUE`, the centring and scaling are learned from the training rows only and re-applied to new data. This is what prevents leakage.
- **`predict_plsda(fit, Xnew, ncomp)`** returns the continuous score; above 0.5 means male.
- **`cv_plsda(X, y)`** runs repeated stratified k-fold. For every fold it fits once with 10 LVs and predicts with 1..10 LVs, giving a (folds × LV) matrix of AUCs. It also returns out-of-fold predictions.
- **`pick_1se(mean, se)`** returns the simplest option within one SE of the best.
- **`vip(fit, ncomp)`** implements the VIP formula from the PLS weights, scores and Y-loadings.
- **`run_rfe(X, y)`** runs the RFE loop and returns the whole path, the selected subset and its number of LVs.
- **`auc_fast(score, y)`** computes AUC via the Mann-Whitney rank formula. It is used inside loops because it is much faster than building a full ROC object.

### Rules that keep the evaluation honest

1. The test set is split off before any supervised step and touched once, in §11.
2. Univariate tests, LV choice, VIPs and RFE all use training data only.
3. Sample-wise steps (mTIC, log10) are applied before the split. Three small steps do use all 121 samples: the zero-replacement value, the mTIC rescaling constant and the outlier PCA. None of them uses the sex labels, and only one sample is removed, so the effect is negligible. A stricter version would run them on the training set only. Feature-wise steps (autoscaling) are learned inside each fit.
4. The permutation test uses all metabolites, so feature selection cannot bias it.
5. The repeated hold-out re-runs *everything*, including RFE, on each new split. It is the fairest estimate of how the method generalises.

## Conclusions and limitations

Urine metabolites separate healthy men from women well: a realistic test AUC of about 0.87, and 0.95 on our particular split. The signal is spread over dozens of metabolites. The strongest, most stable markers include succinic and malic acid, TCA-cycle intermediates that are higher in women.

### Conclusions

- **Sex leaves a clear but diffuse metabolic signature.** It is invisible in the first two PCs, only 5 metabolites survive FDR correction on 90 training samples, yet a multivariate PLS-DA model predicts sex on unseen people with AUC about 0.87 (repeated hold-out; 0.95 on our single split, a favourable one).
- **The** direction matches the paper for every highlighted metabolite. Succinic, malic, fumaric, citric and 2-hydroxyglutaric acid, glycine and N-acetylaspartic acid are higher in women. α-ketoglutarate, 4-hydroxybutyric acid and medium-chain fatty acids are higher in men. The paper's "TCA", "butyrates" and "saturated fatty acids" clusters fit this, but the TCA cycle does not go up as a block: α-ketoglutarate is a TCA-cycle intermediate and is higher in men. The sex difference lies within the cycle. The authors link part of the difference to sex hormones, e.g. androgen-driven UDP-glucose dehydrogenase for UDP-glucuronic acid.
- **Feature selection** gives no clear gain. Over 30 repeated splits, RFE beats the all-metabolite model by 0.027 ± 0.070 AUC and wins in only 17 of 30 splits. Its value is interpretability; the selected list is unstable (20 to 180 metabolites across splits).
- **The** all-metabolite PLS-DA model is significant: permutation p ≤ 0.005.
- **Practical implication (the paper's point):** urinary biomarker studies, e.g. for interstitial cystitis, should account for sex, or baseline sex differences may be mistaken for disease effects.

### Limitations

- **Small test set.** With 30 samples, the accuracy CI spans 65–94%. The repeated hold-out is the more reliable summary.
- **Optimistic CV after RFE.** The 0.965 CV AUC is biased upwards, because the subset was chosen on those same folds. Nested CV, with RFE inside each outer fold, would remove this bias. Our repeated hold-out plays that role. The SE used by the 1-SE rule is also too small, because repeated folds share samples.
- **Unstable exact subsets.** The chosen subset size varies from 20 to 180 metabolites across splits (median 98). The core markers are stable, but the exact list is not.
- **Many unknowns.** 271 of 414 features are unidentified BinBase compounds, and several are among the top VIPs. They cannot be interpreted biologically.
- **Noisy features kept.** 176 metabolites have QC RSD > 30%. We kept them, as the paper did. Filtering them is a reasonable alternative worth trying.
- **Confounders not measured.** Diet, age (only the 45–65 range is reported), hormonal status and urine dilution beyond mTIC and creatinine adjustment are not in the data.
- **One population.** All samples come from one clinic, so the model is not validated on an independent cohort.

- **Batch effect.** Samples were acquired over 3 days, partly confounded with sex, and all QC pools were run on the last day. The day correction does not change the conclusions, but day 170917 has only 21 biological samples, so its offset is imprecise.
- **Single test set used twice.** The external test set was evaluated twice during development (AUC 0.933 on the first split, 0.947 on the current one), so treat 0.947 with some caution.
- **Shortcut in the hold-out.** Each repeated hold-out split uses 2 CV repeats instead of 5, to limit the runtime.

### Possible extensions

- Nested CV around the whole RFE for an unbiased internal estimate.
- Compare with regularised logistic regression (lasso or elastic net) or random forest.
- Test sensitivity to a QC-RSD filter (< 30%) and to probabilistic quotient normalisation instead of mTIC.
