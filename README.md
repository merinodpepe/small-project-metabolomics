# Small Project — Computational Metabolomics

**Sex-associated differences in baseline urinary metabolites of healthy adults**
Introduction to Statistical Learning for Health — Universitat de Barcelona

**Team:** Pepe Merino, Oscar Miguel, Yeray De Manuel, Ivan Rodriguez

Re-analysis of Fan et al., *Sci Rep* 8, 11883 (2018) — https://doi.org/10.1038/s41598-018-29592-3

## How to run

```bash
# once: install the packages (R >= 4.1; ggplot2 >= 3.4, the code uses linewidth)
Rscript -e 'install.packages(c("readxl","pls","pROC","ggplot2","ggrepel","pheatmap","e1071","gridExtra","knitr","rmarkdown","kableExtra"))'

# from this folder (about 6 minutes)
Rscript small_project_analysis.R > output_log.txt 2>&1
```

Every random step uses `set.seed(2023)`, so the numbers are reproducible
(every `geom_text_repel()` has its own `seed = 42`, otherwise drawing a labelled
plot would shift the random stream). The Rmd report does not recompute anything. It loads `output/results.RData`, the figures and the tables produced by the script, and shows the script's code. So run the script first, then render (a few seconds):

```bash
cd Rmd_report && Rscript -e 'rmarkdown::render("small_project_report.Rmd", output_format = "all")'
```
All tunable parameters (test fraction, k, repeats, max LV, RFE step, number of
permutations/bootstraps/splits) are at the top of the script.

## Files

| Path | Content |
|---|---|
| `small_project_analysis.R` | The complete pipeline (sections 0–14, commented) |
| `PLAN.md` | Task checklist and progress log |
| `output_log.txt` | Console log of the last run (all key numbers) |
| `output/figures/` | All figures (prefix = pipeline step) |
| `output/tables/` | All result tables as CSV (prefix = pipeline step) |
| `output/results.RData` | Main R objects; also the input of the Rmd report |
| `Rmd_report/small_project_report.Rmd` | Same analysis as an R Markdown report (code + explanation + figures); renders to `.html` / `.pdf` |
| `SUMMARY.txt` | One-page plain-language summary |
| `Small Project — Statistical Learning How Everything Works.md` and its PDF | Plain-language explainer of the methods and results |
| `41598_2018_29592_MOESM3_ESM.xlsx` | Input: raw intensities (414 metabolites × 133 injections) |
| `41598_2018_29592_MOESM2_ESM.xlsx` | Input: the paper's per-metabolite statistics (for comparison) |

## Pipeline (script sections)

1. **Import**: parse sample header (label, sex), metabolite annotation, intensities
2. **Pre-processing**: zero replacement, mTIC normalisation, QC RSD
3. **EDA**: summary statistics, Shapiro-Wilk raw vs log10, skewness
4. **Outliers**: Hotelling T² vs Q-residuals on PCA (removed only if extreme in both)
5. **PCA**: scree / cumulative variance / broken-stick, score plots
6. **Hold-out**: 75/25 split stratified by sex
7. **Univariate (training)**: primary = Mann-Whitney U + BH-FDR (with per-metabolite AUC, fold change); side columns = Welch t-test, Bonferroni
8. **PLS-DA**: 5×repeated stratified 5-fold CV, #LV by 1-SE rule on CV AUC
9. **VIP** ranking
10. **RFE**: drop 10 % lowest VIP per step, CV AUC per subset, 1-SE rule
11. **Final model** → external test set
12. **Uncertainty**: DeLong & bootstrap AUC CIs, Clopper-Pearson CIs, permutation test, 30× repeated hold-out, selection stability
13. **Comparison with the paper**
14. **Batch effect** (acquisition day): day × sex table, per-metabolite Kruskal-Wallis, PCA by day, sex-adjusted day correction fitted on training only, repeated hold-out with and without correction

## Main results

| | |
|---|---|
| Final model | PLS-DA, 73 metabolites, 3 LV |
| External test AUC, single split (n = 30) | 0.947 (95 % DeLong CI 0.88–1.00), a favourable split |
| Test accuracy / sensitivity / specificity | 83.3 % / 86.7 % / 80.0 % |
| Permutation test (all-metabolite model) | p ≤ 0.005 |
| Repeated hold-out test AUC (30 splits), headline | 0.87 ± 0.05 |
| Day-corrected repeated hold-out test AUC (30 splits) | 0.854 ± 0.063 |
| Agreement with paper's p-values (reproduction check) | Spearman ρ = 0.98 |

Batch-robust markers higher in women: succinic, malic, fumaric, 2-hydroxyglutaric,
N-acetylaspartic acid and glycine. α-ketoglutarate (a TCA-cycle intermediate) and
4-hydroxybutyric acid are higher in men. This is a sex difference within the TCA cycle,
not a uniform increase in women, and it is consistent with the published study.
