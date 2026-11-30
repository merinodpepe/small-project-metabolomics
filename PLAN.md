# Small Project — Computational Metabolomics (Sex differences in urine)

**Team:** Pepe Merino, Oscar Miguel, Yeray De Manuel, Ivan Rodriguez
**Course:** Introduction to Statistical Learning for Health (Aprenentatge Estadístic) — Universitat de Barcelona
**Study:** Fan S. et al., *Sex-associated differences in baseline urinary metabolites of healthy adults*, Sci Rep 8, 11883 (2018).

## Inputs found in the folder

| File | Content |
|---|---|
| `Small_Project_2023.pdf` | Assignment slides (the pipeline to implement) |
| `41598_2018_29592_MOESM3_ESM.xlsx` | Supp. Table 1/2 — raw GC-TOF-MS intensities: 414 metabolites × 133 injections (60 male, 61 female, 12 pooled QC) |
| `41598_2018_29592_MOESM2_ESM.xlsx` | Paper's own results per metabolite (VIP, QC RSD, Mann-Whitney p, BH-adjusted p) — used to compare with ours |
| `41598_2018_29592_MOESM1_ESM.pdf` | Supplementary legends |
| `Sex-associated ... .html` | The article (methods: mTIC normalisation, Mann-Whitney + BH, PLS-DA) |

## Plan (assignment requirement → how we do it)

- [x] 0. Read assignment, paper, and data layout
- [x] 1. **Import**: parse header block (sample label, sex), metabolite annotation, intensity matrix; separate QC pools
- [x] 2. **Pre-processing**: replace zeros, mTIC normalisation (as in paper), QC RSD per metabolite
- [x] 3. **EDA**: summary statistics; Shapiro-Wilk raw vs log10 (Gaussianity); skewness; histograms / QQ plots
- [x] 4. **Outliers**: PCA Hotelling T² and Q-residuals (SPE) with 95/99% limits
- [x] 5. **PCA**: scree + cumulative variance, #PCs for 80/90% variance, 2-D score plot (sex + QC)
- [x] 6. **Hold-out split** stratified by sex (≈75% train / 25% external test)
- [x] 7. **Univariate testing (training only)**: Mann-Whitney U, per-metabolite AUC-ROC, fold change, BH-FDR and Bonferroni; volcano plot
- [x] 8. **PLS-DA**: log10 + autoscaling fitted inside each fold; repeated stratified k-fold CV; choose #LV by CV AUC (1-SE rule)
- [x] 9. **VIP ranking** from the PLS-DA model
- [x] 10. **Recursive Feature Elimination** driven by VIP, CV AUC per subset size, #LV re-optimised
- [x] 11. **Final model** on training with selected features + #LV → **external validation** on test
- [x] 12. **Uncertainty**: DeLong + bootstrap CIs for AUC, Clopper-Pearson for accuracy/sens/spec, permutation test, repeated hold-out
- [x] 13. **Interpretation vs prior art**: compare our biomarkers/VIPs/p-values with the paper
- [x] 14. Documentation: code comments, README, explanatory document (Claude Doc)

## Progress log

Note: numbers in entries dated 2026-09-30 before the R Markdown section are historical (first split: 49 metabolites, test AUC 0.933); current numbers are in output_log.txt.

- 2026-09-30 — Data inspected: 414 features (143 named, 271 unknown BinBase IDs), 60 M / 61 F / 12 QC, 3 zeros, no NAs. R 4.3.3; installed `pls`. Plan written.
- 2026-09-30 — `small_project_analysis.R` written and run end to end (~3 min). Outputs in `output/figures`, `output/tables`, `output/results.RData`, log in `output_log.txt`.
- Key results: mTIC normalisation; median QC RSD 26.6%; log10 raises "normal in both sexes" from 10% to 22%; 1 outlier removed (M60_052, extreme in T2 and Q); PCA: sex not in PC1/PC2 (best PC6).
- Training univariate: 80 metabolites p<0.05, 5 after BH-FDR, 3 after Bonferroni.
- PLS-DA all metabolites: 4 LV, CV AUC 0.84. RFE → 49 metabolites, 3 LV, CV AUC 0.97.
- External test (n=30): AUC 0.933 (DeLong 95% CI 0.85–1.00), accuracy 86.7% (69–96%), sens 80%, spec 93%. Permutation p = 0.005.
- Repeated hold-out (30 splits, whole pipeline): test AUC 0.87 ± 0.05 → the single split was a bit lucky; CV AUC after RFE is optimistic (selection bias).
- Agreement with paper: Spearman rho 0.98 on p-values; paper's main metabolites (succinic, malic, citric, 2-HG, glycine, α-KG, 4-HB, N-acetylaspartic) recovered.
- Fix: direction labels now from training medians (a coefficient sign can flip in a multivariate model).
- 2026-09-30 — Final clean run reproduces all numbers (seed 2023): 21 figures, 17 tables. README.md written. Explanatory document published as a Claude Doc: https://claude.ai/code/artifact/5843e3b6-2a4d-4347-a925-7ffd1c2b65ad (Overview, Data & EDA, Methodology + pipeline diagram, Results + RFE chart, How the code works, Conclusions & limitations).

## Possible next steps
- [ ] Nested CV around the whole RFE (unbiased internal estimate)
- [ ] Compare with lasso / elastic-net logistic regression or random forest
- [ ] Sensitivity analysis: QC-RSD < 30% filter, PQN normalisation instead of mTIC

## Council review (2026-09-30) and fixes
Three independent reviewers (compliance, statistics, scope). Verdict: all assignment bullets covered, no formula bugs, a few fixes needed.
- [x] Heatmap was never written (graphics-device mix-up, stray Rplots.pdf) → `pheatmap(filename=)` + `pdf(NULL)`; 22 figures now
- [x] Clipped title in `12_repeated_holdout.png` → shorter title + subtitle; duplicated outlier dots removed
- [x] Univariate: Mann-Whitney + BH is the primary result; Welch t-test and Bonferroni kept as side columns (t-test 76 vs MW 80 at p<0.05, 63 shared, Spearman 0.87; 3 Bonferroni hits all inside the 5 BH hits)
- [x] Doc: RFE CV AUC 0.968 flagged explicitly as optimistic; 49 metabolites framed as a point on a plateau (20–250)
- [x] Doc: "Macht per sex" interpretation, fixed 0.5 threshold, pooled pre-split steps (zero value, mTIC constant, outlier PCA), QC RSD 25.6→26.6% explained
- [ ] Optional (not done): trim to ~12 headline figures; move permutation/bootstrap/selection-stability to an appendix

## R Markdown report (2026-09-30)
- [x] `Rmd_report/small_project_report.Rmd`: self-contained literate version (params in YAML, inline R for every number, kable tables); renders to HTML and PDF
- [x] Found a reproducibility bug while checking it: `ggrepel` consumes the global RNG when a labelled plot is drawn, so results depended on plotting. Fixed with `seed = 42` in every `geom_text_repel()` (script + Rmd). Script and Rmd now give identical numbers.
- New headline numbers after the fix (different split): final model 73 metabolites / 3 LV (CV AUC 0.965); test AUC 0.947 (DeLong 0.88–1.00), accuracy 83.3%, sens 86.7%, spec 80.0%; all-metabolite model 0.822; training univariate 84 p<0.05, 5 BH, 2 Bonferroni. Repeated hold-out unchanged (0.873 ± 0.046), paper agreement unchanged (rho 0.98).
- [x] Doc, README, SUMMARY, RFE chart and pipeline diagram updated to the new numbers

## Independent review and fixes (2026-11-30)
- [x] P1: batch effect by acquisition day (script section 14), Rmd now loads the script's results instead of reimplementing the pipeline, small fixes (outlier comment, reps = 2 note, ROC CV curve labelled optimistic, PCA subtitle)
- [x] P2: report conclusions corrected (TCA direction, RFE no clear gain, permutation scope, paper agreement as reproduction check, batch limitation, test set evaluated twice, 1-SE SE underestimated)
- [x] P3: README, SUMMARY, PLAN and the explanatory doc (online + .md/.pdf) updated
- Key new results:
  - Day effect: 111 of 414 metabolites BH < 0.05.
  - Day-corrected repeated hold-out: 0.854 ± 0.063 vs 0.873 ± 0.046 uncorrected.
  - Batch-robust markers: succinic, malic, fumaric, 2-hydroxyglutaric, N-acetylaspartic acid, glycine (higher in women); α-ketoglutarate and 4-hydroxybutyric acid higher in men.
- Still open:
  - Nested CV around RFE.
  - Lasso/elastic-net or random forest comparison.
  - Permutation test with RFE inside the loop.
  - Sharing the online doc with graders (user's decision).
  - AI-use declaration (user's decision).
