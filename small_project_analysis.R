###############################################################################
#  Small Project on Computational Metabolomics
#  Sex-associated differences in baseline urinary metabolites of healthy adults
#  (Fan et al., Sci Rep 2018, doi:10.1038/s41598-018-29592-3)
#
#  Course : Introduction to Statistical Learning for Health — Universitat de Barcelona
#  Authors: Pepe Merino, Oscar Miguel, Yeray De Manuel, Ivan Rodriguez
#
#  Pipeline
#    1. Import data                     7. Univariate tests (training only)
#    2. Pre-processing + QC             8. PLS-DA, k-fold CV, choose #LV
#    3. Exploratory data analysis       9. VIP feature ranking
#    4. Outlier detection (T2 / Q)     10. Recursive Feature Elimination (RFE)
#    5. PCA                            11. Final model + external validation
#    6. Stratified hold-out split      12. Figure-of-merit uncertainty
#                                      13. Comparison with the published study
#                                      14. Batch effect (acquisition day)
#
#  Run from the project folder:   Rscript small_project_analysis.R
#  Outputs go to output/figures (PNG) and output/tables (CSV).
###############################################################################

## ---- src_setup ----
# ---------------------------------------------------------------------------
# 0. Setup
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(readxl)    # read the supplementary Excel files
  library(pls)       # PLS regression (used as PLS-DA with a 0/1 response)
  library(pROC)      # ROC curves, AUC, DeLong and bootstrap CIs
  library(ggplot2)   # figures
  library(ggrepel)   # non-overlapping labels
  library(pheatmap)  # heatmap of top metabolites
  library(e1071)     # skewness
  library(gridExtra) # arrange several ggplots
})

set.seed(2023)                    # everything below is reproducible
# NOTE: every geom_text_repel() gets its own seed = 42. Without it ggrepel draws
# from the global random stream when a plot is rendered, so the results would
# depend on which plots are drawn (and when).
pdf(NULL)   # null default device: stops gridExtra/pheatmap writing a stray Rplots.pdf

DATA_FILE   <- "41598_2018_29592_MOESM3_ESM.xlsx"   # raw intensities
PAPER_FILE  <- "41598_2018_29592_MOESM2_ESM.xlsx"   # paper's own statistics
FIG_DIR     <- "output/figures"
TAB_DIR     <- "output/tables"
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

# Analysis parameters (all in one place so they are easy to change)
TEST_FRACTION <- 0.25   # external hold-out size (stratified by sex)
K_FOLDS       <- 5      # internal k-fold cross-validation
N_REPEATS     <- 5      # repetitions of the k-fold (reduces split noise)
MAX_LV        <- 10     # largest number of latent variables explored
RFE_DROP      <- 0.10   # fraction of features removed at every RFE step
RFE_MIN       <- 2      # smallest subset evaluated by RFE
N_PERM        <- 200    # permutations for the model significance test
N_BOOT        <- 2000   # bootstrap resamples for test-set CIs
N_SPLITS      <- 30     # repeated hold-out runs of the whole pipeline
FDR_LEVEL     <- 0.05

COL_SEX <- c(Female = "#C0392B", Male = "#2471A3", QC = "#7F8C8D")
theme_set(theme_bw(base_size = 11))
save_fig <- function(p, name, w = 7, h = 5) {
  ggsave(file.path(FIG_DIR, name), p, width = w, height = h, dpi = 150)
}
save_tab <- function(x, name) write.csv(x, file.path(TAB_DIR, name), row.names = FALSE)
log_msg  <- function(...) cat(sprintf(...), "\n")

## ---- src_import ----
# ---------------------------------------------------------------------------
# 1. Import data
# ---------------------------------------------------------------------------
# The sheet has an 8-row header block (one column per injection) above a
# normal table: rows = metabolites, first 9 columns = annotation,
# columns 10.. = intensities.
raw <- suppressMessages(read_excel(DATA_FILE, col_names = FALSE,
                                   .name_repair = "minimal"))
raw <- as.data.frame(raw)
sample_cols <- 10:ncol(raw)
sample_id   <- as.character(unlist(raw[4, sample_cols]))   # "label" row
treatment   <- as.character(unlist(raw[8, sample_cols]))   # "treatment" row
group <- ifelse(grepl("Female", treatment), "Female",
         ifelse(grepl("Male",   treatment), "Male", "QC"))
# Acquisition day = first 6 chars (YYMMDD) of the file id in header row 1.
# Used only in section 14 (batch effect); aligned with the injection order.
day <- substr(as.character(unlist(raw[1, sample_cols])), 1, 6)

annot <- raw[10:nrow(raw), 1:9]
names(annot) <- c("name", "ret_index", "quant_mz", "bb_id", "mass_spec",
                  "pubchem", "kegg", "rsd_formula", "inchikey")
annot$bb_id <- as.integer(annot$bb_id)
annot$known <- !grepl("^[0-9]+$", annot$name)      # unknowns are named by a number
annot$label <- ifelse(annot$known, annot$name, paste0("BB", annot$bb_id))
annot$label <- make.unique(annot$label)

X_all <- apply(as.matrix(raw[10:nrow(raw), sample_cols]), 2, as.numeric)
X_all <- t(X_all)                                   # samples x metabolites
dimnames(X_all) <- list(sample_id, annot$label)

log_msg("Imported %d injections x %d metabolites (%d known, %d unknown)",
        nrow(X_all), ncol(X_all), sum(annot$known), sum(!annot$known))
print(table(group))

## ---- src_preprocess ----
# ---------------------------------------------------------------------------
# 2. Pre-processing and quality control
# ---------------------------------------------------------------------------
# 2a. Zeros: only 3 values are 0 (not detected). Replace with half of the
#     smallest positive value of that metabolite so log10 is defined.
n_zero <- sum(X_all == 0)
for (j in which(colSums(X_all == 0) > 0)) {
  pos <- X_all[X_all[, j] > 0, j]
  X_all[X_all[, j] == 0, j] <- min(pos) / 2
}
log_msg("Replaced %d zero intensities", n_zero)

# 2b. mTIC normalisation (as in the paper): divide every sample by the sum of
#     the intensities of the *identified* metabolites, then rescale by the
#     average sum. Corrects for differences in overall sample concentration.
#     It is sample-wise, so it can be applied before the split without leakage.
mtic   <- rowSums(X_all[, annot$known])
X_norm <- X_all / mtic * mean(mtic)

# 2c. QC: relative standard deviation (RSD) of each metabolite across the 12
#     pooled QC injections. Low RSD = measurement is technically reproducible.
is_qc  <- group == "QC"
rsd_qc <- apply(X_norm[is_qc, ], 2, function(v) sd(v) / mean(v))
rsd_raw <- apply(X_all[is_qc, ], 2, function(v) sd(v) / mean(v))
log_msg("Median QC RSD: raw %.1f%%, after mTIC %.1f%% (paper reports 24.5%%)",
        100 * median(rsd_raw), 100 * median(rsd_qc))
log_msg("Metabolites with QC RSD > 30%%: %d of %d", sum(rsd_qc > 0.30), length(rsd_qc))

p <- ggplot(data.frame(rsd = 100 * rsd_qc), aes(rsd)) +
  geom_histogram(bins = 40, fill = "grey60", colour = "white") +
  geom_vline(xintercept = 30, linetype = 2, colour = "red") +
  geom_vline(xintercept = 100 * median(rsd_qc), colour = "blue") +
  labs(title = "Technical variability of each metabolite in pooled QC samples",
       subtitle = sprintf("Median RSD = %.1f%% (blue); 30%% acceptance limit (red)",
                          100 * median(rsd_qc)),
       x = "QC relative standard deviation (%)", y = "Number of metabolites")
save_fig(p, "02_qc_rsd_histogram.png")

# Biological samples only from here on (QC kept for the PCA plot)
X   <- X_norm[!is_qc, ]
y   <- factor(group[!is_qc], levels = c("Female", "Male"))
day_bio <- day[!is_qc]                           # acquisition day, aligned with y
Xl  <- log10(X)                                  # log10-transformed data
Xl_all <- log10(X_norm)                          # incl. QC, for PCA
log_msg("Biological samples: %d (%d Female, %d Male)",
        nrow(X), sum(y == "Female"), sum(y == "Male"))

## ---- src_eda ----
# ---------------------------------------------------------------------------
# 3. Exploratory data analysis
# ---------------------------------------------------------------------------
# 3a. Summary statistics per metabolite (normalised intensities)
summ <- data.frame(
  metabolite = colnames(X), known = annot$known,
  mean = colMeans(X), sd = apply(X, 2, sd), median = apply(X, 2, median),
  min = apply(X, 2, min), max = apply(X, 2, max),
  cv = apply(X, 2, sd) / colMeans(X),
  skew_raw = apply(X, 2, skewness), skew_log = apply(Xl, 2, skewness),
  qc_rsd = rsd_qc[colnames(X)]
)

# 3b. Gaussianity: Shapiro-Wilk test on every metabolite, raw vs log10.
#     Tested within each sex separately (a sex effect would itself make the
#     pooled distribution non-normal); a metabolite is "normal" if p > 0.05
#     in both groups.
sw_p <- function(M) sapply(levels(y), function(g)
  apply(M[y == g, ], 2, function(v) shapiro.test(v)$p.value))
sw_raw <- sw_p(X); sw_log <- sw_p(Xl)
summ$shapiro_normal_raw <- apply(sw_raw > 0.05, 1, all)
summ$shapiro_normal_log <- apply(sw_log > 0.05, 1, all)
gauss <- data.frame(
  scale = c("raw", "log10"),
  pct_normal = 100 * c(mean(summ$shapiro_normal_raw), mean(summ$shapiro_normal_log)),
  median_abs_skew = c(median(abs(summ$skew_raw)), median(abs(summ$skew_log))))
print(gauss)
save_tab(summ, "03_summary_statistics.csv")
save_tab(gauss, "03_gaussianity.csv")

# Figure: distribution of skewness before / after log
sk <- rbind(data.frame(scale = "raw",   skew = summ$skew_raw),
            data.frame(scale = "log10", skew = summ$skew_log))
sk$scale <- factor(sk$scale, c("raw", "log10"))
p <- ggplot(sk, aes(skew, fill = scale)) +
  geom_histogram(bins = 50, alpha = .7, position = "identity") +
  geom_vline(xintercept = 0, linetype = 2) +
  scale_fill_manual(values = c(raw = "grey50", log10 = "#2471A3")) +
  labs(title = "Skewness of the 414 metabolites before and after log10",
       subtitle = sprintf("Normal in both sexes (Shapiro-Wilk p>0.05): raw %.0f%%, log10 %.0f%%",
                          gauss$pct_normal[1], gauss$pct_normal[2]),
       x = "Skewness", y = "Number of metabolites")
save_fig(p, "03_skewness_raw_vs_log.png")

# Figure: histogram + QQ-plot of one example metabolite, raw vs log
ex <- "citric acid"
d_ex <- data.frame(raw = X[, ex], log10 = Xl[, ex])
g1 <- ggplot(d_ex, aes(raw)) + geom_histogram(bins = 25, fill = "grey60") +
  labs(title = paste(ex, "- raw"), x = "Intensity")
g2 <- ggplot(d_ex, aes(log10)) + geom_histogram(bins = 25, fill = "#2471A3") +
  labs(title = paste(ex, "- log10"), x = "log10 intensity")
g3 <- ggplot(d_ex, aes(sample = raw)) + stat_qq() + stat_qq_line(colour = "red") +
  labs(title = "QQ-plot raw")
g4 <- ggplot(d_ex, aes(sample = log10)) + stat_qq() + stat_qq_line(colour = "red") +
  labs(title = "QQ-plot log10")
ggsave(file.path(FIG_DIR, "03_example_distribution.png"),
       arrangeGrob(g1, g2, g3, g4, ncol = 2), width = 8, height = 6, dpi = 150)

# Figure: boxplots of sample totals (should be flat after mTIC)
tot <- data.frame(sample = rownames(X), sex = y,
                  before = rowSums(X_all[!is_qc, ]), after = rowSums(X))
p <- ggplot(tot, aes(sex, log10(before), fill = sex)) + geom_boxplot() +
  scale_fill_manual(values = COL_SEX) + guides(fill = "none") +
  labs(title = "Total signal per sample (raw)", y = "log10 total intensity", x = NULL)
save_fig(p, "03_total_signal_by_sex.png", 5, 4)

## ---- src_pca_outliers ----
# ---------------------------------------------------------------------------
# 4 & 5. PCA and outlier detection
# ---------------------------------------------------------------------------
# PCA on log10 + autoscaled data (every metabolite mean 0, sd 1), so
# abundant metabolites do not dominate.
pca_all <- prcomp(Xl_all, center = TRUE, scale. = TRUE)          # with QC
pca     <- prcomp(Xl,     center = TRUE, scale. = TRUE)          # biological
var_exp <- pca$sdev^2 / sum(pca$sdev^2)
cum_exp <- cumsum(var_exp)
n80 <- which(cum_exp >= 0.80)[1]; n90 <- which(cum_exp >= 0.90)[1]
# Parallel analysis-like reference: broken-stick model
bstick <- rev(cumsum(1 / (length(var_exp):1))) / length(var_exp)
n_bs <- which(var_exp < bstick)[1] - 1
log_msg("PCA: PC1 %.1f%%, PC2 %.1f%%; %d PCs for 80%%, %d for 90%%; broken-stick keeps %d",
        100 * var_exp[1], 100 * var_exp[2], n80, n90, n_bs)
pca_var <- data.frame(PC = seq_along(var_exp), var = var_exp, cum = cum_exp,
                      broken_stick = bstick)
save_tab(pca_var, "05_pca_variance.csv")

p <- ggplot(head(pca_var, 40), aes(PC)) +
  geom_col(aes(y = 100 * var), fill = "grey60") +
  geom_line(aes(y = 100 * broken_stick), colour = "red", linetype = 2) +
  geom_line(aes(y = 100 * cum / 5), colour = "#2471A3") +
  geom_point(aes(y = 100 * cum / 5), colour = "#2471A3", size = 1) +
  scale_y_continuous(sec.axis = sec_axis(~ . * 5, name = "Cumulative variance (%)")) +
  labs(title = "PCA scree plot (log10, autoscaled)",
       subtitle = sprintf("Bars: variance per PC; red: broken-stick; blue: cumulative. 80%% needs %d PCs, 90%% needs %d",
                          n80, n90), y = "Explained variance (%)")
save_fig(p, "05_pca_scree.png")

sc <- data.frame(pca_all$x[, 1:3], group = group)
ve_all <- 100 * pca_all$sdev^2 / sum(pca_all$sdev^2)
p <- ggplot(sc, aes(PC1, PC2, colour = group, shape = group)) +
  geom_point(size = 2.2, alpha = .85) +
  stat_ellipse(data = subset(sc, group != "QC"), level = .95) +
  scale_colour_manual(values = COL_SEX) +
  labs(title = "PCA score plot (all injections)",
       subtitle = "QC pools (grey) are tighter than samples but off-centre (see batch analysis)",
       x = sprintf("PC1 (%.1f%%)", ve_all[1]), y = sprintf("PC2 (%.1f%%)", ve_all[2]))
save_fig(p, "05_pca_scores_with_qc.png")

sc_b <- data.frame(pca$x[, 1:4], sex = y)
p <- ggplot(sc_b, aes(PC1, PC2, colour = sex)) + geom_point(size = 2) +
  stat_ellipse(level = .95) + scale_colour_manual(values = COL_SEX) +
  labs(title = "PCA score plot (biological samples)",
       subtitle = "Unsupervised: sex is not the main source of variance",
       x = sprintf("PC1 (%.1f%%)", 100 * var_exp[1]), y = sprintf("PC2 (%.1f%%)", 100 * var_exp[2]))
save_fig(p, "05_pca_scores_sex.png")

# Which PC is most associated with sex? (Mann-Whitney per PC)
pc_sex_p <- apply(pca$x[, 1:10], 2, function(s) wilcox.test(s ~ y)$p.value)
log_msg("PC most associated with sex: %s (p = %.2g)",
        names(which.min(pc_sex_p)), min(pc_sex_p))

# Outliers: Hotelling T2 (distance inside the PCA model) and Q / SPE
# (distance to the model). A = number of PCs retained by broken-stick.
A  <- max(2, n_bs); n <- nrow(Xl)
Z  <- scale(Xl)
Tm <- pca$x[, 1:A]
T2 <- rowSums(sweep(Tm^2, 2, pca$sdev[1:A]^2, "/"))
E  <- Z - Tm %*% t(pca$rotation[, 1:A])
Q  <- rowSums(E^2)
T2_lim <- function(a) A * (n - 1) * (n + 1) / (n * (n - A)) * qf(a, A, n - A)
Q_lim  <- function(a) { g <- var(Q) / (2 * mean(Q)); h <- 2 * mean(Q)^2 / var(Q); g * qchisq(a, h) }
out <- data.frame(sample = rownames(Xl), sex = y, T2 = T2, Q = Q,
                  T2_99 = T2 > T2_lim(.99), Q_99 = Q > Q_lim(.99))
out$outlier_both <- out$T2_99 & out$Q_99
log_msg("Outliers (99%%): T2 %d, Q %d, both %d", sum(out$T2_99), sum(out$Q_99),
        sum(out$outlier_both))
save_tab(out, "04_outliers_T2_Q.csv")
p <- ggplot(out, aes(T2, Q, colour = sex)) + geom_point(size = 2) +
  geom_vline(xintercept = c(T2_lim(.95), T2_lim(.99)), linetype = c(3, 2)) +
  geom_hline(yintercept = c(Q_lim(.95),  Q_lim(.99)),  linetype = c(3, 2)) +
  geom_text_repel(seed = 42, data = subset(out, T2_99 | Q_99), aes(label = sample),
                  size = 3, show.legend = FALSE) +
  scale_colour_manual(values = COL_SEX) +
  labs(title = sprintf("Outlier map: Hotelling T2 vs Q residuals (%d PCs)", A),
       subtitle = "Dotted = 95% limit, dashed = 99% limit", x = "Hotelling T2", y = "Q (SPE)")
save_fig(p, "04_outlier_map.png")
# Rule: samples extreme in BOTH T2 and Q at the 99% limit are removed automatically;
# samples flagged by only one of them are kept and listed in the table.
REMOVE <- out$sample[out$outlier_both]
if (length(REMOVE)) log_msg("Removing (extreme in T2 and Q): %s", paste(REMOVE, collapse = ", "))
keep <- !rownames(Xl) %in% REMOVE
Xl <- Xl[keep, ]; X <- X[keep, ]; y <- droplevels(y[keep])
day_bio <- day_bio[keep]

## ---- src_split ----
# ---------------------------------------------------------------------------
# 6. Stratified hold-out split (external validation set)
# ---------------------------------------------------------------------------
strat_split <- function(y, frac) {
  unlist(lapply(split(seq_along(y), y), function(i) sample(i, round(frac * length(i)))))
}
test_idx  <- sort(strat_split(y, TEST_FRACTION))
train_idx <- setdiff(seq_along(y), test_idx)
Xtr <- Xl[train_idx, ]; ytr <- y[train_idx]
Xte <- Xl[test_idx, ];  yte <- y[test_idx]
split_tab <- data.frame(set = c("train", "test"),
                        Female = c(sum(ytr == "Female"), sum(yte == "Female")),
                        Male   = c(sum(ytr == "Male"),   sum(yte == "Male")))
print(split_tab); save_tab(split_tab, "06_split.csv")
save_tab(data.frame(sample = rownames(Xl), sex = y,
                    set = ifelse(seq_along(y) %in% test_idx, "test", "train")),
         "06_sample_assignment.csv")

## ---- src_univariate ----
# ---------------------------------------------------------------------------
# 7. Univariate hypothesis testing (TRAINING SET ONLY)
# ---------------------------------------------------------------------------
# PRIMARY analysis: Mann-Whitney U test (non-parametric, as most metabolites
# are not Gaussian even after log10) + Benjamini-Hochberg FDR correction,
# plus the AUC of each metabolite alone and the median fold change M/F.
# SIDE columns (sensitivity check only): Welch t-test on log10 data and
# Bonferroni correction (stricter: controls any false positive).
auc_fast <- function(score, yy) {           # AUC = P(score_M > score_F)
  r <- rank(score); n1 <- sum(yy == "Male"); n0 <- sum(yy == "Female")
  (sum(r[yy == "Male"]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
univariate <- function(Xlog, yy) {
  raw_int <- 10^Xlog
  p_mw <- apply(Xlog, 2, function(v) wilcox.test(v[yy == "Male"], v[yy == "Female"], exact = FALSE)$p.value)
  res <- data.frame(
    metabolite = colnames(Xlog),
    known = annot$known[match(colnames(Xlog), annot$label)],
    # primary
    p_mw  = p_mw,
    p_bh  = p.adjust(p_mw, "BH"),
    auc   = apply(Xlog, 2, auc_fast, yy = yy),
    fc_MF = apply(raw_int, 2, function(v) median(v[yy == "Male"]) / median(v[yy == "Female"])),
    # side columns
    p_bonf = p.adjust(p_mw, "bonferroni"),
    p_t    = apply(Xlog, 2, function(v) t.test(v[yy == "Male"], v[yy == "Female"])$p.value))
  res$auc_dir <- pmax(res$auc, 1 - res$auc)  # discriminative power, direction-free
  res[order(res$p_mw), ]
}
uni <- univariate(Xtr, ytr)
log_msg("Training univariate (PRIMARY Mann-Whitney + BH): %d p<0.05 (%.0f expected by chance), %d BH-FDR<0.05",
        sum(uni$p_mw < .05), .05 * nrow(uni), sum(uni$p_bh < FDR_LEVEL))
log_msg("  side check: Bonferroni<0.05 %d (all within the BH set: %s); t-test p<0.05 %d, overlap with MW %d; Spearman(p_mw, p_t) %.2f",
        sum(uni$p_bonf < .05), all(uni$p_bh[uni$p_bonf < .05] < FDR_LEVEL), sum(uni$p_t < .05),
        sum(uni$p_t < .05 & uni$p_mw < .05), cor(uni$p_mw, uni$p_t, method = "spearman"))
save_tab(uni, "07_univariate_training.csv")

uni$sig <- ifelse(uni$p_bh < FDR_LEVEL, "BH-FDR < 0.05",
           ifelse(uni$p_mw < 0.05, "p < 0.05 (unadjusted)", "n.s."))
p <- ggplot(uni, aes(log2(fc_MF), -log10(p_mw), colour = sig)) +
  geom_point(alpha = .8) +
  geom_hline(yintercept = -log10(.05), linetype = 2) +
  geom_vline(xintercept = log2(c(1 / 1.2, 1.2)), linetype = 3) +
  geom_text_repel(seed = 42, data = subset(uni, p_bh < FDR_LEVEL & known), aes(label = metabolite),
                  size = 3, max.overlaps = 30, show.legend = FALSE) +
  scale_colour_manual(values = c("BH-FDR < 0.05" = "#C0392B",
                                 "p < 0.05 (unadjusted)" = "#E67E22", "n.s." = "grey70")) +
  labs(title = "Volcano plot (training set, Mann-Whitney U)",
       subtitle = "Right = higher in males, left = higher in females",
       x = "log2 fold change (median Male / median Female)", y = "-log10 p-value", colour = NULL)
save_fig(p, "07_volcano_training.png", 8, 6)

p <- ggplot(uni, aes(p_mw)) + geom_histogram(breaks = seq(0, 1, .05), fill = "grey60", colour = "white") +
  geom_hline(yintercept = nrow(uni) / 20, linetype = 2, colour = "red") +
  labs(title = "Distribution of univariate p-values (training)",
       subtitle = "Red line = expected count per bin if no metabolite differed (uniform)",
       x = "Mann-Whitney p-value", y = "Count")
save_fig(p, "07_pvalue_histogram.png")

# Boxplots of the top 12 metabolites (by training p-value)
top12 <- head(uni$metabolite, 12)
bx <- do.call(rbind, lapply(top12, function(m)
  data.frame(metabolite = m, sex = ytr, value = Xtr[, m])))
bx$metabolite <- factor(bx$metabolite, top12)
p <- ggplot(bx, aes(sex, value, fill = sex)) + geom_boxplot(outlier.size = .8) +
  facet_wrap(~ metabolite, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = COL_SEX) + guides(fill = "none") +
  labs(title = "Top 12 metabolites by univariate p-value (training set)",
       x = NULL, y = "log10 normalised intensity")
save_fig(p, "07_top12_boxplots.png", 10, 7)

## ---- src_plsda ----
# ---------------------------------------------------------------------------
# 8. PLS-DA with repeated stratified k-fold cross-validation
# ---------------------------------------------------------------------------
# PLS-DA = PLS regression of a dummy response (Male = 1, Female = 0) on X.
# plsr(scale = TRUE) centres and autoscales X using ONLY the rows it is
# trained on and applies the same centring/scaling to new data -> no leakage
# from validation folds or the test set.
fit_plsda <- function(Xm, yy, ncomp) {
  d <- data.frame(Y = as.numeric(yy == "Male")); d$X <- I(Xm)
  plsr(Y ~ X, ncomp = ncomp, data = d, scale = TRUE, method = "oscorespls")
}
predict_plsda <- function(fit, Xnew, ncomp) {
  d <- data.frame(X = I(Xnew))
  as.numeric(predict(fit, newdata = d, ncomp = ncomp))
}
make_folds <- function(yy, k) {            # stratified fold assignment
  f <- integer(length(yy))
  for (g in levels(yy)) { i <- which(yy == g); f[i] <- sample(rep_len(1:k, length(i))) }
  f
}
# Returns a matrix [fold-repeat x LV] of AUCs and the pooled out-of-fold
# predictions (averaged over repeats).
cv_plsda <- function(Xm, yy, max_lv = MAX_LV, k = K_FOLDS, reps = N_REPEATS) {
  max_lv <- min(max_lv, ncol(Xm), floor(nrow(Xm) * (k - 1) / k) - 1)
  aucs <- NULL; oof <- matrix(0, nrow(Xm), max_lv)
  for (r in 1:reps) {
    folds <- make_folds(yy, k)
    for (f in 1:k) {
      tr <- folds != f
      fit <- fit_plsda(Xm[tr, , drop = FALSE], yy[tr], max_lv)
      pr <- sapply(1:max_lv, function(a) predict_plsda(fit, Xm[!tr, , drop = FALSE], a))
      pr <- matrix(pr, ncol = max_lv)
      oof[!tr, ] <- oof[!tr, ] + pr / reps
      aucs <- rbind(aucs, apply(pr, 2, auc_fast, yy = yy[!tr]))
    }
  }
  list(auc = aucs, mean = colMeans(aucs),
       se = apply(aucs, 2, sd) / sqrt(nrow(aucs)), oof = oof)
}
# One-standard-error rule: the simplest model whose CV AUC is within one SE
# of the best one (protects against over-fitting the CV estimate itself).
pick_1se <- function(m, se) { b <- which.max(m); which(m >= m[b] - se[b])[1] }

cv_full <- cv_plsda(Xtr, ytr)
lv_full <- pick_1se(cv_full$mean, cv_full$se)
log_msg("PLS-DA all %d metabolites: best CV AUC %.3f at %d LV; 1-SE choice = %d LV (AUC %.3f)",
        ncol(Xtr), max(cv_full$mean), which.max(cv_full$mean), lv_full, cv_full$mean[lv_full])
lv_tab <- data.frame(LV = seq_along(cv_full$mean), cv_auc = cv_full$mean, se = cv_full$se)
save_tab(lv_tab, "08_plsda_lv_selection.csv")
# R2Y (fit) vs CV AUC (prediction) to show over-fitting with many LVs
fit_tmp <- fit_plsda(Xtr, ytr, nrow(lv_tab))
lv_tab$R2Y <- as.numeric(R2(fit_tmp, estimate = "train", intercept = FALSE)$val)
p <- ggplot(lv_tab, aes(LV)) +
  geom_ribbon(aes(ymin = cv_auc - se, ymax = cv_auc + se), fill = "#2471A3", alpha = .2) +
  geom_line(aes(y = cv_auc, colour = "CV AUC")) + geom_point(aes(y = cv_auc, colour = "CV AUC")) +
  geom_line(aes(y = R2Y, colour = "R2Y (training fit)"), linetype = 2) +
  geom_vline(xintercept = lv_full, linetype = 3) +
  scale_colour_manual(values = c("CV AUC" = "#2471A3", "R2Y (training fit)" = "grey40")) +
  scale_x_continuous(breaks = lv_tab$LV) +
  labs(title = "Choosing the number of latent variables (all metabolites)",
       subtitle = sprintf("%d x repeated %d-fold CV on training set; dotted = 1-SE choice (%d LV)",
                          N_REPEATS, K_FOLDS, lv_full),
       y = "Value", colour = NULL)
save_fig(p, "08_plsda_lv_selection.png")

# Score plot of the PLS-DA model (training) for illustration
fit_full <- fit_plsda(Xtr, ytr, max(2, lv_full))
ps <- data.frame(LV1 = scores(fit_full)[, 1], LV2 = scores(fit_full)[, 2], sex = ytr)
p <- ggplot(ps, aes(LV1, LV2, colour = sex)) + geom_point(size = 2) +
  stat_ellipse(level = .95) + scale_colour_manual(values = COL_SEX) +
  labs(title = "PLS-DA score plot (training set, all metabolites)",
       subtitle = "Supervised projection: separation here is optimistic, validate with CV / test")
save_fig(p, "08_plsda_scores_training.png")

## ---- src_vip ----
# ---------------------------------------------------------------------------
# 9. VIP scores (Variable Importance in Projection)
# ---------------------------------------------------------------------------
# VIP_j = sqrt( p * sum_a SSY_a * (w_ja / ||w_a||)^2 / sum_a SSY_a )
# SSY_a = variance of Y explained by LV a. Mean of VIP^2 is 1, so VIP > 1
# is the usual "important" threshold.
vip <- function(fit, ncomp) {
  W <- loading.weights(fit)[, 1:ncomp, drop = FALSE]
  Tt <- scores(fit)[, 1:ncomp, drop = FALSE]
  q <- Yloadings(fit)[1, 1:ncomp]
  ssy <- q^2 * colSums(Tt^2)
  Wn <- sweep(W, 2, sqrt(colSums(W^2)), "/")
  sqrt(nrow(W) * (Wn^2 %*% ssy) / sum(ssy))[, 1]
}
vip_full <- vip(fit_full, lv_full)
# Direction from the training medians (a PLS coefficient sign can flip when
# metabolites are correlated, so it is not a reliable "up/down" label).
higher_in <- function(Xm, yy) ifelse(apply(Xm[yy == "Male", , drop = FALSE], 2, median) >
                                     apply(Xm[yy == "Female", , drop = FALSE], 2, median),
                                     "higher in Male", "higher in Female")
vip_tab <- data.frame(metabolite = names(vip_full), VIP = vip_full,
                      direction = higher_in(Xtr, ytr)[names(vip_full)])
vip_tab <- vip_tab[order(-vip_tab$VIP), ]
log_msg("Metabolites with VIP > 1: %d", sum(vip_tab$VIP > 1))
save_tab(vip_tab, "09_vip_ranking_full_model.csv")
top25 <- head(vip_tab, 25)
p <- ggplot(top25, aes(reorder(metabolite, VIP), VIP, fill = direction)) + geom_col() +
  geom_hline(yintercept = 1, linetype = 2) + coord_flip() +
  scale_fill_manual(values = c("higher in Male" = COL_SEX[["Male"]], "higher in Female" = COL_SEX[["Female"]])) +
  labs(title = "Top 25 metabolites by VIP (PLS-DA, all metabolites, training)",
       x = NULL, fill = NULL)
save_fig(p, "09_vip_top25.png", 7, 7)

## ---- src_rfe ----
# ---------------------------------------------------------------------------
# 10. Recursive Feature Elimination (RFE) guided by VIP
# ---------------------------------------------------------------------------
# Start with all metabolites. At each step: (1) choose #LV by CV,
# (2) record CV AUC, (3) refit on the training set, compute VIPs and drop the
# RFE_DROP fraction with the lowest VIP. Repeat down to RFE_MIN features.
run_rfe <- function(Xm, yy, reps = N_REPEATS, verbose = TRUE) {
  feats <- colnames(Xm); path <- list(); sets <- list()
  repeat {
    cv <- cv_plsda(Xm[, feats, drop = FALSE], yy, reps = reps)
    lv <- pick_1se(cv$mean, cv$se)
    path[[length(path) + 1]] <- data.frame(n_features = length(feats), LV = lv,
                                           cv_auc = cv$mean[lv], se = cv$se[lv])
    sets[[as.character(length(feats))]] <- feats
    if (verbose) cat(sprintf("  RFE %3d features: LV=%d CV AUC=%.3f\n", length(feats), lv, cv$mean[lv]))
    if (length(feats) <= RFE_MIN) break
    fit <- fit_plsda(Xm[, feats, drop = FALSE], yy, max(lv, 1))
    v <- vip(fit, lv)
    n_drop <- max(1, floor(RFE_DROP * length(feats)))
    n_keep <- max(RFE_MIN, length(feats) - n_drop)
    feats <- names(sort(v, decreasing = TRUE))[1:n_keep]
  }
  path <- do.call(rbind, path)
  # optimal size: fewest features within 1 SE of the best CV AUC
  b <- which.max(path$cv_auc)
  ok <- which(path$cv_auc >= path$cv_auc[b] - path$se[b])
  best <- ok[which.min(path$n_features[ok])]
  list(path = path, sets = sets, best = best,
       features = sets[[as.character(path$n_features[best])]], lv = path$LV[best])
}
log_msg("Running RFE on the training set ...")
rfe <- run_rfe(Xtr, ytr)
rfe$path$selected <- seq_len(nrow(rfe$path)) == rfe$best
save_tab(rfe$path, "10_rfe_path.csv")
log_msg("RFE optimum: %d metabolites, %d LV, CV AUC %.3f (best CV AUC along path %.3f)",
        length(rfe$features), rfe$lv, rfe$path$cv_auc[rfe$best], max(rfe$path$cv_auc))
p <- ggplot(rfe$path, aes(n_features, cv_auc)) +
  geom_ribbon(aes(ymin = cv_auc - se, ymax = cv_auc + se), fill = "#2471A3", alpha = .2) +
  geom_line(colour = "#2471A3") + geom_point(aes(colour = selected), size = 2) +
  scale_colour_manual(values = c(`FALSE` = "#2471A3", `TRUE` = "red"), guide = "none") +
  scale_x_log10() +
  labs(title = "Recursive Feature Elimination (VIP-guided PLS-DA)",
       subtitle = sprintf("Red = selected subset: %d metabolites, %d LV (1-SE rule)",
                          length(rfe$features), rfe$lv),
       x = "Number of metabolites (log scale)", y = "CV AUC (mean +/- SE)")
save_fig(p, "10_rfe_curve.png")

## ---- src_final ----
# ---------------------------------------------------------------------------
# 11. Final model and external validation
# ---------------------------------------------------------------------------
sel <- rfe$features; lv_final <- rfe$lv
fit_final <- fit_plsda(Xtr[, sel, drop = FALSE], ytr, lv_final)
vip_final <- vip(fit_final, lv_final)
score_te  <- predict_plsda(fit_final, Xte[, sel, drop = FALSE], lv_final)
score_tr  <- predict_plsda(fit_final, Xtr[, sel, drop = FALSE], lv_final)
# Threshold: 0.5 is the natural midpoint of the 0/1 coding for balanced classes
pred_te <- factor(ifelse(score_te > 0.5, "Male", "Female"), levels(y))
cm <- table(Predicted = pred_te, True = yte)
print(cm)

# Baseline for comparison: model with ALL metabolites and its own #LV
score_te_full <- predict_plsda(fit_plsda(Xtr, ytr, lv_full), Xte, lv_full)

roc_te      <- roc(yte, score_te,      levels = c("Female", "Male"), direction = "<", quiet = TRUE)
roc_te_full <- roc(yte, score_te_full, levels = c("Female", "Male"), direction = "<", quiet = TRUE)
roc_cv      <- roc(ytr, cv_plsda(Xtr[, sel, drop = FALSE], ytr, max_lv = lv_final)$oof[, lv_final],
                   levels = c("Female", "Male"), direction = "<", quiet = TRUE)

final_features <- data.frame(metabolite = sel, VIP_final = vip_final[sel],
                             coef = coef(fit_final, ncomp = lv_final)[sel, 1, 1])
final_features$direction <- higher_in(Xtr, ytr)[sel]
final_features <- merge(final_features, uni[, c("metabolite", "p_mw", "p_bh", "auc", "fc_MF")])
final_features <- final_features[order(-final_features$VIP_final), ]
save_tab(final_features, "11_final_selected_features.csv")

## ---- src_uncertainty ----
# ---------------------------------------------------------------------------
# 12. Figure-of-merit uncertainty
# ---------------------------------------------------------------------------
# (a) AUC CI: DeLong (analytical) and stratified bootstrap
ci_delong <- ci.auc(roc_te, method = "delong")
ci_boot   <- ci.auc(roc_te, method = "bootstrap", boot.n = N_BOOT, boot.stratified = TRUE)
# (b) Accuracy, sensitivity (Male = positive), specificity: exact binomial CIs
bci <- function(x, n) { b <- binom.test(x, n); c(x / n, b$conf.int) }
TP <- cm["Male", "Male"]; TN <- cm["Female", "Female"]
acc  <- bci(TP + TN, sum(cm))
sens <- bci(TP, sum(yte == "Male"))
spec <- bci(TN, sum(yte == "Female"))
bal  <- (sens[1] + spec[1]) / 2
metrics <- data.frame(
  metric = c("AUC (DeLong)", "AUC (bootstrap)", "Accuracy", "Sensitivity (Male)", "Specificity (Female)",
             "Balanced accuracy", "AUC all-metabolite model", "CV AUC selected model (training)"),
  estimate = c(auc(roc_te), auc(roc_te), acc[1], sens[1], spec[1], bal, auc(roc_te_full), auc(roc_cv)),
  lower = c(ci_delong[1], ci_boot[1], acc[2], sens[2], spec[2], NA, ci.auc(roc_te_full)[1], ci.auc(roc_cv)[1]),
  upper = c(ci_delong[3], ci_boot[3], acc[3], sens[3], spec[3], NA, ci.auc(roc_te_full)[3], ci.auc(roc_cv)[3]))
print(metrics, digits = 3)
save_tab(metrics, "12_external_validation_metrics.csv")

## ---- src_permutation ----
# (c) Permutation test: is the CV AUC better than chance? Labels are
#     permuted and the LV selection is repeated each time (all metabolites,
#     so the test is not biased by feature selection).
log_msg("Permutation test (%d permutations) ...", N_PERM)
perm_auc <- replicate(N_PERM, {
  yp <- sample(ytr); cvp <- cv_plsda(Xtr, yp, reps = 1)
  max(cvp$mean)                        # most favourable #LV for the null
})
cv_obs <- cv_plsda(Xtr, ytr, reps = 1); obs_auc <- max(cv_obs$mean)
p_perm <- (sum(perm_auc >= obs_auc) + 1) / (N_PERM + 1)
log_msg("Permutation: observed CV AUC %.3f, null mean %.3f, p = %.4f",
        obs_auc, mean(perm_auc), p_perm)
save_tab(data.frame(perm_auc = perm_auc), "12_permutation_null.csv")
p <- ggplot(data.frame(a = perm_auc), aes(a)) +
  geom_histogram(bins = 30, fill = "grey60", colour = "white") +
  geom_vline(xintercept = obs_auc, colour = "red", linewidth = 1) +
  labs(title = "Permutation test of the PLS-DA model (training CV AUC)",
       subtitle = sprintf("Red = observed CV AUC %.3f; p = %.4f (%d permutations)", obs_auc, p_perm, N_PERM),
       x = "CV AUC with permuted sex labels", y = "Count")
save_fig(p, "12_permutation_test.png")

## ---- src_repeated ----
# (d) Repeated hold-out: rerun the WHOLE pipeline (split, LV choice, RFE,
#     final fit) on N_SPLITS random stratified splits. The spread of the
#     test AUCs shows how much the result depends on one particular split.
log_msg("Repeated hold-out (%d splits of the full pipeline) ...", N_SPLITS)
# shortcut: reps = 2 (not N_REPEATS = 5) inside each split to keep runtime ~3 min; use N_REPEATS for the final submission run if time allows.
rep_res <- lapply(1:N_SPLITS, function(s) {
  te <- sort(strat_split(y, TEST_FRACTION)); tr <- setdiff(seq_along(y), te)
  r  <- run_rfe(Xl[tr, ], y[tr], reps = 2, verbose = FALSE)
  f  <- fit_plsda(Xl[tr, r$features, drop = FALSE], y[tr], r$lv)
  sc <- predict_plsda(f, Xl[te, r$features, drop = FALSE], r$lv)
  cvf <- cv_plsda(Xl[tr, ], y[tr], reps = 2); lvf <- pick_1se(cvf$mean, cvf$se)
  scf <- predict_plsda(fit_plsda(Xl[tr, ], y[tr], lvf), Xl[te, ], lvf)
  list(res = data.frame(split = s, n_features = length(r$features), LV = r$lv,
                        test_auc_rfe = auc_fast(sc, y[te]), test_auc_all = auc_fast(scf, y[te]),
                        test_acc_rfe = mean((sc > .5) == (y[te] == "Male"))),
       feats = r$features, te = te)     # te recorded only (used by section 14)
})
rep_tab <- do.call(rbind, lapply(rep_res, `[[`, "res"))
save_tab(rep_tab, "12_repeated_holdout.csv")
sel_freq <- sort(table(unlist(lapply(rep_res, `[[`, "feats"))), decreasing = TRUE) / N_SPLITS
sel_freq <- data.frame(metabolite = names(sel_freq), freq = as.numeric(sel_freq))
save_tab(sel_freq, "12_selection_stability.csv")
log_msg("Repeated hold-out test AUC: RFE model %.3f +/- %.3f (median %d features); all-metabolite model %.3f +/- %.3f",
        mean(rep_tab$test_auc_rfe), sd(rep_tab$test_auc_rfe), median(rep_tab$n_features),
        mean(rep_tab$test_auc_all), sd(rep_tab$test_auc_all))
rh <- rbind(data.frame(model = "RFE-selected", auc = rep_tab$test_auc_rfe),
            data.frame(model = "All metabolites", auc = rep_tab$test_auc_all))
p <- ggplot(rh, aes(model, auc, fill = model)) + geom_boxplot(width = .5, alpha = .6, outlier.shape = NA) +
  geom_jitter(width = .1, size = 1.5) + guides(fill = "none") +
  geom_hline(yintercept = .5, linetype = 2) +
  labs(title = sprintf("Test AUC over %d repeated hold-out splits", N_SPLITS),
       subtitle = "Whole pipeline re-run on every split (2 CV repeats per split)",
       x = NULL, y = "External test AUC")
save_fig(p, "12_repeated_holdout.png", 6, 5)
p <- ggplot(head(sel_freq, 25), aes(reorder(metabolite, freq), 100 * freq)) +
  geom_col(fill = "#2471A3") + coord_flip() +
  labs(title = "Selection stability: how often RFE kept each metabolite",
       subtitle = sprintf("Across %d repeated hold-out splits", N_SPLITS),
       x = NULL, y = "Selected in % of splits")
save_fig(p, "12_selection_stability.png", 7, 7)

## ---- src_final_figs ----
# ROC figure: test set (selected & all), CV on training
roc_df <- function(r, lab) data.frame(fpr = 1 - r$specificities, tpr = r$sensitivities,
                                      curve = sprintf("%s (AUC %.2f)", lab, auc(r)))
rd <- rbind(roc_df(roc_te, "Test, selected features"),
            roc_df(roc_te_full, "Test, all metabolites"),
            roc_df(roc_cv, "Training CV, selected features (optimistic)"))
p <- ggplot(rd, aes(fpr, tpr, colour = curve)) + geom_path(linewidth = 1) +
  geom_abline(linetype = 2, colour = "grey50") + coord_equal() +
  scale_colour_manual(values = c("grey55", "#27AE60", "#2471A3")) +
  labs(title = "ROC curves of the final PLS-DA model",
       subtitle = sprintf("External test AUC %.3f (95%% DeLong CI %.3f-%.3f)",
                          auc(roc_te), ci_delong[1], ci_delong[3]),
       x = "1 - Specificity (Female misclassified)", y = "Sensitivity (Male detected)", colour = NULL) +
  theme(legend.position = "bottom", legend.direction = "vertical")
save_fig(p, "11_roc_final.png", 6, 6.5)

pd <- data.frame(score = c(score_tr, score_te), sex = c(ytr, yte),
                 set = rep(c("Training (fitted)", "External test"), c(length(ytr), length(yte))))
p <- ggplot(pd, aes(sex, score, colour = sex)) + geom_jitter(width = .15, size = 2) +
  geom_hline(yintercept = .5, linetype = 2) + facet_wrap(~ factor(set, c("Training (fitted)", "External test"))) +
  scale_colour_manual(values = COL_SEX) + guides(colour = "none") +
  labs(title = "Predicted PLS-DA score (Male = 1, Female = 0)", x = NULL, y = "Predicted score")
save_fig(p, "11_prediction_scores.png", 7, 4.5)

# Heatmap of the selected metabolites (all samples, autoscaled)
hm <- scale(Xl[, sel, drop = FALSE])
ann <- data.frame(Sex = y, Set = ifelse(seq_along(y) %in% test_idx, "test", "train"),
                  row.names = rownames(Xl))
pheatmap(t(pmin(pmax(hm, -3), 3))[, order(y)], cluster_cols = FALSE, show_colnames = FALSE,
         annotation_col = ann, annotation_colors = list(Sex = COL_SEX[1:2],
         Set = c(train = "grey80", test = "black")), fontsize_row = 6,
         main = "Selected metabolites (autoscaled log10, samples ordered by sex)",
         filename = file.path(FIG_DIR, "11_heatmap_selected.png"), width = 9, height = 8)

## ---- src_paper ----
# ---------------------------------------------------------------------------
# 13. Comparison with the published study (prior art)
# ---------------------------------------------------------------------------
# (a) Our univariate test on ALL samples (as the paper did) vs the paper's
#     p-values and VIPs, matched by BinBase id.
paper <- suppressMessages(read_excel(PAPER_FILE, skip = 7, .name_repair = "minimal"))
paper <- as.data.frame(paper)[, 1:12]
names(paper) <- c("index", "inchikey", "ret_index", "quant_mz", "bb_id", "pubchem", "kegg",
                  "known", "paper_VIP", "paper_RSD", "paper_p", "paper_p_adj")
paper$bb_id <- as.integer(paper$bb_id)
uni_all <- univariate(Xl, y)
uni_all$bb_id <- annot$bb_id[match(uni_all$metabolite, annot$label)]
cmp <- merge(uni_all, paper[, c("bb_id", "paper_VIP", "paper_RSD", "paper_p", "paper_p_adj")], by = "bb_id")
cmp$our_VIP_train <- vip_full[cmp$metabolite]
r_p   <- cor(-log10(cmp$p_mw), -log10(cmp$paper_p), method = "spearman")
r_vip <- cor(cmp$our_VIP_train, cmp$paper_VIP, method = "spearman")
log_msg("Agreement with paper (n=%d matched): Spearman rho p-values %.2f, VIP %.2f",
        nrow(cmp), r_p, r_vip)
log_msg("All-sample BH-FDR<0.05: ours %d, paper %d", sum(cmp$p_bh < .05), sum(cmp$paper_p_adj < .05))
save_tab(cmp[order(cmp$p_mw), ], "13_comparison_with_paper.csv")

p <- ggplot(cmp, aes(-log10(paper_p), -log10(p_mw), colour = known)) +
  geom_abline(linetype = 2) + geom_point(alpha = .7) +
  geom_text_repel(seed = 42, data = subset(cmp, p_bh < .05 & known), aes(label = metabolite),
                  size = 2.8, show.legend = FALSE, max.overlaps = 30) +
  scale_colour_manual(values = c(`TRUE` = "#2471A3", `FALSE` = "grey60"),
                      labels = c(`TRUE` = "identified", `FALSE` = "unknown")) +
  labs(title = "Our Mann-Whitney p-values vs the published ones (all samples)",
       subtitle = sprintf("Spearman rho = %.2f over %d metabolites", r_p, nrow(cmp)),
       x = "-log10 p (paper)", y = "-log10 p (this project)", colour = NULL)
save_fig(p, "13_pvalues_vs_paper.png", 7, 6)

# (b) Metabolites highlighted in the paper and where they land in our analysis
paper_highlights <- c("alpha-ketoglutarate", "4-hydroxybutyric acid", "succinic acid", "malic acid",
                      "glycine", "citric acid", "2-hydroxyglutaric acid", "N-acetylaspartic acid",
                      "UDP-glucuronic acid", "fumaric acid", "stearic acid", "caprylic acid",
                      "capric acid", "pelargonic acid", "heptadecanoic acid", "xylose", "maltose",
                      "lyxose", "galactonic acid", "propane-1,3-diol")
match_name <- function(n) {
  alt <- c("alpha-ketoglutarate" = "alpha-ketoglutarate|2-ketoglutaric|oxoglutar",
           "4-hydroxybutyric acid" = "4-hydroxybutyric", "propane-1,3-diol" = "1,3-propanediol|propane-1,3-diol")
  pat <- if (n %in% names(alt)) alt[[n]] else paste0("^", gsub("([().+])", "\\\\\\1", n), "$")
  hit <- grep(pat, colnames(Xl), value = TRUE, ignore.case = TRUE); if (length(hit)) hit[1] else NA
}
hl <- data.frame(paper_name = paper_highlights, metabolite = sapply(paper_highlights, match_name))
hl <- merge(hl, uni_all[, c("metabolite", "p_mw", "p_bh", "fc_MF", "auc")], all.x = TRUE)
hl$our_VIP_rank <- match(hl$metabolite, vip_tab$metabolite)
hl$in_final_model <- hl$metabolite %in% sel
hl$rfe_stability <- sel_freq$freq[match(hl$metabolite, sel_freq$metabolite)]
hl <- hl[order(hl$p_mw), ]
print(hl, digits = 3)
save_tab(hl, "13_paper_highlighted_metabolites.csv")

## ---- src_batch ----
# ---------------------------------------------------------------------------
# 14. Batch effect: acquisition day
# ---------------------------------------------------------------------------
# The injections were acquired on 3 days and day is partly confounded with sex
# (and all QC pools were run on day 3), so QC RSD only measures within-day-3
# variability. Everything random is kept at the END of the script so the main
# analysis above is not altered.
log_msg("Batch effect: acquisition day ...")
day_by_group <- as.data.frame.matrix(table(day, group))
print(day_by_group)
save_tab(cbind(day = rownames(day_by_group), day_by_group), "14_day_by_group.csv")

# 14a. Kruskal-Wallis of every metabolite vs day (biological, outlier removed)
kw_p <- apply(Xl, 2, function(v) kruskal.test(v ~ factor(day_bio))$p.value)
day_kw <- data.frame(metabolite = colnames(Xl), p = kw_p, p_bh = p.adjust(kw_p, "BH"))
save_tab(day_kw, "14_day_kruskal.csv")
log_msg("Day effect (Kruskal-Wallis, %d biological samples): %d of %d metabolites p<0.05, %d BH<0.05",
        nrow(Xl), sum(day_kw$p < .05), nrow(day_kw), sum(day_kw$p_bh < .05))

# 14b. Which PC carries the day? (biological samples of pca_all)
ib <- match(rownames(Xl), rownames(pca_all$x))
pc_day_p <- sapply(1:5, function(k) kruskal.test(pca_all$x[ib, k] ~ factor(day_bio))$p.value)
log_msg("PC vs day (Kruskal p): %s", paste(sprintf("PC%d %.2g", 1:5, pc_day_p), collapse = ", "))
pcy <- 1 + which.min(pc_day_p[-1])            # PC1 on x, most day-associated other PC on y
sc_d <- data.frame(pca_all$x[, 1:5], day = day, group = group)
p <- ggplot(sc_d, aes(PC1, .data[[paste0("PC", pcy)]], colour = day, shape = group)) +
  geom_point(size = 2.2, alpha = .85) +
  labs(title = "PCA scores by acquisition day",
       subtitle = sprintf("All injections; PC%d is the PC most associated with day", pcy),
       x = sprintf("PC1 (%.1f%%)", ve_all[1]),
       y = sprintf("PC%d (%.1f%%)", pcy, ve_all[pcy]), colour = "Day (YYMMDD)", shape = "Group")
save_fig(p, "14_pca_by_day.png")

# 14c. Sensitivity analysis: day correction fitted on TRAINING data only.
# lm(x ~ day + sex): sex is in the model so the day offsets do not absorb the
# sex signal (sex is unbalanced across days). Only day coefficients are
# subtracted, from training and new samples alike (no leakage).
day_correct <- function(Xtr, ytr, dtr, Xnew, dnew) {
  dtr <- factor(dtr); B <- coef(lm(Xtr ~ dtr + ytr))
  off <- function(d) {                     # day offset per sample; unseen day -> 0
    M <- matrix(0, length(d), ncol(Xtr), dimnames = list(NULL, colnames(Xtr)))
    for (l in levels(dtr)[-1]) {
      i <- d %in% l; M[i, ] <- matrix(B[paste0("dtr", l), ], sum(i), ncol(Xtr), byrow = TRUE)
    }
    M
  }
  list(train = Xtr - off(as.character(dtr)), new = Xnew - off(as.character(dnew)))
}
day_tr <- day_bio[train_idx]; day_te <- day_bio[test_idx]
cc <- day_correct(Xtr, ytr, day_tr, Xte, day_te)

# Main split, corrected
rfe_c <- run_rfe(cc$train, ytr, verbose = FALSE)
fit_c <- fit_plsda(cc$train[, rfe_c$features, drop = FALSE], ytr, rfe_c$lv)
roc_c <- roc(yte, predict_plsda(fit_c, cc$new[, rfe_c$features, drop = FALSE], rfe_c$lv),
             levels = c("Female", "Male"), direction = "<", quiet = TRUE)
cv_c  <- cv_plsda(cc$train, ytr); lv_c <- pick_1se(cv_c$mean, cv_c$se)
roc_c_full <- roc(yte, predict_plsda(fit_plsda(cc$train, ytr, lv_c), cc$new, lv_c),
                  levels = c("Female", "Male"), direction = "<", quiet = TRUE)
ci_c <- ci.auc(roc_c, method = "delong")
log_msg("Day-corrected main split: RFE %d metabolites, %d LV, test AUC %.3f (DeLong %.3f-%.3f); all-metabolite AUC %.3f",
        length(rfe_c$features), rfe_c$lv, auc(roc_c), ci_c[1], ci_c[3], auc(roc_c_full))
log_msg("  uncorrected: %d metabolites, %d LV, test AUC %.3f (DeLong %.3f-%.3f); all-metabolite AUC %.3f",
        length(sel), lv_final, auc(roc_te), ci_delong[1], ci_delong[3], auc(roc_te_full))

# Repeated hold-out on the SAME splits as 12(d) (paired). The CV folds inside
# run_rfe / cv_plsda are drawn anew, so they still differ from 12(d).
log_msg("Repeated hold-out with day correction (%d splits, same test sets as 12d) ...", N_SPLITS)
rep_c <- lapply(1:N_SPLITS, function(s) {
  te <- rep_res[[s]]$te; tr <- setdiff(seq_along(y), te)
  cc <- day_correct(Xl[tr, ], y[tr], day_bio[tr], Xl[te, ], day_bio[te])
  r  <- run_rfe(cc$train, y[tr], reps = 2, verbose = FALSE)
  f  <- fit_plsda(cc$train[, r$features, drop = FALSE], y[tr], r$lv)
  sc <- predict_plsda(f, cc$new[, r$features, drop = FALSE], r$lv)
  cvf <- cv_plsda(cc$train, y[tr], reps = 2); lvf <- pick_1se(cvf$mean, cvf$se)
  scf <- predict_plsda(fit_plsda(cc$train, y[tr], lvf), cc$new, lvf)
  list(res = data.frame(split = s, n_features = length(r$features), LV = r$lv,
                        test_auc_rfe = auc_fast(sc, y[te]), test_auc_all = auc_fast(scf, y[te])),
       feats = r$features)
})
rep_c_tab <- do.call(rbind, lapply(rep_c, `[[`, "res"))
batch_sens <- data.frame(split = rep_tab$split,
  auc_rfe_uncorrected = rep_tab$test_auc_rfe, auc_rfe_corrected = rep_c_tab$test_auc_rfe,
  auc_all_uncorrected = rep_tab$test_auc_all, auc_all_corrected = rep_c_tab$test_auc_all,
  n_features_uncorrected = rep_tab$n_features, n_features_corrected = rep_c_tab$n_features)
save_tab(batch_sens, "14_batch_sensitivity.csv")
d_rfe <- batch_sens$auc_rfe_corrected - batch_sens$auc_rfe_uncorrected
d_all <- batch_sens$auc_all_corrected - batch_sens$auc_all_uncorrected
log_msg("Repeated hold-out test AUC, uncorrected: RFE %.3f +/- %.3f; all-metabolite %.3f +/- %.3f",
        mean(rep_tab$test_auc_rfe), sd(rep_tab$test_auc_rfe), mean(rep_tab$test_auc_all), sd(rep_tab$test_auc_all))
log_msg("Repeated hold-out test AUC, day-corrected: RFE %.3f +/- %.3f (median %d features); all-metabolite %.3f +/- %.3f",
        mean(rep_c_tab$test_auc_rfe), sd(rep_c_tab$test_auc_rfe), median(rep_c_tab$n_features),
        mean(rep_c_tab$test_auc_all), sd(rep_c_tab$test_auc_all))
log_msg("Paired difference corrected - uncorrected: RFE %.3f +/- %.3f (corrected higher in %d/%d splits); all-metabolite %.3f +/- %.3f (%d/%d)",
        mean(d_rfe), sd(d_rfe), sum(d_rfe > 0), N_SPLITS, mean(d_all), sd(d_all), sum(d_all > 0), N_SPLITS)

# Marker stability after correction
sel_freq_c <- sort(table(unlist(lapply(rep_c, `[[`, "feats"))), decreasing = TRUE) / N_SPLITS
sel_freq_c <- data.frame(metabolite = names(sel_freq_c), freq = as.numeric(sel_freq_c))
sel_freq_c$freq_uncorrected <- sel_freq$freq[match(sel_freq_c$metabolite, sel_freq$metabolite)]
sel_freq_c$direction <- higher_in(cc$train, ytr)[sel_freq_c$metabolite]
save_tab(sel_freq_c, "14_selection_stability_daycorrected.csv")
stable_unc <- sel_freq$metabolite[sel_freq$freq >= 0.9]
f_c <- sel_freq_c$freq[match(stable_unc, sel_freq_c$metabolite)]
log_msg("Markers with selection freq >= 0.9: %d uncorrected; %d of them keep freq >= 0.9 after day correction (%d corrected markers >= 0.9)",
        length(stable_unc), sum(f_c >= 0.9, na.rm = TRUE), sum(sel_freq_c$freq >= 0.9))
top10_c <- head(sel_freq_c, 10)
log_msg("Top 10 corrected markers: %s", paste(sprintf("%s (%.2f, %s)", top10_c$metabolite, top10_c$freq,
        sub("higher in ", "", top10_c$direction)), collapse = "; "))

# Univariate check on the corrected training set
uni_c <- univariate(cc$train, ytr)
log_msg("Day-corrected training univariate: %d BH<0.05 (uncorrected: %d)",
        sum(uni_c$p_bh < FDR_LEVEL), sum(uni$p_bh < FDR_LEVEL))
key_mets <- c("succinic acid", "malic acid", "N-acetylaspartic acid", "glycine",
              "alpha-ketoglutarate", "4-hydroxybutyric acid")
key_chk <- do.call(rbind, lapply(key_mets, function(n) {
  m <- match_name(n); a <- uni[uni$metabolite == m, ]; b <- uni_c[uni_c$metabolite == m, ]
  data.frame(metabolite = m, p_unc = a$p_mw, fc_unc = a$fc_MF, p_cor = b$p_mw, p_bh_cor = b$p_bh,
             fc_cor = b$fc_MF, same_direction = (a$fc_MF > 1) == (b$fc_MF > 1),
             keeps = (a$fc_MF > 1) == (b$fc_MF > 1) && b$p_mw < .05)
}))
for (i in seq_len(nrow(key_chk))) with(key_chk[i, ],
  log_msg("  %-22s p %.2g -> %.2g (BH %.2g), FC M/F %.2f -> %.2f, same direction %s, keeps p<0.05: %s",
          metabolite, p_unc, p_cor, p_bh_cor, fc_unc, fc_cor, same_direction, keeps))

## ---- src_save ----
# ---------------------------------------------------------------------------
# Save everything for the report
# ---------------------------------------------------------------------------
save(list = c("annot", "group", "X", "Xl", "y", "train_idx", "test_idx", "uni", "uni_all",
              "vip_tab", "rfe", "final_features", "metrics", "cm", "rep_tab", "sel_freq",
              "pca_var", "gauss", "out", "cmp", "hl", "perm_auc", "obs_auc", "p_perm", "lv_tab",
              "day", "day_bio", "day_by_group", "day_kw", "pc_day_p", "batch_sens", "sel_freq_c",
              "uni_c", "key_chk", "rfe_c",
              # extra objects used by Rmd_report/small_project_report.Rmd
              "TEST_FRACTION", "K_FOLDS", "N_REPEATS", "MAX_LV", "RFE_DROP", "RFE_MIN", "N_PERM",
              "N_BOOT", "N_SPLITS", "FDR_LEVEL", "X_all", "n_zero", "rsd_qc", "rsd_raw", "summ",
              "n80", "n90", "n_bs", "var_exp", "pc_sex_p", "split_tab", "ytr", "yte", "lv_full",
              "ci_delong", "ci_boot", "acc", "sens", "spec", "r_p", "r_vip", "rep_c_tab",
              "d_rfe", "d_all"),
     file = "output/results.RData")
writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")
log_msg("Done. Figures in %s, tables in %s", FIG_DIR, TAB_DIR)
