## Shared settings and helper functions, sourced by every numbered script.
## Every script takes two command-line arguments:
##   Rscript <script>.R <data_dir> <out_dir>
##   <data_dir>: folder holding RCC_upload_final_raw_counts.h5ad (Li et al. 2022, Mendeley Data);
##               the GSE159115 files are downloaded to <data_dir>/GSE159115
##   <out_dir>:  output folder; the results, tables and figures subfolders are created inside it
CONFIG_ARGS <- commandArgs(trailingOnly = TRUE)
if (length(CONFIG_ARGS) != 2L) message("usage: Rscript <script>.R <data_dir> <out_dir>")
stopifnot(length(CONFIG_ARGS) == 2L)
LI_H5    <- file.path(CONFIG_ARGS[1], "RCC_upload_final_raw_counts.h5ad")
GEO_DIR  <- CONFIG_ARGS[1]
OUT      <- CONFIG_ARGS[2]
for (s in c("results", "tables", "figures")) dir.create(file.path(OUT, s), recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(lme4); library(ggrepel)
})
set.seed(1)

NON_CCRCC <- c("PD44714", "PD47172")   # benign cyst and oncocytoma, excluded
MIN_CELLS <- 50                        # minimum cells per patient x group for a pseudobulk value
EPI_GSE   <- c("PT-A", "PT-B", "PT-C", "TAL", "tAL", "DCT", "CNT", "IC-A", "IC-B", "IC-PC", "PC", "DL")
okabe     <- c(mal = "#D55E00", mye = "#0072B2", oth = "grey45", nrm = "grey60")

## Li et al.: drop non-ccRCC patients and low-quality cells; code the tissue of origin
prep_li <- function(d_all) {
  d <- d_all[annotation != "Low quality" & !patient %in% NON_CCRCC]
  d[, tis := fcase(tissue_desc == "Tumour", "core", tissue_desc == "Tumour-normal", "interface",
                   tissue_desc == "Normal kidney", "normal", tissue_desc == "Blood", "blood", default = "other")]
  d[]
}

## Pseudobulk CPM = 1e6 * summed BHLHE41 counts / summed total counts (x needs columns bhl, nCount)
pseudo <- function(x, by, minc = MIN_CELLS) {
  o <- x[, .(cells = .N, pos = sum(bhl > 0), b = sum(bhl), umi = sum(nCount)), by = by]
  o[, `:=`(cpm = 1e6 * b / umi, pct = 100 * pos / cells)][cells >= minc]
}

## Paired comparison of A vs B across patients (exact Wilcoxon when n >= 5)
pair_test <- function(a, b) {
  ok <- complete.cases(a, b); a <- a[ok]; b <- b[ok]; n <- length(a)
  up <- sum(a > b); dn <- sum(a < b)
  data.table(n_pairs = n, n_higher = up, n_lower = dn, n_tied = sum(a == b),
             median_A = round(median(a), 1), median_B = round(median(b), 1),
             p_wilcox = if (n >= 5) suppressWarnings(wilcox.test(a, b, paired = TRUE)$p.value) else NA_real_,
             p_sign   = if (up + dn > 0) binom.test(up, up + dn)$p.value else NA_real_)
}

## Cell-level malignant vs normal epithelium (descriptive; cells are not independent replicates)
## x needs columns patient, bhl, tot (total counts per cell), grp ("Malignant" / "Normal epithelium")
cell_compare <- function(x, label) {
  x <- copy(x)[, `:=`(pos = bhl > 0, ln = log1p(1e4 * bhl / tot))]
  x[, grp := factor(grp, levels = c("Normal epithelium", "Malignant"))]
  a <- x[grp == "Malignant"]; b <- x[grp == "Normal epithelium"]
  ft <- fisher.test(matrix(c(sum(a$pos), sum(!a$pos), sum(b$pos), sum(!b$pos)), 2, byrow = TRUE))
  wt <- wilcox.test(a$ln, b$ln, exact = FALSE)
  pooled <- data.table(dataset = label, cells_mal = nrow(a), cells_norm = nrow(b),
                       pct_mal = round(100 * mean(a$pos), 1), pct_norm = round(100 * mean(b$pos), 1),
                       mean_ln_mal = round(mean(a$ln), 3), mean_ln_norm = round(mean(b$ln), 3),
                       OR_fisher = round(unname(ft$estimate), 1), OR_lo = round(ft$conf.int[1], 1), OR_hi = round(ft$conf.int[2], 1),
                       p_fisher = ft$p.value, AUC_wilcox = round(unname(wt$statistic) / (nrow(a) * nrow(b)), 3), p_wilcox = wt$p.value)
  both <- x[, uniqueN(grp), by = patient][V1 == 2, patient]
  mm <- tryCatch(glmer(pos ~ grp + (1 | patient), data = x[patient %in% both], family = binomial), error = function(e) NULL)
  mixed <- if (!is.null(mm)) {
    s <- summary(mm)$coefficients["grpMalignant", ]
    data.table(dataset = label, patients = length(both), OR = round(exp(unname(s[1])), 1),
               OR_lo = round(exp(unname(s[1] - 1.96 * s[2])), 1), OR_hi = round(exp(unname(s[1] + 1.96 * s[2])), 1),   # Wald 95% CI
               p = unname(s[4]), re_sd = round(as.data.frame(VarCorr(mm))$sdcor[1], 3), singular = isSingular(mm),
               converged = isTRUE(mm@optinfo$conv$opt == 0) && length(mm@optinfo$conv$lme4) == 0)
  } else NULL
  within <- x[patient %in% both, {
    A <- pos[grp == "Malignant"]; B <- pos[grp == "Normal epithelium"]
    .(n_mal = length(A), n_norm = length(B), pct_mal = round(100 * mean(A), 1), pct_norm = round(100 * mean(B), 1),
      p_fisher = fisher.test(matrix(c(sum(A), sum(!A), sum(B), sum(!B)), 2, byrow = TRUE))$p.value)
  }, by = patient][, higher_in_malignant := pct_mal > pct_norm][]
  list(pooled = pooled, mixed = mixed, within = within)
}

sv <- function(p, name, w, h, pdf = TRUE) {
  if (pdf) ggsave(file.path(OUT, "figures", paste0(name, ".pdf")), p, width = w, height = h, units = "mm",
                  device = if (capabilities("cairo")) cairo_pdf else "pdf")
  ggsave(file.path(OUT, "figures", paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 300)
}
