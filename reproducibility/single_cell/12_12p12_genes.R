## 12p12.1 genes (BHLHE41, RASSF8, SSPN, ITPR2): patient-level malignant vs normal epithelium in both datasets
## Usage: Rscript 12_12p12_genes.R <data_dir> <out_dir>. Writes only tables/12p12_genes.csv and sessionInfo_12p12_genes.txt.
## Locate 00_config.R next to this script (run with Rscript).
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script_file)), "00_config.R"))
library(rhdf5); library(Seurat)
G4 <- c("BHLHE41", "RASSF8", "SSPN", "ITPR2")

## Li et al.: add the genes to the saved cell table (same cell order as the h5ad)
d_all <- readRDS(file.path(OUT, "results", "li2022_cells.rds"))
vn   <- as.character(h5read(LI_H5, "var/_index"))
ip   <- h5read(LI_H5, "X/indptr", bit64conversion = "double")
nobs <- length(h5read(LI_H5, "obs/_index"))
stopifnot(nrow(d_all) == nobs, identical(d_all$cell, as.character(h5read(LI_H5, "obs/_index"))))
get_gene <- function(sym) {
  j <- match(sym, vn); x <- numeric(nobs); s <- ip[j]; e <- ip[j + 1]
  if (e > s) {
    idx <- as.integer(h5read(LI_H5, "X/indices", index = list((s + 1):e)))
    x[idx + 1] <- as.numeric(h5read(LI_H5, "X/data", index = list((s + 1):e)))
  }
  x
}
for (g in setdiff(G4, "BHLHE41")) set(d_all, j = g, value = if (g %in% vn) get_gene(g) else rep(NA_real_, nobs))
d <- prep_li(d_all); d[, tot := nCount]
mal_li <- d[broad_type == "RCC" & tis == "core"]
nrm_li <- d[broad_type %in% c("Epi_PT", "Epi_non-PT") & tis == "normal"]

## GSE159115: read the same genes from the 10x files and add them to the saved cell table
keep <- readRDS(file.path(OUT, "results", "gse159115_cells.rds"))
h5f  <- list.files(file.path(GEO_DIR, "GSE159115", "raw"), "\\.h5$", full.names = TRUE); stopifnot(length(h5f) == 14)
one <- function(p) {
  id <- sub("^GSM[0-9]+_(SI_[0-9]+)_.*$", "\\1", basename(p))
  m <- Read10X_h5(p); if (is.list(m)) m <- m[[1]]
  gg <- intersect(G4, rownames(m))
  data.table(cell = paste0(id, "_", colnames(m)), as.matrix(t(m[gg, , drop = FALSE])))
}
nw <- rbindlist(lapply(h5f, one), fill = TRUE)
for (g in setdiff(G4, "BHLHE41"))
  set(keep, j = g, value = if (g %in% names(nw)) nw[[g]][match(keep$cell, nw$cell)] else rep(NA_real_, nrow(keep)))
keep[, tot := lib]
mal_gs <- keep[tissue == "ccRCC" & anno == "Tumor"]
nrm_gs <- keep[tissue == "normal" & anno %in% EPI_GSE]

## One row per gene and dataset: patient-level CPM, paired n, exact paired Wilcoxon, pooled detection over paired patients
gene_row <- function(mal, nrm, g, ds) {
  if (all(is.na(mal[[g]]))) return(data.table(dataset = ds, gene = g, note = "not in matrix"))
  f <- function(x) x[, .(cells = .N, pos = sum(get(g) > 0), cpm = 1e6 * sum(get(g)) / sum(tot)), by = patient][cells >= MIN_CELLS]
  m <- merge(f(mal), f(nrm), by = "patient", suffixes = c("_mal", "_norm"))
  dif <- m$cpm_mal - m$cpm_norm
  p <- if (any(dif == 0)) NA_real_ else wilcox.test(m$cpm_mal, m$cpm_norm, paired = TRUE, exact = TRUE)$p.value
  data.table(dataset = ds, gene = g, paired_n = nrow(m),
             median_mal_cpm = round(median(m$cpm_mal), 1), median_norm_cpm = round(median(m$cpm_norm), 1),
             k_higher = sum(dif > 0), p_exact = p,
             det_mal_pct = round(100 * sum(m$pos_mal) / sum(m$cells_mal), 1),
             det_norm_pct = round(100 * sum(m$pos_norm) / sum(m$cells_norm), 1),
             note = fifelse(nrow(m) < 5, "directional only", if (is.na(p)) "tied or zero differences, no exact p" else ""))
}
res <- rbindlist(c(lapply(G4, function(g) gene_row(mal_li, nrm_li, g, "Li 2022")),
                   lapply(G4, function(g) gene_row(mal_gs, nrm_gs, g, "GSE159115"))), fill = TRUE)
print(res)
fwrite(res, file.path(OUT, "tables", "12p12_genes.csv"))
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_12p12_genes.txt"))
