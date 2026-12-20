## GSE159115 (Zhang et al.): per-patient comparison, cell-level model, PT states -> Tables S15 and S16
## Locate 00_config.R next to this script (run with Rscript).
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script_file)), "00_config.R"))
library(Seurat)   # used only for Read10X_h5 (needs hdf5r)
GSE <- file.path(GEO_DIR, "GSE159115"); dir.create(file.path(GSE, "raw"), recursive = TRUE, showWarnings = FALSE)
geo_get <- function(file) {
  dest <- file.path(GSE, file)
  if (!file.exists(dest)) download.file(sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE159nnn/GSE159115/suppl/%s", file), dest, mode = "wb")
  dest
}
if (length(list.files(file.path(GSE, "raw"), "\\.h5(\\.gz)?$")) == 0) untar(geo_get("GSE159115_RAW.tar"), exdir = file.path(GSE, "raw"))
for (x in list.files(file.path(GSE, "raw"), "\\.h5\\.gz$", full.names = TRUE)) R.utils::gunzip(x, overwrite = TRUE)
h5f <- list.files(file.path(GSE, "raw"), "\\.h5$", full.names = TRUE); stopifnot(length(h5f) == 14)

genes <- c("BHLHE41", "VCAM1", "HAVCR1", "PROM1", "SOX4", "CD24", "LRP2", "CUBN", "SLC34A1", "CA9")
one <- function(p) {
  id <- sub("^GSM[0-9]+_(SI_[0-9]+)_.*$", "\\1", basename(p))
  m <- Read10X_h5(p); if (is.list(m)) m <- m[[1]]
  g <- intersect(genes, rownames(m))
  data.table(cell = paste0(id, "_", colnames(m)), lib = as.numeric(Matrix::colSums(m)), as.matrix(t(m[g, , drop = FALSE])))
}
allc <- rbindlist(lapply(h5f, one), fill = TRUE)
ann <- rbindlist(lapply(c("ccRCC", "normal", "chRCC"), function(a)
  cbind(fread(geo_get(sprintf("GSE159115_%s_anno.csv.gz", a))), tissue = a)))
keep <- merge(ann, allc, by = "cell"); stopifnot(nrow(keep) == 29474)
keep[, bhl := BHLHE41]
print(keep[, .N, by = .(sample, patient, tissue)][order(patient, tissue)])

mg <- keep[tissue == "ccRCC" & anno == "Tumor"]; ng <- keep[tissue == "normal" & anno %in% EPI_GSE]
perg <- function(x) x[, .(n = .N, pct = 100 * mean(bhl > 0), cpm = 1e6 * sum(bhl) / sum(lib)), by = patient]
T2 <- merge(perg(mg), perg(ng), by = "patient", suffixes = c("_mal", "_norm"))[order(patient)]
T2r <- T2[, .(Patient = patient, N_malignant = n_mal, N_normal = n_norm, Pct_mal = round(pct_mal, 1), Pct_norm = round(pct_norm, 1),
              CPM_mal = round(cpm_mal, 1), CPM_norm = round(cpm_norm, 1))]
print(T2r); fwrite(T2r, file.path(OUT, "tables", "TableS15_GSE159115_per_patient.csv"))
cat("\nFour pairs: the smallest possible exact two-sided p is 0.125, so report direction only\n")

xg <- rbind(mg[, .(patient, bhl, tot = lib, grp = "Malignant")], ng[, .(patient, bhl, tot = lib, grp = "Normal epithelium")])
g159 <- cell_compare(xg, "GSE159115"); print(g159$pooled, digits = 3); print(g159$mixed); print(g159$within)
fwrite(g159$pooled, file.path(OUT, "tables", "GSE159115_cell_pooled.csv"))
fwrite(g159$mixed,  file.path(OUT, "tables", "GSE159115_cell_mixed.csv"))

pt <- keep[tissue == "normal" & anno %in% c("PT-A", "PT-B", "PT-C")]
PTt <- pt[, .(cells = .N, positive = sum(bhl > 0), pct = round(100 * mean(bhl > 0), 1), patients = uniqueN(patient)), by = anno][order(anno)]
PTp <- pt[, .(cells = .N, positive = sum(bhl > 0)), by = .(anno, patient)][order(anno, patient)]
print(PTt); print(PTp)
fwrite(PTt, file.path(OUT, "tables", "TablePT_PT_subtypes.csv"))
fwrite(PTp, file.path(OUT, "tables", "TablePT_PT_by_patient.csv"))

saveRDS(list(T2 = T2, g159 = g159, PTt = PTt, PTp = PTp), file.path(OUT, "results", "res06_GSE159115.rds"))
saveRDS(keep, file.path(OUT, "results", "gse159115_cells.rds"), compress = FALSE)
