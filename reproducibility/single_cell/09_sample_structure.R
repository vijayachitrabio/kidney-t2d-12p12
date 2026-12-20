## Sample structure (Table S13), sequencing depth and detection-vs-CPM concordance
## Locate 00_config.R next to this script (run with Rscript).
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script_file)), "00_config.R"))
d <- prep_li(readRDS(file.path(OUT, "results", "li2022_cells.rds")))
mal <- d[broad_type == "RCC" & tis == "core"]
nrm <- d[broad_type %in% c("Epi_PT", "Epi_non-PT") & tis == "normal"]
k    <- readRDS(file.path(OUT, "results", "gse159115_cells.rds"))
kmal <- k[tissue == "ccRCC" & anno == "Tumor"]; knrm <- k[tissue == "normal" & anno %in% EPI_GSE]

tab <- function(ids, m, n) {
  T <- data.table(patient = ids)
  T <- merge(T, m[, .(n_malignant = .N), by = patient], by = "patient", all.x = TRUE)
  T <- merge(T, n[, .(n_normal_epi = .N), by = patient], by = "patient", all.x = TRUE)
  T[is.na(n_malignant), n_malignant := 0L][is.na(n_normal_epi), n_normal_epi := 0L][order(patient)]
}
summ <- function(T, label) T[, .(dataset = label, patients = .N,
                                 malignant_any = sum(n_malignant > 0), malignant_min50 = sum(n_malignant >= MIN_CELLS),
                                 normal_any = sum(n_normal_epi > 0), normal_min50 = sum(n_normal_epi >= MIN_CELLS),
                                 paired_any = sum(n_malignant > 0 & n_normal_epi > 0),
                                 paired_min50 = sum(n_malignant >= MIN_CELLS & n_normal_epi >= MIN_CELLS))]
LI <- tab(sort(unique(d$patient)), mal, nrm)
GS <- tab(sort(unique(k$patient)), kmal, knrm)
cat("\nLi et al. per patient\n"); print(LI)
cat("\nGSE159115 per patient (incl. chromophobe)\n"); print(GS)
cat("\nGSE159115 samples per patient and tissue\n")
print(k[, .(samples = uniqueN(sample)), by = .(patient, tissue)][order(patient, tissue)])
S <- rbind(summ(LI, "Li 2022"), summ(GS, "GSE159115")); print(S)
fwrite(S,  file.path(OUT, "tables", "TableS13_sample_structure.csv"))
fwrite(LI, file.path(OUT, "tables", "Li2022_patient_counts.csv"))
fwrite(GS, file.path(OUT, "tables", "GSE159115_patient_counts.csv"))

T1 <- readRDS(file.path(OUT, "results", "T1_Li2022.rds")); T2 <- readRDS(file.path(OUT, "results", "res06_GSE159115.rds"))$T2
cat("\nSmallest paired group: Li", min(T1$n_mal, T1$n_norm), "| GSE159115", min(T2$n_mal, T2$n_norm), "\n")

dep <- rbind(mal[, .(dataset = "Li 2022", grp = "Malignant", umi = nCount)],
             nrm[, .(dataset = "Li 2022", grp = "Normal epithelium", umi = nCount)],
             kmal[, .(dataset = "GSE159115", grp = "Malignant", umi = lib)],
             knrm[, .(dataset = "GSE159115", grp = "Normal epithelium", umi = lib)])
depth <- dep[, .(cells = .N, median_UMI = median(umi), mean_UMI = round(mean(umi))), by = .(dataset, grp)]
cat("\nMedian UMI per cell\n"); print(depth)
fwrite(depth, file.path(OUT, "tables", "Depth_median_UMI.csv"))

U <- rbind(T1[, .(dataset = "Li 2022", pct = pct_mal, cpm = cpm_mal)], T1[, .(dataset = "Li 2022", pct = pct_norm, cpm = cpm_norm)],
           T2[, .(dataset = "GSE159115", pct = pct_mal, cpm = cpm_mal)], T2[, .(dataset = "GSE159115", pct = pct_norm, cpm = cpm_norm)])
rho <- U[, .(units = .N, rho = round(cor(pct, cpm, method = "spearman"), 3)), by = dataset]
cat("\nSpearman: % detected vs pseudobulk CPM\n"); print(rho)
fwrite(rho, file.path(OUT, "tables", "Spearman_detection_vs_CPM.csv"))
