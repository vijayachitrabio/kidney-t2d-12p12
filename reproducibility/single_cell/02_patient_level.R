## Li et al.: patient-level malignant vs normal epithelium (primary analysis) -> Table S14
## Locate 00_config.R next to this script (run with Rscript).
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script_file)), "00_config.R"))
d_all <- readRDS(file.path(OUT, "results", "li2022_cells.rds"))
cat("Low-quality cells removed (all patients):", d_all[annotation == "Low quality", .N], "\n")
d <- prep_li(d_all)
stopifnot(uniqueN(d$patient) == 10)
cat("Cells kept:", nrow(d), "| ccRCC patients:", uniqueN(d$patient), "\n")

mal <- d[broad_type == "RCC" & tis == "core"]
nrm <- d[broad_type %in% c("Epi_PT", "Epi_non-PT") & tis == "normal"]

per <- function(x) x[, .(n = .N, pct = 100 * mean(bhl > 0), cpm = 1e6 * sum(bhl) / sum(nCount)), by = patient]
T1 <- merge(per(mal), per(nrm), by = "patient", suffixes = c("_mal", "_norm"))[order(patient)]
T1r <- T1[, .(Patient = patient, N_malignant = n_mal, N_normal = n_norm,
              Pct_malignant_detected = round(pct_mal, 1), Pct_normal_detected = round(pct_norm, 1),
              CPM_malignant = round(cpm_mal, 1), CPM_normal = round(cpm_norm, 1))]
print(T1r)
fwrite(T1r, file.path(OUT, "tables", "TableS14_Li_per_patient.csv"))
saveRDS(T1, file.path(OUT, "results", "T1_Li2022.rds"))

m1 <- merge(pseudo(mal, "patient")[, .(patient, mal = cpm)], pseudo(nrm, "patient")[, .(patient, norm = cpm)], by = "patient")
P1 <- pair_test(m1$mal, m1$norm)
cat("\nMalignant (A) vs normal epithelium (B)\n"); print(P1)

sens <- rbindlist(lapply(c(25, 50, 100), function(mc) {
  m <- merge(pseudo(mal, "patient", mc)[, .(patient, mal = cpm)], pseudo(nrm, "patient", mc)[, .(patient, norm = cpm)], by = "patient")
  cbind(min_cells = mc, pair_test(m$mal, m$norm))
}))
cat("\nSensitivity to the minimum-cell rule\n"); print(sens)
saveRDS(list(P1 = P1, sens = sens), file.path(OUT, "results", "res02_patient_level.rds"))
fwrite(sens, file.path(OUT, "tables", "Li_min_cell_sensitivity.csv"))
