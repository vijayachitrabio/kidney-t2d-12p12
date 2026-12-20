## Li et al.: read the h5ad once; save cell metadata, selected genes (incl. ANGPTL4) and UMAP
## Locate 00_config.R next to this script (run with Rscript).
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script_file)), "00_config.R"))
library(rhdf5)
stopifnot(file.exists(LI_H5))
lsx  <- h5ls(LI_H5)
nobs <- length(h5read(LI_H5, "obs/_index"))
vn   <- as.character(h5read(LI_H5, "var/_index"))
ip   <- h5read(LI_H5, "X/indptr", bit64conversion = "double")
stopifnot(nobs == 270855, length(vn) == 19736, length(ip) == length(vn) + 1, "BHLHE41" %in% vn)

get_gene <- function(sym) {
  j <- match(sym, vn); x <- numeric(nobs); s <- ip[j]; e <- ip[j + 1]
  if (e > s) {
    idx <- as.integer(h5read(LI_H5, "X/indices", index = list((s + 1):e)))
    x[idx + 1] <- as.numeric(h5read(LI_H5, "X/data", index = list((s + 1):e)))
  }
  x
}

cat_cols <- lsx$name[lsx$group == "/obs/__categories"]
get_obs <- function(col) {
  x <- h5read(LI_H5, paste0("obs/", col))
  if (col %in% cat_cols) {
    lv <- as.character(h5read(LI_H5, paste0("obs/__categories/", col)))
    x <- as.integer(x); ifelse(x < 0, NA_character_, lv[x + 1])
  } else as.vector(x)
}
obs <- data.table(cell = as.character(h5read(LI_H5, "obs/_index")),
                  annotation = get_obs("annotation"), broad_type = get_obs("broad_type"), patient = get_obs("patient"),
                  region = get_obs("region"), tissue_desc = get_obs("summaryDescription"), sample = get_obs("orig.ident"),
                  nCount = as.numeric(get_obs("nCount_RNA")), pmt = as.numeric(get_obs("percent.mt")))

genes <- unique(c("BHLHE41", "BHLHE40",
                  "CA9", "NDUFA4L2", "LRP2", "CUBN", "EPCAM", "KRT8", "CD68", "CD163", "CD3D", "CD8A", "NKG7", "MS4A1", "JCHAIN",
                  "COL1A1", "VWF", "PECAM1",
                  "VEGFA", "EGLN3", "BNIP3", "EPAS1", "HIF1A", "FOS", "JUN", "HSPA1A", "DNAJB1", "ZFP36",
                  "VCAM1", "PROM1", "SOX4", "CD24", "SLC34A1", "ANGPTL4"))
cat("Genes not in this object:", setdiff(genes, vn), "\n")
G <- sapply(intersect(genes, vn), get_gene)
cells <- cbind(obs, as.data.table(G))
cells[, bhl := BHLHE41]

stopifnot(sum(cells$bhl > 0) == 6361, sum(cells$bhl) == 8042, max(cells$bhl) == 9)
cat("BHLHE41: positive cells", sum(cells$bhl > 0), "| total counts", sum(cells$bhl), "\n")
print(table(cells$broad_type)); print(table(cells$tissue_desc)); print(table(cells$patient))

um <- h5read(LI_H5, "obsm/X_umap"); if (nrow(um) == nobs) um <- t(um); stopifnot(ncol(um) == nobs)
saveRDS(cells, file.path(OUT, "results", "li2022_cells.rds"), compress = FALSE)
saveRDS(data.table(cell = obs$cell, u1 = um[1, ], u2 = um[2, ]), file.path(OUT, "results", "li2022_umap.rds"), compress = FALSE)
