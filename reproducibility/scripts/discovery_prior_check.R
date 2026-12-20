#!/usr/bin/env Rscript
# Discovery-stage 12p12.1 disease coloc.abf comparison across the common prior grid.
# Usage: Rscript discovery_prior_check.R <renal_block_rds> <ccrcc_block_rds> <out_dir>
#   <renal_block_rds>, <ccrcc_block_rds>: discovery coloc inputs for kidney cancer (P2) and clear-cell RCC (P11)
#   versus T2D at 12p12.1, each an RDS list with ds1, ds2 and coloc_res.
suppressPackageStartupMessages({library(data.table);library(coloc)})
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) message("usage: Rscript discovery_prior_check.R <renal_block_rds> <ccrcc_block_rds> <out_dir>")
stopifnot(length(args)==3L)
out <- args[3]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
ranges <- c(P2="Renal",P11="ccRCC")
paths <- setNames(args[1:2],names(ranges))
ans <- rbindlist(lapply(names(ranges),function(code) {
  path <- paths[[code]]
  stopifnot(file.exists(path))
  stored <- readRDS(path)
  # Confirm that the stored inputs reproduce the stored discovery result at p12 = 1e-5.
  discovery <- coloc.abf(stored$ds1,stored$ds2,p1=1e-4,p2=1e-4,p12=1e-5)
  stopifnot(max(abs(discovery$summary-stored$coloc_res$summary))<1e-8)
  rbindlist(lapply(c(1e-6,5e-6,1e-5,5e-5),function(prior) {
    response <- as.data.table(as.list(coloc.abf(stored$ds1,stored$ds2,p1=1e-4,p2=1e-4,p12=prior)$summary))
    response[, `:=`(cancer=ranges[code],p12=prior)]
  }))
}))
fwrite(ans,file.path(out,"discovery_coloc_abf_prior_grid.csv"))
print(ans[p12==5e-6])
