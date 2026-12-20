#!/usr/bin/env Rscript
# Discovery 12p12.1 kidney cancer and T2D colocalization: coloc.abf at p12 = 1e-5 and SuSiE-coloc over the prior grid.
# Usage: Rscript coloc_selected_blocks.R <renal_block_rds> <renal_susie_rds> <ccrcc_block_rds> <ccrcc_susie_rds> <out_dir>
#   <*_block_rds>: discovery coloc inputs (RDS list with ds1, ds2 and coloc_res) for kidney cancer (P2) or
#                  clear-cell RCC (P11) versus T2D
#   <*_susie_rds>: discovery SuSiE fits for the same pair (RDS list with fit_c and fit_p)
suppressPackageStartupMessages(library(coloc))
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=5L) message("usage: Rscript coloc_selected_blocks.R <renal_block_rds> <renal_susie_rds> ",
                              "<ccrcc_block_rds> <ccrcc_susie_rds> <out_dir>")
stopifnot(length(args)==5L)
out_dir <- args[5]
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
cases <- c(P2="Renal",P11="ccRCC")
block_files <- c(P2=args[1],P11=args[3])
susie_files <- c(P2=args[2],P11=args[4])
out <- list()
for (code in names(cases)) {
  f <- block_files[[code]]
  stopifnot(file.exists(f))
  stored <- readRDS(f)
  abf <- coloc.abf(stored$ds1,stored$ds2,p1=1e-4,p2=1e-4,p12=1e-5)
  stopifnot(max(abs(abf$summary-stored$coloc_res$summary))<1e-8)
  fit <- readRDS(susie_files[[code]])
  stopifnot(isTRUE(fit$fit_c$converged),isTRUE(fit$fit_p$converged))
  for (prior in c(1e-6,5e-6,1e-5,5e-5)) {
    r <- coloc.susie(fit$fit_c,fit$fit_p,p1=1e-4,p2=1e-4,p12=prior)
    out[[length(out)+1L]] <- data.table(pair=code,cancer=cases[code],abf_H4=abf$summary[["PP.H4.abf"]],
      abf_overlap=abf$summary[["nsnps"]],p12=prior,H4=max(r$summary$PP.H4.abf),
      cancer_credible_sets=length(fit$fit_c$sets$cs),t2d_credible_sets=length(fit$fit_p$sets$cs))
  }
}
fwrite(rbindlist(out),file.path(out_dir,"original_coloc_replay.csv"))
print(sessionInfo())
