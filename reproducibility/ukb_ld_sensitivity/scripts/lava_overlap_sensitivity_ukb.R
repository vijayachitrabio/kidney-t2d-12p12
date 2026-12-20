#!/usr/bin/env Rscript
# UK Biobank fixed-block intercept stress test that retains rows when the univariate gate fails.
# Usage: Rscript lava_overlap_sensitivity_ukb.R <reference_prefix> <work_dir> <scan_dir> <locfile>
#   <scan_dir>: output directory of the UK Biobank run of ungated_lava.R (ungated_lava_4990_tests.csv and
#               {Renal,ccRCC}_input.tsv); the sensitivity table is written there as well
#   <work_dir>: directory for the modified overlap matrices
#   <locfile>: GRCh37 LAVA block file (blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile)
suppressPackageStartupMessages({library(LAVA);library(data.table)})
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L) message("usage: Rscript lava_overlap_sensitivity_ukb.R <reference_prefix> <work_dir> <scan_dir> <locfile>")
stopifnot(length(args)==4L)
reference <- args[1]; work <- args[2]; out <- args[3]
dir.create(work,recursive=TRUE,showWarnings=FALSE)
block <- as.data.frame(fread(args[4])[LOC==1766])
recorded <- fread(file.path(out,"ungated_lava_4990_tests.csv"))[LOC==1766]
stopifnot(nrow(recorded)==2L)
answer <- list()
for (cancer in c("Renal","ccRCC")) {
  id <- c(cancer,"T2D")
  base_intercept <- recorded[cancer==id[1],intercept]
  config <- file.path(out,paste0(cancer,"_input.tsv"))
  for (multiplier in c(0,1,2)) {
    supplied <- base_intercept*multiplier
    ss <- matrix(c(1,supplied,supplied,1),2,2,dimnames=list(id,id))
    matrix_file <- file.path(work,paste0(cancer,"_overlap_",multiplier,".tsv"))
    write.table(ss,matrix_file,sep="\t",quote=FALSE,col.names=NA)
    set.seed(20261210L+1766L+10000L*(cancer=="ccRCC"))
    x <- process.input(config,matrix_file,reference)
    l <- process.locus(block,x)
    stopifnot(!is.null(l),all(id %in% l$phenos))
    u <- run.univ(l,phenos=id)
    eligible <- all(is.finite(u$p) & u$p < 1e-4)
    biv <- if (eligible) run.bivar(l,phenos=id) else NULL
    has_bivar <- !is.null(biv) && nrow(biv)==1L
    answer[[length(answer)+1L]] <- data.table(
      cancer=cancer,intercept_multiplier=multiplier,supplied_intercept=supplied,
      n_snps=l$n.snps,local_h2_p_cancer=u$p[1],local_h2_p_T2D=u$p[2],
      eligible=eligible,rho=if(has_bivar) biv$rho else NA_real_,
      ci_low=if(has_bivar) biv$rho.lower else NA_real_,
      ci_high=if(has_bivar) biv$rho.upper else NA_real_,
      p=if(has_bivar) biv$p else NA_real_,
      scan_adjusted_p=if(has_bivar) pmin(1,biv$p*4990) else NA_real_,
      status=if(has_bivar) "estimated" else if(eligible) "bivariate estimate unavailable" else "failed univariate p < 1e-4 gate")
  }
}
result <- rbindlist(answer)
fwrite(result,file.path(out,"LAVA_12p12_1_intercept_sensitivity.csv"),na="NA")
print(result)
