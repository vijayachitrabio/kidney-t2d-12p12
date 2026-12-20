#!/usr/bin/env Rscript
# Univariate LAVA statistics (observed and latent local heritability, p) for the block 1766 models of
# focal_lava_gates.R, with the same inputs and arguments.
# Usage: Rscript focal_univariate_metrics.R <reference_prefix> <dense_dir> <out_dir> <locfile> <overlap_tsv>
#                                           <updated_ldsc_csv> <lava_sumstats_dir> <t2dggi_hm3_sumstats>
#   See focal_lava_gates.R for the description of each argument.
suppressPackageStartupMessages({library(data.table); library(LAVA)})
a <- commandArgs(trailingOnly=TRUE)
if (length(a)!=8L) message("usage: Rscript focal_univariate_metrics.R <reference_prefix> <dense_dir> <out_dir> <locfile> ",
                           "<overlap_tsv> <updated_ldsc_csv> <lava_sumstats_dir> <t2dggi_hm3_sumstats>")
stopifnot(length(a)==8L)
reference <- a[1]; dense <- a[2]; out <- a[3]; dir.create(out,recursive=TRUE,showWarnings=FALSE)
sumstats <- a[7]; t2dggi_hm3 <- a[8]
block <- as.data.frame(fread(a[4])[LOC==1766])
overlap_matrix <- as.matrix(read.table(a[5],check.names=FALSE))
updated <- fread(a[6])
cases <- c(Renal=25890,ccRCC=14627,T2D=80154,T2DGGI=242283)
controls <- c(Renal=743585,ccRCC=738190,T2D=853816,T2DGGI=1569734)
ans <- list()
for (panel in c("HapMap3","Dense regional")) for (cancer in c("Renal","ccRCC")) for (diabetes in c("T2D","T2DGGI")) {
  id <- c(cancer,diabetes)
  intercept <- if (diabetes=="T2D") overlap_matrix[cancer,diabetes] else updated[endpoint==cancer,updated_intercept]
  files <- if (panel=="Dense regional") file.path(dense,paste0(id,".sumstats.gz")) else
    c(file.path(sumstats,paste0(cancer,".sumstats.gz")),if(diabetes=="T2D") file.path(sumstats,"T2D.sumstats.gz") else t2dggi_hm3)
  info <- data.table(phenotype=id,cases=unname(cases[id]),controls=unname(controls[id]),filename=files)
  mat <- matrix(c(1,intercept,intercept,1),2,2,dimnames=list(id,id))
  it <- tempfile(); mt <- tempfile(); fwrite(info,it,sep="\t"); write.table(mat,mt,sep="\t",col.names=NA,quote=FALSE)
  x <- process.input(it,mt,reference); unlink(c(it,mt)); l <- process.locus(block,x)
  u <- run.univ(l,phenos=id)
  ans[[length(ans)+1L]] <- data.table(panel=panel,cancer=cancer,diabetes=diabetes,intercept=intercept,
    snps=l$n.snps,trait=u$phen,h2_observed=u$h2.obs,h2_latent=u$h2.latent,ascertained=u$ascertained,p=u$p)
}
fwrite(rbindlist(ans),file.path(out,"focal_univariate_metrics.csv"),na="NA")
