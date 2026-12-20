#!/usr/bin/env Rscript
# Fixed-block stress test of the sampling covariance proxy used by LAVA (intercept x 0, 1, 2 at block 1766).
# Usage: Rscript lava_overlap_check.R <reference_prefix> <work_dir> <scan_dir> <locfile>
#   <scan_dir>: output directory of ungated_lava.R (ungated_lava_4990_tests.csv and {Renal,ccRCC}_input.tsv);
#               the sensitivity table is written there as well
#   <work_dir>: directory for the modified overlap matrices
#   <locfile>: GRCh37 LAVA block file (blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile)
suppressPackageStartupMessages({library(LAVA);library(data.table)})
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L) message("usage: Rscript lava_overlap_check.R <reference_prefix> <work_dir> <scan_dir> <locfile>")
stopifnot(length(args)==4L)
reference <- args[1]
w <- args[2]
out <- args[3]
dir.create(w,recursive=TRUE,showWarnings=FALSE)
block <- as.data.frame(fread(args[4])[LOC==1766])
recorded <- fread(file.path(out,"ungated_lava_4990_tests.csv"))[LOC==1766]
answer <- list()
for (cancer in c("Renal","ccRCC")) {
    id <- c(cancer,"T2D")
    ss0 <- recorded[cancer==id[1],intercept]
    for (multiplier in c(0,1,2)) {
        ss <- matrix(c(1,ss0*multiplier,ss0*multiplier,1),2,2,dimnames=list(id,id))
        config <- file.path(out,paste0(cancer,"_input.tsv"))
        matrix_file <- file.path(w,paste0(cancer,"_overlap_",multiplier,".tsv"))
        write.table(ss,matrix_file,sep="\t",quote=FALSE,col.names=NA)
        set.seed(20261210L+1766L+10000L*(cancer=="ccRCC"))
        x <- process.input(config,matrix_file,reference)
        l <- process.locus(block,x)
        stopifnot(l$n.snps==recorded[cancer==id[1],n_snps])
        b <- run.univ.bivar(l,phenos=id,univ.thresh=1e-4)$bivar
        answer[[length(answer)+1L]] <- data.table(cancer=cancer,intercept_multiplier=multiplier,
            supplied_intercept=ss[1,2],rho=b$rho,ci_low=b$rho.lower,ci_high=b$rho.upper,p=b$p,
            scan_adjusted_p=pmin(1,b$p*4990))
    }
}
a <- rbindlist(answer)
stopifnot(max(abs(a[intercept_multiplier==1,p]-recorded$p))<1e-12)
fwrite(a,file.path(out,"LAVA_12p12_1_intercept_sensitivity.csv"))
print(a)
