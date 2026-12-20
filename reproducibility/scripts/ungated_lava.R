#!/usr/bin/env Rscript
# Selection-independent LAVA scan: both kidney cancer outcomes with T2D in all 2,495 autosomal blocks.
# Usage: Rscript ungated_lava.R <reference_prefix> <out_dir> <locfile> <overlap_tsv> <lava_sumstats_dir>
#   <reference_prefix>: PLINK LD reference prefix passed to LAVA
#   <locfile>: GRCh37 LAVA block file (blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile)
#   <overlap_tsv>: LDSC intercept matrix used as the LAVA sample-overlap matrix (source_metadata/lava_sample_overlap.tsv)
#   <lava_sumstats_dir>: HapMap3 LAVA inputs Renal.sumstats.gz, ccRCC.sumstats.gz and T2D.sumstats.gz
# The environment variable LAVA_BLOCK_WORKERS sets the number of forked workers per pair (default 3).
suppressPackageStartupMessages({library(LAVA); library(data.table)})
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=5L) message("usage: Rscript ungated_lava.R <reference_prefix> <out_dir> <locfile> <overlap_tsv> <lava_sumstats_dir>")
stopifnot(length(args)==5L)
reference <- args[1]
output <- args[2]
sumstats <- args[5]
dir.create(output, recursive=TRUE, showWarnings=FALSE)
loci <- fread(args[3])
stopifnot(nrow(loci)==2495L, !anyDuplicated(loci$LOC), all(loci$CHR %in% 1:22))
cov <- as.matrix(read.table(args[4],check.names=FALSE))
stopifnot(isSymmetric(cov),all(diag(cov)==1))
case_counts <- c(Renal=25890,ccRCC=14627,T2D=80154)
control_counts <- c(Renal=743585,ccRCC=738190,T2D=853816)
alpha <- .05/(2*nrow(loci))

scan_pair <- function(cancer) {
    id <- c(cancer,"T2D")
    phenotypes <- data.table(phenotype=id,cases=unname(case_counts[id]),
                             controls=unname(control_counts[id]),
                             filename=file.path(sumstats,paste0(id,".sumstats.gz")))
    ss <- cov[id,id,drop=FALSE]
    stopifnot(all(eigen(ss,symmetric=TRUE,only.values=TRUE)$values>0))
    info <- file.path(output,paste0(cancer,"_input.tsv"))
    overlap <- file.path(output,paste0(cancer,"_overlap.tsv"))
    fwrite(phenotypes, info, sep="\t")
    write.table(ss, overlap, sep="\t", quote=FALSE, col.names=NA)
    input <- process.input(info, overlap, reference)
    scan_block <- function(i) {
        # Per-block seed: 20261210 + block row index (equal to LOC), plus 10,000 for clear-cell RCC.
        set.seed(20261210L+i+10000L*(cancer=="ccRCC"))
        block <- as.data.frame(loci[i])
        result <- as.list(block)
        result <- c(list(cancer=cancer,phenotype="T2D"),result,
                    list(intercept=ss[1,2], n_snps=NA_integer_, K=NA_integer_,
                         h2obs_cancer=NA_real_, h2obs_T2D=NA_real_, univ_p_cancer=NA_real_,
                         univ_p_T2D=NA_real_, omega_cov=NA_real_, rho=NA_real_,
                         ci_low=NA_real_,ci_high=NA_real_,p=NA_real_,status="no usable locus",
                         warning=""))
        notes <- character()
        checked <- tryCatch(withCallingHandlers({
            loc <- process.locus(block,input)
            if (!is.null(loc)) {
                result$n_snps <- loc$n.snps
                result$K <- loc$K
                result$status <- "insufficient shared SNPs or usable phenotypes"
                if (loc$n.snps>=3 && all(id %in% loc$phenos)) {
                    univ <- run.univ(loc,phenos=id)
                    result$h2obs_cancer <- univ$h2.obs[1]
                    result$h2obs_T2D <- univ$h2.obs[2]
                    result$univ_p_cancer <- univ$p[1]
                    result$univ_p_T2D <- univ$p[2]
                    result$status <- "univariate gate"
                    # Univariate local heritability gate: p < 1e-4 for both phenotypes.
                    if (all(is.finite(univ$p) & univ$p<1e-4)) {
                        result$status <- "bivariate estimate unavailable"
                        biv <- run.bivar(loc,phenos=id)
                        if (!is.null(biv) && nrow(biv)==1L) {
                            result$omega_cov <- loc$omega[id[1],id[2]]
                            result$rho <- biv$rho
                            result$ci_low <- biv$rho.lower
                            result$ci_high <- biv$rho.upper
                            result$p <- biv$p
                            if (is.finite(result$p)) result$status <- "estimated"
                        }
                    }
                }
            }
            result
        }, warning=function(w) {
            notes <<- c(notes,conditionMessage(w))
            invokeRestart("muffleWarning")
        }), error=function(e) {
            result$status <- paste("error",conditionMessage(e),sep=": ")
            result
        })
        checked$warning <- paste(unique(notes),collapse=" | ")
        as.data.table(checked)
    }
    workers <- as.integer(Sys.getenv("LAVA_BLOCK_WORKERS", "3"))
    stopifnot(is.finite(workers),workers>=1L)
    partial <- parallel::mclapply(seq_len(nrow(loci)),scan_block,mc.cores=workers,mc.set.seed=FALSE)
    stopifnot(all(vapply(partial,is.data.table,logical(1))))
    ans <- rbindlist(partial)
    ans[, `:=`(alpha=alpha, adjusted_p=pmin(1,p*2*nrow(loci)),
               significant=!is.na(p) & p<alpha)]
    fwrite(ans,file.path(output,paste0(cancer,"_ungated_lava.csv")),na="NA")
    ans
}

parts <- parallel::mclapply(c("Renal","ccRCC"),scan_pair,mc.cores=2L,mc.set.seed=FALSE)
stopifnot(all(vapply(parts,is.data.table,logical(1))))
ans <- rbindlist(parts)
stopifnot(nrow(ans)==4990L,!anyDuplicated(ans[,.(cancer,LOC)]))
fwrite(ans,file.path(output,"ungated_lava_4990_tests.csv"),na="NA")
print(ans[,.(planned=.N,estimated=sum(status=="estimated"),hits=sum(significant)),by=cancer])
print(ans[LOC==1766 | significant,.(cancer,LOC,n_snps,rho,ci_low,ci_high,p,adjusted_p,significant,status)])
writeLines(capture.output(sessionInfo()),file.path(output,"lava_session.txt"))
