#!/usr/bin/env Rscript
# Refit the 39 discovery LAVA pair-block hypotheses with the 1000 Genomes regional reference.
# Usage: Rscript lava_selected_blocks.R <selection_table> <locfile> <overlap_tsv> <selected_ldsc_table>
#                                       <lava_dir> <reference_prefix> <out_dir>
#   <selection_table>: S20_lava_original_vs_corrected.csv from selection_correction.py
#   <locfile>: GRCh37 LAVA block file (blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile)
#   <overlap_tsv>: LDSC intercept matrix used as the LAVA sample-overlap matrix (source_metadata/lava_sample_overlap.tsv)
#   <selected_ldsc_table>: discovery LDSC results for the selected pairs (Table S3, columns cancer, phenotype, intercept)
#   <lava_dir>: HapMap3 LAVA inputs {phenotype}.sumstats.gz
#   <reference_prefix>: PLINK LD reference prefix passed to LAVA
# The per-pair LAVA input and overlap files are written to <out_dir> together with lava_replay.csv.
suppressPackageStartupMessages(library(LAVA))
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=7L) message("usage: Rscript lava_selected_blocks.R <selection_table> <locfile> <overlap_tsv> ",
                              "<selected_ldsc_table> <lava_dir> <reference_prefix> <out_dir>")
stopifnot(length(args)==7L)
lava_dir <- args[5]
reference <- args[6]
out <- args[7]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
set.seed(20261205)
targets <- fread(args[1])
locs <- fread(args[2])
cov <- as.matrix(read.table(args[3],check.names=FALSE))
stopifnot(isSymmetric(cov),all(diag(cov)==1))
selected_ldsc <- fread(args[4])
pairs <- unique(targets[,.(cancer,phenotype)])
ncase <- c(Renal=25890,ccRCC=14627,Prostate=79148,T2D=80154)
nctrl <- c(Renal=743585,ccRCC=738190,Prostate=61106,T2D=853816)
res <- list()
for (i in seq_len(nrow(pairs))) {
  ca <- pairs$cancer[i]
  ph <- pairs$phenotype[i]
  id <- c(ca,ph)
  ss <- cov[id,id,drop=FALSE]
  # The overlap matrix must agree with the discovery LDSC intercept to its reported precision.
  stopifnot(abs(ss[1,2]-selected_ldsc[cancer==ca & phenotype==ph,intercept])<5.1e-5,
            all(eigen(ss,symmetric=TRUE,only.values=TRUE)$values>0))
  info <- data.table(phenotype=id,cases=unname(ncase[id]),controls=unname(nctrl[id]),
                     filename=file.path(lava_dir,paste0(id,".sumstats.gz")))
  overlap_path <- file.path(out,paste0("overlap_",i,".tsv"))
  info_path <- file.path(out,paste0("info_",i,".tsv"))
  write.table(ss,overlap_path,sep="\t",quote=FALSE,col.names=NA)
  fwrite(info,info_path,sep="\t",na="NA")
  input <- process.input(info_path,overlap_path,reference)
  for (j in which(targets$cancer==ca & targets$phenotype==ph)) {
    t <- targets[j]
    loc <- process.locus(as.data.frame(locs[LOC==t$LOC]),input)
    r <- t[,.(cancer,phenotype,LOC,p,rho,n_snps,protocol_included,protocol_significant)]
    r[, `:=`(intercept=ss[1,2],replay_snps=NA_integer_,univ_p_cancer=NA_real_,
              univ_p_phenotype=NA_real_,replay_p=NA_real_,replay_rho=NA_real_,status="no SNP intersection")]
    if (!is.null(loc) && loc$n.snps>=3) {
      f <- run.univ.bivar(loc,phenos=id,univ.thresh=1e-4)
      r[, `:=`(replay_snps=loc$n.snps,univ_p_cancer=f$univ$p[match(ca,f$univ$phen)],
                univ_p_phenotype=f$univ$p[match(ph,f$univ$phen)],status="univariate gate or model failure")]
      if (!is.null(f$bivar) && nrow(f$bivar)) {
        r[, `:=`(replay_p=f$bivar$p[1],replay_rho=f$bivar$rho[1],status="estimated")]
      }
    }
    res[[length(res)+1L]] <- r
  }
}
final <- rbindlist(res)
fwrite(final,file.path(out,"lava_replay.csv"))
stopifnot(nrow(final)==39,all(is.na(final$p)==is.na(final$replay_p)))
print(final[LOC==1766])
print(sessionInfo())
