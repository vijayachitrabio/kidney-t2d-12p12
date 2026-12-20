#!/usr/bin/env Rscript
# Block 1766 (12p12.1) LAVA sensitivity: two SNP panels, two T2D releases and three univariate gates.
# Usage: Rscript focal_lava_gates.R <reference_prefix> <dense_dir> <out_dir> <locfile> <overlap_tsv>
#                                   <updated_ldsc_csv> <lava_sumstats_dir> <t2dggi_hm3_sumstats>
#   <reference_prefix>: PLINK LD reference prefix passed to LAVA
#   <dense_dir>: dense regional {Renal,ccRCC,T2D,T2DGGI}.sumstats.gz from prepare_focal_lava_inputs.py
#   <locfile>: GRCh37 LAVA block file (blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile)
#   <overlap_tsv>: LDSC intercept matrix used as the LAVA sample-overlap matrix (source_metadata/lava_sample_overlap.tsv)
#   <updated_ldsc_csv>: LDSC intercepts with T2D-GGI (source_metadata/updated_ldsc_comparison.csv)
#   <lava_sumstats_dir>: HapMap3 LAVA inputs Renal.sumstats.gz, ccRCC.sumstats.gz and T2D.sumstats.gz
#   <t2dggi_hm3_sumstats>: HapMap3 T2D-GGI input (T2DGGI.hm3.sumstats.gz from discovery_code/ldsc_updated.sh)
suppressPackageStartupMessages({library(data.table);library(LAVA)})
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=8L) message("usage: Rscript focal_lava_gates.R <reference_prefix> <dense_dir> <out_dir> <locfile> ",
                              "<overlap_tsv> <updated_ldsc_csv> <lava_sumstats_dir> <t2dggi_hm3_sumstats>")
stopifnot(length(args)==8L)
reference <- args[1]
dense <- args[2]
out <- args[3]
sumstats <- args[7]
t2dggi_hm3 <- args[8]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
block <- as.data.frame(fread(args[4])[LOC==1766])
overlap_matrix <- as.matrix(read.table(args[5],check.names=FALSE))
updated <- fread(args[6])
cases <- c(Renal=25890,ccRCC=14627,T2D=80154,T2DGGI=242283)
controls <- c(Renal=743585,ccRCC=738190,T2D=853816,T2DGGI=1569734)
ans <- list()
for (panel in c("HapMap3","Dense regional")) for (a in c("Renal","ccRCC")) for (t in c("T2D","T2DGGI")) {
    id <- c(a,t)
    intercept <- if (t=="T2D") overlap_matrix[a,t] else updated[endpoint==a,updated_intercept]
    file <- if (panel=="Dense regional") file.path(dense,paste0(id,".sumstats.gz")) else
        c(file.path(sumstats,paste0(a,".sumstats.gz")),
          if (t=="T2D") file.path(sumstats,"T2D.sumstats.gz") else t2dggi_hm3)
    info <- data.table(phenotype=id,cases=unname(cases[id]),controls=unname(controls[id]),filename=file)
    mat <- matrix(c(1,intercept,intercept,1),2,2,dimnames=list(id,id))
    item <- tempfile()
    m <- tempfile()
    fwrite(info,item,sep="\t")
    write.table(mat,m,sep="\t",col.names=NA,quote=FALSE)
    x <- process.input(item,m,reference)
    unlink(c(item,m))
    # Same per-block seed as the scan: 20261210 + LOC, plus 10,000 for clear-cell RCC.
    set.seed(20261210L+1766L+10000L*(a=="ccRCC"))
    l <- process.locus(block,x)
    stopifnot(!is.null(l),all(id %in% l$phenos))
    u <- run.univ(l,phenos=id)
    model <- if (all(u$p<1e-3)) run.bivar(l,phenos=id) else NULL
    for (gate in c(1e-5,1e-4,1e-3)) {
        pass <- all(u$p<gate)
        ans[[length(ans)+1L]] <- data.table(panel=panel,cancer=a,diabetes=t,intercept=intercept,
          snps=l$n.snps,local_h2_p_cancer=u$p[1],local_h2_p_diabetes=u$p[2],threshold=gate,
          eligible=pass,rho=if (pass) model$rho else NA_real_,
          lower=if (pass) model$rho.lower else NA_real_,upper=if (pass) model$rho.upper else NA_real_,
          p=if (pass) model$p else NA_real_,focal_Bonferroni_p=if (pass) min(1,2*model$p) else NA_real_)
    }
}
d <- rbindlist(ans)
fwrite(d,file.path(out,"focal_lava_t2dggi_and_gates.csv"),na="NA")
print(d)
