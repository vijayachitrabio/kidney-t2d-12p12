#!/usr/bin/env Rscript
# Kidney cancer and GlycA colocalization at the chr7 locus: coloc.abf over the prior grid, then SuSiE-coloc
# with 1000 Genomes European LD when coloc.abf PP.H4 > 0.5 at p12 = 1e-5.
# Usage: Rscript coloc_glyca.R <renal_chr7_tsv> <glyca_chr7_tsv> <chr7_dosage> <out_dir>
#   <renal_chr7_tsv>, <glyca_chr7_tsv>: chr7 regional extracts in GWAS Catalog summary-statistics format
#   <chr7_dosage>: eur_chr7_dosage.tsv.gz written by prepare_regional.py
suppressPackageStartupMessages(library(coloc))
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L) message("usage: Rscript coloc_glyca.R <renal_chr7_tsv> <glyca_chr7_tsv> <chr7_dosage> <out_dir>")
stopifnot(length(args)==4L)
out <- args[4]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
read_block <- function(path) {
  h <- fread(path)
  h <- h[effect_allele %in% c("A","C","G","T") & other_allele %in% c("A","C","G","T") &
         effect_allele!=other_allele & effect_allele_frequency>0 & effect_allele_frequency<1 &
         standard_error>0 & is.finite(beta)]
  h[, a1 := pmin(effect_allele,other_allele)]
  h[, a2 := pmax(effect_allele,other_allele)]
  h[, key := paste(base_pair_location,a1,a2,sep=":")]
  # Drop duplicated keys and palindromic SNVs; sign betas to the alphabetical a1 allele.
  h <- h[!duplicated(key) & !duplicated(key,fromLast=TRUE) & !paste0(a1,a2)%in%c("AT","CG")]
  h[, beta := ifelse(effect_allele==a1,beta,-beta)]
  h
}
r <- read_block(args[1])
g <- read_block(args[2])
m <- merge(r,g,by="key",suffixes=c(".r",".g"))
m <- m[!duplicated(base_pair_location.r) & !duplicated(base_pair_location.r,fromLast=TRUE)]
stopifnot(nrow(m)>=200)
d1 <- list(beta=m$beta.r,varbeta=m$standard_error.r^2,snp=m$key,type="cc",s=25890/769475,N=769475)
d2 <- list(beta=m$beta.g,varbeta=m$standard_error.g^2,snp=m$key,type="quant",sdY=1,N=599249)
ans <- lapply(c(1e-6,5e-6,1e-5,5e-5),function(prior) {
  z <- coloc.abf(d1,d2,p1=1e-4,p2=1e-4,p12=prior)
  cbind(data.table(p12=prior),as.data.table(as.list(z$summary)),
        glycA_lead_neglogp=max(m$neg_log_10_p_value),renal_lead_p=min(m$p_value),
        n_renal=nrow(r),n_glycA=nrow(g))
})
fwrite(rbindlist(ans),file.path(out,"glyca_new_locus_coloc.csv"))
if (ans[[3]][["PP.H4.abf"]]>0.5) {
  gt <- fread(args[3])
  ids <- gt[[1]]
  gt <- as.matrix(gt[,-1])
  gt[gt<0] <- NA
  valid <- rowSums(is.na(gt))==0 & apply(gt,1,var)>0
  gt <- gt[valid,,drop=FALSE]
  rownames(gt) <- ids[valid]
  ss <- m[key %in% rownames(gt)]
  ld <- cor(t(gt[ss$key,,drop=FALSE]))
  dimnames(ld) <- list(ss$key,ss$key)
  stopifnot(isSymmetric(ld),max(abs(diag(ld)-1))<1e-8,
            identical(rownames(ld),ss$key))
  ds1 <- list(beta=ss$beta.r,varbeta=ss$standard_error.r^2,snp=ss$key,type="cc",s=25890/769475,N=769475,LD=ld)
  ds2 <- list(beta=ss$beta.g,varbeta=ss$standard_error.g^2,snp=ss$key,type="quant",sdY=1,N=599249,LD=ld)
  fits <- lapply(list(ds1,ds2),function(d)
    runsusie(d,L=5,coverage=.95,maxit=500,repeat_until_convergence=FALSE,
             refine=FALSE,estimate_residual_variance=FALSE))
  qc <- data.table(ld_snps=nrow(ss),side=c("Kidney cancer","GlycA"),
      converged=vapply(fits,function(f) isTRUE(f$converged),logical(1)),
      credible_sets=vapply(fits,function(f) length(f$sets$cs),integer(1)),
      shared_leads_in_ld=all(c(m$key[which.min(m$p_value)],m$key[which.max(m$neg_log_10_p_value)])%in%ss$key))
  fwrite(qc,file.path(out,"glyca_susie_qc.csv"))
  if (all(qc$converged & qc$credible_sets>0)) {
    csets <- lapply(seq_along(fits),function(i) {
      f <- fits[[i]]
      rbindlist(lapply(seq_along(f$sets$cs),function(j) {
        idx <- f$sets$cs[[j]]
        data.table(side=qc$side[i],set=names(f$sets$cs)[j],snv=ss$key[idx],rsid=ss$rsid[idx],pip=f$pip[idx])
      }))
    })
    fwrite(rbindlist(csets),file.path(out,"glyca_susie_credible_sets.csv"))
    fits_out <- lapply(c(1e-6,5e-6,1e-5,5e-5),function(prior) {
      z <- coloc.susie(fits[[1]],fits[[2]],p1=1e-4,p2=1e-4,p12=prior)
      cbind(data.table(p12=prior),as.data.table(z$summary))
    })
    fwrite(rbindlist(fits_out),file.path(out,"glyca_susie_signals.csv"))
  }
}
print(sessionInfo())
