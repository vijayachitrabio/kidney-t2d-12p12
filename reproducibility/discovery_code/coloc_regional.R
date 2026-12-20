#!/usr/bin/env Rscript
# Regional colocalization at 12p12.1: eQTL Catalogue genes (abf, susie) or disease pairs (disease, disease_susie).
# Usage: Rscript coloc_regional.R <mode> <regional_dir> <qtl_metadata> <locus_genes> <credible_set_table> <out_dir>
#   <mode>: abf, susie, disease or disease_susie
#   <regional_dir>: output of prepare_regional.py ({trait}.grch38.tsv, QTD*.harmonised.gz, eur_dosage.tsv.gz)
#   <qtl_metadata>: eQTL Catalogue dataset metadata (release 7; columns dataset_id, sample_size)
#   <locus_genes>: genes in the window (source_metadata/locus_genes.tsv)
#   <credible_set_table>: discovery chr12 credible-set table (column rsid)
suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
  library(susieR)
})
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=6L) message("usage: Rscript coloc_regional.R <mode> <regional_dir> <qtl_metadata> <locus_genes> ",
                              "<credible_set_table> <out_dir>")
stopifnot(length(args)==6L)
mode <- args[1]
regional <- args[2]
out <- args[6]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(mode %in% c("abf","susie","disease","disease_susie"))
set.seed(20261205)
priors <- c(1e-6,5e-6,1e-5,5e-5)
metadata <- fread(args[3])
genes <- fread(args[4])
gw_names <- c("T2D","Renal","ccRCC","Papillary","T2DGGI","FinnGen","FinnGenWide")
gw_names <- gw_names[file.exists(file.path(regional,paste0(gw_names,".grch38.tsv")))]
gwas <- setNames(lapply(gw_names,function(t) fread(file.path(regional,paste0(t,".grch38.tsv")))),gw_names)
credible <- fread(args[5])
stopifnot("rsid" %in% names(credible))
renal_cs <- unique(credible$rsid)
dataset <- function(d, suffix, type, n, s=NULL) {
  value <- list(beta=d[[paste0("beta",suffix)]], varbeta=d[[paste0("se",suffix)]]^2,
                snp=d$key, position=d$pos.x, N=n, type=type)
  if (type=="cc") value$s <- s
  value
}
bin_n <- c(T2D=933970,Renal=769475,ccRCC=752817,Papillary=738319,T2DGGI=1812017,FinnGen=373422,FinnGenWide=376301)
bin_s <- c(T2D=80154/933970,Renal=25890/769475,ccRCC=14627/752817,T2DGGI=242283/1812017,FinnGen=1263/373422,FinnGenWide=4142/376301)
if ("Papillary" %in% names(gwas)) {
  bin_s["Papillary"] <- max(gwas[["Papillary"]]$cases,na.rm=TRUE)/bin_n["Papillary"]
}
rows <- list()
signals <- list()
sets <- list()
if (grepl("susie",mode)) {
  gt <- fread(file.path(regional,"eur_dosage.tsv.gz"))
  ids <- gt[[1]]
  gt <- as.matrix(gt[,-1])
  gt[gt<0] <- NA
  valid <- rowSums(is.na(gt))==0 & apply(gt,1,var)>0
  gt <- gt[valid,,drop=FALSE]
  rownames(gt) <- ids[valid]
  stopifnot(!anyDuplicated(rownames(gt)))
}
fit_susie <- function(d, ld) {
  stopifnot(identical(d$snp,rownames(ld)),identical(colnames(ld),rownames(ld)),
            all(is.finite(ld)), isSymmetric(ld,tol=1e-10), max(abs(diag(ld)-1))<1e-9)
  d$LD <- ld
  runsusie(d, L=5, coverage=0.95, maxit=500, repeat_until_convergence=FALSE,
           refine=FALSE, estimate_residual_variance=FALSE)
}
compare <- function(g, q, trait, panel, target, type, n2, s2=NULL) {
  m <- merge(g,q,by="key",suffixes=c(".x",".y"))
  initial_n <- nrow(m)
  # An unordered allele key can contain multiple alternate alleles at one position.
  m <- m[!duplicated(pos.x) & !duplicated(pos.x,fromLast=TRUE)]
  lead <- function(d) if (nrow(d)) d$key[which.min(d$p)] else NA_character_
  g_lead <- lead(g)
  q_lead <- lead(q)
  q_min <- if (nrow(q)) min(q$p) else NA_real_
  lead_report <- function(variant_key) {
    r <- m[key == variant_key]
    if (nrow(r)) list(key, r$rsid.x[1], r$a1.x[1],r$beta.x[1],r$beta.y[1]) else rep(list(NA),5)
  }
  g_row <- lead_report(g_lead)
  q_row <- lead_report(q_lead)
  r <- data.table(trait=trait,panel=panel,target=target,study_n=as.numeric(n2),
                  gwas_rows=nrow(g),second_rows=nrow(q),initial_overlap=initial_n,overlap=nrow(m),
                  gwas_coverage=nrow(m)/nrow(g),second_coverage=if(nrow(q)) nrow(m)/nrow(q) else NA_real_,
                  original_credible_rsids=sum(renal_cs %in% m$rsid.x),
                  gwas_lead=g_lead, second_lead=q_lead, second_min_p=q_min,
                  gwas_lead_rsid=g_row[[2]],gwas_lead_aligned_allele=g_row[[3]],
                  beta_gwas_at_gwas_lead=g_row[[4]],beta_second_at_gwas_lead=g_row[[5]],
                  second_lead_rsid=q_row[[2]],second_lead_aligned_allele=q_row[[3]],
                  beta_gwas_at_second_lead=q_row[[4]],beta_second_at_second_lead=q_row[[5]],
                  ld_n=NA_integer_,fit_gwas_converged=NA,fit_second_converged=NA,status="estimated")
  add <- function(d) rows[[length(rows)+1L]] <<- d
  if (nrow(m)<200) {
    r[,status := if (nrow(q)==0) "no regional statistics for gene" else "fewer than 200 common SNVs"]
    return(add(r))
  }
  if (grepl("susie",mode)) {
    if (q_min>=1e-4) {
      r[,status := "weak QTL evidence (minimum p >= 1e-4)"]
      return(add(r))
    }
    m <- m[key %in% rownames(gt)]
    # For strand-ambiguous SNVs, require the eQTL Catalogue REF allele to match GRCh38
    # and both allele frequencies to favor the signed reference orientation.
    m[, eur_af := rowMeans(gt[key,,drop=FALSE])/2]
    pal <- paste0(m$a1.x,m$a2.x) %in% c("AT","CG")
    supports <- function(observed, expected) {
      abs(observed-expected)<.12 & abs(observed-expected)+.045 < abs(1-observed-expected)
    }
    resolved <- if (type=="quant") {
      m$ref_verified %in% TRUE & supports(m$af.x,m$eur_af) & supports(m$aligned_af,m$eur_af)
    } else {
      supports(m$af.x,m$eur_af) & supports(m$af.y,m$eur_af)
    }
    m <- m[!pal | (!is.na(resolved) & resolved)]
    r[,ld_n := nrow(m)]
    if (nrow(m)<200 || !all(c(g_lead,q_lead) %in% m$key)) {
      r[,status := "LD subset below 200 SNVs or missing study lead"]
      return(add(r))
    }
  }
  d1 <- dataset(m,".x","cc",unname(bin_n[trait]),unname(bin_s[trait]))
  d2 <- dataset(m,".y",type,n2,s2)
  if (type=="quant") d2$sdY <- 1
  if (!grepl("susie",mode)) {
    for (prior in priors) {
      f <- coloc.abf(d1,d2,p1=1e-4,p2=1e-4,p12=prior)
      bins <- as.list(as.numeric(f$summary[2:6]))
      names(bins) <- paste0("H",0:4)
      add(cbind(r,p12=prior,as.data.table(bins)))
    }
    return(invisible(NULL))
  }
  ld <- cor(t(gt[m$key,,drop=FALSE]))
  dimnames(ld) <- list(m$key,m$key)
  fit <- tryCatch(list(fit_susie(d1,ld),fit_susie(d2,ld)),error=function(e) e)
  if (inherits(fit,"error")) {
    r[,status := paste("SuSiE fit error",conditionMessage(fit))]
    return(add(r))
  }
  r[, `:=`(fit_gwas_converged=isTRUE(fit[[1]]$converged),fit_second_converged=isTRUE(fit[[2]]$converged))]
  for (i in seq_along(fit)) {
    f <- fit[[i]]
    if (!isTRUE(f$converged) || is.null(f$sets$cs)) next
    for (s in seq_along(f$sets$cs)) {
      v <- f$sets$cs[[s]]
      sets[[length(sets)+1L]] <<- data.table(trait,panel,target,side=i,set=names(f$sets$cs)[s],
                                            snv=m$key[v],rsid=m$rsid.x[v],pip=f$pip[v])
    }
  }
  if (!r$fit_gwas_converged || !r$fit_second_converged ||
      is.null(fit[[1]]$sets$cs) || is.null(fit[[2]]$sets$cs)) {
    r[,status := if (!fit_gwas_converged || !fit_second_converged) "SuSiE failed to converge" else "No credible set on one or both sides"]
    return(add(r))
  }
  for (prior in priors) {
    f <- coloc.susie(fit[[1]],fit[[2]],p1=1e-4,p2=1e-4,p12=prior)
    if (!is.null(f$summary) && nrow(f$summary) && "PP.H4.abf" %in% names(f$summary)) {
      signals[[length(signals)+1L]] <<- cbind(r[,.(trait,panel,target)],p12=prior,as.data.table(f$summary))
    }
  }
  add(r)
}
if (grepl("^disease",mode)) {
  for (t1 in intersect(c("T2D","T2DGGI"),names(gwas))) {
    comparison <- if (mode=="disease_susie") c("Renal","ccRCC") else c("Renal","ccRCC","Papillary","FinnGen","FinnGenWide")
    for (t2 in intersect(comparison,names(gwas))) {
      compare(gwas[[t1]],gwas[[t2]],t1,t2,"12p12.1","cc",unname(bin_n[t2]),unname(bin_s[t2]))
    }
  }
} else {
  for (path in Sys.glob(file.path(regional,"QTD*.harmonised.gz"))) {
    panel <- sub("\\.harmonised\\.gz$","",basename(path))
    n <- metadata[dataset_id==panel,sample_size]
    qtl <- fread(path)
    for (gene_id in genes$gene_id) {
      q <- qtl[gene==gene_id]
      for (t in c("T2D","Renal","ccRCC")) {
        compare(gwas[[t]],q,t,panel,gene_id,"quant",n)
      }
    }
  }
}
fwrite(rbindlist(rows,fill=TRUE),file.path(out,paste0("coloc_",mode,".csv")))
if (length(signals)) fwrite(rbindlist(signals,fill=TRUE),file.path(out,paste0("coloc_",mode,"_signals.csv")))
if (length(sets)) fwrite(rbindlist(sets,fill=TRUE),file.path(out,paste0("coloc_",mode,"_credible_sets.csv")))
print(sessionInfo())
