# MVP kidney cancer and discovery T2D colocalization (coloc.abf and SuSiE-coloc with signed European LD).
# Usage: Rscript mvp_coloc.R <tables_dir> <work_dir>
#   <tables_dir>: --tables-dir of mvp_region.py (mvp_harmonization_qc.json, mvp_vs_discovery_t2d_shared.tsv);
#                 results are written to the same directory
#   <work_dir>: --work-dir of mvp_region.py (mvp_eur_ld.tsv)
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) message("usage: Rscript mvp_coloc.R <tables_dir> <work_dir>")
stopifnot(length(args)==2L)
tables <- args[1]
work <- args[2]
suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
  library(susieR)
})
qc <- jsonlite::fromJSON(file.path(tables,"mvp_harmonization_qc.json"))
if (!qc$exploratory_comparison_gate) quit(save="no",status=0)
d <- fread(file.path(tables,"mvp_vs_discovery_t2d_shared.tsv"))
ld_table <- fread(file.path(work,"mvp_eur_ld.tsv"))
ld <- as.matrix(ld_table[,-1])
rownames(ld) <- ld_table[[1]]
stopifnot(identical(rownames(ld),colnames(ld)),identical(colnames(ld),d$key),
          all(is.finite(ld)),isSymmetric(ld,tol=1e-10),max(abs(diag(ld)-1))<1e-9)
eig <- min(eigen(ld,symmetric=TRUE,only.values=TRUE)$values)
stopifnot(eig>= -1e-6)
mvp <- list(beta=d$beta_mvp,varbeta=d$se_mvp^2,snp=d$key,type="cc",s=5875/449772,N=449772)
t2d <- list(beta=d$beta_t2d,varbeta=d$se_t2d^2,snp=d$key,type="cc",s=80154/933970,N=933970)
inputs <- list(MVP=mvp,T2D=t2d)
priors <- c(1e-6,5e-6,1e-5,5e-5)
abf <- rbindlist(lapply(priors,function(p) {
  result <- coloc.abf(mvp,t2d,p1=1e-4,p2=1e-4,p12=p)
  row <- as.data.table(as.list(result$summary))
  lead <- result$results[which.max(result$results$SNP.PP.H4),]
  row[, `:=`(p12=p,top_shared_variant=lead$snp,top_shared_variant_conditional_PIP=lead$SNP.PP.H4)]
  row
}))
fwrite(abf,file.path(tables,"mvp_discovery_t2d_abf.csv"))

fit_one <- function(x, label, effective_n) {
  z <- setNames(x$beta/sqrt(x$varbeta),x$snp)
  consistency <- estimate_s_rss(z,ld,n=effective_n)
  pass <- is.finite(consistency) && consistency<=.20
  model <- if (pass) susie_rss(z,ld,n=effective_n,L=5,coverage=.95,min_abs_corr=.5,
                                     max_iter=1000,estimate_residual_variance=FALSE) else list()
  info <- data.table(trait=label,variants=length(z),N_effective=effective_n,min_eig=eig,
                         max_symmetry_difference=max(abs(ld-t(ld))),max_diagonal_error=max(abs(diag(ld)-1)),
                         s=consistency,s_pass=pass,converged=isTRUE(model$converged),
                         credible_sets=length(model$sets$cs))
  list(model=model,info=info)
}
models <- list(MVP=fit_one(mvp,"MVP",4*mvp$N*mvp$s*(1-mvp$s)),
               T2D=fit_one(t2d,"T2D",251739),
               T2D_pooled_N=fit_one(t2d,"T2D_pooled_N",4*t2d$N*t2d$s*(1-t2d$s)))
diagnostics <- rbindlist(lapply(models,`[[`,"info"))
fit <- lapply(models,`[[`,"model")
fwrite(diagnostics,file.path(tables,"mvp_discovery_t2d_ld_diagnostics.csv"))
if (diagnostics[trait=="MVP",converged && credible_sets>=1]) {
  result <- rbindlist(lapply(c("T2D","T2D_pooled_N"),function(panel) {
    if (!diagnostics[trait==panel,converged && credible_sets>=1]) return(NULL)
    rbindlist(lapply(priors,function(p) {
      z <- coloc.susie(fit$MVP,fit[[panel]],p1=1e-4,p2=1e-4,p12=p)$summary
      z[, `:=`(p12=p, T2D_effective_N_model=panel)]
      z
    }))
  }))
  fwrite(result,file.path(tables,"mvp_discovery_t2d_susie_coloc.csv"))
  sets <- rbindlist(lapply(names(fit),function(label) {
    model <- fit[[label]]
    rbindlist(lapply(seq_along(model$sets$cs),function(i) {
      ind <- model$sets$cs[[i]]
      data.frame(trait=label,set=names(model$sets$cs)[i],key=d$key[ind],mvp_rsid=d$SNP_ID[ind],
                 PIP=model$pip[ind],coverage=model$sets$coverage[i],min_abs_r=model$sets$purity[i,"min.abs.corr"])
    }))
  }))
  fwrite(sets,file.path(tables,"mvp_discovery_t2d_credible_sets.csv"))
}
writeLines(capture.output(sessionInfo()),file.path(tables,"mvp_coloc_session.txt"))
