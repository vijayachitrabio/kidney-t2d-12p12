#!/usr/bin/env Rscript
# VHL sensitivity: coloc.abf and SuSiE-coloc of kidney cancer and BMI; SuSiE is fitted whenever LD and
# summary statistics pass QC.
# Usage: Rscript vhl_susie.R <vhl_panel_dir> <out_dir>
#   <vhl_panel_dir>: --work directory of vhl_panel.py (vhl_summary.tsv and vhl_dosages.tsv.gz)
suppressPackageStartupMessages({library(data.table); library(coloc); library(susieR)})
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) message("usage: Rscript vhl_susie.R <vhl_panel_dir> <out_dir>")
stopifnot(length(args)==2L)
w <- args[1]
out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- fread(file.path(w,"vhl_summary.tsv"))
G <- as.matrix(fread(file.path(w,"vhl_dosages.tsv.gz")))
stopifnot(identical(colnames(G),d$rsid),nrow(G)==503L,ncol(G)>=500L)
R <- cor(G)
stopifnot(isSymmetric(R),all(is.finite(R)),max(abs(diag(R)-1))<1e-8)
make <- function(name,N,type) {
    list(beta=d[[paste0(name,"_beta")]],varbeta=d[[paste0(name,"_se")]]^2,
         snp=d$rsid, position=d$pos37,N=N,type=type)
}
renal <- make("kidney",769475,"cc")
renal$s <- 25890/769475
bmi <- make("bmi",median(d$bmi_n),"quant")
bmi$sdY <- 1
effective <- c(kidney=median(4*d$kidney_cases*(1-d$kidney_cases/d$kidney_n)),bmi=bmi$N)
stopifnot(all(is.finite(effective)))
p12 <- c(1e-6,5e-6,1e-5,5e-5)
summaries <- list(kidney=renal,bmi=bmi)
abf <- rbindlist(lapply(p12,function(p) {
    res <- as.data.table(as.list(coloc.abf(renal,bmi,p12=p)$summary))
    res[,p12:=p]
}))
fits <- lapply(summaries,function(x) setNames(x$beta/sqrt(x$varbeta),x$snp))
consistency <- sapply(names(fits),function(t) estimate_s_rss(fits[[t]],R,n=effective[t]))
diagnostics <- comparisons <- credible <- list()
for (L in c(1L,3L,5L)) {
    m <- lapply(names(fits),function(t) {
        if (!is.finite(consistency[t]) || consistency[t]>.20) return(NULL)
        susie_rss(fits[[t]],R,n=effective[t],L=L,coverage=.95,min_abs_corr=.5,max_iter=1000,
                  estimate_residual_variance=FALSE)
    })
    names(m) <- names(fits)
    diagnostic <- data.table(L=L,trait=names(fits),n_snp=nrow(d),n_effective=effective,s=consistency,
                             converged=vapply(m,function(x) isTRUE(x$converged),logical(1)),
                             credible_sets=lengths(lapply(m,function(x)x$sets$cs)))
    diagnostics[[length(diagnostics)+1L]] <- diagnostic
    if (!all(diagnostic$converged & diagnostic$credible_sets>0)) next
    comparisons[[length(comparisons)+1L]] <- rbindlist(lapply(p12,function(p) {
        res <- as.data.table(coloc.susie(m$kidney,m$bmi,p12=p)$summary)
        res[, `:=`(p12=p,L=L)]
    }))
    credible[[length(credible)+1L]] <- rbindlist(lapply(names(m),function(t) {
        x <- m[[t]]
        rbindlist(lapply(seq_along(x$sets$cs),function(i) {
            ids <- x$sets$cs[[i]]
            data.table(L=L,trait=t,signal=names(x$sets$cs)[i],rsid=d$rsid[ids],PIP=x$pip[ids],
                       rmin=x$sets$purity[i,"min.abs.corr"])
        }))
    }))
}
fwrite(rbindlist(diagnostics),file.path(out,"VHL_diagnostics.csv"))
fwrite(abf,file.path(out,"VHL_ABF.csv"))
print(rbindlist(diagnostics))
if (length(comparisons)) {
    fwrite(rbindlist(comparisons),file.path(out,"VHL_SuSiE_all_signal_pairs.csv"))
    fwrite(rbindlist(credible),file.path(out,"VHL_credible_sets.csv"))
}
