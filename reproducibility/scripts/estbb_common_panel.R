#!/usr/bin/env Rscript
# Compare discovery and Estonian T2D on the identical SNP set and signed EUR LD.
# Usage: Rscript estbb_common_panel.R <mvp_t2d_shared> <mvp_estbb_shared> <mvp_eur_ld> <mvp_estbb_ld> <out_dir>
#   <mvp_t2d_shared>: mvp_vs_discovery_t2d_shared.tsv from discovery_code/mvp_region.py
#   <mvp_estbb_shared>: mvp_estbb_shared.tsv.gz from discovery_code/estbb_region.py
#   <mvp_eur_ld>, <mvp_estbb_ld>: signed European LD matrices (mvp_eur_ld.tsv, mvp_estbb_ld.tsv) from the same scripts
suppressPackageStartupMessages({library(data.table); library(coloc); library(susieR)})
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=5L) message("usage: Rscript estbb_common_panel.R <mvp_t2d_shared> <mvp_estbb_shared> <mvp_eur_ld> <mvp_estbb_ld> <out_dir>")
stopifnot(length(args)==5L)
out <- args[5]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
ds <- fread(args[1])
es <- fread(args[2])
stopifnot(!anyDuplicated(ds$key),!anyDuplicated(es$key))
joined <- merge(ds[,.(key,pos,SNP_ID,beta_mvp,se_mvp,beta_discovery=beta_t2d,se_discovery=se_t2d)],
                es[,.(key,pos_est=pos,rs_est=SNP_ID,check_beta=beta_mvp,check_se=se_mvp,beta_estonian=beta_estbb,se_estonian=se_estbb)],
                by="key",sort=FALSE)
setorder(joined,pos,key)
stopifnot(nrow(joined)>=500,all(joined$pos==joined$pos_est),
          max(abs(joined$beta_mvp-joined$check_beta))<1e-10,
          max(abs(joined$se_mvp-joined$check_se))<1e-10)
lead_name <- "rs11534749"
anchor <- unique(joined[SNP_ID==lead_name,pos])
stopifnot(length(anchor)==1)

read_ld <- function(path) {
    source <- fread(path)
    matrix <- as.matrix(source[,-1])
    rownames(matrix) <- source[[1]]
    stopifnot(identical(rownames(matrix),colnames(matrix)),
              all(is.finite(matrix)),isSymmetric(matrix,tol=1e-10),
              max(abs(diag(matrix)-1))<1e-9)
    matrix
}
R <- read_ld(args[3])[joined$key,joined$key,drop=FALSE]
R_est <- read_ld(args[4])[joined$key,joined$key,drop=FALSE]
stopifnot(max(abs(R - R_est))<1e-8)
rm(R_est)

samples <- data.table(trait=c("mvp","discovery","estonian"),
                      cases=c(5875,80154,16492),controls=c(443897,853816,189667))
samples[, Neff := 4*cases*controls/(cases+controls)]
samples[trait=="discovery",Neff:=251739] # Discovery T2D effective N, as in discovery_code/mvp_coloc.R.
priors <- c(1e-6,5e-6,1e-5,5e-5)
analyses <- list(fixed_block=list(keep=rep(TRUE,nrow(joined)),L=c(1L,3L,5L,10L)),
                 anchor_250kb=list(keep=abs(joined$pos-anchor)<=250000,L=5L))
abf <- fits <- pairwise <- signals <- conditional <- list()
for (window in names(analyses)) {
    a <- analyses[[window]]
    d <- joined[a$keep]
    ld <- R[a$keep,a$keep,drop=FALSE]
    stopifnot(nrow(d)>=500,min(eigen(ld,symmetric=TRUE,only.values=TRUE)$values)> -1e-6)
    inputs <- setNames(lapply(seq_len(nrow(samples)),function(i) {
        x <- samples[i]
        list(beta=d[[paste0("beta_",x$trait)]],varbeta=d[[paste0("se_",x$trait)]]^2,
             snp=d$key,type="cc",s=x$cases/(x$cases+x$controls),N=x$cases+x$controls)
    }),samples$trait)
    zs <- lapply(inputs,function(x) setNames(x$beta/sqrt(x$varbeta),x$snp))
    consistency <- sapply(samples$trait,function(t) estimate_s_rss(zs[[t]],ld,n=samples[trait==t,Neff]))
    for (t in samples$trait) {
        z <- zs[[t]]
        lead <- which.max(abs(z))
        r <- ld[,lead]
        residual <- rep(NA_real_,length(z))
        ok <- abs(r)<.95
        residual[ok] <- (z[ok]-r[ok]*z[lead])/sqrt(1-r[ok]^2)
        top <- which.max(abs(residual))
        conditional[[length(conditional)+1L]] <- data.table(window=window,trait=t,
             lead_rsid=d$SNP_ID[lead],lead_z=z[lead],residual_rsid=d$SNP_ID[top],
             residual_z=residual[top],r_lead=r[top],nominal_p=2*pnorm(-abs(residual[top])),
             compared=sum(ok))
    }
    for (t in c("discovery","estonian")) for (p in priors) {
        ares <- as.data.table(as.list(coloc.abf(inputs$mvp,inputs[[t]],p1=1e-4,p2=1e-4,p12=p)$summary))
        ares[, `:=`(window=window,comparison=t,p12=p)]
        abf[[length(abf)+1L]] <- ares
    }
    for (L in a$L) {
        models <- setNames(lapply(samples$trait,function(t) {
            if (!is.finite(consistency[t]) || consistency[t]>.20) return(NULL)
            susie_rss(zs[[t]],ld,n=samples[trait==t,Neff],L=L,coverage=.95,
                      min_abs_corr=.5,max_iter=1000,estimate_residual_variance=FALSE)
        }),samples$trait)
        for (t in samples$trait) {
            m <- models[[t]]
            fits[[length(fits)+1L]] <- data.table(window=window,L=L,trait=t,nsnps=nrow(d),
                                     s=consistency[t],Neff=samples[trait==t,Neff],
                                     converged=isTRUE(m$converged),credible_sets=length(m$sets$cs))
            for (j in seq_along(m$sets$cs)) {
                ii <- m$sets$cs[[j]]
                signals[[length(signals)+1L]] <- data.table(window=window,L=L,trait=t,
                     signal=names(m$sets$cs)[j],variant=d$key[ii],rsid=d$SNP_ID[ii],
                     PIP=m$pip[ii],coverage=m$sets$coverage[j],
                     min_abs_r=m$sets$purity[j,"min.abs.corr"])
            }
        }
        for (t in c("discovery","estonian")) {
            h <- models$mvp
            q <- models[[t]]
            if (!(isTRUE(h$converged) && isTRUE(q$converged) && length(h$sets$cs) && length(q$sets$cs))) next
            for (p in priors) {
                res <- as.data.table(coloc.susie(h,q,p1=1e-4,p2=1e-4,p12=p)$summary)
                res[, overlap := mapply(function(a,b) {
                    set_a <- h$sets$cs[[paste0("L",a)]]
                    set_b <- q$sets$cs[[paste0("L",b)]]
                    length(intersect(set_a,set_b))
                },idx1,idx2)]
                res[, `:=`(window=window,L=L,comparison=t,p12=p)]
                pairwise[[length(pairwise)+1L]] <- res
            }
        }
    }
}
for (label in c("abf","fits","pairwise","signals","conditional")) {
    fwrite(rbindlist(get(label),fill=TRUE),file.path(out,paste0("common_panel_",label,".csv")))
}
writeLines(capture.output(sessionInfo()),file.path(out,"coloc_session.txt"))
print(rbindlist(abf)[p12==5e-6,.(window,comparison,nsnps,PP.H3.abf,PP.H4.abf)])
print(rbindlist(pairwise)[p12==5e-6,.(window,L,comparison,nsnps,PP.H3.abf,PP.H4.abf,overlap)])
