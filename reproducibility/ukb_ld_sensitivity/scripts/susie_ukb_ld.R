#!/usr/bin/env Rscript
# Disease SuSiE-coloc at 12p12.1 with UK Biobank LD (LAVA v1.1 reference, signed LD reconstructed by LAVA's own
# loader) versus 1000 Genomes European LD, on the same SNPs, with the settings of discovery_code/coloc_regional.R
# (disease_susie mode).
# Usage: Rscript susie_ukb_ld.R <UKB reference prefix> <out_dir> <regional_dir>
#   <regional_dir>: output of discovery_code/prepare_regional.py ({T2D,Renal,ccRCC,T2DGGI}.grch38.tsv and
#                   eur_dosage.tsv.gz)
suppressPackageStartupMessages({library(data.table); library(coloc); library(susieR); library(LAVA)})
a <- commandArgs(trailingOnly=TRUE)
if (length(a)!=3L) message("usage: Rscript susie_ukb_ld.R <UKB reference prefix> <out_dir> <regional_dir>")
stopifnot(length(a)==3L)
ukb_prefix <- a[1]; out <- a[2]; regional <- a[3]; dir.create(out, recursive=TRUE, showWarnings=FALSE)
set.seed(20261205)
priors <- c(1e-6, 5e-6, 1e-5, 5e-5)
bin_n <- c(T2D=933970, Renal=769475, ccRCC=752817, T2DGGI=1812017)
bin_s <- c(T2D=80154/933970, Renal=25890/769475, ccRCC=14627/752817, T2DGGI=242283/1812017)
gw <- setNames(lapply(names(bin_n), function(t) fread(file.path(regional, paste0(t, ".grch38.tsv")))), names(bin_n))
# beta, af and the 1000 Genomes dosage refer to the same allele (a1, see discovery_code/prepare_regional.py); rsid map from files with rsids
rs <- unique(rbindlist(lapply(gw[c("T2D","Renal","ccRCC")], function(d) d[rsid != ".", .(key, rsid, a1, a2)])))
rs <- rs[!(key %in% key[duplicated(key)])]   # drop keys mapped to more than one rsid (one position)

# 1000 Genomes EUR dosage of the same allele as the betas (as for discovery_code/coloc_regional.R)
gt <- fread(file.path(regional, "eur_dosage.tsv.gz")); ids <- gt[[1]]; gt <- as.matrix(gt[, -1]); gt[gt < 0] <- NA
ok <- rowSums(is.na(gt)) == 0 & apply(gt, 1, var) > 0; gt <- gt[ok, , drop=FALSE]; rownames(gt) <- ids[ok]

# UK Biobank reference
ref <- LAVA:::load.reference(ukb_prefix)
ui <- as.data.table(ref$snp.info)[CHR == 12]
cand <- merge(rs[, .(key, snp=tolower(rsid), a1, a2)], ui[, .(snp=SNP, A1, A2, FREQ)], by="snp")
cand <- cand[(a1 == A1 & a2 == A2) | (a1 == A2 & a2 == A1)]
cand[, sgn := ifelse(a2 == A1, 1, -1)]          # aligns the regional allele coding with the UK Biobank allele coding

fit_susie <- function(d, ld) {
  d$LD <- ld
  runsusie(d, L=5, coverage=0.95, maxit=500, repeat_until_convergence=FALSE, refine=FALSE, estimate_residual_variance=FALSE)
}
dataset <- function(m, sfx, trait) list(beta=m[[paste0("beta", sfx)]] * m$sgn, varbeta=m[[paste0("se", sfx)]]^2,
                                         snp=m$key, position=m$pos.x, N=unname(bin_n[trait]), type="cc", s=unname(bin_s[trait]))
rows <- list(); sig <- list(); cs <- list(); ldq <- list()
for (t1 in c("T2D", "T2DGGI")) for (t2 in c("Renal", "ccRCC")) {
  m <- merge(gw[[t1]], gw[[t2]], by="key", suffixes=c(".x", ".y"))
  m <- m[!duplicated(pos.x) & !duplicated(pos.x, fromLast=TRUE)]
  m <- merge(m, cand[, .(key, snp, A1, sgn)], by="key")
  m <- m[key %in% rownames(gt)]
  setorder(m, pos.x)
  leads <- c(m$key[which.min(m$p.x)], m$key[which.min(m$p.y)])
  # signed LD: UK Biobank via LAVA's loader; 1000 Genomes from dosages, re-signed to the UK Biobank A1 allele
  L <- LAVA:::read.ld(ref, m$snp)$ld
  L <- L[m$snp, m$snp]
  raw_diag <- range(diag(L)); raw_asym <- max(abs(L - t(L)))
  L <- (L + t(L)) / 2; L <- cov2cor(L); dimnames(L) <- list(m$key, m$key)
  K <- cor(t(gt[m$key, , drop=FALSE])) * outer(m$sgn, m$sgn); dimnames(K) <- list(m$key, m$key)
  e <- eigen(L, symmetric=TRUE); ev <- e$values
  # nearest positive semidefinite version (negative eigenvalues set to zero), as a sensitivity analysis
  P <- e$vectors %*% (pmax(ev, 0) * t(e$vectors)); P <- cov2cor((P + t(P)) / 2); dimnames(P) <- dimnames(L)
  off <- upper.tri(L)
  ldq[[length(ldq) + 1L]] <- data.table(trait=t1, panel=t2, snps=nrow(m), ukb_diag_min=raw_diag[1], ukb_diag_max=raw_diag[2],
    ukb_max_asymmetry=raw_asym, ukb_min_eigen=min(ev), ukb_eigen_over_1e6=sum(ev > 1e-6),
    r_ukb_vs_1kg=cor(L[off], K[off]), max_abs_change_psd=max(abs(P[off] - L[off])), mean_abs_diff=mean(abs(L[off] - K[off])),
    strong_pairs_same_sign=mean(sign(L[off][abs(K[off]) > .5]) == sign(K[off][abs(K[off]) > .5])), leads_in_panel=all(leads %in% m$key))
  for (ldname in c("UK Biobank v1.1", "UK Biobank v1.1 PSD", "1000 Genomes EUR")) {
    R <- switch(ldname, "UK Biobank v1.1"=L, "UK Biobank v1.1 PSD"=P, "1000 Genomes EUR"=K)
    d1 <- dataset(m, ".x", t1); d2 <- dataset(m, ".y", t2)
    zc <- function(d) d$beta / sqrt(d$varbeta)
    lam <- c(estimate_s_rss(zc(d1), R, n=d1$N), estimate_s_rss(zc(d2), R, n=d2$N))
    f <- tryCatch(list(fit_susie(d1, R), fit_susie(d2, R)), error=function(e) e)
    r <- data.table(trait=t1, panel=t2, ld=ldname, snps=nrow(m), s_rss_t2d=lam[1], s_rss_kidney=lam[2],
                    converged_t2d=NA, converged_kidney=NA, cs_t2d=NA_integer_, cs_kidney=NA_integer_, status="estimated")
    if (inherits(f, "error")) { r[, status := paste("SuSiE error:", conditionMessage(f))]; rows[[length(rows)+1L]] <- r; next }
    r[, `:=`(converged_t2d=isTRUE(f[[1]]$converged), converged_kidney=isTRUE(f[[2]]$converged),
             cs_t2d=length(f[[1]]$sets$cs), cs_kidney=length(f[[2]]$sets$cs))]
    for (i in 1:2) if (length(f[[i]]$sets$cs)) for (k in seq_along(f[[i]]$sets$cs)) {
      v <- f[[i]]$sets$cs[[k]]
      cs[[length(cs)+1L]] <- data.table(trait=t1, panel=t2, ld=ldname, side=c(t1, t2)[i], set=names(f[[i]]$sets$cs)[k],
                                        purity_min_abs_r=f[[i]]$sets$purity[k, "min.abs.corr"], snp=m$snp[v], pos_grch38=m$pos.x[v], pip=f[[i]]$pip[v])
    }
    if (!r$converged_t2d || !r$converged_kidney || !r$cs_t2d || !r$cs_kidney) {
      r[, status := "no credible set or not converged"]; rows[[length(rows)+1L]] <- r; next
    }
    for (p in priors) {
      s <- coloc.susie(f[[1]], f[[2]], p1=1e-4, p2=1e-4, p12=p)$summary
      sig[[length(sig)+1L]] <- cbind(data.table(trait=t1, panel=t2, ld=ldname, p12=p), as.data.table(s))
    }
    rows[[length(rows)+1L]] <- r
  }
}
fwrite(rbindlist(ldq), file.path(out, "susie_ld_quality.csv"))
fwrite(rbindlist(rows), file.path(out, "susie_ukb_vs_1kg_fits.csv"))
fwrite(rbindlist(sig, fill=TRUE), file.path(out, "susie_ukb_vs_1kg_signals.csv"))
fwrite(rbindlist(cs), file.path(out, "susie_ukb_vs_1kg_credible_sets.csv"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo_susie.txt"))
print(rbindlist(ldq)); print(rbindlist(rows))
S <- rbindlist(sig, fill=TRUE)
print(S[p12 %in% c(1e-6, 5e-6), .(trait, panel, ld, p12, nsnps, PP.H3.abf, PP.H4.abf)][order(trait, panel, p12, ld)])
