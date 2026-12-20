#!/usr/bin/env Rscript
# Disease SuSiE-coloc at 12p12.1 with UK Biobank LD (LAVA v1.1 reference, signed LD reconstructed by LAVA's own
# loader) versus 1000 Genomes European LD, on the same SNPs, with the settings of discovery_code/coloc_regional.R
# (disease_susie mode).
#
# LD matrix role: the nearest positive semidefinite (PSD) projection of the UK Biobank matrix is the primary
# large-reference sensitivity; the raw symmetrized UK Biobank matrix is retained as a diagnostic row.
#
# Allele coding: in the regional files ({T2D,Renal,ccRCC,T2DGGI}.grch38.tsv, from discovery_code/prepare_regional.py),
# beta, af and the 1000 Genomes dosage refer to the alphabetical first allele (a1). In the UK Biobank LAVA v1.1
# reference, FREQ and signed LD refer to the UK Biobank A2 allele. Therefore sgn = +1 when a2 == A1 (so a1 == A2)
# and sgn = -1 when a1 == A1 (so a2 == A2); multiplying regional betas by sgn and 1000 Genomes dosage correlation
# by outer(sgn, sgn) converts both to the UK Biobank A2 allele coding.
#
# Usage: Rscript susie_ukb_ld.R <UKB reference prefix> <out_dir> <regional_dir>
#   <regional_dir>: output of discovery_code/prepare_regional.py ({T2D,Renal,ccRCC,T2DGGI}.grch38.tsv and
#                   eur_dosage.tsv.gz)
suppressPackageStartupMessages({library(data.table); library(coloc); library(susieR); library(LAVA); library(digest)})
a <- commandArgs(trailingOnly=TRUE)
if (length(a)!=3L) message("usage: Rscript susie_ukb_ld.R <UKB reference prefix> <out_dir> <regional_dir>")
stopifnot(length(a)==3L)
ukb_prefix <- a[1]; out <- a[2]; regional <- a[3]; dir.create(out, recursive=TRUE, showWarnings=FALSE)
set.seed(20261205)
priors <- c(1e-6, 5e-6, 1e-5, 5e-5)
bin_n <- c(T2D=933970, Renal=769475, ccRCC=752817, T2DGGI=1812017)
bin_s <- c(T2D=80154/933970, Renal=25890/769475, ccRCC=14627/752817, T2DGGI=242283/1812017)
ld_order_primary <- c("UK Biobank v1.1 PSD", "UK Biobank v1.1", "1000 Genomes EUR")
ld_roles <- c("UK Biobank v1.1 PSD"="primary_large_ld_sensitivity",
              "UK Biobank v1.1"="diagnostic_raw",
              "1000 Genomes EUR"="reference_1kg")
sha256_matrix <- function(mat) {
  tf <- tempfile(fileext=".bin")
  on.exit(unlink(tf), add=TRUE)
  con <- file(tf, "wb")
  writeBin(as.numeric(mat), con, size=8L, endian="little")
  close(con)
  digest(file=tf, algo="sha256", serialize=FALSE)
}
sha256_id_list <- function(ids) {
  digest(paste0(paste(ids, collapse="\n"), "\n"), algo="sha256", serialize=FALSE)
}
gw <- setNames(lapply(names(bin_n), function(t) fread(file.path(regional, paste0(t, ".grch38.tsv")))), names(bin_n))

# Record source leads from the regional files before any filtering
prefilter_leads <- rbindlist(lapply(names(gw), function(t) {
  d <- gw[[t]]
  i <- which.min(d$p)
  dt <- data.table(trait=t, rsid=d$rsid[i], pos_grch38=d$pos[i],
                   a1=d$a1[i], a2=d$a2[i], beta=d$beta[i], p=d$p[i], n=d$n[i])
  dt[, key := d$key[i]]
  setcolorder(dt, c("trait", "key"))
  dt
}))

# beta, af and the 1000 Genomes dosage refer to the alphabetical first allele (a1, see discovery_code/prepare_regional.py);
# rsid map comes from the regional files that carry rsids
rs <- unique(rbindlist(lapply(gw[c("T2D","Renal","ccRCC")], function(d) d[rsid != ".", .(key, rsid, a1, a2)])))
rs <- rs[!(key %in% key[duplicated(key)])]   # drop keys mapped to more than one rsid (one position)

# 1000 Genomes EUR dosage counted for the alphabetical first allele (a1), matching regional betas
gt <- fread(file.path(regional, "eur_dosage.tsv.gz")); ids <- gt[[1]]; gt <- as.matrix(gt[, -1]); gt[gt < 0] <- NA
ok <- rowSums(is.na(gt)) == 0 & apply(gt, 1, var) > 0; gt <- gt[ok, , drop=FALSE]; rownames(gt) <- ids[ok]

# UK Biobank reference (FREQ and signed LD are coded to the UK Biobank A2 allele)
ref <- LAVA:::load.reference(ukb_prefix)
ui <- as.data.table(ref$snp.info)[CHR == 12]
cand <- merge(rs[, .(key, snp=tolower(rsid), a1, a2)], ui[, .(snp=SNP, A1, A2, FREQ)], by="snp")
cand <- cand[(a1 == A1 & a2 == A2) | (a1 == A2 & a2 == A1)]
# Convert regional a1-coded betas and 1000 Genomes a1-coded dosages to the UK Biobank A2 allele coding.
cand[, sgn := ifelse(a2 == A1, 1, -1)]

# Known allele-convention check on Renal rs11534749 (a1=G, beta=-0.155235; beta for allele T is positive, OR 1.168)
chk_rn <- gw[["Renal"]][rsid == "rs11534749"]
chk_cb <- cand[snp == "rs11534749"]
stopifnot(nrow(chk_rn) == 1L, nrow(chk_cb) == 1L, chk_rn$a1 == "G", chk_rn$a2 == "T")
chk_aligned_a2 <- chk_rn$beta * chk_cb$sgn
chk_beta_T <- if (chk_cb$A2 == "T") chk_aligned_a2 else -chk_aligned_a2
chk_or_T <- exp(chk_beta_T)
stopifnot(chk_beta_T > 0, abs(chk_or_T - 1.168) < 0.002)
allele_check <- data.table(
  rsid="rs11534749", regional_a1=chk_rn$a1, regional_a2=chk_rn$a2,
  regional_af_a1=chk_rn$af, regional_beta_a1=chk_rn$beta,
  ukb_A1=chk_cb$A1, ukb_A2=chk_cb$A2, ukb_freq_A2=chk_cb$FREQ,
  sgn=chk_cb$sgn, aligned_beta_ukb_A2=chk_aligned_a2,
  beta_for_T=chk_beta_T, or_for_T=chk_or_T, passed=TRUE
)
allele_check[, key := chk_rn$key]
setcolorder(allele_check, c("rsid", "key"))

fit_susie <- function(d, ld) {
  d$LD <- ld
  runsusie(d, L=5, coverage=0.95, maxit=500, repeat_until_convergence=FALSE, refine=FALSE, estimate_residual_variance=FALSE)
}
dataset <- function(m, sfx, trait) list(beta=m[[paste0("beta", sfx)]] * m$sgn, varbeta=m[[paste0("se", sfx)]]^2,
                                         snp=m$key, position=m$pos.x, N=unname(bin_n[trait]), type="cc", s=unname(bin_s[trait]))
rows <- list(); sig <- list(); cs <- list(); ldq <- list(); sig_sum <- list()
panel_keys_ref <- NULL; ld_hash_ref <- NULL; panel_manifest <- NULL; hash_rows <- NULL
kriging_done <- list(); kriging_rows <- list()
for (t1 in c("T2D", "T2DGGI")) for (t2 in c("Renal", "ccRCC")) {
  m <- merge(gw[[t1]], gw[[t2]], by="key", suffixes=c(".x", ".y"))
  m <- m[!duplicated(pos.x) & !duplicated(pos.x, fromLast=TRUE)]
  m <- merge(m, cand[, .(key, snp, A1, A2, FREQ, sgn)], by="key")
  m <- m[key %in% rownames(gt)]
  setorder(m, pos.x)
  # Assert identical SNP IDs and ordering across all four trait comparisons
  if (is.null(panel_keys_ref)) {
    panel_keys_ref <- m$key
  } else {
    stopifnot(identical(m$key, panel_keys_ref))
  }
  # Assert pre-filter source leads for t1 and t2 are present in the final panel
  for (tr in c(t1, t2)) {
    lk <- prefilter_leads[trait == tr, key]
    stopifnot(length(lk) == 1L, lk %in% m$key)
  }
  # Signed LD: UK Biobank via LAVA's loader (coded to UK Biobank A2); 1000 Genomes from a1 dosages, re-signed to UK Biobank A2
  L <- LAVA:::read.ld(ref, m$snp)$ld
  L <- L[m$snp, m$snp]
  raw_diag <- range(diag(L)); raw_asym <- max(abs(L - t(L)))
  L <- (L + t(L)) / 2; L <- cov2cor(L); dimnames(L) <- list(m$key, m$key)
  K <- cor(t(gt[m$key, , drop=FALSE])) * outer(m$sgn, m$sgn); dimnames(K) <- list(m$key, m$key)
  e <- eigen(L, symmetric=TRUE); ev <- e$values
  # Nearest positive semidefinite version (negative eigenvalues set to zero); primary large-reference sensitivity
  P <- e$vectors %*% (pmax(ev, 0) * t(e$vectors)); P <- cov2cor((P + t(P)) / 2); dimnames(P) <- dimnames(L)
  stopifnot(identical(rownames(P), m$key), identical(colnames(P), m$key),
            identical(rownames(L), m$key), identical(colnames(L), m$key),
            identical(rownames(K), m$key), identical(colnames(K), m$key))
  ep <- eigen(P, symmetric=TRUE); ev_p <- ep$values
  ek <- eigen(K, symmetric=TRUE); ev_k <- ek$values
  id_hash <- sha256_id_list(m$key)
  cur_hashes <- c(
    "UK Biobank v1.1 PSD"=sha256_matrix(P),
    "UK Biobank v1.1"=sha256_matrix(L),
    "1000 Genomes EUR"=sha256_matrix(K)
  )
  if (is.null(ld_hash_ref)) {
    ld_hash_ref <- cur_hashes
    hash_rows <- data.table(
      ld=ld_order_primary,
      role=unname(ld_roles[ld_order_primary]),
      n_snps=nrow(m),
      id_list_sha256=id_hash,
      matrix_sha256=unname(cur_hashes[ld_order_primary]),
      min_eigen=c(min(ev_p), min(ev), min(ev_k)),
      eigen_over_1e6=c(sum(ev_p > 1e-6), sum(ev > 1e-6), sum(ev_k > 1e-6)),
      max_abs_diff_from_raw_ukb=c(max(abs(P[upper.tri(P)] - L[upper.tri(L)])), 0, max(abs(K[upper.tri(K)] - L[upper.tri(L)])))
    )
    # Build ordered panel manifest with per-trait allele frequency and GWAS N
    pm <- data.table(panel_index=seq_len(nrow(m)), rsid=m$snp, pos_grch38=m$pos.x,
                     a1=m$a1.x, a2=m$a2.x, ukb_A1=m$A1, ukb_A2=m$A2, ukb_freq_A2=m$FREQ, sgn_to_ukb_A2=m$sgn)
    pm[, key := m$key]
    setcolorder(pm, c("panel_index", "key"))
    for (tr in names(gw)) {
      sub_g <- gw[[tr]][match(pm$key, key)]
      stopifnot(identical(sub_g$key, pm$key))
      pm[, (paste0("af_", tr)) := sub_g$af]
      pm[, (paste0("n_", tr)) := sub_g$n]
    }
    panel_manifest <- pm
  } else {
    stopifnot(identical(cur_hashes, ld_hash_ref))
  }
  off <- upper.tri(L)
  ldq[[length(ldq) + 1L]] <- data.table(trait=t1, panel=t2, snps=nrow(m), ukb_diag_min=raw_diag[1], ukb_diag_max=raw_diag[2],
    ukb_max_asymmetry=raw_asym, ukb_min_eigen=min(ev), ukb_eigen_over_1e6=sum(ev > 1e-6),
    r_ukb_vs_1kg=cor(L[off], K[off]), max_abs_change_psd=max(abs(P[off] - L[off])), mean_abs_diff=mean(abs(L[off] - K[off])),
    strong_pairs_same_sign=mean(sign(L[off][abs(K[off]) > .5]) == sign(K[off][abs(K[off]) > .5])), leads_in_panel=TRUE)
  for (ldname in c("UK Biobank v1.1", "UK Biobank v1.1 PSD", "1000 Genomes EUR")) {
    R <- switch(ldname, "UK Biobank v1.1"=L, "UK Biobank v1.1 PSD"=P, "1000 Genomes EUR"=K)
    R_eig <- switch(ldname, "UK Biobank v1.1"=e, "UK Biobank v1.1 PSD"=ep, "1000 Genomes EUR"=ek)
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
    # Variant-level kriging_rss consistency check once per unique (trait, LD)
    for (i in 1:2) {
      tr_name <- c(t1, t2)[i]
      ktag <- paste(tr_name, ldname, sep="|")
      if (is.null(kriging_done[[ktag]])) {
        R_with_eig <- R
        attr(R_with_eig, "eigen") <- R_eig
        di <- if (i == 1L) d1 else d2
        kr <- suppressWarnings(kriging_rss(zc(di), R_with_eig, n=di$N, s=lam[i])$conditional_dist)
        cs_labels <- rep("", nrow(m))
        if (length(f[[i]]$sets$cs)) {
          for (k in seq_along(f[[i]]$sets$cs)) {
            idx_v <- f[[i]]$sets$cs[[k]]
            nm_k <- names(f[[i]]$sets$cs)[k]
            cs_labels[idx_v] <- ifelse(cs_labels[idx_v] == "", nm_k, paste(cs_labels[idx_v], nm_k, sep=";"))
          }
        }
        kd <- data.table(
          trait=tr_name, ld=ldname, role=unname(ld_roles[ldname]),
          panel_index=seq_len(nrow(m)), rsid=m$snp, pos_grch38=m$pos.x,
          z=kr$z, condmean=kr$condmean, condvar=kr$condvar, z_std_diff=kr$z_std_diff, logLR=kr$logLR,
          abs_z_std_diff_gt_3=(abs(kr$z_std_diff) > 3), abs_raw_z_gt_3=(abs(kr$z) > 3),
          in_cs=(cs_labels != ""), cs_sets=cs_labels
        )
        kd[, key := m$key]
        setcolorder(kd, c("trait", "ld", "role", "panel_index", "key"))
        kriging_rows[[length(kriging_rows) + 1L]] <- kd
        kriging_done[[ktag]] <- TRUE
      }
    }
    if (!r$converged_t2d || !r$converged_kidney || !r$cs_t2d || !r$cs_kidney) {
      r[, status := "no credible set or not converged"]; rows[[length(rows)+1L]] <- r; next
    }
    s_by_p <- list()
    for (p in priors) {
      s <- coloc.susie(f[[1]], f[[2]], p1=1e-4, p2=1e-4, p12=p)$summary
      sd_dt <- cbind(data.table(trait=t1, panel=t2, ld=ldname, p12=p), as.data.table(s))
      sig[[length(sig)+1L]] <- sd_dt
      s_by_p[[as.character(p)]] <- sd_dt
    }
    # Summary row per signal pair with credible-set sizes and posterior probabilities at p12 = 5e-6 and 1e-6
    s5 <- s_by_p[["5e-06"]]
    s1 <- s_by_p[["1e-06"]]
    for (row_i in seq_len(nrow(s5))) {
      i1 <- s5$idx1[row_i]; i2 <- s5$idx2[row_i]
      j1 <- which(s1$idx1 == i1 & s1$idx2 == i2)
      stopifnot(length(j1) == 1L)
      sig_sum[[length(sig_sum) + 1L]] <- data.table(
        trait=t1, panel=t2, ld=ldname, role=unname(ld_roles[ldname]),
        idx1=i1, idx2=i2,
        cs1_size=length(f[[1]]$sets$cs[[i1]]), cs2_size=length(f[[2]]$sets$cs[[i2]]),
        hit1=s5$hit1[row_i], hit2=s5$hit2[row_i],
        PP_H3_p12_5e6=s5$PP.H3.abf[row_i], PP_H4_p12_5e6=s5$PP.H4.abf[row_i],
        PP_H3_p12_1e6=s1$PP.H3.abf[j1], PP_H4_p12_1e6=s1$PP.H4.abf[j1]
      )
    }
    rows[[length(rows)+1L]] <- r
  }
}

# Complete pre-filter lead presence table with final panel index
prefilter_leads[, panel_index := match(key, panel_keys_ref)]
prefilter_leads[, in_final_panel := !is.na(panel_index)]
stopifnot(all(prefilter_leads$in_final_panel))

# Order new summary and kriging tables with PSD primary first, raw UKB diagnostic second, 1000 Genomes third
kr_all <- rbindlist(kriging_rows)
kr_all[, ld_rank := match(ld, ld_order_primary)]
setorder(kr_all, trait, ld_rank, panel_index)
kr_all[, ld_rank := NULL]
kr_out <- kr_all[abs_z_std_diff_gt_3 == TRUE]

ss_all <- rbindlist(sig_sum)
ss_all[, ld_rank := match(ld, ld_order_primary)]
setorder(ss_all, trait, panel, ld_rank, idx1, idx2)
ss_all[, ld_rank := NULL]

# Existing four result files (kept unchanged in schema and row order for exact reproducibility)
fwrite(rbindlist(ldq), file.path(out, "susie_ld_quality.csv"))
fwrite(rbindlist(rows), file.path(out, "susie_ukb_vs_1kg_fits.csv"))
fwrite(rbindlist(sig, fill=TRUE), file.path(out, "susie_ukb_vs_1kg_signals.csv"))
fwrite(rbindlist(cs), file.path(out, "susie_ukb_vs_1kg_credible_sets.csv"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo_susie.txt"))

# New panel manifest, hash summary, pre-filter lead check, allele check, kriging residuals/outliers, and signal-pair summary
fwrite(panel_manifest, file.path(out, "susie_panel_manifest.csv"))
fwrite(hash_rows, file.path(out, "susie_panel_hashes.tsv"), sep="\t")
fwrite(prefilter_leads, file.path(out, "susie_prefilter_leads.csv"))
fwrite(allele_check, file.path(out, "susie_allele_check.csv"))
fwrite(kr_all, file.path(out, "susie_kriging_residuals.csv"))
fwrite(kr_out, file.path(out, "susie_kriging_outliers.csv"))
fwrite(ss_all, file.path(out, "susie_signal_pairs_summary.csv"))

print(prefilter_leads)
print(allele_check)
print(hash_rows)
print(ss_all)
cat("Kriging |z_std_diff| > 3 rows:", nrow(kr_out), " (in credible set:", sum(kr_out$in_cs), ")\n")
cat("Kriging |raw z| > 3 rows:", sum(kr_all$abs_raw_z_gt_3), "\n")
print(rbindlist(ldq)); print(rbindlist(rows))
S <- rbindlist(sig, fill=TRUE)
print(S[p12 %in% c(1e-6, 5e-6), .(trait, panel, ld, p12, nsnps, PP.H3.abf, PP.H4.abf)][order(trait, panel, p12, ld)])
