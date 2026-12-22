#!/usr/bin/env Rscript
# Exploratory cross-cohort and fat-distribution colocalization at 12p12.1 (Section 2.10, Table S38).
# Usage: Rscript followup_coloc.R <input directory> <output directory>
# Input files and checksums are listed in metadata/input_manifest.tsv.
suppressPackageStartupMessages({library(data.table); library(coloc); library(susieR)})
args <- commandArgs(trailingOnly=TRUE); stopifnot(length(args) == 2)
inp <- args[1]; out <- args[2]; dir.create(out, showWarnings=FALSE, recursive=TRUE)
set.seed(20261211)
priors <- c(1e-6, 5e-6, 1e-5, 5e-5); gate <- 1e-4

mvp <- fread(file.path(inp, "mvp_kidney_region.tsv.gz"))[, .(key, pos=as.integer(pos), rsid=SNP_ID, a1, a2,
  af=af_a1, beta, se, p=pval, n=449772, r2)]
rd <- function(f) fread(file.path(inp, f))
D <- list(
  MVP=list(d=mvp, type="cc", n=449772, s=5875/449772, label="MVP kidney malignancy"),
  FinnGen_T2D=list(d=rd("T2D_FinngenR13.grch38.tsv.gz"), type="cc", n=486019, s=89727/486019, label="FinnGen R13 T2D"),
  Kidney=list(d=rd("Renal.grch38.tsv"), type="cc", n=769475, s=25890/769475, label="Discovery kidney cancer"),
  ccRCC=list(d=rd("ccRCC.grch38.tsv"), type="cc", n=752817, s=14627/752817, label="Discovery ccRCC"),
  T2D=list(d=rd("T2D.grch38.tsv"), type="cc", n=933970, s=80154/933970, label="Discovery T2D (DIAMANTE)"),
  WHR=list(d=rd("WHR.grch38.tsv"), type="quant", label="WHR"),
  WHRadjBMI=list(d=rd("WHRADJBMI.grch38.tsv"), type="quant", label="WHRadjBMI"),
  BMI=list(d=rd("BMI.grch38.tsv"), type="quant", label="BMI"))
for (t in c("WHR", "WHRadjBMI", "BMI")) D[[t]]$n <- median(D[[t]]$d$n)
pairs <- list(c("MVP","FinnGen_T2D"), c("Kidney","WHR"), c("Kidney","WHRadjBMI"), c("Kidney","BMI"),
  c("ccRCC","WHR"), c("ccRCC","WHRadjBMI"), c("ccRCC","BMI"), c("T2D","WHR"), c("T2D","WHRadjBMI"), c("T2D","BMI"),
  c("MVP","WHR"), c("MVP","WHRadjBMI"), c("FinnGen_T2D","Kidney"), c("FinnGen_T2D","ccRCC"), c("FinnGen_T2D","WHR"))

gt <- rd("eur_dosage.tsv.gz"); ids <- gt[[1]]; gt <- as.matrix(gt[, -1]); storage.mode(gt) <- "numeric"; gt[gt < 0] <- NA
ok <- rowSums(is.na(gt)) == 0 & apply(gt, 1, var) > 0; gt <- gt[ok, , drop=FALSE]; rownames(gt) <- ids[ok]

unique_pos <- function(d) d[!duplicated(pos) & !duplicated(pos, fromLast=TRUE)]
dataset <- function(m, sfx, x) {
  v <- list(beta=m[[paste0("beta", sfx)]], varbeta=m[[paste0("se", sfx)]]^2, snp=m$key, position=m$pos.x, N=x$n, type=x$type)
  if (x$type == "cc") v$s <- x$s else v$sdY <- 1
  v }
af_match <- function(o, e) abs(o - e) < .12 & abs(o - e) + .045 < abs(1 - o - e)
fit <- function(d, ld, L) { d$LD <- ld
  runsusie(d, L=L, coverage=0.95, maxit=500, repeat_until_convergence=FALSE, refine=FALSE, estimate_residual_variance=FALSE) }
quiet <- function(x) { utils::capture.output(v <- suppressMessages(x)); v }

analyze <- function(t1, t2, panel="All shared variants", L=5) {
  a <- D[[t1]]; b <- D[[t2]]
  d1 <- a$d; d2 <- b$d
  # MVP is made position-unique before merging with the quantitative traits
  if (t1 == "MVP" && b$type == "quant") { d1 <- unique_pos(d1); d2 <- unique_pos(d2) }
  gate_ok <- min(d1$p) <= gate && min(d2$p) <= gate
  m <- merge(d1, d2, by="key", suffixes=c(".x", ".y")); m <- m[!duplicated(pos.x) & !duplicated(pos.x, fromLast=TRUE)]
  if (panel != "All shared variants") m <- m[pmin(af.x, 1-af.x) >= .01 & pmin(af.y, 1-af.y) >= .01 & r2 >= .8]
  id <- data.table(trait_1=a$label, trait_2=b$label, panel=panel)
  base <- cbind(id, method="coloc.abf", signal_1=NA_integer_, signal_2=NA_integer_, lead_1=m$rsid.x[which.min(m$p.x)],
                lead_2=m$rsid.x[which.min(m$p.y)], variants=nrow(m))
  abf <- rbindlist(lapply(priors, function(p) { s <- quiet(coloc.abf(dataset(m, ".x", a), dataset(m, ".y", b), p1=1e-4, p2=1e-4, p12=p))$summary
    cbind(base, p12=p, as.data.table(setNames(as.list(as.numeric(s[2:6])), paste0("PP.H", 0:4)))) }))
  q <- m[key %in% rownames(gt)]; e <- rowMeans(gt[q$key, , drop=FALSE]) / 2
  pal <- paste0(q$a1.x, q$a2.x) %in% c("AT", "CG"); keep <- af_match(q$af.x, e) & af_match(q$af.y, e)
  q <- q[!pal | (!is.na(keep) & keep)]
  ld <- cor(t(gt[q$key, , drop=FALSE])); dimnames(ld) <- list(q$key, q$key)
  f <- quiet(list(fit(dataset(q, ".x", a), ld, L), fit(dataset(q, ".y", b), ld, L)))
  cs <- lapply(f, function(z) z$sets$cs)
  diag <- cbind(id, max_effects=L, abf_variants=nrow(m), susie_variants=nrow(q), min_p_1=min(d1$p), min_p_2=min(d2$p),
    regional_gate=if (gate_ok) "pass" else "fail", converged_1=f[[1]]$converged, converged_2=f[[2]]$converged,
    credible_sets_1=length(cs[[1]]), credible_sets_2=length(cs[[2]]),
    primary_set_size_1=length(unlist(cs[[1]][1])), primary_set_size_2=length(unlist(cs[[2]][1])),
    primary_set_overlap=length(intersect(unlist(cs[[1]][1]), unlist(cs[[2]][1]))))
  sus <- if (length(cs[[1]]) && length(cs[[2]])) rbindlist(lapply(priors, function(p) {
    s <- as.data.table(quiet(coloc.susie(f[[1]], f[[2]], p1=1e-4, p2=1e-4, p12=p))$summary)
    cbind(id, method="SuSiE-coloc", s[, .(signal_1=idx1, signal_2=idx2, lead_1=q$rsid.x[match(hit1, q$key)], lead_2=q$rsid.x[match(hit2, q$key)],
      variants=nsnps, p12=p, PP.H0=PP.H0.abf, PP.H1=PP.H1.abf, PP.H2=PP.H2.abf, PP.H3=PP.H3.abf, PP.H4=PP.H4.abf)]) }))
  sets <- rbindlist(lapply(1:2, function(i) rbindlist(lapply(seq_along(cs[[i]]), function(k) { v <- cs[[i]][[k]]
    cbind(id, data.table(trait=c(a$label, b$label)[i], credible_set=k, rsid=q$rsid.x[v], variant=q$key[v], pip=f[[i]]$pip[v])) }))))
  list(pp=rbind(abf, sus)[, `:=`(max_effects=ifelse(method == "coloc.abf", 1L, L), regional_gate=diag$regional_gate)], diag=diag, sets=sets) }

runs <- c(lapply(pairs, function(p) analyze(p[1], p[2])),
  list(analyze("MVP", "FinnGen_T2D", "MAF>=1% in both and MVP imputation R2>=0.8"),
       analyze("MVP", "FinnGen_T2D", L=1), analyze("MVP", "FinnGen_T2D", L=10)))
pp <- unique(rbindlist(lapply(runs, `[[`, "pp"))); pp[, conditional_sharing := PP.H4 / (PP.H3 + PP.H4)]
pp[, two_prior_criterion := if (regional_gate[1] == "fail") "not evaluated" else {
  x <- p12 %in% c(1e-6, 5e-6); if (all(PP.H4[x] >= .8 & conditional_sharing[x] >= .9)) "met" else "not met" },
  by=.(trait_1, trait_2, panel, method, max_effects, signal_1, signal_2)]
fwrite(pp, file.path(out, "colocalization_posteriors.csv"))
fwrite(rbindlist(lapply(runs, `[[`, "diag")), file.path(out, "fit_diagnostics.csv"))
fwrite(rbindlist(lapply(runs[seq_along(pairs)], `[[`, "sets")), file.path(out, "credible_sets.csv"))

# Association of selected variants, aligned to the kidney cancer risk allele at the lead (positive discovery kidney beta)
extra <- c(D, list(T2DGGI=list(d=rd("T2DGGI.grch38.tsv"), label="European T2DGGI T2D")))
rs <- c("rs11534749","rs1872992","rs7132434","rs12814794","rs11048456","rs11048447","rs10842707","rs9668810")
ref <- D$WHR$d[match(rs, rsid)]; kb <- D$Kidney$d[match(ref$key, key)]$beta
r <- as.numeric(cor(t(gt[ref$key, ]))[, ref$key[rs == "rs11048456"]])
eff <- rbindlist(lapply(extra, function(x) { h <- x$d[match(ref$key, key)]; sg <- sign(kb)
  data.table(trait=x$label, rsid=rs, variant=ref$key, effect_allele=ifelse(kb > 0, ref$a1, ref$a2), other_allele=ifelse(kb > 0, ref$a2, ref$a1),
    effect_allele_frequency=ifelse(kb > 0, h$af, 1 - h$af), beta=h$beta * sg, se=h$se, p=h$p, r2_with_rs11048456=round(r^2, 3)) }))
fwrite(eff, file.path(out, "variant_associations.csv"))

# Agreement between z-scores and the 1000 Genomes European LD panel (susieR estimate_s_rss; 0 indicates consistency)
fitq <- rbindlist(lapply(D, function(x) { d <- unique_pos(x$d)[key %in% rownames(gt) & !(paste0(a1, a2) %in% c("AT","CG"))]
  R <- cor(t(gt[d$key, ])); data.table(trait=x$label, nonpalindromic_variants=nrow(d),
    allele_frequency_correlation=cor(d$af, rowMeans(gt[d$key, ])/2), estimate_s=as.numeric(quiet(estimate_s_rss(d$beta/d$se, R, n=x$n)))) }))
fwrite(fitq, file.path(out, "ld_panel_consistency.csv"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
