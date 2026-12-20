#!/usr/bin/env Rscript
# Comparison of LAVA results between the 1000 Genomes and UK Biobank LD references.
# Usage: Rscript lava_ld_reference_comparison.R <1000G genome-wide prefix> <1000G regional prefix> <UKB prefix>
#          <out_dir> <locfile> <overlap_tsv> <updated_ldsc_csv> <lava_sumstats_dir> <t2dggi_hm3_sumstats> <selection_table>
#   <locfile>: GRCh37 LAVA block file (blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile)
#   <overlap_tsv>: LDSC intercept matrix used as the LAVA sample-overlap matrix (source_metadata/lava_sample_overlap.tsv)
#   <updated_ldsc_csv>: LDSC intercepts with T2D-GGI (source_metadata/updated_ldsc_comparison.csv)
#   <lava_sumstats_dir>: HapMap3 LAVA inputs {phenotype}.sumstats.gz
#   <t2dggi_hm3_sumstats>: HapMap3 T2D-GGI input (T2DGGI.hm3.sumstats.gz from discovery_code/ldsc_updated.sh)
#   <selection_table>: S20_lava_original_vs_corrected.csv (bundled summary input, or from selection_correction.py)
# Task 1: block 1766 on an identical SNP set (same rsID, position and alleles) under both references.
# Task 2: the 29 pair-block hypotheses of the corrected selection with the UK Biobank reference and with the
#         1000 Genomes regional reference used for the archived estimates. Gate p < 1e-4 for both traits;
#         alpha 0.05/29.
suppressPackageStartupMessages({library(LAVA); library(data.table)})
a <- commandArgs(trailingOnly=TRUE)
if (length(a)!=10L) message("usage: Rscript lava_ld_reference_comparison.R <1000G genome-wide prefix> <1000G regional prefix> ",
                            "<UKB prefix> <out_dir> <locfile> <overlap_tsv> <updated_ldsc_csv> <lava_sumstats_dir> ",
                            "<t2dggi_hm3_sumstats> <selection_table>")
stopifnot(length(a)==10L)
ref_g <- a[1]; ref_r <- a[2]; ref_u <- a[3]; out <- a[4]
sumstats <- a[8]; t2dggi_hm3 <- a[9]; selection_table <- a[10]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
loci <- fread(a[5])
cov <- as.matrix(read.table(a[6], check.names=FALSE))
upd <- fread(a[7])
cases <- c(Renal=25890, ccRCC=14627, Prostate=79148, T2D=80154, T2DGGI=242283)
ctrls <- c(Renal=743585, ccRCC=738190, Prostate=61106, T2D=853816, T2DGGI=1569734)
file_of <- function(p) if (p=="T2DGGI") t2dggi_hm3 else file.path(sumstats, paste0(p, ".sumstats.gz"))
msgs <- character()

make_input <- function(id, intercept, ref) {
  info <- data.table(phenotype=id, cases=unname(cases[id]), controls=unname(ctrls[id]), filename=sapply(id, file_of))
  f1 <- tempfile(fileext=".tsv"); f2 <- tempfile(fileext=".tsv")
  fwrite(info, f1, sep="\t", na="NA")
  write.table(matrix(c(1, intercept, intercept, 1), 2, 2, dimnames=list(id, id)), f2, sep="\t", col.names=NA, quote=FALSE)
  invisible(capture.output(x <- process.input(f1, f2, ref)))
  unlink(c(f1, f2)); x
}

fit <- function(block, input, id, seed, label) {
  set.seed(seed)
  printed <- capture.output(l <- process.locus(block, input))
  printed <- grep("Warning|Error|Fewer", printed, value=TRUE)
  msgs <<- c(msgs, if (length(printed)) paste(label, printed, sep=" | "))
  r <- data.table(n_snps=NA_integer_, K=NA_integer_, h2p_1=NA_real_, h2p_2=NA_real_, gate=FALSE,
                  rho=NA_real_, lower=NA_real_, upper=NA_real_, p=NA_real_,
                  lava_message=paste(sub('^\\[1\\] "', "", sub('"$', "", printed)), collapse=" ; "), status="no usable locus")
  if (is.null(l)) return(r)
  r[, `:=`(n_snps=l$n.snps, K=l$K, status="phenotype dropped (negative local variance)")]
  if (!all(id %in% l$phenos) || l$n.snps < 3) return(r)
  u <- run.univ(l, phenos=id)
  r[, `:=`(h2p_1=u$p[1], h2p_2=u$p[2], gate=all(u$p < 1e-4), status="failed local heritability gate")]
  if (!r$gate) return(r)
  b <- run.bivar(l, phenos=id)
  r[, `:=`(rho=b$rho, lower=b$rho.lower, upper=b$rho.upper, p=b$p, status="estimated")]
  r
}

# ---------------- Task 1 (message label T1)
blk <- as.data.frame(loci[LOC==1766])
bim <- fread(paste0(ref_g, ".bim"), header=FALSE, col.names=c("chr","snp","cm","pos","a1","a2"))[chr==12 & pos>=blk$START & pos<=blk$STOP]
uinf <- fread(paste0(ref_u, "_chr12.info"))
setnames(uinf, 1:5, c("snp","chr","pos","b1","b2"))
t1 <- list(); sets <- list()
for (ca in c("Renal","ccRCC")) for (t2 in c("T2D","T2DGGI")) {
  id <- c(ca, t2)
  ic <- if (t2=="T2D") cov[ca, t2] else upd[endpoint==ca, updated_intercept]
  ins <- list(g=make_input(id, ic, ref_g), u=make_input(id, ic, ref_u))
  snps <- lapply(ins, function(x) { invisible(capture.output(l <- process.locus(blk, x))); tolower(l$snps) })
  cm <- merge(bim[, .(snp=tolower(snp), pos, al=paste(pmin(a1,a2), pmax(a1,a2)))],
              uinf[, .(snp=tolower(snp), upos=pos, ual=paste(pmin(b1,b2), pmax(b1,b2)))], by="snp")
  common <- sort(intersect(intersect(snps$g, snps$u), cm[pos==upos & al==ual, snp]))
  sets[[paste(ca, t2)]] <- common
  sha <- sub(" .*", "", system2("shasum", c("-a","256"), input=paste(common, collapse="\n"), stdout=TRUE))
  for (ref in c("g","u")) for (set in c("reference-specific","common")) {
    b <- blk; if (set=="common") b$SNPS <- paste(common, collapse=";")
    r <- fit(b, ins[[ref]], id, 20261210L + 1766L + 10000L*(ca=="ccRCC"), paste("T1", ca, t2, ref, set))
    t1[[length(t1)+1L]] <- cbind(data.table(cancer=ca, diabetes=t2, reference=c(g="1000 Genomes EUR", u="UK Biobank v1.1")[[ref]],
                                            snp_set=set, n_common=length(common), common_set_sha256=sha), r)
  }
}
t1 <- rbindlist(t1)
fwrite(t1, file.path(out, "block1766_common_snp_set.csv"), na="NA")
writeLines(sets[["Renal T2D"]], file.path(out, "block1766_common_snps.txt"))

# ---------------- Task 2 (message label T2)
s20 <- fread(selection_table)[protocol_included==TRUE]
stopifnot(nrow(s20)==29L, sum(s20$protocol_significant)==11L)
alpha <- 0.05/29
t2 <- list()
for (pr in split(s20, by=c("cancer","phenotype"))) {
  id <- c(pr$cancer[1], pr$phenotype[1])
  ins <- list(r=make_input(id, cov[id[1], id[2]], ref_r), u=make_input(id, cov[id[1], id[2]], ref_u))
  for (j in seq_len(nrow(pr))) for (ref in c("r","u")) {
    b <- as.data.frame(loci[LOC==pr$LOC[j]])
    # Seed: 20261205 + LOC for the targeted tests.
    r <- fit(b, ins[[ref]], id, 20261205L + pr$LOC[j], paste("T2", id[1], id[2], pr$LOC[j], ref))
    t2[[length(t2)+1L]] <- cbind(data.table(cancer=id[1], trait=id[2], LOC=pr$LOC[j],
      reference=c(r="1000 Genomes EUR (regional)", u="UK Biobank v1.1")[[ref]],
      archived_rho=pr$rho[j], archived_p=pr$p[j], archived_significant=pr$protocol_significant[j]), r)
  }
}
t2 <- rbindlist(t2)
t2[, `:=`(adjusted_p=pmin(1, p*29), significant=!is.na(p) & p < alpha)]
fwrite(t2, file.path(out, "targeted_29_by_reference.csv"), na="NA")
rp <- t2[reference=="1000 Genomes EUR (regional)"]
archived_match <- all(is.na(rp$archived_rho)==is.na(rp$rho)) && all(abs(rp$archived_rho-rp$rho) < 1e-4, na.rm=TRUE) &&
             all(rp$significant==rp$archived_significant)
writeLines(msgs, file.path(out, "lava_printed_messages.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
print(t1[, .(cancer, diabetes, reference, snp_set, n_snps, n_common, h2p_1, h2p_2, gate, rho, p, status)])
print(dcast(t2, cancer+trait+LOC+archived_significant ~ reference, value.var="significant"))
cat("1000 Genomes regional estimates match the archived estimates:", archived_match, "\n")
