#!/usr/bin/env Rscript
# Fit a sample-type effect within matched participants using open GDC raw gene counts.
# Usage: Rscript paired_tcga.R <work_dir> <out_dir>
#   <work_dir>: work directory of fetch_tcga_pairs.py (paired_GDC_manifest.tsv and star_counts/)
suppressPackageStartupMessages({library(data.table); library(edgeR)})
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) message("usage: Rscript paired_tcga.R <work_dir> <out_dir>")
stopifnot(length(args)==2L)
w <- args[1]
out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
meta <- fread(file.path(w,"paired_GDC_manifest.tsv"),colClasses="character")
projects <- sort(unique(meta$project))
stopifnot(setequal(projects,c("TCGA-KIRC","TCGA-KIRP")),!anyDuplicated(meta$file_id),!anyDuplicated(meta[,.(project,case,condition)]))
candidate <- "ENSG00000123095"
fit_cohort <- function(cohort) {
    d <- meta[project==cohort]
    setorder(d,case,condition)
    cases <- length(unique(d$case))
    with_condition <- table(d$case,d$condition)
    stopifnot(all(with_condition==1L),nrow(d)==2*cases)
    paths <- file.path(w,"star_counts",paste0(d$file_id,".tsv"))
    stopifnot(all(file.exists(paths)),identical(unname(tools::md5sum(paths)),d$md5))
    embedded_samples <- lapply(paths,function(path) {
        z <- fread(path,skip="gene_id",select=c("gene_id","gene_name","unstranded","tpm_unstranded"))
        z[grepl("^ENSG",gene_id)]
    })
    geneids <- embedded_samples[[1]]$gene_id
    stopifnot(!anyDuplicated(geneids),all(vapply(embedded_samples,function(z) identical(z$gene_id,geneids),logical(1))))
    candidate_index <- which(sub("\\..*$","",geneids)==candidate)
    stopifnot(length(candidate_index)==1,embedded_samples[[1]]$gene_name[candidate_index]=="BHLHE41")
    tpm <- vapply(embedded_samples,function(z) as.numeric(z$tpm_unstranded[candidate_index]),numeric(1))
    count_data <- do.call(cbind,lapply(embedded_samples,`[[`,"unstranded"))
    rownames(count_data) <- geneids
    stopifnot(all(is.finite(count_data)&count_data>=0&count_data==floor(count_data)),all(is.finite(tpm)&tpm>=0))
    condition <- factor(d$condition,levels=c("normal","tumor"))
    subject <- factor(d$case)
    design <- model.matrix(~subject + condition)
    stopifnot(qr(design)$rank==ncol(design))
    y <- DGEList(counts=count_data,group=condition)
    keep <- filterByExpr(y,group=condition)
    stopifnot(keep[candidate_index])
    y <- normLibSizes(y[keep,,keep.lib.sizes=FALSE],method="TMM")
    model <- glmQLFit(y,design,robust=TRUE)
    stats <- glmQLFTest(model,coef="conditiontumor")$table[geneids[candidate_index],]
    tumor <- tpm[condition=="tumor"]
    normal <- tpm[condition=="normal"]
    stopifnot(identical(d$case[condition=="tumor"],d$case[condition=="normal"]))
    paired_log <- log2(tumor+1)-log2(normal+1)
    data.table(project=cohort, paired_cases=cases, filtered_genes=nrow(y),
               gene_id=geneids[candidate_index],log2_fold_change=stats$logFC,
               ql_f=stats$F, p_edgeR=stats$PValue,tumor_median_tpm=median(tumor),normal_median_tpm=median(normal),
               median_paired_log2_tpm1_diff=median(paired_log),
               direction_tumor_higher=sum(tumor>normal),ties=sum(tumor==normal),
               p_paired_wilcoxon=wilcox.test(paired_log,exact=FALSE)$p.value)
}
answer <- rbindlist(lapply(projects,fit_cohort))
answer[, `:=`(BH_edgeR_two_cohorts=p.adjust(p_edgeR,method="BH"),
              BH_Wilcoxon_two_cohorts=p.adjust(p_paired_wilcoxon,method="BH"))]
fwrite(answer,file.path(out,"paired_TCGA_BHLHE41.csv"))
writeLines(capture.output(sessionInfo()),file.path(out,"tcga_session.txt"))
print(answer)
