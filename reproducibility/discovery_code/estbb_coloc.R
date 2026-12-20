# Fixed-region sensitivity pairing named recruitment cohorts EstBB T2D and MVP kidney malignancy.
# Usage: Rscript estbb_coloc.R <estbb_dir> <mvp_estbb_ld>
#   <estbb_dir>: --out-dir of estbb_region.py (harmonisation_qc.json, mvp_estbb_shared.tsv.gz,
#                lead_associations.csv); results are written to the same directory
#   <mvp_estbb_ld>: signed European LD matrix mvp_estbb_ld.tsv written by estbb_region.py
suppressPackageStartupMessages({
    library(data.table)
    library(coloc)
    library(susieR)
})

args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) message("usage: Rscript estbb_coloc.R <estbb_dir> <mvp_estbb_ld>")
stopifnot(length(args)==2L)
out <- args[1]
qc <- jsonlite::fromJSON(file.path(out, "harmonisation_qc.json"))
stopifnot(qc$comparison_gate)
d <- fread(file.path(out, "mvp_estbb_shared.tsv.gz"))
raw_ld <- fread(args[2])
ld <- as.matrix(raw_ld[, -1])
rownames(ld) <- raw_ld[[1]]
stopifnot(identical(rownames(ld), d$key), identical(colnames(ld), d$key),
          all(is.finite(ld)), isSymmetric(ld, tol=1e-10), max(abs(diag(ld) - 1)) < 1e-9)
eigen_min <- min(eigen(ld, symmetric=TRUE, only.values=TRUE)$values)
stopifnot(eigen_min >= -1e-6)

lead <- fread(file.path(out, "lead_associations.csv"))[endpoint == "E11_general"]
dataset <- function(beta, se, cases, controls) {
    list(beta=beta, varbeta=se^2, snp=d$key, type="cc", s=cases/(cases+controls), N=cases+controls)
}
inputs <- list(MVP=dataset(d$beta_mvp, d$se_mvp, 5875, 443897),
               EstBB_T2D=dataset(d$beta_estbb, d$se_estbb, lead$cases, lead$controls))
priors <- c(1e-6, 5e-6, 1e-5, 5e-5)
abf <- rbindlist(lapply(priors, function(p) {
    result <- coloc.abf(inputs$MVP, inputs$EstBB_T2D, p1=1e-4, p2=1e-4, p12=p)
    row <- as.data.table(as.list(result$summary))
    row[, p12 := p]
}))
fwrite(abf, file.path(out, "mvp_estbb_abf.csv"))

fits <- lapply(names(inputs), function(trait) {
    x <- inputs[[trait]]
    effective_n <- 4*x$N*x$s*(1-x$s)
    z <- setNames(x$beta/sqrt(x$varbeta), x$snp)
    diagnostic <- estimate_s_rss(z, ld, n=effective_n)
    pass <- is.finite(diagnostic) && diagnostic <= .20
    fit <- if (pass) susie_rss(z, ld, n=effective_n, L=5, coverage=.95, min_abs_corr=.5,
                              max_iter=1000, estimate_residual_variance=FALSE) else list()
    list(model=fit, info=data.table(trait=trait, variants=length(z), effective_n=effective_n,
                                  min_eigenvalue=eigen_min, s=diagnostic, s_pass=pass,
                                  converged=isTRUE(fit$converged), credible_sets=length(fit$sets$cs)))
})
diagnostics <- rbindlist(lapply(fits, `[[`, "info"))
fwrite(diagnostics, file.path(out, "mvp_estbb_ld_diagnostics.csv"))
if (all(diagnostics$converged & diagnostics$credible_sets >= 1)) {
    susie <- rbindlist(lapply(priors, function(p) {
        row <- coloc.susie(fits[[1]]$model, fits[[2]]$model, p1=1e-4, p2=1e-4, p12=p)$summary
        row[, p12 := p]
    }))
    fwrite(susie, file.path(out, "mvp_estbb_susie_coloc.csv"))
}
writeLines(capture.output(sessionInfo()), file.path(out, "coloc_session.txt"))
print(abf)
print(diagnostics)
