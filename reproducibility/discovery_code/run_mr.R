#!/usr/bin/env Rscript
# Two-sample MR between T2D and kidney cancer in both directions (IVW, weighted median, MR-Egger with
# at least 10 instruments), leave-one-out IVW and a prevalence-grid variance-direction diagnostic.
# Usage: Rscript run_mr.R <mr_harmonisation_csv> <out_dir>
#   <mr_harmonisation_csv>: mr_harmonisation.csv from prepare_mr.py
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(TwoSampleMR))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) message("usage: Rscript run_mr.R <mr_harmonisation_csv> <out_dir>")
stopifnot(length(args)==2L)
out_dir <- args[2]
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
set.seed(20261205)
pars <- default_parameters()
pars$nboot <- 10000L
dat <- fread(args[1])
stopifnot(all(dat[status=="retained",F]>10))
results <- list()
loo <- list()
steiger <- list()
for (ex in unique(dat$exposure)) {
  for (oy in unique(dat[exposure==ex,outcome])) {
    for (region in c("all","outside")) {
      d <- dat[exposure==ex & outcome==oy & scope==region & status=="retained"]
      n <- nrow(d)
      if (n<2) stop("Insufficient MR instruments for ",ex," vs ",oy)
      est <- list(IVW=mr_ivw(d$bx,d$by,d$sex,d$sey,pars),
                  weighted_median=mr_weighted_median(d$bx,d$by,d$sex,d$sey,pars))
      w <- 1/d$sex^2
      bmag <- abs(d$bx)
      qx <- sum(w*(bmag-weighted.mean(bmag,w))^2)
      i2gx <- max(0,1-(n-1)/qx)
      if (n>=10) est$Egger <- mr_egger_regression(d$bx,d$by,d$sex,d$sey,pars)
      for (m in names(est)) {
        e <- est[[m]]
        # Effects scaled to a doubling of the odds of the genetic exposure.
        z <- if (m=="Egger") qt(.975,n-2) else qnorm(.975)
        raw <- function(name) if (is.null(e[[name]])) NA_real_ else e[[name]]
        results[[length(results)+1L]] <- data.table(
          exposure=ex,outcome=oy,scope=region,method=m,n_snp=n,n_locus=sum(d$in_locus),
          min_F=min(d$F),median_F=median(d$F),I2_GX=i2gx,beta=e$b,se=e$se,p=e$pval,
          OR_doubling=exp(log(2)*e$b),lower=exp(log(2)*(e$b-z*e$se)),
          upper=exp(log(2)*(e$b+z*e$se)),Q=raw("Q"),Q_df=raw("Q_df"),Q_p=raw("Q_pval"),
          egger_intercept=raw("b_i"),egger_intercept_se=raw("se_i"),egger_intercept_p=raw("pval_i"))
      }
      for (j in seq_len(n)) {
        h <- d[-j]
        e <- mr_ivw(h$bx,h$by,h$sex,h$sey,pars)
        loo[[length(loo)+1L]] <- data.table(exposure=ex,outcome=oy,scope=region,
                                           omitted=d$rsid[j],locus_variant=d$in_locus[j],
                                           beta=e$b,se=e$se,p=e$pval)
      }
      # Ascertainment-aware variance direction, with a deliberately broad prevalence grid.
      # This is a sensitivity diagnostic, without independent-sample Steiger p-values.
      prev <- list(T2D=c(.05,.10,.15),Renal=c(.002,.006,.02),ccRCC=c(.001,.004,.015))
      for (kx in prev[[ex]]) {
        for (ky in prev[[oy]]) {
          rx <- get_r_from_lor(d$bx,d$afx,d$casesx,d$nx-d$casesx,kx)^2
          ry <- get_r_from_lor(d$by,d$afy,d$casesy,d$ny-d$casesy,ky)^2
          keep <- is.finite(rx) & is.finite(ry)
          steiger[[length(steiger)+1L]] <- data.table(exposure=ex,outcome=oy,scope=region,
            prevalence_exposure=kx,prevalence_outcome=ky,n_evaluable=sum(keep),
            n_exposure_r2_greater=sum(keep & rx>ry,na.rm=TRUE),
            exposure_r2_sum=sum(rx[keep]),outcome_r2_sum=sum(ry[keep]))
        }
      }
    }
  }
}
final <- rbindlist(results)
final[method=="IVW",p_bonferroni_four_directions := p.adjust(p,method="bonferroni"),by=scope]
fwrite(final,file.path(out_dir,"mr_estimates.csv"))
fwrite(rbindlist(loo),file.path(out_dir,"mr_leave_one_out.csv"))
fwrite(rbindlist(steiger),file.path(out_dir,"mr_steiger.csv"))
print(final[method=="IVW"])
print(sessionInfo())
