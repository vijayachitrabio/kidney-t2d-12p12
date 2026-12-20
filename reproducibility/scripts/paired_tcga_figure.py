#!/usr/bin/env python3
"""Build the paired expression figure and median intervals from checksum-verified GDC counts."""
import argparse
import csv
from hashlib import file_digest
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binom
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("work",type=Path,help="work directory of fetch_tcga_pairs.py (paired_GDC_manifest.tsv and star_counts/)")
p.add_argument("twas",type=Path,help="eight 12p12.1 TWAS models for panel A (bundled summary input Figure5A_TWAS.csv)")
p.add_argument("out_table",type=Path,help="output CSV of paired median differences and exact intervals")
p.add_argument("figure",type=Path,help="output figure file (format from the extension, e.g. .pdf)")
a=p.parse_args()
with (a.work/"paired_GDC_manifest.tsv").open() as f:
    manifest=list(csv.DictReader(f,delimiter="\t"))
data=[]
for item in manifest:
    path=a.work/"star_counts"/f"{item['file_id']}.tsv"
    with path.open("rb") as f:
        assert file_digest(f,"md5").hexdigest()==item["md5"]
    with path.open() as f:
        assert next(f).startswith("# gene-model: GENCODE v36")
        matches=[row for row in csv.DictReader(f,delimiter="\t") if row["gene_name"]=="BHLHE41"]
    assert len(matches)==1 and matches[0]["gene_id"].split(".")[0]=="ENSG00000123095"
    data.append({**item,"TPM":float(matches[0]["tpm_unstranded"])})
pairs=pd.DataFrame(data).pivot(index=["project","case"],columns="condition",values="TPM")
assert pairs.groupby(level="project").size().to_dict()=={"TCGA-KIRC":72,"TCGA-KIRP":32}
delta=np.log2(pairs.tumor+1)-np.log2(pairs.normal+1)
estimates=[]
for cohort,series in delta.groupby(level="project"):
    ordered=np.sort(series.to_numpy())
    n=len(ordered)
    k=max(k for k in range(1,n//2+1) if binom.cdf(k-1,n,.5)<=.025)
    med,low,high=np.median(ordered),ordered[k-1],ordered[n-k]
    estimates.append(dict(cohort=cohort,pairs=n,n_tumor_higher=int(np.sum(ordered>0)),
                          median_paired_log2_tpm1_diff=med,ci_low_log2=low,ci_high_log2=high,
                          paired_tpm1_fold=2**med,ci_low_fold=2**low,ci_high_fold=2**high,
                          exact_median_ci_coverage=1-2*binom.cdf(k-1,n,.5)))
pd.DataFrame(estimates).to_csv(a.out_table,index=False)

tw=pd.read_csv(a.twas).sort_values("zscore")
assert len(tw)==8 and tw.zscore.notna().all()
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,"axes.spines.right":False,
                     "pdf.fonttype":42})
fig,(ax,t)=plt.subplots(2,1,figsize=(7.6,6.65),gridspec_kw={"height_ratios":[1.25,1]},layout="constrained")
colors={"Renal":"#b95d29","ccRCC":"#643119"}
endpoints=tw.cancer_gwas.str.split("_").str[0]
yy=np.arange(len(tw))
ax.barh(yy,tw.zscore,color=[colors[key] for key in endpoints],height=.62)
for y,z in zip(yy,tw.zscore):
    ax.text(z+.14,y,f"{z:.2f}",va="center",fontsize=8)
ax.set_yticks(yy,[f"{r.gene} ({r.tissue.replace('_',' ')})" for r in tw.itertuples()])
ax.axvline(1.96,color="#74797c",lw=.8,ls="--")
ax.set(xlim=(0,14),xlabel="TWAS z-score")
ax.legend(handles=[Patch(color=colors["Renal"],label="Overall kidney cancer"),Patch(color=colors["ccRCC"],label="Clear-cell RCC")],
          frameon=False,loc="lower right",fontsize=8)
ax.set_title("A   Predicted expression at 12p12.1",loc="left",fontweight="bold")
rng=np.random.default_rng(20261210)
for y,est in zip((1,0),estimates):
    x=delta.xs(est["cohort"]).to_numpy()
    med,lo,hi=(est[key] for key in ("median_paired_log2_tpm1_diff","ci_low_log2","ci_high_log2"))
    t.scatter(x,y+rng.uniform(-.135,.135,len(x)),s=14,color="#3b7895",alpha=.52,lw=0)
    t.errorbar(med,y-.24,xerr=[[med-lo],[hi-med]],fmt="D",elinewidth=1.6,capsize=4,color="#12374b",ms=5)
t.axvline(0,color="#777",lw=.8,ls="--")
t.set_yticks([1,0],[f"{e['cohort']}\n{e['pairs']} matched pairs" for e in estimates])
t.set_ylim(-.48,1.35)
t.set_xlabel("Within-patient log₂(TPM + 1) difference, tumor minus normal")
t.set_title("B   Patient-matched TCGA BHLHE41 expression",loc="left",fontweight="bold")
t.text(.98,.04,"Diamond and bars are the median and 95% CI",transform=t.transAxes,ha="right",fontsize=7.8)
fig.savefig(a.figure,dpi=300,bbox_inches="tight",facecolor="white")
