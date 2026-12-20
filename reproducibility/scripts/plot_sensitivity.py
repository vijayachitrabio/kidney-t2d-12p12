#!/usr/bin/env python3
"""Plot the autosomal LAVA scan and fixed common-SNP colocalization grid."""
from pathlib import Path
import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("tables", type=Path,
                 help="directory with ungated_lava_4990_tests.csv, common_panel_abf.csv and common_panel_pairwise.csv")
cli.add_argument("figure", type=Path, help="output figure file (format from the extension)")
opts = cli.parse_args()
root = opts.tables
output = opts.figure
output.parent.mkdir(parents=True,exist_ok=True)
lava = pd.read_csv(root/"ungated_lava_4990_tests.csv")
abf = pd.read_csv(root/"common_panel_abf.csv")
susie = pd.read_csv(root/"common_panel_pairwise.csv")
one = lava[lava.cancer.eq("Renal")]
ticks = one.groupby("CHR").LOC.mean()
boundaries = one.groupby("CHR").LOC.max()
abf = abf[abf.window.eq("fixed_block")]
susie = susie[(susie.window=="fixed_block") & (susie.L==5)]

plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,
                     "axes.spines.right":False,"axes.labelcolor":"#151515","axes.edgecolor":"#4d5156"})
fig, (a,b) = plt.subplots(1,2,figsize=(11,4.1),gridspec_kw={"width_ratios":[1.45,1]},layout="constrained")
colors = {"Renal":"#135b78","ccRCC":"#b65b29"}
for disease, label, mark in [("Renal","Overall kidney cancer","o"),("ccRCC","Clear-cell RCC","^")]:
    d = lava[lava.cancer.eq(disease) & lava.p.notna()]
    a.scatter(d.LOC,-np.log10(d.p),marker=mark,color=colors[disease],alpha=.72,s=16,label=label,zorder=3)
    locus = d[d.LOC.eq(1766)].iloc[0]
    a.scatter(locus.LOC,-np.log10(locus.p),marker=mark,edgecolor="#111111",
              facecolor=colors[disease],linewidth=.8,s=41,zorder=4)
a.axhline(-np.log10(.05/4990),color="#555555",ls="--",lw=1,label="Bonferroni threshold")
for boundary in boundaries.iloc[:-1]:
    a.axvline(boundary+.5,color="#eceef0",lw=.7,zorder=0)
a.annotate("12p12.1",(1766,5.32),xytext=(1990,5.46),ha="left",va="center",
           arrowprops={"arrowstyle":"-","lw":.7,"color":"#404040"},fontsize=9)
a.set(xlim=(0,2520),ylim=(0,6.45),xlabel="Chromosome",ylabel="−log₁₀(local correlation p)")
a.set_xticks(ticks,ticks.index,fontsize=7,rotation=55)
a.legend(loc="upper left",frameon=False,fontsize=8,ncol=1)
a.set_title("A   Autosomal local correlation scan",loc="left",fontweight="bold")
for comp,label,color,marker in [("discovery","Discovery T2D","#135b78","o"),("estonian","Estonian T2D","#b65b29","s")]:
    for dataset,method,style in [(abf,"ABF","--"),(susie,"SuSiE","-")]:
        d=dataset[dataset.comparison.eq(comp)].sort_values("p12")
        b.plot(d.p12,d["PP.H4.abf"],color=color,marker=marker,ms=4,ls=style,lw=1.5,
               label=f"{label}, {method}")
b.set_xscale("log")
b.set_xticks([1e-6,5e-6,1e-5,5e-5],["10⁻⁶","5 × 10⁻⁶","10⁻⁵","5 × 10⁻⁵"])
b.minorticks_off()
b.set(ylim=(-.02,1.05),xlabel="Prior probability of a shared signal",ylabel="Posterior probability of sharing")
b.axvline(5e-6,color="#e1e4e6",lw=1)
b.grid(axis="y",color="#eff1f2")
b.legend(loc="lower right",framealpha=.95,edgecolor="#dde1e4",fontsize=8)
b.set_title("B   MVP comparisons on 2,194 common SNPs",loc="left",fontweight="bold")
fig.savefig(output,dpi=240,facecolor="white",bbox_inches="tight")
