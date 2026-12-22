#!/usr/bin/env python3
"""Figure 1 (study design).

Left column: the discovery pipeline with the corrected-selection counts.
Right column: post hoc analyses drawn as parallel branches (the complete LDSC matrix and
the selection-independent scan do not depend on PheWAS selection), then the exploratory
12p12.1 follow-up. Counts are taken from the manuscript tables (Table 2, Tables S19-S20,
S36) and are asserted against the result files passed on the command line.

Usage: python3 -I figure1.py <package root> <targeted_29_by_reference.csv> <out stem>
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import FancyBboxPatch

pkg, targeted_csv, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "pdf.fonttype": 42, "savefig.dpi": 600})
GREY = "#4D4D4D"

# ---- counts, checked against the shipped result files
scan = pd.read_csv(pkg / "supplementary/analytical_tables/ungated_lava_4990_tests.csv")
assert len(scan) == 4990
ukb = pd.read_csv(pkg / "reproducibility/ukb_ld_sensitivity/results/ukb_ungated_lava_4990_tests.csv")
n_sig_1kg = int(scan.significant.sum()) if "significant" in scan else int((scan.adjusted_p < 0.05).sum())
n_sig_ukb = int((ukb.adjusted_p < 0.05).sum())
assert (n_sig_1kg, n_sig_ukb) == (1, 0), (n_sig_1kg, n_sig_ukb)
t = pd.read_csv(targeted_csv)
r1 = t[t.reference.str.startswith("1000")]
ru = t[t.reference.str.startswith("UK")]
assert len(r1) == len(ru) == 29 and int(r1.significant.sum()) == 11
n_est_ukb, n_sig_ukb29 = int(ru.status.eq("estimated").sum()), int(ru.significant.sum())

fig, ax = plt.subplots(figsize=(7.4, 7.0))
ax.set_xlim(0, 10.6)
ax.set_ylim(0, 10.6)
ax.axis("off")


def box(x, y, w, h, title, sub, dashed=False, fill="#F2F2F2"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="square,pad=0.0", fc=fill, ec=GREY, lw=0.7,
                                ls="--" if dashed else "-"))
    ax.text(x + w / 2, y + h - 0.2, title, ha="center", va="top", fontsize=7.6, fontweight="bold")
    ax.text(x + w / 2, y + h - 0.47, sub, ha="center", va="top", fontsize=6.4, linespacing=1.25)


def arrow(p, q, dashed=False):
    ax.annotate("", q, p, arrowprops=dict(arrowstyle="-|>", color=GREY, lw=0.7, ls="--" if dashed else "-",
                                          shrinkA=0, shrinkB=0))


# ---- left column: discovery pipeline
L = [
    ("GWAS of six cancer types (seven endpoints)",
     "breast, prostate, ovarian, kidney (overall and ccRCC),\ncolorectal, esophageal adenocarcinoma"),
    ("Cancer-associated index variants",
     "442 genome-wide significant SNPs\n(p<5×10$^{-8}$; r$^2$<0.001, 10 Mb)"),
    ("Phenome-wide association study",
     "19 phenotypes; 8,398 planned pairs\n369 associations after correction across cancer types"),
    ("Genome-wide genetic correlation (LDSC)",
     "PheWAS-selected: 84 eligible pairs\n10 pairs carried forward to LAVA"),
    ("Local genetic correlation (LAVA)",
     "29 pair–block tests; 11 significant (1000 Genomes LD)\n"
     f"Post hoc repeat, UK Biobank LD: {n_est_ukb} estimated; {n_sig_ukb29} significant"),
    ("Colocalization (coloc.abf, SuSiE)",
     "11 significant pair–block tests\ncoloc.abf PP.H4>0.8: 6 tests at 4 blocks\nSuSiE PP.H4>0.8: 3 tests at 2 blocks"),
    ("Transcriptome-wide association study",
     "S-PrediXcan, GTEx v8 mashr\n3 endpoints, 11 tissues"),
    ("Locus-specific Mendelian randomization", "2 loci, both directions, 6 tests"),
]
hs = [0.95, 0.95, 0.95, 0.95, 0.95, 1.12, 0.95, 0.72]
x0, w, gap = 0.15, 4.75, 0.3
y = 10.25
ys = []
for (ti, su), h in zip(L, hs):
    y -= h
    box(x0, y, w, h, ti, su)
    if ys:
        arrow((x0 + w / 2, ys[-1]), (x0 + w / 2, y + h))
    ys.append(y)
    y -= gap
ax.text(x0 + w / 2, 10.38, "Discovery pipeline", ha="center", fontsize=7.6, style="italic", color=GREY)

# ---- right column: post hoc analyses (parallel branches)
x1, w1 = 5.55, 4.9
ax.text(x1 + w1 / 2, 10.38, "Post hoc analyses", ha="center", fontsize=7.6, style="italic", color=GREY)
R = [
    ("Complete LDSC matrix", "119 cancer–phenotype pairs; 9 significant\n(separate route from the PheWAS-selected pairs)", 0.95),
    ("Selection-independent local scan",
     "Kidney cancer and ccRCC × T2D, 2,495 blocks (4,990 tests)\n"
     f"Significant: {n_sig_1kg} with 1000 Genomes LD; {n_sig_ukb} with UK Biobank LD", 0.95),
    ("Updated T2D GWAS (T2DGGI) at 12p12.1",
     "Local correlation and colocalization with both\nLD references (1000 Genomes and UK Biobank)", 0.95),
    ("Cross-cohort and cross-ancestry follow-up",
     "MVP, Estonian Biobank, FinnGen, Chinese RCC, Japanese T2D\nmarker replication and regional colocalization", 0.95),
]
yr = 10.25
rys = []
for ti, su, h in R:
    yr -= h
    box(x1, yr, w1, h, ti, su, fill="white")
    rys.append((yr, h))
    yr -= gap
# branch arrows: complete matrix and scan start from the GWAS summary statistics, not from PheWAS
gx = x0 + w
gy = ys[0] + hs[0] / 2
bus = x1 - 0.3
ax.plot([gx, bus], [gy, gy], color=GREY, lw=0.7)
ax.plot([bus, bus], [gy, rys[3][0] + rys[3][1] / 2], color=GREY, lw=0.7)
for yy, h in rys:
    arrow((bus, yy + h / 2), (x1, yy + h / 2))

# ---- exploratory follow-up
ey_top = ys[4] + hs[4]
eb = ey_top - 3.5
eh = ey_top - eb
box(x1, eb, w1, eh, "Exploratory follow-up of the 12p12.1 locus", "", dashed=True, fill="white")
items = ["Regulatory annotation of the credible set", "Molecular (eQTL) colocalization",
         "Allele-direction comparison", "STRING network; AlphaGenome prediction",
         "Tractability (Open Targets, ChEMBL)", "TCGA tumor expression; single-cell RNA-seq",
         "Colocalization with body fat distribution (WHR, WHRadjBMI)"]
yy = eb + eh - 0.62
for it in items:
    ax.text(x1 + 0.25, yy, "•  " + it, ha="left", va="top", fontsize=6.4)
    yy -= 0.4
arrow((x0 + w, ys[5] + hs[5] / 2), (x1, ys[5] + hs[5] / 2), dashed=True)

out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
fig.savefig(out.with_suffix(".png"), bbox_inches="tight", facecolor="white", dpi=300)
print("wrote", out.with_suffix(".pdf"))
