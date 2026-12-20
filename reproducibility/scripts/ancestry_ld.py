#!/usr/bin/env python3
"""Compare LD tagging of four anchors and the 19-marker discovery credible set across ancestries."""
from pathlib import Path
from itertools import combinations
import argparse
import gzip

import numpy as np
import pandas as pd

cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("out", type=Path, help="output directory")
cli.add_argument("--credible-sets", required=True, type=Path,
                 help="CSV of the 19 discovery credible-set variants (column rsid)")
cli.add_argument("--bim", required=True, type=Path,
                 help="PLINK .bim of the chr12 European reference, used for the dosage allele of each variant")
cli.add_argument("--panel", required=True, type=Path,
                 help="IGSR 1000 Genomes Phase 3 sample panel (columns sample, pop, super_pop)")
cli.add_argument("--vcf", required=True, type=Path,
                 help="IGSR 1000 Genomes Phase 3 chr12 regional VCF (GRCh37, chr12:25,990,814-26,958,056)")
cli.add_argument("--heterogeneity", required=True, type=Path,
                 help="CSV of anchor effect differences between studies (columns z, difference, se_difference)")
cli.add_argument("--power", required=True, type=Path,
                 help="CSV of anchor replication power by scenario (column scenario)")
opts = cli.parse_args()
out = opts.out
out.mkdir(parents=True,exist_ok=True)
credible = pd.read_csv(opts.credible_sets)
anchors = {"rs11534749","rs1872992","rs7132434","rs12814794"}
required = set(credible.rsid) | anchors
bim = pd.read_table(opts.bim,sep=r"\s+",header=None,names=["chrom","rsid","cm","pos","a1","a2"])
bim = bim.loc[bim.rsid.isin(required)]
assert set(bim.rsid)==required and not bim.rsid.duplicated().any()
pos_to_variants = {}
for row in bim.itertuples(index=False):
    pos_to_variants[row.pos] = (row.rsid, row.a1, row.a2)
panel = pd.read_table(opts.panel,usecols=["sample","pop","super_pop"])
panel = panel.set_index("sample",verify_integrity=True)
genotype = {}
vcf = opts.vcf
with gzip.open(vcf,"rt") as source:
    for line in source:
        if line.startswith("##"):
            continue
        fields=line.rstrip().split("\t")
        if line.startswith("#CHROM"):
            people=fields[9:]
            assert set(people)==set(panel.index)
            continue
        pos = int(fields[1])
        if pos not in pos_to_variants:
            continue
        rsid, a1, a2 = pos_to_variants[pos]
        ref,alt=fields[3:5]
        if {ref,alt}!={a1,a2}:
            continue
        assert rsid not in genotype and fields[8]=="GT"
        dosage=[]
        for gt in fields[9:]:
            tokens=gt.replace("|","/").split("/")
            val=sum(map(int,tokens)) if len(tokens)==2 and all(v in {"0","1"} for v in tokens) else np.nan
            # Dosage counts the .bim a1 allele.
            dosage.append(val if a1==alt else 2-val)
        genotype[rsid] = pd.Series(dosage, index=people)
assert set(genotype)==required and len(credible.rsid.unique())==19
geno=pd.DataFrame(genotype).join(panel)
groups = {"EUR":geno.super_pop.eq("EUR"),"CHB+CHS":geno["pop"].isin(["CHB","CHS"]),
          "JPT":geno["pop"].eq("JPT"),"AFR":geno.super_pop.eq("AFR")}
assert {k:int(v.sum()) for k,v in groups.items()}=={"EUR":503,"CHB+CHS":208,"JPT":104,"AFR":661}
rows=[]
for group,which in groups.items():
    for a,b in combinations(sorted(required),2):
        subset=geno.loc[which,[a,b]].dropna()
        rs_a, rs_b = (bim.loc[bim.rsid==rs,"a1"].item() for rs in (a,b))
        r = (subset[a].corr(subset[b]) if len(subset)>=3 and subset[a].nunique()>1 and subset[b].nunique()>1
             else np.nan)
        rows.append(dict(panel=group,rsid_a=a,rsid_b=b,dosage_a=rs_a,dosage_b=rs_b,
                         sample_n=len(subset),af_a=subset[a].mean()/2,af_b=subset[b].mean()/2,
                         r=r,r2=r**2,anchor_pair=a in anchors and b in anchors))
ld = pd.DataFrame(rows)
assert ld.r2.dropna().between(0,1.00000000001).all()
ld.to_csv(out/"cross_ancestry_anchor_and_credible_set_LD.csv",index=False)

q = pd.read_csv(opts.heterogeneity)
assert np.allclose(q.z,q.difference/q.se_difference)
q["Q_1df"] = q.z**2
q["I2_two_studies"] = np.maximum(0,(q.Q_1df-1)/q.Q_1df)
q.to_csv(out/"cross_ancestry_two_study_heterogeneity.csv",index=False)
power = pd.read_csv(opts.power)
power = power[power.scenario.eq("observed_eaf_observed_se")].copy()
assert len(power)==6
power.to_csv(out/"cross_ancestry_marker_power.csv",index=False)
print(ld[ld.anchor_pair].pivot(index=["rsid_a","rsid_b"],columns="panel",values="r2").round(3))
