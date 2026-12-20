#!/usr/bin/env python3
"""Harmonize the publicly released VHL regional GWAS to signed reference LD."""
import argparse
import gzip
from pathlib import Path
import subprocess

from pyliftover import LiftOver
import numpy as np
import pandas as pd

cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("--bmi",required=True,type=Path,
                 help="gzipped Pulit et al. 2019 BMI summary statistics (GRCh37, BMI_Pulit2019_giant_ukbb_combined.txt.gz)")
cli.add_argument("--kidney",required=True,type=Path,
                 help="gzipped European kidney cancer summary statistics (GRCh38, GWAS Catalog GCST90320057)")
cli.add_argument("--ref",required=True,help="GRCh37 European PLINK reference prefix (503 1000 Genomes EUR samples)")
cli.add_argument("--plink",required=True,help="PLINK 1.9 executable")
cli.add_argument("--chain",required=True,help="UCSC hg19ToHg38 liftOver chain file")
cli.add_argument("--work",required=True,type=Path,help="output directory for the harmonized panel and dosages")
opts = cli.parse_args()
out = opts.work
out.mkdir(parents=True,exist_ok=True)
start, stop = 9970732,11226367
bim = pd.read_table(opts.ref+".bim",sep=r"\s+",header=None,names=["chrom","rsid","cm","pos37","a1","a2"])
ref = bim[bim.chrom.eq(3) & bim.pos37.between(start,stop)].copy()
ref = ref[ref.a1.isin(list("ACGT")) & ref.a2.isin(list("ACGT")) & ref.a1.ne(ref.a2)]
ref["alleles"] = ["".join(sorted(x)) for x in zip(ref.a1,ref.a2)]
# Exclude palindromic SNVs and duplicated identifiers or positions.
ref = ref[~ref.alleles.isin(["AT","CG"]) & ~ref.duplicated("rsid",keep=False) &
          ~ref.duplicated("pos37",keep=False)]
lift = LiftOver(opts.chain)
def target(p):
    rows = lift.convert_coordinate("chr3",int(p)-1)
    if rows and len(rows)==1 and rows[0][0]=="chr3" and rows[0][2]=="+":
        return rows[0][1]+1
    return np.nan
ref["pos38"] = ref.pos37.map(target)
ref = ref.dropna(subset="pos38")
ref = ref[~ref.duplicated("pos38",keep=False)]
mapping = {
    # Indexes are asserted by matching source headers.
    "bmi": ("CHR","POS","Tested_Allele","Other_Allele","BETA","SE","Freq_Tested_Allele","N",None,opts.bmi,"pos37"),
    "kidney": ("chromosome","base_pair_location","effect_allele","other_allele","beta","standard_error",
               "effect_allele_frequency","n_samples","n_cases",opts.kidney,"pos38"),
}
for name,(chr_col,pos_col,ea,oa,beta,se,af,n,cases,path,ref_pos) in mapping.items():
    expected = {(int(r[ref_pos]),r.alleles):(r.rsid,r.a1) for _,r in ref.iterrows()}
    rows = []
    with gzip.open(path,"rt") as source:
        idx = {key:i for i,key in enumerate(next(source).split())}
        assert set([chr_col,pos_col,ea,oa,beta,se,af,n]).issubset(idx)
        lower,upper = min(p for p,_ in expected),max(p for p,_ in expected)
        for line in source:
            x = line.split()
            if x[idx[chr_col]]!="3":
                continue
            pos = int(x[idx[pos_col]])
            if not lower<=pos<=upper:
                continue
            effect,other = x[idx[ea]],x[idx[oa]]
            variant = expected.get((pos,"".join(sorted((effect,other)))))
            if variant is None:
                continue
            marker,dosage = variant
            try:
                b,s,f,IntegerN = (float(x[idx[j]]) for j in (beta,se,af,n))
                k = float(x[idx[cases]]) if cases else np.nan
            except ValueError:
                continue
            if s<=0 or not np.isfinite(b+s+f+IntegerN) or not .01<=f<=.99 or IntegerN<=1:
                continue
            # Orient effects and frequencies to the reference .bim a1 allele (the PLINK dosage allele).
            if effect!=dosage:
                b,f = -b,1-f
            rows.append(dict(rsid=marker,**{f"{name}_beta":b,f"{name}_se":s,f"{name}_af":f,
                             f"{name}_n":IntegerN,f"{name}_cases":k}))
    stats = pd.DataFrame(rows).drop_duplicates("rsid",keep=False)
    ref = ref.merge(stats,on="rsid",validate="one_to_one")

assert len(ref)>=500
ref[["rsid"]].to_csv(out/"vhl_ids.txt",index=False,header=False)
subprocess.run([opts.plink,"--bfile",opts.ref,"--extract",str(out/"vhl_ids.txt"),"--keep-allele-order","--recode","A",
                "--threads","2","--out",str(out/"vhl_reference")],check=True)
raw = pd.read_table(out/"vhl_reference.raw",sep=r"\s+")
dosage = raw[[f"{x.rsid}_{x.a1}" for x in ref.itertuples()]]
dosage.columns = ref.rsid
assert len(dosage)==503
af = dosage.mean()/2
valid = af.between(.01,.99) & dosage.notna().all()
# Large mismatches can indicate allele coding or ancestry differences. Exclude symmetrically.
for cohort in mapping:
    valid &= (af-ref.set_index("rsid")[f"{cohort}_af"]).abs().le(.15)
ref = ref[ref.rsid.map(valid)].copy()
assert len(ref)>=500
ref.to_csv(out/"vhl_summary.tsv",index=False,sep="\t")
dosage.loc[:,ref.rsid].to_csv(out/"vhl_dosages.tsv.gz",index=False,sep="\t")
print(f"Variants retained for coloc: {len(ref)}")
