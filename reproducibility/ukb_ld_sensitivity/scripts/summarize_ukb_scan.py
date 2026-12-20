#!/usr/bin/env python3
"""Compare planned LAVA scan dispositions and significant blocks between the 1000 Genomes and UK Biobank scans."""
from pathlib import Path
import argparse
import pandas as pd
cli=argparse.ArgumentParser(description=__doc__)
cli.add_argument("--scan-1kg",required=True,type=Path,
                 help="scan table from the 1000 Genomes reference (supplementary/analytical_tables/ungated_lava_4990_tests.csv)")
cli.add_argument("--scan-ukb",required=True,type=Path,help="scan table from the UK Biobank reference")
cli.add_argument("--out-dir",required=True,type=Path,help="output directory")
opts=cli.parse_args()
out=opts.out_dir
out.mkdir(parents=True,exist_ok=True)
new=pd.read_csv(opts.scan_ukb)
old=pd.read_csv(opts.scan_1kg)
if len(new)!=4990 or len(old)!=4990:
    raise SystemExit(f"Expected 4,990 planned rows in each scan, got UKB={len(new)}, 1000G={len(old)}")
def category(status):
    if status=="estimated": return "estimable"
    if status=="univariate gate": return "failed local h2 gate"
    if status=="insufficient shared SNPs or usable phenotypes": return "insufficient shared SNPs or phenotypes"
    if status=="no usable locus": return "no usable locus"
    if status=="bivariate estimate unavailable": return "bivariate model unavailable"
    if str(status).startswith("error:"): return "error"
    return "other status: "+str(status)
parts=[]
for label,frame in [("1000 Genomes EUR",old),("UK Biobank v1.1",new)]:
    d=frame.copy(); d["disposition"]=d.status.map(category); d["reference"]=label
    parts.append(d.groupby(["reference","cancer","disposition"],dropna=False).size().rename("n").reset_index())
pd.concat(parts,ignore_index=True).to_csv(out/"block_disposition_comparison.csv",index=False)
other=new[(new.significant==True)&(new.LOC!=1766)].sort_values("adjusted_p")
other.to_csv(out/"ukb_significant_blocks_other_than_LOC1766.csv",index=False)
print("new planned rows",len(new),"significant including focal",int(new.significant.fillna(False).sum()),"non-focal significant",len(other))
print("wrote block dispositions and non-focal discoveries")
