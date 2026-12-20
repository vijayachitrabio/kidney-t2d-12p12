#!/usr/bin/env python3
"""Align clumped instruments across the study builds and record exclusions."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from pyliftover import LiftOver

cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("--chain", required=True, type=Path, help="UCSC hg19ToHg38 liftOver chain file")
cli.add_argument("--work-dir", required=True, type=Path,
                 help="work directory of clump_mr.sh ({trait}.lookup.tsv and {trait}.{all,outside}.clumped)")
cli.add_argument("--out-dir", required=True, type=Path, help="output directory for mr_harmonisation.csv")
opts = cli.parse_args()
src, out = opts.work_dir, opts.out_dir
out.mkdir(parents=True, exist_ok=True)
# DIAMANTE T2D positions are GRCh37 and are lifted to GRCh38 to match the kidney cancer files.
lifter = LiftOver(str(opts.chain))
bases = set("ACGT")
def load_gwas(trait):
    d = pd.read_table(src / f"{trait}.lookup.tsv")
    if trait == "T2D":
        def lifted(row):
            h = lifter.convert_coordinate("chr" + str(row.chr), int(row.pos) - 1)
            if len(h) != 1 or h[0][0] != "chr"+str(row.chr) or h[0][2] != "+":
                return np.nan
            return h[0][1] + 1
        d["pos38"] = [lifted(row) for row in d.itertuples()]
    else:
        d["pos38"] = d.pos
    return d

data = {name: load_gwas(name) for name in ("T2D","Renal","ccRCC")}
rows = []
for exposure, outcome in (("T2D","Renal"),("T2D","ccRCC"),("Renal","T2D"),("ccRCC","T2D")):
    gx, gy = data[exposure], data[outcome]
    for scope in ("all","outside"):
        ld = pd.read_csv(src / f"{exposure}.{scope}.clumped", sep=r"\s+")
        for clump in ld.itertuples():
            r = dict(exposure=exposure,outcome=outcome,scope=scope,rsid=clump.SNP,chr=clump.CHR,
                     pos37=clump.BP,in_locus=clump.CHR == 12 and 25990814<=clump.BP<=26958056,
                     status="retained")
            a = gx[gx.rsid.eq(clump.SNP) & gx.p.lt(5e-8) & gx.ea.isin(bases) & gx.oa.isin(bases)]
            if len(a) != 1:
                r["status"] = "missing or ambiguous exposure association"
            else:
                x = a.iloc[0]
                b = gy[gy.rsid.eq(clump.SNP)]
                bx = b[b.chr.eq(x.chr) & b.pos38.eq(x.pos38) & b.ea.isin({x.ea,x.oa}) &
                       b.oa.isin({x.ea,x.oa}) & b.ea.ne(b.oa)]
                if len(bx)!=1:
                    r["status"] = ("missing outcome SNP" if b.empty else "outcome coordinate or allele ambiguous")
                else:
                    y = bx.iloc[0]
                    if {x.ea,x.oa} in ({"A","T"},{"C","G"}):
                        r["status"] = "palindromic SNV"
                    elif not (np.isfinite([x.beta,y.beta,x.se,y.se,x.af,y.af]).all() and
                              min(x.se,y.se)>0 and 0<x.af<1 and 0<y.af<1):
                        r["status"] = "invalid effect, standard error or frequency"
                    else:
                        # Align the outcome effect and frequency to the exposure effect allele.
                        sign = 1 if x.ea == y.ea else -1
                        yf = y.af if sign==1 else 1-y.af
                        if abs(x.af-yf)>0.20:
                            r["status"] = "aligned frequency difference exceeds 0.20"
                        else:
                            r.update(pos38=x.pos38,ea=x.ea,oa=x.oa,bx=x.beta,by=sign*y.beta,
                                     sex=x.se,sey=y.se,px=x.p,py=y.p,afx=x.af,afy=yf,
                                     nx=x.n,ny=y.n,casesx=x.cases,casesy=y.cases,
                                     F=(x.beta/x.se)**2)
            rows.append(r)
d = pd.DataFrame(rows)
assert not ((d.scope=="outside") & d.in_locus & (d.status=="retained")).any()
d.to_csv(out / "mr_harmonisation.csv",index=False)
print(d.groupby(["exposure","outcome","scope","status"]).size().to_string())
