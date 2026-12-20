#!/usr/bin/env python3
"""Align full public regional summary statistics to unique GRCh37 reference SNVs."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from pyliftover import LiftOver

cli=argparse.ArgumentParser(description=__doc__)
cli.add_argument("bim",type=Path,help="PLINK .bim of the GRCh37 LAVA reference")
cli.add_argument("chain",type=Path,help="UCSC hg19ToHg38 liftOver chain file")
cli.add_argument("regional",type=Path,
                 help="directory with {Renal,ccRCC,T2D,T2DGGI}.grch38.tsv from discovery_code/prepare_regional.py")
cli.add_argument("out",type=Path,help="output directory for the dense regional LAVA inputs")
args=cli.parse_args()
args.out.mkdir(parents=True,exist_ok=True)
bim=pd.read_table(args.bim,sep=r"\s+",header=None,names=["chr","SNP","cm","pos37","a1","a2"])
ref=bim[bim.chr.eq(12) & bim.pos37.between(25990814,26958056)].copy()
ref=ref[ref.a1.isin(list("ACGT")) & ref.a2.isin(list("ACGT")) & ref.a1.ne(ref.a2)]
ref=ref[~ref.duplicated("SNP",keep=False) & ~ref.duplicated("pos37",keep=False)]
lift=LiftOver(str(args.chain))

def b38(pos):
    coords=lift.convert_coordinate("chr12",int(pos)-1)
    if coords and len(coords)==1 and coords[0][0]=="chr12" and coords[0][2]=="+":
        return coords[0][1]+1
    return np.nan

ref["pos"]=ref.pos37.map(b38)
ref=ref.dropna(subset="pos")
ref=ref[~ref.duplicated("pos",keep=False)]
ref["alleles"]=["".join(sorted(x)) for x in zip(ref.a1,ref.a2)]
# Strand-ambiguous (palindromic) SNVs are excluded.
ref=ref[~ref.alleles.isin({"AT","CG"})]
for label in ("Renal","ccRCC","T2D","T2DGGI"):
    raw=pd.read_table(args.regional/f"{label}.grch38.tsv",na_values=["NA","."],low_memory=False)
    raw=raw[raw.ea.isin(list("ACGT"))&raw.oa.isin(list("ACGT"))&raw.ea.ne(raw.oa)&
            raw.se.gt(0)&raw.af.between(.01,.99)&raw.n.gt(0)&np.isfinite(raw.beta)]
    raw["alleles"]=["".join(sorted(x)) for x in zip(raw.ea,raw.oa)]
    raw=raw[~raw.duplicated(["pos","alleles"],keep=False)]
    m=raw.merge(ref[["pos","alleles","SNP"]],on=["pos","alleles"],validate="one_to_one")
    assert len(m)>1000 and not m.SNP.duplicated().any()
    # prepare_regional.py has already oriented beta to alphabetical a1.
    assert (m.a1 < m.a2).all() and (m.a1+m.a2).eq(m.alleles).all()
    pd.DataFrame(dict(SNP=m.SNP,A1=m.a1,A2=m.a2,Z=m.beta/m.se,N=m.n.astype(int))).to_csv(
        args.out/f"{label}.sumstats.gz",sep="\t",index=False)
    print(label,len(m))
