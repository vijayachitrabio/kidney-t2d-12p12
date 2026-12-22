#!/usr/bin/env python3
"""Lift Pulit 2019 12p12.1 extracts to GRCh38 and harmonize to the shared allele key.

Expects raw/{whr,whradjbmi,bmi}.chr12_block.GRCh37.txt (chr12:25,990,814-26,958,056 extracted from the combined-sex
files of Zenodo record 1251813) and inputs/hg19ToHg38.over.chain.gz next to this script.
"""
from pathlib import Path
import numpy as np, pandas as pd
from pyliftover import LiftOver
here = Path(__file__).resolve().parent
inputs = here / "inputs"
lifter = LiftOver(str(inputs / "hg19ToHg38.over.chain.gz"))
bases = set("ACGT")
def lift(pos):
    h = lifter.convert_coordinate("chr12", int(pos) - 1)
    return h[0][1] + 1 if len(h) == 1 and h[0][0] == "chr12" and h[0][2] == "+" else np.nan
qc = []
for t in ("whr", "whradjbmi", "bmi"):
    d = pd.read_csv(here / "raw" / f"{t}.chr12_block.GRCh37.txt", sep=r"\s+")
    n0 = len(d)
    d = d.rename(columns={"CHR": "chr", "POS": "pos37", "Tested_Allele": "ea", "Other_Allele": "oa",
                          "Freq_Tested_Allele": "af", "BETA": "beta", "SE": "se", "P": "p", "N": "n"})
    d["rsid"] = d.SNP.str.split(":").str[0]
    d = d[d.ea.isin(bases) & d.oa.isin(bases) & d.ea.ne(d.oa) & np.isfinite(d.beta) & d.se.gt(0)
          & d.p.between(0, 1) & d.af.gt(0) & d.af.lt(1)].copy()
    d["pos"] = d.pos37.map(lift)
    d = d[d.pos.notna()].copy(); d["pos"] = d.pos.astype(int)
    d["a1"] = np.where(d.ea < d.oa, d.ea, d.oa); d["a2"] = np.where(d.ea < d.oa, d.oa, d.ea)
    flip = d.ea.ne(d.a1)
    d.loc[flip, "beta"] *= -1; d.loc[flip, "af"] = 1 - d.loc[flip, "af"]
    d["key"] = d.pos.astype(str) + ":" + d.a1 + ":" + d.a2
    d = d[~d.duplicated("key", keep=False)]
    cols = ["chr", "pos", "rsid", "ea", "oa", "af", "beta", "se", "p", "n", "a1", "a2", "key"]
    d[cols].to_csv(here / f"{t.upper()}.grch38.tsv", sep="\t", index=False)
    qc.append((t, n0, len(d), float(d.p.min()), d.loc[d.p.idxmin(), "rsid"]))
q = pd.DataFrame(qc, columns=["trait", "rows_GRCh37", "rows_retained", "min_p", "lead_rsid"])
q.to_csv(here / "input_qc.csv", index=False); print(q.to_string(index=False))
