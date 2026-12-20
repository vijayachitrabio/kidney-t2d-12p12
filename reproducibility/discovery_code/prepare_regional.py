#!/usr/bin/env python3
"""Normalize regional SNVs to GRCh38 and count the rows excluded at each step."""
from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
from pyliftover import LiftOver

cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("--chain", required=True, type=Path, help="UCSC hg19ToHg38 liftOver chain file")
cli.add_argument("--qtl-metadata", required=True, type=Path,
                 help="eQTL Catalogue dataset metadata (release 7; column dataset_id)")
cli.add_argument("--chr12-sequence", required=True, type=Path,
                 help="JSON with the GRCh38 chr12 reference sequence of the window (keys dna, start)")
cli.add_argument("--work-dir", required=True, type=Path,
                 help="directory with the regional GWAS extracts ({T2D,Renal,ccRCC}.discovery.tsv and other "
                      "{trait}.region.tsv from extract_gwas.sh and extract_updated_t2d.sh), eQTL Catalogue "
                      "QTD*.tsv regional files and the European PLINK references eur_chr12 (and optionally eur_chr7); "
                      "the normalized {trait}.grch38.tsv, QTD*.harmonised.gz and dosage files are written here")
cli.add_argument("--out-dir", required=True, type=Path, help="output directory for S21_regional_input_qc.csv")
opts = cli.parse_args()
src, out = opts.work_dir, opts.out_dir
out.mkdir(parents=True, exist_ok=True)
lifter = LiftOver(str(opts.chain))
bases = set("ACGT")
qc = []
def lift(pos, chrom=12):
    chromosome = f"chr{chrom}"
    hits = lifter.convert_coordinate(chromosome, int(pos) - 1)
    if len(hits) == 1 and hits[0][0] == chromosome and hits[0][2] == "+":
        return hits[0][1] + 1
    return np.nan

def normalize(d, label, orient, grouping):
    n = len(d)
    d = d[d.pos.notna() & d.ea.isin(bases) & d.oa.isin(bases) & d.ea.ne(d.oa)
          & np.isfinite(d.beta) & np.isfinite(d.se) & d.se.gt(0)
          & d.p.between(0, 1) & d.af.gt(0) & d.af.lt(1)].copy()
    n_valid = len(d)
    d["pos"] = d.pos.astype(int)
    d["a1"] = np.where(d.ea < d.oa, d.ea, d.oa)
    d["a2"] = np.where(d.ea < d.oa, d.oa, d.ea)
    d["key"] = d.pos.astype(str) + ":" + d.a1 + ":" + d.a2
    # Sign betas (and GWAS allele frequencies) to the alphabetical a1 allele.
    if orient:
        flip = d.ea.ne(d.a1)
        d.loc[flip, "beta"] *= -1
        if label not in qtl_studies:
            d.loc[flip, "af"] = 1 - d.loc[flip, "af"]
    # Repeated eQTL Catalogue rows can be aliases of the same tested allele.
    d = d.drop_duplicates(grouping + ["pos", "a1", "a2", "beta", "se", "p", "af"])
    n_distinct = len(d)
    d = d[~d.duplicated(grouping + ["key"], keep=False)].copy()
    qc.append((label, n, n_valid, n_valid - n_distinct, n_distinct - len(d), len(d)))
    return d

meta = pd.read_table(opts.qtl_metadata)
qtl_studies = set(meta.dataset_id)
ref = json.loads(opts.chr12_sequence.read_text())
ref_dna = np.array(list(ref["dna"].upper()))
for trait in ("T2D","Renal","ccRCC","Papillary","T2DGGI","FinnGen","FinnGenWide"):
    path = src / (trait + (".discovery.tsv" if trait in {"T2D","Renal","ccRCC"} else ".region.tsv"))
    if not path.exists():
        continue
    g = pd.read_table(path)
    lo, hi = (25990814,26958056) if trait in {"T2D","T2DGGI"} else (25837880,26805123)
    g = g[g.chr.eq(12) & g.pos.between(lo,hi)].copy()
    if trait in {"T2D","T2DGGI"}:
        g["pos"] = g.pos.map(lift)
    normalize(g, trait, True, []).to_csv(src / f"{trait}.grch38.tsv", sep="\t", index=False)

for path in sorted(src.glob("QTD*.tsv")):
    q = pd.read_table(path, header=None, usecols=[1,2,3,4,7,8,9,10,12,13,16,18],
                      names=["chr","pos","oa","ea","af","p","beta","se","ac","an","gene","rsid"])
    assert q.chr.eq(12).all() and q.pos.between(25837880,26805123).all()
    q["ref_verified"] = q.oa.eq(ref_dna[q.pos.to_numpy()-ref["start"]-1])
    q["alt_af"] = q.ac / q.an
    q["aligned_af"] = np.where(q.ea < q.oa,q.alt_af,1-q.alt_af)
    q["gene"] = q.gene.str.split(".").str[0]
    normalize(q, path.stem, True, ["gene"]).to_csv(src / f"{path.stem}.harmonised.gz", sep="\t", index=False)

def write_dosage(chrom, name):
    bim = pd.read_csv(src / f"eur_chr{chrom}.bim", sep=r"\s+", header=None, names=["chr","rsid","cm","pos","ea","oa"])
    bim["pos"] = bim.pos.map(lambda pos: lift(pos, chrom))
    bim["i"] = np.arange(len(bim))
    bim = bim[bim.pos.notna() & bim.ea.isin(bases) & bim.oa.isin(bases)].copy()
    bim["key"] = [f"{int(p)}:{min(a,b)}:{max(a,b)}" for p,a,b in zip(bim.pos,bim.ea,bim.oa)]
    bim = bim[~bim.duplicated("key", keep=False)].copy()
    nref = sum(1 for _ in open(src / f"eur_chr{chrom}.fam"))
    stride = (nref + 3) // 4
    bed = np.fromfile(src / f"eur_chr{chrom}.bed", dtype=np.uint8)
    assert list(bed[:3]) == [108,27,1]
    packed = bed[3:].reshape(-1, stride)[bim.i]
    codes = ((packed[:,:,None] >> np.array([0,2,4,6], dtype=np.uint8)) & 3).reshape(len(bim), -1)[:, :nref]
    dosage = np.take(np.array([2,-1,1,0], dtype=np.int8), codes)
    # Store dosage of the same alphabetical allele used to sign both betas.
    dosage = np.where(dosage == -1, -1, np.where(bim.ea.to_numpy()[:,None] < bim.oa.to_numpy()[:,None], dosage, 2-dosage))
    dosage = pd.DataFrame(dosage, index=bim.key)
    dosage.to_csv(src / name, sep="\t", header=False)

write_dosage(12, "eur_dosage.tsv.gz")
if (src / "eur_chr7.bed").exists():
    write_dosage(7, "eur_chr7_dosage.tsv.gz")
pd.DataFrame(qc, columns=["dataset","regional_rows","valid_snv_rows","identical_duplicates",
                          "conflicting_variant_rows","retained"]).to_csv(out / "S21_regional_input_qc.csv",index=False)
