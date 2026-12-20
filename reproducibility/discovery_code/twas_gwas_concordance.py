#!/usr/bin/env python3
"""Recompute the one-variant BHLHE41 liver TWAS z-score from the cis-model weight and the GWAS lead variant."""
import argparse
import sqlite3
from pathlib import Path
import numpy as np
import pandas as pd

cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("db", type=Path, help="PredictDB liver model database (SQLite) used by S-PrediXcan")
cli.add_argument("complete", type=Path,
                 help="complete S-PrediXcan table (supplementary/TableS5b_complete_TWAS_results.csv.gz)")
cli.add_argument("--regional-dir", required=True, type=Path,
                 help="directory with Renal.grch38.tsv and ccRCC.grch38.tsv from prepare_regional.py")
cli.add_argument("--out-dir", required=True, type=Path, help="output directory")
opts = cli.parse_args()
db, complete = opts.db, opts.complete
opts.out_dir.mkdir(parents=True, exist_ok=True)
with sqlite3.connect(f"{db.as_uri()}?mode=ro", uri=True) as conn:
    w = pd.read_sql_query("select * from weights where gene like 'ENSG00000123095.%'", conn)
    extra = pd.read_sql_query("select * from extra where gene like 'ENSG00000123095.%'", conn)
assert len(w)==1 and len(extra)==1 and extra["n.snps.in.model"].iloc[0]==1
weight = w.iloc[0]
reported = pd.read_csv(complete)
rows = []
for trait, acc in (("Renal","GCST90320057"),("ccRCC","GCST90320058")):
    d = pd.read_table(opts.regional_dir / f"{trait}.grch38.tsv")
    lead = d.loc[d.rsid==weight.rsid].iloc[0]
    assert {lead.ea,lead.oa} == {weight.ref_allele,weight.eff_allele}
    # Regional betas refer to the alphabetical a1 allele; align them to the model effect allele.
    b = lead.beta if lead.a1 == weight.eff_allele else -lead.beta
    old = reported[
        reported.cancer_gwas.eq(trait+"_"+acc) & reported.tissue.eq("Liver") & reported.gene.eq(weight.gene)]
    assert len(old)==1 and old.n_snps_in_model.iloc[0]==old.n_snps_used.iloc[0]==1
    z = np.sign(weight.weight)*b/lead.se
    assert abs(z-old.zscore.iloc[0])<0.00015
    rows.append(dict(trait=trait,accession=acc,gene=weight.gene,variant=weight.rsid,variant_key=weight.varID,
                     weight=weight.weight,model_effect_allele=weight.eff_allele,model_other_allele=weight.ref_allele,
                     gwas_beta_aligned=b,gwas_se=lead.se,published_twas_z=old.zscore.iloc[0],replayed_z=z))
pd.DataFrame(rows).to_csv(opts.out_dir / "twas_liver_audit.csv",index=False)
assert len(reported)==398756 and reported.pvalue.notna().sum()==397988
