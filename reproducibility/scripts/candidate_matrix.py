#!/usr/bin/env python3
"""Aggregate candidate evidence without turning heterogeneous assays into a score."""
from pathlib import Path
import argparse

import pandas as pd

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("out", type=Path, help="output directory")
p.add_argument("--locus-genes", required=True, type=Path,
               help="TSV of the 22 genes in the 12p12.1 window (source_metadata/locus_genes.tsv)")
p.add_argument("--coloc-abf", required=True, type=Path,
               help="eQTL coloc.abf results from discovery_code/coloc_regional.R abf mode (source_metadata/coloc_abf.csv)")
p.add_argument("--coloc-susie-signals", required=True, type=Path,
               help="eQTL SuSiE-coloc signal pairs from discovery_code/coloc_regional.R susie mode "
                    "(source_metadata/coloc_susie_signals.csv)")
p.add_argument("--abc-links", required=True, type=Path,
               help="published Dai et al. enhancer-gene (ABC) links for rs12814794 (source_metadata/published_dai_abc_links.csv)")
p.add_argument("--twas", required=True, type=Path,
               help="complete S-PrediXcan table (supplementary/TableS5b_complete_TWAS_results.csv.gz)")
p.add_argument("--single-cell", required=True, type=Path,
               help="eight-test single-cell table written by summary_checks.py (single_cell_eight_test_BH.csv)")
opts = p.parse_args()
out = opts.out
out.mkdir(parents=True, exist_ok=True)
genes = pd.read_table(opts.locus_genes)
assert len(genes) == 22 and genes.gene_id.is_unique
abf = pd.read_csv(opts.coloc_abf)
abf = abf[abf.H4.notna()]
susie = pd.read_csv(opts.coloc_susie_signals)
abc = pd.read_csv(opts.abc_links)
twas = pd.read_csv(opts.twas,low_memory=False)
twas["gene_id"] = twas.gene.str.split(".").str[0]
renal_twas = twas[twas.cancer_gwas.str.startswith(("Renal_","ccRCC_"))]
cell = pd.read_csv(opts.single_cell)

ans = []
for gene in genes.itertuples(index=False):
    gv = abf[abf.target.eq(gene.gene_id)]
    record = dict(gene_id=gene.gene_id,gene=gene.symbol,biotype=gene.biotype,
                  ABF_comparisons=gv[["trait","panel"]].drop_duplicates().shape[0])
    for prior, label in [(1e-5,"1e_5"),(1e-6,"1e_6")]:
        prior_rows = gv[gv.p12.eq(prior)]
        result = prior_rows.loc[prior_rows.H4.idxmax()] if not prior_rows.empty else None
        record.update({f"max_ABF_H4_{label}": result.H4 if result is not None else None,
                       f"ABF_comparison_{label}": f"{result.trait}/{result.panel}" if result is not None else None})
    fits = susie[(susie.target==gene.gene_id) & susie.p12.eq(5e-6)]
    record["evaluable_SuSiE_signal_pairs"] = len(fits)
    record["max_SuSiE_H4_5e_6"] = fits["PP.H4.abf"].max()
    model = renal_twas[renal_twas.gene_id.eq(gene.gene_id)]
    passed = model[model.bonferroni_p.le(.05)]
    record["kidney_TWAS_Bonferroni_significant"] = len(passed)
    record["kidney_TWAS_significant_using_multiple_SNPs"] = int(passed.n_snps_used.gt(1).sum())
    record["rs12814794_ABC_score"] = abc.loc[abc.symbol==gene.symbol,"ABC_score"].max()
    cells = cell[cell.Gene.eq(gene.symbol)]
    record["paired_expression_per_dataset"] = " | ".join(
        cells.Dataset + ": " + cells["Pairs higher in malignant"] + " higher in malignant")
    ans.append(record)
pd.DataFrame(ans).to_csv(out/"candidate_gene_evidence_matrix.csv",index=False)
abc[~abc.gene_overlaps_analysis_window].to_csv(out/"published_distal_regulatory_predictions.csv",index=False)
