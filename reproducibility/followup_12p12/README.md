# Exploratory cross-cohort and fat-distribution colocalization at 12p12.1

Supports Sections 2.10 and 3.10 and Table S38.

- `scripts/followup_coloc.R` runs all comparisons: `Rscript scripts/followup_coloc.R <input directory> <output directory>`
- `scripts/prepare_finngen_t2d.py` streams the FinnGen R13 T2D file and keeps the 12p12.1 interval.
- `scripts/prepare_whr.py` lifts the WHR, WHRadjBMI and BMI regional extracts to GRCh38 and aligns alleles.
- `scripts/verify_followup.py` checks the values reported in the manuscript: `python3 scripts/verify_followup.py results`
- `metadata/input_manifest.tsv` lists the regional inputs, sources and SHA-256 checksums. Regional extracts are not redistributed.
- `results/` holds posterior probabilities, model diagnostics, credible sets, variant associations, LD-panel consistency and the R session record.

Interval: GRCh38 chr12:25,837,880-26,805,123. Priors: p1=p2=1e-4; p12=1e-6, 5e-6, 1e-5 and 5e-5. SuSiE: coverage 0.95 and up to five effects unless stated. Quantitative traits use a unit standard deviation. Regional evidence threshold: p<=1e-4 in both GWAS. Two-prior criterion: PP.H4>=0.80 and PP.H4/(PP.H3+PP.H4)>=0.90 at p12=1e-6 and 5e-6.
