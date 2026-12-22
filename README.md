# Kidney cancer and type 2 diabetes at 12p12.1: analysis code and derived results

Code and derived results for the article "Genetic sharing between kidney cancer and type 2 diabetes at 12p12.1 in a cross-cancer analysis" (Modhukur V, Punjabi R, Ostrowska-Leśko M, Sudhakaran SL, Salumets A, Lingasamy P; prepared for submission).

The study used public GWAS summary statistics for seven cancer endpoints and 19 phenotypes (PheWAS, LDSC, LAVA local genetic correlation, coloc.abf and SuSiE colocalization, TWAS and Mendelian randomization), followed by cross-cohort replication of the 12p12.1 kidney cancer lead and expression analyses in TCGA and published single-cell data.

## Contents

| Folder | Contents |
|---|---|
| `reproducibility/scripts/` | Selection and multiplicity checks, verification scripts, LAVA scan and focal refits, VHL, ancestry LD, TCGA and figure utilities |
| `reproducibility/discovery_code/` | Discovery-stage GWAS extraction, selection correction, LDSC and LAVA refits, colocalization, MR, and MVP/Estonian regional preparation; MetaXcan 0.7.5 NumPy 2 patch |
| `reproducibility/ukb_ld_sensitivity/` | LD-reference sensitivity with the UK Biobank LAVA reference: 4,990-test scan, block 1766 common-SNP refit, 29 targeted tests, SuSiE colocalization with signed UK Biobank LD, logs and results |
| `reproducibility/followup_12p12/` | Exploratory FinnGen R13 T2D and body fat distribution (WHR, WHRadjBMI, BMI) colocalization scripts, metadata, verification script and derived results |
| `reproducibility/single_cell/` | Single-cell pseudobulk scripts and acquisition notes |
| `reproducibility/summary_inputs/`, `source_metadata/` | Aggregate inputs used by the summary, refit and verification scripts |
| `reproducibility/protocols/` | Replication protocol fixed before the validation data were inspected |
| `supplementary/analytical_tables/` | Derived model results reported in the article |
| `supplementary/Supplementary_Table_S38.xlsx` | Supplementary Table S38: exploratory FinnGen R13 T2D and body fat distribution colocalization results |
| `supplementary/TableS5b_complete_TWAS_results.csv.gz` | Complete S-PrediXcan outputs (398,756 gene–tissue–cancer rows) |

`reproducibility/analysis_constants.tsv` lists every threshold, prior, block coordinate and random seed with the scripts that use them. `reproducibility/reference_verification_register.tsv` records the PubMed/DOI verification of the article's references.

## Quick check

Python 3.12 or 3.13 with the packages in `reproducibility/requirements.txt`. From the repository root:

```sh
python3 -m pip install -r reproducibility/requirements.txt
python3 reproducibility/scripts/verify_inputs.py .
python3 reproducibility/scripts/verify_results.py supplementary/analytical_tables
python3 reproducibility/ukb_ld_sensitivity/scripts/verify_ukb_sensitivity.py
python3 reproducibility/followup_12p12/scripts/verify_followup.py reproducibility/followup_12p12/results
```

Each script prints a PASS line when all checks hold. The aggregate recalculation (`summary_checks.py`) is described in [the reproduction guide](reproducibility/README.md). Full model refits need the original summary statistics and LD references, obtained from their providers; every script takes its input and output locations as command-line arguments (see the guide and each script's `--help` or header). R analyses used R 4.5.2 with LAVA 0.1.5, coloc 5.2.3 and susieR 0.14.2 (`reproducibility/R_packages.tsv`).

## Data

No individual-level data are included. GWAS summary statistics are not redistributed and must be obtained from the original providers (GWAS Catalog, DIAGRAM, FinnGen, dbGaP, Estonian Biobank PheWeb, NBDC). The 1000 Genomes reference is available from the International Genome Sample Resource and the UK Biobank LAVA LD reference from Zenodo (doi:10.5281/zenodo.24718541). TCGA data are available from the Genomic Data Commons; the exact file manifest and checksums are in `reproducibility/paired_GDC_manifest.tsv`.

## License

Code is released under the MIT License (`LICENSE`). Derived result tables are released under CC BY 4.0. Third-party data remain under their providers' terms.

## Citation

Please cite the article and this archive (see `CITATION.cff`).
