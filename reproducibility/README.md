# Reproduction guide

## Verification levels

1. **File integrity.** `verify_inputs.py` checks the bundled aggregate inputs and the TCGA file assignments against their recorded checksums.
2. **Aggregate recalculation.** `summary_checks.py` derives multiple-testing, selection and TWAS statistics from the bundled input tables. `verify_results.py` checks packaged result values and their internal consistency.
3. **Statistical refit.** The R commands below refit models when the specified summary statistics, LD and count files are supplied. The paired expression figure additionally reads the GDC count files and recomputes median effect intervals.
4. **Source reconstruction.** The exact public TCGA file manifest and acquisition code are provided. Reconstructing the discovery GWAS and LD inputs requires the provider data and the discovery-stage files listed under [Inputs not shipped](#inputs-not-shipped).
5. **External replication.** Kidney cancer lead replication and the T2D sensitivity evidence are described in the manuscript. Independent regional T2D replication remains unresolved.

## Run the bundled checks

Run from the repository root with Python 3.12 or 3.13 and the libraries pinned in `requirements.txt`. Each script prints a PASS line when all assertions hold. The summary check reads its inputs from one folder and writes to another; both can be any writable location (here a temporary folder).

```sh
check=$(mktemp -d)
mkdir -p "$check/in"
cp reproducibility/summary_inputs/* "$check/in"
cp supplementary/TableS5b_complete_TWAS_results.csv.gz "$check/in"
python3 reproducibility/scripts/summary_checks.py "$check/in" "$check/out"
python3 reproducibility/scripts/verify_results.py supplementary/analytical_tables
python3 reproducibility/scripts/verify_inputs.py .
python3 reproducibility/ukb_ld_sensitivity/scripts/verify_ukb_sensitivity.py
rm -rf "$check"
```

`summary_checks.py` recomputes 8,398 PheWAS tests under four corrections, maps all retained variants to the local block family, checks the archived LDSC and LAVA estimates, corrects the eight single-cell tests and recomputes the corrections for 398,756 TWAS rows. The compressed TWAS companion contains aggregate S-PrediXcan outputs.

## Command-line conventions

Every script takes all input and output locations as arguments. Python scripts document their arguments with `--help`; R and shell scripts print a usage line when called with the wrong number of arguments, and their header comments describe each argument. The commands below use these shell variables for locations you choose:

| Variable | Meaning |
|---|---|
| `repo` | This repository |
| `work`, `out` | Any writable work folder and output folder |
| `eur_ref` | 1000 Genomes Phase 3 European PLINK reference prefix (GRCh37, genome-wide) |
| `regional_ref` | 1000 Genomes European PLINK reference prefix used by the discovery LAVA analysis (GRCh37) |
| `ukb_ref` | UK Biobank v1.1 LAVA reference prefix (see [UK Biobank LD sensitivity](ukb_ld_sensitivity/README.md)) |
| `lava_inputs` | Folder with the HapMap3-munged LAVA inputs `Renal.sumstats.gz`, `ccRCC.sumstats.gz` and `T2D.sumstats.gz` |
| `t2dggi_hm3` | HapMap3 T2D-GGI input `T2DGGI.hm3.sumstats.gz` written by `discovery_code/ldsc_updated.sh` |
| `locfile` | GRCh37 LAVA block file `blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile`, distributed with LAVA |
| `chain` | UCSC `hg19ToHg38.over.chain.gz` |
| `regional` | Output folder of `discovery_code/prepare_regional.py` |

The remaining variables in the commands name individual input files or folders; each is described in the script's `--help` or header comment and in [Inputs not shipped](#inputs-not-shipped).

## Reproduce the model fits

Use PLINK 1.9.0-b.7.11 and R 4.5.2 with LAVA 0.1.5, data.table 1.18.4, coloc 5.2.3, susieR 0.14.2 and edgeR 4.8.2. The R session logs and [R package versions](R_packages.tsv) record the runtime, and [Python requirements](requirements.txt) pin the tested Python libraries.

```sh
s=$repo/reproducibility/scripts
meta=$repo/reproducibility/source_metadata
bash "$s/prepare_lava_reference.sh" plink "$eur_ref" "$work/lava_reference" "$lava_inputs"
Rscript "$s/ungated_lava.R" "$work/lava_reference" "$out" "$locfile" "$meta/lava_sample_overlap.tsv" "$lava_inputs"
Rscript "$s/lava_overlap_check.R" "$work/lava_reference" "$work" "$out" "$locfile"
python3 "$s/prepare_focal_lava_inputs.py" "$regional_ref.bim" "$chain" "$regional" "$work/focal_dense"
Rscript "$s/focal_lava_gates.R" "$regional_ref" "$work/focal_dense" "$out" "$locfile" \
  "$meta/lava_sample_overlap.tsv" "$meta/updated_ldsc_comparison.csv" "$lava_inputs" "$t2dggi_hm3"
Rscript "$s/discovery_prior_check.R" "$renal_block_rds" "$ccrcc_block_rds" "$out"
Rscript "$s/estbb_common_panel.R" "$mvp_tables/mvp_vs_discovery_t2d_shared.tsv" "$estbb_dir/mvp_estbb_shared.tsv.gz" \
  "$mvp_ld/mvp_eur_ld.tsv" "$estbb_ld/mvp_estbb_ld.tsv" "$out"
python3 "$s/ancestry_ld.py" "$out" --credible-sets "$credible_csv" --bim "$eur_chr12.bim" --panel "$igsr_panel" \
  --vcf "$igsr_vcf" --heterogeneity "$anchor_heterogeneity" --power "$anchor_power"
python3 "$s/candidate_matrix.py" "$out" --locus-genes "$meta/locus_genes.tsv" --coloc-abf "$meta/coloc_abf.csv" \
  --coloc-susie-signals "$meta/coloc_susie_signals.csv" --abc-links "$meta/published_dai_abc_links.csv" \
  --twas "$repo/supplementary/TableS5b_complete_TWAS_results.csv.gz" --single-cell "$out/single_cell_eight_test_BH.csv"
python3 "$s/fetch_tcga_pairs.py" "$work/tcga"
Rscript "$s/paired_tcga.R" "$work/tcga" "$out"
python3 "$s/paired_tcga_figure.py" "$work/tcga" "$repo/reproducibility/summary_inputs/Figure5A_TWAS.csv" \
  "$out/paired_TCGA_expression_intervals.csv" "$work/Figure_04.pdf"
python3 "$s/plot_sensitivity.py" "$out" "$work/sensitivity_figure.pdf"
```

`candidate_matrix.py` reads `single_cell_eight_test_BH.csv` from the output of `summary_checks.py`. `plot_sensitivity.py` needs `ungated_lava_4990_tests.csv`, `common_panel_abf.csv` and `common_panel_pairwise.csv` in the folder given.

- **LAVA.** The scan, overlap check and focal refits use the HapMap3 LAVA inputs, the LDSC intercept matrix in `source_metadata/lava_sample_overlap.tsv` (used as the sample-overlap matrix) and the GRCh37 LAVA blocks. The output records all model dispositions. The fixed per-block seed is 20261210 plus the block row index, which equals the LOC ID for all 2,495 blocks, with 10,000 added for ccRCC. `ungated_lava.R` parallelizes with fork-based `parallel::mclapply` and should be run on macOS or Linux; the environment variable `LAVA_BLOCK_WORKERS` sets the workers per pair (default 3). `lava_overlap_check.R` reads the scan table and the LAVA input files that `ungated_lava.R` wrote to `$out`. LAVA reads its input table with whitespace-separated fields, so the summary-statistics paths passed to the LAVA scripts must not contain spaces.
- **Seeds and thresholds.** The discovery-stage `coloc_regional.R`, `run_mr.R` and `lava_selected_blocks.R` use the fixed seed 20261205. The single-cell workflow sets seed 1 in `single_cell/00_config.R`. All thresholds, priors, block coordinates and seeds are listed, with the scripts that use them, in [analysis constants](analysis_constants.tsv).
- **Estonian comparison.** `estbb_common_panel.R` expects the two MVP–T2D matched panels and their signed LD matrices, prepared by `discovery_code/mvp_region.py` and `discovery_code/estbb_region.py` (folders `$mvp_tables`, `$mvp_ld`, `$estbb_dir` and `$estbb_ld` below). The panel comparison verifies agreement of the two supplied LD matrices on the common SNPs. Comparative model outputs are included.
- **Cross-ancestry LD.** `ancestry_ld.py` uses the public IGSR regional VCF and Phase 3 sample panel, a chr12 European reference `.bim` and three discovery-stage tables (credible set, anchor heterogeneity and anchor power); see `ancestry_ld.py --help`.
- **VHL.** The VHL workflow uses the European Purdue kidney cancer release and the Pulit BMI release. Run `vhl_panel.py --bmi ... --kidney ... --ref ... --plink ... --chain ... --work "$work/vhl"` (see `--help`), then `Rscript "$s/vhl_susie.R" "$work/vhl" "$out"`.
- **TCGA.** By default `fetch_tcga_pairs.py` reads the bundled [GDC manifest](paired_GDC_manifest.tsv), which contains 72 KIRC and 32 KIRP pairs, and verifies all 208 public STAR count files against the provider MD5 checksums. To reconstruct a contemporary GDC cohort, run with `--live` in a separate work folder; that mode writes `live_paired_GDC_manifest.tsv`. The reported analysis used `paired_GDC_manifest.tsv`.
- **Single cell.** The [single-cell workflow](single_cell/README.md) provides the pseudobulk scripts, acquisition notes and exact signed-rank statistics for Tables S17 and S28.
- **Source metadata.** The [source metadata](source_metadata/) folder holds the LAVA LDSC intercept matrix, the T2D-GGI intercept estimates and the candidate-gene evidence inputs; pass these files directly as arguments. Where source terms restrict redistribution, obtain summary statistics separately from the original providers. Signed LD matrices and discovery RDS inputs are not included.
- **TWAS.** The discovery S-PrediXcan version and commit were not recorded. The companion verifies its outputs; it does not regenerate the TWAS models or acquire restricted cohorts.

## Discovery-stage scripts

The [discovery code](discovery_code/) covers GWAS extraction, MR, the selection correction, the LAVA and colocalization refits, the T2D-GGI LDSC comparison and the MVP and Estonian regional preparation. The commands below are listed in dependency order; `$gwas` is the folder with the provider GWAS files under their provider names (for example `GCST90320057.tsv.gz`, `DIAMANTE-EUR.sumstats.zip`, `T2DGGI_EUR.zip`), and `$disc` is a work folder that collects the regional extracts.

```sh
d=$repo/reproducibility/discovery_code
for trait in T2D Renal ccRCC; do bash "$d/extract_gwas.sh" "$trait" discovery "$gwas" "$disc"; done
bash "$d/extract_gwas.sh" Papillary region "$gwas" "$disc"
bash "$d/extract_updated_t2d.sh" "$gwas/T2DGGI_EUR.zip" "$disc"
bash "$d/clump_mr.sh" plink "$eur_ref" "$gwas" "$disc" "$work/logs"
python3 "$d/prepare_mr.py" --chain "$chain" --work-dir "$disc" --out-dir "$out"
Rscript "$d/run_mr.R" "$out/mr_harmonisation.csv" "$out"
python3 "$d/selection_correction.py" --tables-dir "$discovery_tables" --phewas-raw "$phewas_raw" \
  --target-blocks "$target_blocks" --blocks "$locfile" \
  --screen-ref "$repo/reproducibility/summary_inputs/screen_ref.tsv" --out-dir "$out"
Rscript "$d/lava_selected_blocks.R" "$out/S20_lava_original_vs_corrected.csv" "$locfile" \
  "$meta/lava_sample_overlap.tsv" "$selected_ldsc_table" "$lava_inputs" "$regional_ref" "$out"
python3 "$d/prepare_regional.py" --chain "$chain" --qtl-metadata "$qtl_metadata" \
  --chr12-sequence "$chr12_sequence" --work-dir "$disc" --out-dir "$out"
for mode in abf susie disease disease_susie; do
  Rscript "$d/coloc_regional.R" "$mode" "$disc" "$qtl_metadata" "$meta/locus_genes.tsv" "$credible_table" "$out"
done
Rscript "$d/coloc_selected_blocks.R" "$renal_block_rds" "$renal_susie_rds" "$ccrcc_block_rds" "$ccrcc_susie_rds" "$out"
Rscript "$d/coloc_glyca.R" "$renal_chr7" "$glyca_chr7" "$disc/eur_chr7_dosage.tsv.gz" "$out"
python3 "$d/twas_gwas_concordance.py" "$liver_model_db" "$repo/supplementary/TableS5b_complete_TWAS_results.csv.gz" \
  --regional-dir "$disc" --out-dir "$out"
bash "$d/ldsc_updated.sh" python ldsc.py "$ld_scores" "$gwas/T2DGGI_EUR.zip" "$hm3_b37" "$lava_inputs" "$work/ldsc"
python3 "$d/fetch_mvp.py" "$work/mvp"
python3 "$d/extract_mvp.py" "$work/mvp/MVP_R4.1000G_AGR.Phe_189_11.EUR.GIA.dbGaP.txt.gz" "$work/mvp/mvp_chr12.tsv"
python3 "$d/mvp_region.py" --mvp-region "$work/mvp/mvp_chr12.tsv" --chr12-sequence "$chr12_sequence" \
  --discovery-effects "$discovery_effects" --t2d-regional "$disc/T2D.grch38.tsv" --dosage "$disc/eur_dosage.tsv.gz" \
  --credible-sets "$credible_table" --tables-dir "$mvp_tables" --work-dir "$mvp_ld"
Rscript "$d/mvp_coloc.R" "$mvp_tables" "$mvp_ld"
python3 "$d/estbb_region.py" --chr12-sequence "$chr12_sequence" --dosage "$disc/eur_dosage.tsv.gz" \
  --mvp-region "$mvp_tables/mvp_kidney_region.tsv.gz" --credible-sets "$credible_table" \
  --work-dir "$estbb_ld" --out-dir "$estbb_dir"
Rscript "$d/estbb_coloc.R" "$estbb_dir" "$estbb_ld/mvp_estbb_ld.tsv"
```

`prepare_regional.py` also expects, in `$disc`, the eQTL Catalogue regional files (`QTD*.tsv`) and the European PLINK references `eur_chr12` and, for the GlycA analysis, `eur_chr7`; optional FinnGen regional extracts (`FinnGen.region.tsv`, `FinnGenWide.region.tsv`) are used when present. `metaxcan_0.7.5_numpy2.patch` makes MetaXcan 0.7.5 run with NumPy 2.

## Inputs not shipped

The refit scripts read the following files, which are not included in this repository. Each is passed to the script as an argument.

| Script | Required input | Source |
|---|---|---|
| `scripts/ungated_lava.R`, `scripts/focal_lava_gates.R`, `discovery_code/lava_selected_blocks.R` and other LAVA scripts | HapMap3-munged LAVA inputs for kidney cancer, clear-cell RCC and T2D (`{Renal,ccRCC,T2D}.sumstats.gz`) | HapMap3-munged LDSC inputs from the discovery GWAS releases (GWAS Catalog GCST90320057 and GCST90320058; DIAMANTE European T2D); checksums in the [source manifest](source_manifest.tsv) |
| LAVA scripts | GRCh37 LAVA block file and 1000 Genomes Phase 3 European PLINK reference | LAVA distribution; International Genome Sample Resource |
| `scripts/estbb_common_panel.R` | MVP–T2D matched panel (`mvp_vs_discovery_t2d_shared.tsv`) and signed LD matrices | Built by `discovery_code/mvp_region.py` and `discovery_code/estbb_region.py` from the MVP regional release (dbGaP pha010156.1), DIAMANTE T2D, the Estonian Biobank PheWeb and 1000 Genomes |
| `discovery_code/estbb_region.py` | Harmonized MVP kidney cancer region (`mvp_kidney_region.tsv.gz`) | Built by `discovery_code/mvp_region.py` |
| `discovery_code/mvp_region.py`, `scripts/ancestry_ld.py` | Discovery regional effects, the 19-variant credible set, anchor heterogeneity and power tables | Derived by the discovery workflow from the Purdue kidney cancer and DIAMANTE T2D releases |
| `scripts/ancestry_ld.py` | IGSR chr12 regional VCF and Phase 3 sample panel | International Genome Sample Resource |
| `scripts/discovery_prior_check.R`, `discovery_code/coloc_selected_blocks.R` | Discovery colocalization inputs and SuSiE fits for the two kidney cancer and T2D pairs (RDS) | Discovery colocalization workflow |
| `discovery_code/selection_correction.py` | Discovery supplementary tables S1 to S4, raw PheWAS associations and the discovery LAVA target blocks | Discovery PheWAS, LDSC and LAVA workflow |
| `discovery_code/coloc_regional.R`, `discovery_code/prepare_regional.py` | eQTL Catalogue release 7 regional files and dataset metadata; GRCh38 chr12 reference sequence of the window as JSON with keys `dna` and `start` | eQTL Catalogue; UCSC Genome Browser (hg38) |
| `discovery_code/twas_gwas_concordance.py` | PredictDB liver model database used by S-PrediXcan | PredictDB |
| `discovery_code/ldsc_updated.sh` | European T2D-GGI archive, HapMap3 SNP map and LDSC European LD scores | T2D-GGI (Suzuki et al. 2024); LDSC resources |

The [source manifest](source_manifest.tsv) lists selected input hashes and acquisition routes. The [analytical tables](../supplementary/analytical_tables/) supply all reported model results.

The [exploratory 12p12.1 follow-up](followup_12p12/README.md) documents the scripts and inputs for Table S38.
