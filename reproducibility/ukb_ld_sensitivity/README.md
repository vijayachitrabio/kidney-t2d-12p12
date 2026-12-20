# UK Biobank LD-reference sensitivity (Table S36)

LAVA 0.1.5 (R 4.5.2) was rerun with the UK Biobank v1.1 European LD reference (Zenodo, https://doi.org/10.5281/zenodo.24718541; about 15 GB, not redistributed here). `scripts/download_ukb_reference.py` downloads the archives listed in the Zenodo record and checks their sizes and MD5 sums. The 4,990-test scan used `reproducibility/scripts/ungated_lava.R` with the UK Biobank reference prefix and a separate output folder; all other inputs were those of the 1000 Genomes scan. Per-block seeds are 20261210 plus the block row index (plus 10,000 for clear-cell RCC).

Files in `results`:

- `ukb_ungated_lava_4990_tests.csv`: all planned pair-block tests with the UK Biobank reference.
- `lava_scan_detailed_dispositions.csv`: every planned test for both references with its disposition. Non-estimable tests are classified by `scripts/classify_lava_dispositions.py` from the messages LAVA printed during each scan (`logs`); the script fails unless every message reconciles with the scan table.
- `block_disposition_comparison.csv` and `disposition_crosstab_1000G_vs_UKB.csv`: disposition counts by reference and the test-by-test comparison of the two references.
- `focal_lava_reference_comparison.csv`: block 1766 for both references, both T2D releases and both SNP panels.
- `ukb_LOC1766_intercept_sensitivity.csv`: block 1766 with intercepts set to zero, retained or doubled (`scripts/lava_overlap_sensitivity_ukb.R`).
- `reference_coverage_by_block.csv`: reference markers per block for the genome-wide 1000 Genomes scan reference and the UK Biobank reference, from `scripts/compare_reference_coverage.py`, which checks that no scan model used more SNPs than its reference holds; input fingerprints are in `reference_coverage_by_block.inputs.tsv`.
- `ukb_reference_manifest.csv`: archive sizes and MD5 checksums.
- `block1766_common_snp_set.csv` and `block1766_common_snps.txt`: block 1766 refitted with both references on the 572 SNPs shared by both (identical rsID, position and alleles), with each reference-specific fit for comparison.
- `targeted_29_by_reference.csv`: the 29 targeted pair-block tests of the corrected selection with the 1000 Genomes regional reference and the UK Biobank reference, alongside the archived estimates.
- `susie_ukb_vs_1kg_*.csv` and `susie_ld_quality.csv`: SuSiE colocalization at 12p12.1 with signed UK Biobank LD (read with the LAVA loader), its positive semidefinite projection, and 1000 Genomes LD on the same 2,672 SNPs, with LD quality checks.
- `susie_panel_manifest.csv`: ordered manifest of the 2,672 SNPs in the final SuSiE panel (key, rsID, GRCh38 position, regional alleles, UK Biobank alleles and A2 frequency, sign factor, and per-trait allele frequency and sample size).
- `susie_panel_hashes.tsv`: SHA-256 checksums of the ordered SNP ID list and of each LD matrix, ordered with the UK Biobank PSD matrix first (primary large-reference sensitivity), raw UK Biobank second (diagnostic), and 1000 Genomes third, together with minimum eigenvalue and count of eigenvalues above 1e-6.
- `susie_prefilter_leads.csv`: minimum-p source lead for T2D, Renal, ccRCC, and T2DGGI recorded from the regional files before filtering, with each lead's presence and index in the final 2,672-SNP panel.
- `susie_allele_check.csv`: allele-convention check on Renal `rs11534749` verifying that converting from regional `a1 = G` coding (`beta = -0.155235`) yields a positive beta for allele `T` (`OR = 1.168`).
- `susie_kriging_residuals.csv`: variant-level `susieR::kriging_rss` conditional means, conditional variances, standardized residuals (`z_std_diff`), and allele-switch log-likelihood ratios for each trait and LD matrix, flagged for credible-set membership.
- `susie_kriging_outliers.csv`: subset of `susie_kriging_residuals.csv` listing every variant with `|z_std_diff| > 3` and whether it lies in a credible set (none do).
- `susie_signal_pairs_summary.csv`: summary of every SuSiE signal pair (including the second T2DGGI signal), ordered PSD first, raw UK Biobank diagnostic second, and 1000 Genomes third, with credible-set sizes and `PP.H3`/`PP.H4` at `p12 = 5e-6` and `1e-6`.

`scripts/lava_ld_reference_comparison.R` produced the block 1766 common-SNP files and the 29 targeted tests; the LAVA messages it recorded are in `logs/ld_reference_followup_messages.txt`. `scripts/susie_ukb_ld.R` produced the SuSiE files. `scripts/summarize_ukb_scan.py` gives coarse disposition counts for both scans and lists any significant UK Biobank block other than LOC 1766.

## Commands

Variables are as in the [reproduction guide](../README.md#command-line-conventions); `ukb` is the download folder and `scan_ukb` the output folder of the UK Biobank scan.

```sh
u=$repo/reproducibility/ukb_ld_sensitivity/scripts
meta=$repo/reproducibility/source_metadata
curl -fsSL https://zenodo.org/api/records/24718541 -o "$ukb/zenodo_record.json"
python3 "$u/download_ukb_reference.py" --record "$ukb/zenodo_record.json" --out-dir "$ukb"
ukb_ref=$ukb/reference/lava-ukb-v1.1
Rscript "$repo/reproducibility/scripts/ungated_lava.R" "$ukb_ref" "$scan_ukb" "$locfile" \
  "$meta/lava_sample_overlap.tsv" "$lava_inputs" > "$scan_ukb/lava_scan_UKB_stdout.log"
python3 "$u/classify_lava_dispositions.py" --label "UK Biobank v1.1" --scan "$scan_ukb/ungated_lava_4990_tests.csv" \
  --log "$scan_ukb/lava_scan_UKB_stdout.log" --out "$out/ukb_dispositions.csv"
python3 "$u/summarize_ukb_scan.py" --scan-1kg "$repo/supplementary/analytical_tables/ungated_lava_4990_tests.csv" \
  --scan-ukb "$scan_ukb/ungated_lava_4990_tests.csv" --out-dir "$out"
python3 "$u/compare_reference_coverage.py" --blocks "$locfile" --bim-1kg "$work/lava_reference.bim" \
  --ukb-info-dir "$ukb/reference" --scan-1kg "$repo/supplementary/analytical_tables/ungated_lava_4990_tests.csv" \
  --scan-ukb "$scan_ukb/ungated_lava_4990_tests.csv" --out "$out/reference_coverage_by_block.csv"
Rscript "$u/lava_overlap_sensitivity_ukb.R" "$ukb_ref" "$work/ukb_overlap" "$scan_ukb" "$locfile"
python3 "$u/prepare_focal_lava_inputs.py" "$regional_ref.bim" "$chain" "$regional" "$work/focal_dense"
Rscript "$u/focal_lava_gates.R" "$ukb_ref" "$work/focal_dense" "$out" "$locfile" \
  "$meta/lava_sample_overlap.tsv" "$meta/updated_ldsc_comparison.csv" "$lava_inputs" "$t2dggi_hm3"
Rscript "$u/focal_univariate_metrics.R" "$ukb_ref" "$work/focal_dense" "$out" "$locfile" \
  "$meta/lava_sample_overlap.tsv" "$meta/updated_ldsc_comparison.csv" "$lava_inputs" "$t2dggi_hm3"
Rscript "$u/lava_ld_reference_comparison.R" "$work/lava_reference" "$regional_ref" "$ukb_ref" "$out" "$locfile" \
  "$meta/lava_sample_overlap.tsv" "$meta/updated_ldsc_comparison.csv" "$lava_inputs" "$t2dggi_hm3" \
  "$repo/reproducibility/summary_inputs/S20_lava_original_vs_corrected.csv"
Rscript "$u/susie_ukb_ld.R" "$ukb_ref" "$out" "$regional"
```

The UK Biobank reference prefix is the path of the extracted `lava-ukb-v1.1_chr*` files without the chromosome suffix; check the extracted file names before running.

Run `python3 reproducibility/ukb_ld_sensitivity/scripts/verify_ukb_sensitivity.py` from the repository root to check these outputs.
