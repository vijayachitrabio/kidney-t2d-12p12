# Patient-level single-cell reproduction

Ruchi Punjabi's scripts reproduce reported patient-level expression from the original public datasets. Download RCC_upload_final_raw_counts.h5ad from [Mendeley Data](https://doi.org/10.17632/g67bkbnhhg.1) into a data folder of your choice. The GEO script downloads public raw counts and annotations for GSE159115 into the `GSE159115` subfolder of the same data folder.

Every script takes the data folder and an output folder as arguments (read by `00_config.R`, which each script loads from its own directory), so the commands can be run from any directory:

```sh
sc=/path/to/reproducibility/single_cell
Rscript "$sc/01_load_li2022.R" "$data_dir" "$out_dir"
Rscript "$sc/02_patient_level.R" "$data_dir" "$out_dir"
Rscript "$sc/06_GSE159115.R" "$data_dir" "$out_dir"
Rscript "$sc/09_sample_structure.R" "$data_dir" "$out_dir"
Rscript "$sc/12_12p12_genes.R" "$data_dir" "$out_dir"
```

Outputs are written to the `results`, `tables` and `figures` subfolders of the output folder. The runtime and package versions are in `sessionInfo_12p12_genes.txt`. The unrounded Wilcoxon values in `published_exact_four_gene_results.csv` were taken from the script output; the aggregate summary check uses that precision. The GSE159115 script also produces auxiliary cell-level summaries; the manuscript uses patient-level inference.
