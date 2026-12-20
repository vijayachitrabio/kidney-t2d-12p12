#!/usr/bin/env bash
# Subset a 1000 Genomes Phase 3 European PLINK reference to the SNPs in the three LAVA inputs.
# Usage: prepare_lava_reference.sh <plink> <source_reference_prefix> <output_prefix> <lava_sumstats_dir>
#   <lava_sumstats_dir>: directory with Renal.sumstats.gz, ccRCC.sumstats.gz and T2D.sumstats.gz
set -euo pipefail
if [ "$#" -ne 4 ]; then
  echo "usage: $0 <plink> <source_reference_prefix> <output_prefix> <lava_sumstats_dir>" >&2
  exit 2
fi
plink_executable="$1"
source_reference="$2"
result_prefix="$3"
sumstats_dir="$4"
mkdir -p "$(dirname "$result_prefix")"
python3 - "${result_prefix}.snps.txt" "$sumstats_dir" <<'PY'
import gzip
from pathlib import Path
import sys
markers = set()
for trait in ("Renal","ccRCC","T2D"):
    with gzip.open(Path(sys.argv[2]) / f"{trait}.sumstats.gz","rt") as source:
        idx = next(source).split().index("SNP")
        markers.update(line.split()[idx] for line in source)
Path(sys.argv[1]).write_text("\n".join(sorted(markers))+"\n")
PY
"$plink_executable" --bfile "$source_reference" --extract "${result_prefix}.snps.txt" \
    --autosome --keep-allele-order --make-bed --threads 2 --out "$result_prefix"
