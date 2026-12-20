#!/usr/bin/env bash
# Clump genome-wide significant instruments for the MR analyses and extract their associations.
# Usage: clump_mr.sh <plink> <reference_prefix> <source_dir> <work_dir> <log_dir>
#   <reference_prefix>: 1000 Genomes Phase 3 European PLINK reference (GRCh37)
#   <source_dir>: provider GWAS files read by extract_gwas.sh
#   <work_dir>: contains {T2D,Renal,ccRCC}.discovery.tsv from "extract_gwas.sh <trait> discovery";
#               the reference subset, clumping results and {T2D,Renal,ccRCC}.lookup.tsv are written here
#   <log_dir>: PLINK and extraction logs
set -euo pipefail
if [ "$#" -ne 5 ]; then
  echo "usage: $0 <plink> <reference_prefix> <source_dir> <work_dir> <log_dir>" >&2
  exit 2
fi
plink=$1
reference=$2
source_dir=$3
work=$4
logs=$5
here="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$work" "$logs"
jobs=()

# Restrict the reference to variants eligible for either PLINK clumping threshold.
# --make-bed sorts the reference and retains the original allele order.
awk 'FNR>1 && $3~/^rs[0-9]+$/ && $9~/^[0-9.]/ && $9+0<5e-8 {print $3}' \
  "$work"/{T2D,Renal,ccRCC}.discovery.tsv | sort -u > "$work/mr_reference_ids.txt"
"$plink" --bfile "$reference" --extract "$work/mr_reference_ids.txt" --keep-allele-order \
  --make-bed --threads 2 --out "$work/mr_reference" > "$logs/mr_reference.log" 2>&1
# Clumping: p < 5e-8, r2 < 0.001 within 10,000 kb. The "outside" scope removes the 12p12.1
# window (GRCh37 for T2D, GRCh38 for the kidney cancer files).
for trait in T2D Renal ccRCC; do
  for scope in all outside; do
    awk -v scope="$scope" -v trait="$trait" '
      BEGIN {print "SNP P"}
      NR>1 && $3~/^rs[0-9]+$/ && $4~/^[ACGT]$/ && $5~/^[ACGT]$/ &&
       $9~/^[0-9.]/ && $9+0<5e-8 && $8+0>0 &&
       (scope=="all" || $1!=12 || (trait=="T2D" && ($2<25990814 || $2>26958056)) ||
       (trait!="T2D" && ($2<25837880 || $2>26805123))) {print $3,$9}
    ' "$work/$trait.discovery.tsv" > "$work/$trait.$scope.candidates"
    "$plink" --bfile "$work/mr_reference" --clump "$work/$trait.$scope.candidates" \
      --clump-p1 5e-8 --clump-p2 5e-8 --clump-r2 0.001 --clump-kb 10000 \
      --threads 2 --out "$work/$trait.$scope" > "$logs/mr_clump_$trait.$scope.log" 2>&1
  done
done
awk 'FNR>1 && $3~/^rs[0-9]+$/ {print $3}' "$work"/{T2D,Renal,ccRCC}.{all,outside}.clumped | sort -u > "$work/mr_ids.txt"
jobs=()

for trait in T2D Renal ccRCC; do
  bash "$here/extract_gwas.sh" "$trait" lookup "$source_dir" "$work" "$work/mr_ids.txt" > "$logs/mr_lookup_$trait.log" 2>&1 &
  jobs[${#jobs[@]}]=$!
done
for job in "${jobs[@]}"; do wait "$job"; done
