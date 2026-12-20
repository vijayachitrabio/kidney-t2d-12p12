#!/usr/bin/env bash
# Build HapMap3 LDSC input for the European T2D-GGI GWAS and estimate its genetic correlation
# with kidney cancer and clear-cell RCC.
# Usage: ldsc_updated.sh <python> <ldsc.py> <ld_score_dir> <T2DGGI_EUR.zip> <hm3_b37.tsv> <lava_sumstats_dir> <out_dir>
#   <ld_score_dir>: LDSC European LD scores, one file set per chromosome (passed to --ref-ld-chr and --w-ld-chr)
#   <hm3_b37.tsv>: HapMap3 SNP map with columns chr, rsid, pos (GRCh37), allele 1, allele 2
#   <lava_sumstats_dir>: HapMap3-munged Renal.sumstats.gz and ccRCC.sumstats.gz
#   Output: <out_dir>/T2DGGI.hm3.sumstats.gz and <out_dir>/ldsc_T2DGGI_{Renal,ccRCC}.log
set -euo pipefail
if [ "$#" -ne 7 ]; then
  echo "usage: $0 <python> <ldsc.py> <ld_score_dir> <T2DGGI_EUR.zip> <hm3_b37.tsv> <lava_sumstats_dir> <out_dir>" >&2
  exit 2
fi
py=$1
ldsc=$2
ref=$3
archive=$4
hm3=$5
sumstats=$6
out_dir=$7
mkdir -p "$out_dir"
# Variants are matched to HapMap3 on chromosome, position and alleles in either orientation;
# keys that occur more than once in the HapMap3 map and strand-ambiguous SNVs are excluded.
# Z = beta / SE and N = cases + controls.
unzip -p "$archive" | LC_ALL=C awk -v hm3="$hm3" '
  BEGIN {OFS="\t";print "SNP","A1","A2","Z","N"
    while ((getline < hm3)>0) {
      key=$1":"$3":"$4":"$5
      swapped=$1":"$3":"$5":"$4
      if (key in id || swapped in id) {amb[key]=1;amb[swapped]=1}
      id[key]=$2;id[swapped]=$2
    }
    close(hm3)
  }
  NR==1 {if ($2!="Position" || $8!="Pval" || $11!="Neff") exit 2; next}
  $6+0>0 && $9+0>0 && $10+0>0 {
    key=$1":"$2":"$3":"$4; pair=$3$4
    if (key in id && !(key in amb) && pair!~/^(AT|TA|CG|GC)$/) print id[key],$3,$4,$5/$6,$9+$10
  }' | gzip -c > "$out_dir/T2DGGI.hm3.sumstats.gz"
for trait in Renal ccRCC; do
  "$py" "$ldsc" --rg "$sumstats/$trait.sumstats.gz,$out_dir/T2DGGI.hm3.sumstats.gz" \
    --ref-ld-chr "$ref/" --w-ld-chr "$ref/" --out "$out_dir/ldsc_T2DGGI_$trait"
done
