#!/usr/bin/env bash
# Extract discovery, regional or lookup rows from the provider GWAS files in a common column layout.
# Usage: extract_gwas.sh <trait> <mode> <source_dir> <out_dir> [ids_file]
#   <trait>: T2D (DIAMANTE-EUR.sumstats.zip), Renal (GCST90320057.tsv.gz), ccRCC (GCST90320058.tsv.gz)
#            or Papillary (GCST90320059.tsv.gz); the provider files are read from <source_dir>
#   <mode>: discovery (p < 5e-8 genome-wide plus the 12p12.1 window), region (12p12.1 window only)
#           or lookup (rsIDs listed in [ids_file], one per line; required for this mode)
#   Output: <out_dir>/<trait>.<mode>.tsv
set -euo pipefail
if [ "$#" -lt 4 ] || [ "$#" -gt 5 ]; then
  echo "usage: $0 <trait> <mode> <source_dir> <out_dir> [ids_file]" >&2
  exit 2
fi
trait=$1
mode=$2
source_dir=$3
out_dir=$4
ids=${5:-}
if [[ $mode == lookup && -z $ids ]]; then
  echo "lookup mode requires ids_file" >&2
  exit 2
fi
case "$trait" in
  T2D) source="$source_dir/DIAMANTE-EUR.sumstats.zip"; format=diamante ;;
  Renal) source="$source_dir/GCST90320057.tsv.gz"; format=ssf ;;
  ccRCC) source="$source_dir/GCST90320058.tsv.gz"; format=ssf ;;
  Papillary) source="$source_dir/GCST90320059.tsv.gz"; format=ssf ;;
  *) exit 2 ;;
esac
mkdir -p "$out_dir"
stream() {
  if [[ $format == diamante ]]; then unzip -p "$source"; else gzip -dc "$source"; fi
}
# The 12p12.1 window is GRCh37 chr12:25,990,814-26,958,056 for DIAMANTE and the
# corresponding GRCh38 chr12:25,837,880-26,805,123 for the GWAS Catalog files.
stream | LC_ALL=C awk -v mode="$mode" -v fmt="$format" -v trait="$trait" -v ids="$ids" '
BEGIN {
  OFS="\t"
  print "chr","pos","rsid","ea","oa","af","beta","se","p","n","cases"
  if (mode=="lookup") {
    while ((getline id < ids)>0) keep[id]=1
    close(ids)
  }
}
NR==1 {
  if (fmt=="diamante" && ($4!="rsID" || $10!="Fixed-effects_p-value")) exit 2
  if (fmt=="ssf" && ($14!="rsid" || $8!="p_value" || $11!="n_samples" || $12!="n_cases")) exit 2
  next
}
{
  if (fmt=="diamante") {id=$4; ea=$5; oa=$6; af=$7; beta=$8; se=$9; p=$10; n=933970; cases=80154; lo=25990814; hi=26958056}
  else {id=$14; ea=$3; oa=$4; af=$7; beta=$5; se=$6; p=$8; n=$11; cases=$12; lo=25837880; hi=26805123}
  if ((mode=="discovery" && ((p ~ /^[0-9.]/ && p+0<5e-8) || ($1==12 && $2>=lo && $2<=hi))) ||
      (mode=="lookup" && id in keep) ||
      (mode=="region" && $1==12 && $2>=lo && $2<=hi))
    print $1,$2,id,toupper(ea),toupper(oa),af,beta,se,p,n,cases
}' > "$out_dir/$trait.$mode.tmp"
mv "$out_dir/$trait.$mode.tmp" "$out_dir/$trait.$mode.tsv"
wc -l "$out_dir/$trait.$mode.tsv"
