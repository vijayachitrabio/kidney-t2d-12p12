#!/usr/bin/env bash
# Extract the 12p12.1 window (GRCh37 chr12:25,990,814-26,958,056) from the European T2D-GGI archive.
# Usage: extract_updated_t2d.sh <T2DGGI_EUR.zip> <out_dir>
#   Output: <out_dir>/T2DGGI.region.tsv, with n = cases + controls
set -euo pipefail
if [ "$#" -ne 2 ]; then
  echo "usage: $0 <T2DGGI_EUR.zip> <out_dir>" >&2
  exit 2
fi
archive=$1
out_dir=$2
mkdir -p "$out_dir"
unzip -p "$archive" | LC_ALL=C awk 'BEGIN{OFS="\t";print "chr","pos","rsid","ea","oa","af","beta","se","p","n","cases"}
NR==1 {if ($2!="Position" || $8!="Pval" || $11!="Neff") exit 2; next}
$1==12 && $2>=25990814 && $2<=26958056 {print $1,$2,".",$3,$4,$7,$5,$6,$8,$9+$10,$9}' > "$out_dir/T2DGGI.region.tmp"
mv "$out_dir/T2DGGI.region.tmp" "$out_dir/T2DGGI.region.tsv"
wc -l "$out_dir/T2DGGI.region.tsv"
