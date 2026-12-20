"""Read the whole published gzip member, checking its CRC and retaining the fixed region."""
import argparse
import gzip
from pathlib import Path

cli=argparse.ArgumentParser(description=__doc__)
cli.add_argument("raw",type=Path,help="MVP phecode 189.11 EUR summary statistics (.txt.gz) fetched by fetch_mvp.py")
cli.add_argument("output",type=Path,help="output TSV with the chr12 rows of the union of the GRCh37 and GRCh38 windows")
opts=cli.parse_args()
raw, output = opts.raw, opts.output
left,right=25837880,26958056
anchor_names={b"rs11534749",b"rs1872992",b"rs7132434",b"rs718314",b"rs10842704",b"rs10842708"}
with gzip.open(raw,"rb") as source, output.open("wb") as target:
    header=source.readline()
    assert header.startswith(b"SNP_ID\tchrom\tpos\tref\talt\tea\taf")
    target.write(header)
    count=0
    anchors=[]
    for line in source:
        rsid,chrom,pos,*_=line.split(b"\t",3)
        if rsid in anchor_names and chrom==b"12":
            anchors.append(line.decode().strip())
        if chrom==b"12" and left<=int(pos)<=right:
            target.write(line)
            count+=1
print(f"Extracted {count} chr12 rows across the union of GRCh37/38 input coordinates.")
print("\n".join(anchors))
