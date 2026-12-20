#!/usr/bin/env python3
"""Verify the bundled aggregate inputs, the TCGA file manifest and selected derived statistics."""
from pathlib import Path
from collections import Counter
import argparse
import csv
from hashlib import file_digest
import math

cli=argparse.ArgumentParser(description=__doc__)
cli.add_argument("repository",type=Path,help="root folder of this repository (the folder containing reproducibility/ and supplementary/)")
p=cli.parse_args().repository
r=p/"reproducibility"
a=p/"supplementary/analytical_tables"
def records(path,sep=","):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream,delimiter=sep))

source=[row for row in records(r/"source_manifest.tsv","\t") if row["Source"]=="Bundled aggregate input"]
assert len(source)==8
for row in source:
    name=row["File name"]
    path=p/"supplementary"/name if name.endswith(".csv.gz") else r/"summary_inputs"/name
    assert path.stat().st_size==int(row["Bytes"])
    with path.open("rb") as stream:
        assert file_digest(stream,"sha256").hexdigest()==row["SHA256"]
tcga_manifest=[row for row in records(r/"source_manifest.tsv","\t") if row["Source"]=="TCGA paired GDC manifest"]
assert len(tcga_manifest)==1
with (r/"paired_GDC_manifest.tsv").open("rb") as stream:
    assert file_digest(stream,"sha256").hexdigest()==tcga_manifest[0]["SHA256"]
t=records(r/"paired_GDC_manifest.tsv","\t")
metadata=records(r/"TCGA_GDC_file_checksums.tsv","\t")
assert len(t)==len(metadata)==208 and len({x["file_id"] for x in t})==208
assert {(x["project"],x["file_id"],x["md5"]) for x in t}=={(x["project"],x["file_uuid"],x["GDC_MD5"]) for x in metadata}
assert Counter((x["project"],x["condition"]) for x in t)=={
    ("TCGA-KIRC","normal"):72,("TCGA-KIRC","tumor"):72,
    ("TCGA-KIRP","normal"):32,("TCGA-KIRP","tumor"):32}
assert all({r["condition"] for r in t if r["case"]==case}=={"normal","tumor"} for case in {r["case"] for r in t})
cell=records(a/"single_cell_eight_test_BH.csv")
assert len(cell)==8 and math.isclose(min(float(q["BH across eight comparisons"]) for q in cell),.0625)
assert not any(x["Passes 5% FDR"]=="True" for x in cell)
strict=[x for x in records(a/"focal_lava_t2dggi_and_gates.csv") if float(x["threshold"])==1e-5]
assert len(strict)==8
assert all(x["eligible"]==("TRUE" if x["diabetes"]=="T2DGGI" else "FALSE") for x in strict)
for row in strict:
    if row["eligible"]=="TRUE":
        assert float(row["focal_Bonferroni_p"])<.05
        assert math.isclose(2*float(row["p"]),float(row["focal_Bonferroni_p"]))
        assert float(row["rho"])>0 and float(row["lower"])>0
fold=records(a/"paired_TCGA_expression_intervals.csv")
assert [int(x["n_tumor_higher"]) for x in fold]==[70,30]
for row,desired in zip(fold,[8.310465141309816,4.147981226199006],strict=True):
    assert math.isclose(float(row["paired_tpm1_fold"]),desired)
    assert float(row["exact_median_ci_coverage"])>=.95
    for target,source in (("ci_low_fold","ci_low_log2"),("ci_high_fold","ci_high_log2")):
        assert math.isclose(float(row[target]),2**float(row[source]))
print("PASS: eight bundled aggregate checksums, 208 exact TCGA file assignments, full-precision FDR, focal LAVA gating, and paired expression intervals.")
