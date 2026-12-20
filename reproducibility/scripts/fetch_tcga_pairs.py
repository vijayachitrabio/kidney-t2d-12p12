#!/usr/bin/env python3
"""Identify and fetch open GDC STAR Counts for matched TCGA renal tumor-normal pairs."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import file_digest, md5
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from urllib.parse import urlencode
import argparse
import csv
import json
import tarfile
import re
from uuid import UUID

cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("work", type=Path,
                 help="work directory; count files are written to star_counts/ and the manifest used is copied here")
cli.add_argument("--live", action="store_true",
                 help="reconstruct the cohort from the current GDC instead of reading --manifest")
cli.add_argument("--manifest", type=Path, default=Path(__file__).resolve().parents[1]/"paired_GDC_manifest.tsv",
                 help="paired GDC file manifest (default: paired_GDC_manifest.tsv bundled in this repository's "
                      "reproducibility folder, located relative to this script)")
opts = cli.parse_args()
work = opts.work
work.mkdir(parents=True,exist_ok=True)
counts = work / "star_counts"
counts.mkdir(exist_ok=True)
columns = ["project","case","condition","sample","aliquot","file_id","md5"]


def live_manifest():
    fields = ("file_id,file_name,md5sum,access,cases.submitter_id,cases.project.project_id,"
              "cases.samples.submitter_id,cases.samples.sample_type,associated_entities.entity_submitter_id,"
              "analysis.workflow_type")
    terms = {
        "cases.project.project_id": ["TCGA-KIRC", "TCGA-KIRP"],
        "data_type": ["Gene Expression Quantification"],
        "analysis.workflow_type": ["STAR - Counts"],
        "access": ["open"],
    }
    filters = {"op": "and", "content": [{"op": "in", "content": {"field": k, "value": v}}
                                       for k,v in terms.items()]}
    query = "https://api.gdc.cancer.gov/files?" + urlencode({
        "filters": json.dumps(filters, separators=(",",":")), "fields": fields, "size": 2000})
    metadata = work / "live_gdc_files.json"
    run(["curl","-fsSL", "--max-time","45",query,"-o",str(metadata)],check=True)
    data = json.loads(metadata.read_text())["data"]
    assert len(data["hits"]) == data["pagination"]["total"]
    sample_types = {"Primary Tumor": "tumor", "Solid Tissue Normal": "normal"}
    available = {}
    for row in data["hits"]:
        assert row["access"]=="open" and row["analysis"]["workflow_type"]=="STAR - Counts"
        case, = row["cases"]
        sample, = case["samples"]
        if sample["sample_type"] not in sample_types:
            continue
        condition = sample_types[sample["sample_type"]]
        aliquot, = row["associated_entities"]
        item = dict(project=case["project"]["project_id"],case=case["submitter_id"],
                    condition=condition,sample=sample["submitter_id"],aliquot=aliquot["entity_submitter_id"],
                    file_id=row["file_id"],md5=row["md5sum"])
        key = (item["project"],item["case"],item["condition"])
        choice = ("sample","aliquot","file_id")
        if key not in available or tuple(item[k] for k in choice) < tuple(available[key][k] for k in choice):
            available[key] = item
    return [available[k] for k in sorted(available)
            if (k[0], k[1], "normal") in available and (k[0], k[1], "tumor") in available]


if opts.live:
    manifest = live_manifest()
else:
    with opts.manifest.open(newline="") as stream:
        reader = csv.DictReader(stream,delimiter="\t")
        assert reader.fieldnames == columns
        manifest = list(reader)
assert manifest and len(manifest)==len({r["file_id"] for r in manifest})
assert all(re.fullmatch(r"[a-f0-9]{32}",r["md5"]) and str(UUID(r["file_id"]))==r["file_id"] and
           r["sample"].startswith(r["case"]+"-") and r["aliquot"].startswith(r["sample"]+"-") for r in manifest)
matching = {}
for r in manifest:
    key = (r["project"],r["case"])
    matching.setdefault(key,[]).append(r["condition"])
assert all(sorted(conditions)==["normal","tumor"] for conditions in matching.values())
pairs = Counter(project for project,case in matching)
if not opts.live:
    assert pairs=={"TCGA-KIRC":72,"TCGA-KIRP":32},pairs
manifest_path = work / ("live_paired_GDC_manifest.tsv" if opts.live else "paired_GDC_manifest.tsv")
if not opts.live and manifest_path.resolve()==opts.manifest.resolve():
    pass
else:
    with manifest_path.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=columns,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(manifest)
print(f"{'Live reconstruction' if opts.live else 'Bundled manifest'} pairs {dict(pairs)}",flush=True)



def fetch(row):
    # A provider digest check catches the case where a response is truncated.
    f = counts / f"{row['file_id']}.tsv"
    if f.exists():
        with f.open("rb") as stream:
            if file_digest(stream,"md5").hexdigest() == row["md5"]:
                return
    temporary = f.with_suffix(".tmp")
    run(["curl","-fsSL","--retry","5","--retry-all-errors","--retry-delay","2","--max-time","35",
         f"https://api.gdc.cancer.gov/data/{row['file_id']}","-o",str(temporary)],check=True)
    with temporary.open("rb") as stream:
        assert file_digest(stream,"md5").hexdigest() == row["md5"], row["file_id"]
    temporary.replace(f)


def valid(row):
    f = counts / f"{row['file_id']}.tsv"
    if not f.exists():
        return False
    with f.open("rb") as stream:
        return file_digest(stream,"md5").hexdigest() == row["md5"]


def fetch_batch(group):
    expected = {r["file_id"]:r for r in group if not valid(r)}
    if not expected:
        return []
    if len(expected)==1:
        return list(expected.values())
    with TemporaryDirectory(dir=work) as temporary:
        archive = Path(temporary)/"gdc.tar.gz"
        fetched = run(["curl","-fsSL","--retry","2","--retry-all-errors","--retry-delay","1","--max-time","45",
                       "https://api.gdc.cancer.gov/data/"+",".join(expected),"-o",str(archive)])
        if fetched.returncode:
            return list(expected.values())
        try:
            with tarfile.open(archive,mode="r:gz") as zipped:
                for member in zipped:
                    parent,_,name = member.name.partition("/")
                    if parent not in expected or not name.endswith(".tsv") or not member.isfile():
                        continue
                    data = zipped.extractfile(member).read()
                    if md5(data).hexdigest() != expected[parent]["md5"]:
                        continue
                    verified = Path(temporary)/(parent+".tsv")
                    verified.write_bytes(data)
                    verified.replace(counts/verified.name)
        except (tarfile.TarError, EOFError):
            pass
    return [r for r in expected.values() if not valid(r)]


def attempt(row):
    try:
        fetch(row)
        return None
    except Exception as error:
        return (row["file_id"], str(error))


missing = [r for r in manifest if not valid(r)]
with ThreadPoolExecutor(max_workers=5) as pool:
    batches = [missing[i:i+8] for i in range(0,len(missing),8)]
    singles = [r for rest in pool.map(fetch_batch,batches) for r in rest]
    failures = [error for error in pool.map(attempt,singles) if error]
if failures:
    print(failures)
    raise RuntimeError(f"{len(failures)} count files remain unverified. Rerun to retry just those files.")
print(f"Verified the MD5 of each of {len(manifest)} public count files.",flush=True)
