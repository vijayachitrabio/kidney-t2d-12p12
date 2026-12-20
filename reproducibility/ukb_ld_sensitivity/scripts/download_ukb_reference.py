#!/usr/bin/env python3
"""Fetch and unpack the public LAVA UKB v1.1 reference one archive at a time.

Each archive is downloaded in byte ranges, checked against the size and MD5 listed in the
Zenodo record, extracted to <out-dir>/reference and deleted. Progress is recorded in
<out-dir>/reference_manifest.csv, so an interrupted run resumes with the next archive.
"""
import argparse
import csv
import concurrent.futures
import hashlib
import json
import shutil
import subprocess
import zipfile
from pathlib import Path

cli = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
cli.add_argument("--record", required=True, type=Path,
                 help="Zenodo record JSON of the reference (https://zenodo.org/api/records/24718541)")
cli.add_argument("--out-dir", required=True, type=Path,
                 help="download directory; needs free space for one archive twice over plus 3 GB")
opts = cli.parse_args()
root = opts.out_dir
root.mkdir(parents=True, exist_ok=True)
record_path = opts.record
record = json.loads(record_path.read_text())
if record["id"] != 24718541 or record["metadata"].get("version") != "1.1":
    raise SystemExit("Unexpected Zenodo record/version")
refdir = root / "reference"
refdir.mkdir(parents=True, exist_ok=True)
manifest = root / "reference_manifest.csv"
files = [f for f in record["files"] if f["key"].endswith(".zip")]
# Fetch the chr10-12 archive first so that the block 1766 (chr12) analyses can start before the full panel is available.
files.sort(key=lambda f: (0 if f["key"].endswith("chr10-12.zip") else 1,
                         int(f["key"].split("_chr", 1)[1].split("-", 1)[0])))
rows = list(csv.DictReader(manifest.open())) if manifest.exists() else []
completed = {row["filename"] for row in rows
             if row.get("status") == "verified and extracted; archive deleted"}


def fetch_range(url, start, end, destination):
    expected = end - start + 1
    if destination.exists() and destination.stat().st_size == expected:
        return
    destination.unlink(missing_ok=True)
    cmd = ["curl", "-fL", "--retry", "4", "--retry-delay", "2",
           "-H", f"Range: bytes={start}-{end}", "-o", str(destination),
           "-w", "%{http_code}", url]
    result = subprocess.run(cmd, check=True, capture_output=True, text=True)
    if result.stdout.strip() != "206" or destination.stat().st_size != expected:
        destination.unlink(missing_ok=True)
        raise RuntimeError(f"Invalid byte range {start}-{end}: HTTP {result.stdout.strip()}, expected {expected} bytes")


def download_archive(url, archive, expected_size):
    existing = archive.stat().st_size if archive.exists() else 0
    if existing > expected_size:
        raise SystemExit(f"Partial archive exceeds expected size: {existing} > {expected_size}")
    if existing == expected_size:
        return url
    parts = archive.with_suffix(archive.suffix + ".parts")
    parts.mkdir(exist_ok=True)
    chunk_bytes = 64 * 1024 * 1024
    ranges = [(start, min(start + chunk_bytes - 1, expected_size - 1))
              for start in range(existing, expected_size, chunk_bytes)]
    print(f"Fetching {len(ranges)} byte ranges for one archive using 8 connections; resuming at byte {existing}", flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        futures = {}
        for i, (start, end) in enumerate(ranges):
            part = parts / f"part_{start}_{end}"
            futures[pool.submit(fetch_range, url, start, end, part)] = (i, start, end, part)
        done = 0
        for future in concurrent.futures.as_completed(futures):
            future.result()
            done += 1
            print(f"Downloaded range {done}/{len(ranges)}", flush=True)
    assembling = archive.with_suffix(archive.suffix + ".assembling")
    with assembling.open("wb") as out:
        if archive.exists():
            with archive.open("rb") as prefix_source:
                shutil.copyfileobj(prefix_source, out, length=8 * 1024 * 1024)
        for start, end in ranges:
            part = parts / f"part_{start}_{end}"
            with part.open("rb") as stream:
                shutil.copyfileobj(stream, out, length=8 * 1024 * 1024)
    assembled_size = assembling.stat().st_size
    if assembled_size != expected_size:
        assembling.unlink(missing_ok=True)
        raise RuntimeError(f"Assembled archive size mismatch: {assembled_size} != {expected_size}")
    assembling.replace(archive)
    shutil.rmtree(parts)
    return url


for item in files:
    name = item["key"]
    if name in completed:
        continue
    expected_size = int(item["size"])
    expected_md5 = item["checksum"].split(":", 1)[1].lower()
    archive = root / name
    free = shutil.disk_usage(root).free
    if free < 2 * expected_size + 3_000_000_000:
        raise SystemExit(f"Insufficient free space before {name}: {free} bytes")
    url = f"https://zenodo.org/records/{record['id']}/files/{name}?download=1"
    print(f"Downloading {name} ({expected_size} bytes), free={free}", flush=True)
    download_archive(url, archive, expected_size)
    actual_size = archive.stat().st_size
    if actual_size != expected_size:
        raise SystemExit(f"Size mismatch for {name}: {actual_size} != {expected_size}")
    h = hashlib.md5()
    with archive.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    actual_md5 = h.hexdigest()
    if actual_md5 != expected_md5:
        raise SystemExit(f"MD5 mismatch for {name}: {actual_md5} != {expected_md5}")
    with zipfile.ZipFile(archive) as zf:
        bad = zf.testzip()
        if bad:
            raise SystemExit(f"Corrupt member {bad} in {name}")
        members = zf.infolist()
        if any(Path(m.filename).is_absolute() or ".." in Path(m.filename).parts for m in members):
            raise SystemExit(f"Unsafe member path in {name}")
        extracted_bytes = sum(m.file_size for m in members)
        zf.extractall(refdir)
    archive.unlink()
    rows.append({
        "zenodo_record_id": record["id"],
        "version": record["metadata"].get("version"),
        "filename": name,
        "source_size_bytes": expected_size,
        "downloaded_size_bytes": actual_size,
        "expected_md5": expected_md5,
        "actual_md5": actual_md5,
        "extracted_size_bytes": extracted_bytes,
        "source_url": url,
        "status": "verified and extracted; archive deleted",
    })
    with manifest.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Verified and extracted {name}; expanded={extracted_bytes}; remaining free={shutil.disk_usage(root).free}", flush=True)
print(f"Completed {len(rows)} archives; extracted reference files are in {refdir}", flush=True)
