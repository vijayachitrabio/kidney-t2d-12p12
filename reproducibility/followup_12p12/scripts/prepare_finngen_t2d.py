#!/usr/bin/env python3
"""Stream FinnGen R13 T2D summary statistics and retain the 12p12.1 region only."""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import math
import subprocess
from collections import Counter
from datetime import date
from pathlib import Path

HERE = Path(__file__).resolve().parent
URL = "https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_T2D.gz"
PHENOCODE = "T2D"
CASES = 89727
CONTROLS = 396292
N = CASES + CONTROLS
LOW, HIGH = 25_837_880, 26_805_123  # GRCh38 chr12
BASES = set("ACGT")
OUT = HERE / "T2D_FinngenR13.grch38.tsv.gz"
PROVENANCE = HERE / "data_provenance.tsv"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    curl = subprocess.Popen(
        ["curl", "--fail", "--location", "--silent", "--show-error", "--retry", "2", URL],
        stdout=subprocess.PIPE,
    )
    assert curl.stdout is not None
    regional: list[dict[str, str]] = []
    header = None
    try:
        with gzip.GzipFile(fileobj=curl.stdout, mode="rb") as gz:
            text = io.TextIOWrapper(gz, encoding="utf-8")
            reader = csv.DictReader(text, delimiter="\t")
            header = reader.fieldnames
            needed = {"#chrom", "pos", "ref", "alt", "rsids", "pval", "beta", "sebeta", "af_alt"}
            if not header or not needed.issubset(header):
                raise RuntimeError(f"Unexpected FinnGen R13 schema: {header}")
            for row in reader:
                chrom = row["#chrom"].removeprefix("chr")
                if chrom != "12":
                    continue
                pos = int(row["pos"])
                if not LOW <= pos <= HIGH:
                    continue
                ref, alt = row["ref"].upper(), row["alt"].upper()
                if ref not in BASES or alt not in BASES or ref == alt:
                    continue
                beta_alt = float(row["beta"])
                se = float(row["sebeta"])
                p = float(row["pval"])
                af_alt = float(row["af_alt"])
                if not (math.isfinite(beta_alt) and math.isfinite(se) and se > 0 and
                        math.isfinite(p) and 0 <= p <= 1 and 0 < af_alt < 1):
                    continue
                a1, a2 = sorted((ref, alt))
                if alt == a1:
                    beta, af = beta_alt, af_alt
                else:
                    beta, af = -beta_alt, 1 - af_alt
                rsids = row["rsids"].strip()
                rsid = rsids.split(",")[0].split(";")[0] if rsids else "NA"
                regional.append({
                    "chr": "12", "pos": str(pos), "rsid": rsid, "rsids": rsids,
                    "a1": a1, "a2": a2, "af": format(af, ".10g"),
                    "beta": format(beta, ".12g"), "se": format(se, ".12g"),
                    "p": format(p, ".12g"), "n": str(N),
                    "key": f"{pos}:{a1}:{a2}",
                })
    finally:
        curl.stdout.close()
        status = curl.wait()
        if status != 0:
            raise RuntimeError(f"curl exited with status {status}")

    position_counts = Counter(row["pos"] for row in regional)
    regional = [r for r in regional if position_counts[r["pos"]] == 1]
    if not regional:
        raise RuntimeError("No valid FinnGen T2D variants remained in the prescribed interval")
    regional.sort(key=lambda r: int(r["pos"]))
    fields = ["chr", "pos", "rsid", "rsids", "a1", "a2", "af", "beta", "se", "p", "n", "key"]
    tmp = OUT.with_suffix(OUT.suffix + ".tmp")
    with tmp.open("wb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as compressed:
            text = io.TextIOWrapper(compressed, encoding="utf-8", newline="")
            writer = csv.DictWriter(text, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(regional)
            text.flush()
            text.detach()
    tmp.replace(OUT)
    digest = sha256(OUT)
    with PROVENANCE.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["phenocode", "phenotype", "source_url", "download_date", "cases", "controls",
                    "genome_build", "region", "regional_file", "regional_file_sha256", "variants_retained"])
        w.writerow([PHENOCODE, "Type 2 diabetes, definitions combined", URL, date.today().isoformat(),
                    CASES, CONTROLS, "GRCh38", "chr12:25837880-26805123", OUT.name, digest, len(regional)])
    print(f"FinnGen R13 {PHENOCODE}: retained {len(regional)} unique regional SNPs; SHA-256 {digest}")


if __name__ == "__main__":
    main()
