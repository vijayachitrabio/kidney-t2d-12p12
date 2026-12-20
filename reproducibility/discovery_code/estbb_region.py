"""Reproduce the EstBB lead comparisons and prepare the MVP–EstBB regional input."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.parse import urlencode

import numpy as np
import pandas as pd

cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("--chr12-sequence", required=True, type=Path,
                 help="JSON with the GRCh38 chr12 reference sequence of the window (keys dna, start)")
cli.add_argument("--dosage", required=True, type=Path,
                 help="1000 Genomes European chr12 dosages (eur_dosage.tsv.gz from prepare_regional.py)")
cli.add_argument("--mvp-region", required=True, type=Path,
                 help="harmonized MVP kidney cancer region (mvp_kidney_region.tsv.gz from mvp_region.py)")
cli.add_argument("--credible-sets", required=True, type=Path,
                 help="discovery chr12 credible-set table (TSV, column rsid)")
cli.add_argument("--work-dir", required=True, type=Path,
                 help="directory for the cached Estonian Biobank PheWeb responses and the LD matrix mvp_estbb_ld.tsv")
cli.add_argument("--out-dir", required=True, type=Path,
                 help="directory for lead_associations.csv, harmonisation_qc.json and mvp_estbb_shared.tsv.gz")
opts = cli.parse_args()
work = opts.work_dir
out = opts.out_dir
work.mkdir(parents=True, exist_ok=True)
out.mkdir(parents=True, exist_ok=True)
lo, hi = 25837880, 26805123
base = "https://pheweb.gi.ut.ee"
outcomes = {
    "C64_general": ("rs11534749", "T", 26312579, 896, 205263),
    "E11_general": ("rs1872992", "G", 26304257, 16492, 189667),
}
build = json.loads(opts.chr12_sequence.read_text())
ref = build["dna"].upper()
phenotypes = json.loads(subprocess.check_output(
    ["curl", "-fsSL", "--max-time", "25", base + "/api/phenotypes.json"]))
counts = {row["phenocode"]: row for row in phenotypes}
leads, provenance, regional = [], {}, {}
for endpoint, (marker, risk, pos, cases, controls) in outcomes.items():
    record = counts[endpoint]
    assert (record["num_cases"], record["num_controls"]) == (cases, controls)
    query = urlencode({"filter": f"chromosome in  '12' and position ge {lo} and position le {hi}"})
    url = f"{base}/api/region/{endpoint}/lz-results/?{query}"
    cached = work / (endpoint + ".json")
    if not cached.exists():
        downloaded = subprocess.check_output(["curl", "-fsSL", "--max-time", "25", url])
        cached.write_bytes(downloaded)
    raw = cached.read_bytes()
    response = json.loads(raw)
    assert response["lastpage"] is None
    d = pd.DataFrame(response["data"])
    assert d.chr.eq("12").all() and d.position.between(lo, hi).all()
    d = d.rename(columns={"position": "pos", "sebeta": "se", "pvalue": "p"})
    valid_base = set("ACGT")
    biallelic = d.loc[d.ref.isin(valid_base) & d.alt.isin(valid_base) & d.ref.ne(d.alt)].copy()
    assert all(r == ref[p - build["start"] - 1] for p, r in zip(biallelic.pos, biallelic.ref))
    lead, = biallelic.loc[biallelic.pos.eq(pos) & biallelic.rsid.eq(marker)].to_dict("records")
    assert risk in (lead["ref"], lead["alt"])
    beta = lead["beta"] if risk == lead["alt"] else -lead["beta"]
    lower, upper = np.exp([beta - 1.96 * lead["se"], beta + 1.96 * lead["se"]])
    leads.append(dict(endpoint=endpoint, marker=marker, risk_allele=risk, pos=pos, cases=cases, controls=controls,
                      ref=lead["ref"], alt=lead["alt"], beta_on_alt=lead["beta"], beta=beta, se=lead["se"],
                      source_p=lead["p"], maf=lead["maf"], OR=np.exp(beta), CI_low=lower, CI_high=upper))
    d = biallelic.loc[biallelic.maf.between(.01,.5) & biallelic.p.gt(0) & biallelic.p.le(1)
                      & np.isfinite(biallelic.beta) & np.isfinite(biallelic.se) & biallelic.se.gt(0)].copy()
    d = d.loc[~d.pos.duplicated(keep=False)].copy()
    a1, a2 = np.sort(d[["ref", "alt"]].to_numpy(dtype=str), axis=1).T
    d["key"] = d.pos.astype(str) + ":" + a1 + ":" + a2
    # PheWeb betas refer to the alternate allele; sign them to the alphabetical a1 allele.
    d["beta"] = np.where(d.alt.eq(a1), d.beta, -d.beta)
    regional[endpoint] = d
    provenance[endpoint] = dict(url=url, sha256=hashlib.sha256(raw).hexdigest(),
                                rows=len(response["data"]["position"]), biallelic_reference_matched=len(biallelic),
                                numeric_common_snv=len(d))
pd.DataFrame(leads).to_csv(out / "lead_associations.csv", index=False)

ld = pd.read_csv(opts.dosage, sep="\t", index_col=0)
ld = ld.loc[ld.ge(0).all(axis=1) & ld.var(axis=1).gt(0)]
frequency = ld.mean(axis=1) / 2
eligible = frequency.index[frequency.between(.01, .99)]
nonpalindromic = eligible[~eligible.str.endswith((":A:T", ":C:G"))]
mvp = pd.read_csv(opts.mvp_region, sep="\t")
e11 = regional["E11_general"]
mvp = mvp.loc[mvp.key.isin(nonpalindromic)]
e11 = e11.loc[e11.key.isin(nonpalindromic)]
pair = mvp[["key", "SNP_ID", "beta", "se", "pval"]].merge(
    e11[["key", "pos", "rsid", "beta", "se", "p"]], on="key", suffixes=("_mvp", "_estbb"),
    validate="1:1").sort_values("pos")
credible = pd.read_csv(opts.credible_sets, sep="\t")
covered = credible.rsid.isin(set(pair.SNP_ID) | set(pair.rsid))
coverage = int(covered.sum())
fractions = [len(pair) / len(mvp), len(pair) / len(e11)]
passed = len(pair) >= 500 and min(fractions) >= .70 and coverage >= 10 and set(
    ["rs11534749", "rs1872992"]).issubset(pair.SNP_ID)
qc = dict(region=f"GRCh38 chr12:{lo}-{hi}", source=provenance, eur_ld_n=ld.shape[1], variants=len(pair),
          reference_supported_nonpalindromic_mvp=len(mvp), reference_supported_nonpalindromic_estbb=len(e11),
          overlap_fraction_mvp=fractions[0], overlap_fraction_estbb=fractions[1], historical_covered=coverage,
          historical_total=len(credible), historical_variants_absent=credible.loc[~covered,"rsid"].tolist(),
          comparison_gate=passed)
(out / "harmonisation_qc.json").write_text(json.dumps(qc, indent=2) + "\n")
print(json.dumps(qc, indent=2))
if passed:
    pair.to_csv(out / "mvp_estbb_shared.tsv.gz", sep="\t", index=False,
                compression={"method": "gzip", "mtime": 0})
    matrix = np.corrcoef(ld.loc[pair.key].to_numpy(dtype=float))
    pd.DataFrame(matrix, index=pair.key, columns=pair.key).to_csv(work / "mvp_estbb_ld.tsv", sep="\t")
