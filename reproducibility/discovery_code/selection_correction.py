#!/usr/bin/env python3
"""Recompute the two-stage PheWAS and LDSC multiplicity gate and trace the discovery LAVA hypotheses."""
from pathlib import Path
import argparse
import pandas as pd

cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("--tables-dir", required=True, type=Path,
                 help="directory with the discovery supplementary tables as CSV, matched by file name prefix: "
                      "TableS1_ (index variants), TableS2_ (PheWAS associations), TableS3_full (complete LDSC matrix), "
                      "TableS3_original (LDSC pairs selected in discovery), TableS4a_ (LAVA estimates), "
                      "TableS4b_ (LAVA blocks without an estimate)")
cli.add_argument("--phewas-raw", required=True, type=Path,
                 help="TSV of raw PheWAS associations (cancer, instrument_rsid, phenotype, pheno_p)")
cli.add_argument("--target-blocks", required=True, type=Path,
                 help="TSV of the discovery LAVA target blocks per pair (cancer, phenotype, instrument_rsid, LOC)")
cli.add_argument("--blocks", required=True, type=Path,
                 help="GRCh37 LAVA block file (blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile)")
cli.add_argument("--screen-ref", required=True, type=Path,
                 help="GRCh37 positions and alleles of the PheWAS instruments (bundled summary input screen_ref.tsv)")
cli.add_argument("--out-dir", required=True, type=Path, help="output directory")
opts = cli.parse_args()
tables, out = opts.tables_dir, opts.out_dir
out.mkdir(parents=True, exist_ok=True)

def table(prefix):
    return pd.read_csv(next(tables.glob(prefix + "*.csv")))

screen = table("TableS2_")
raw = pd.read_table(opts.phewas_raw)
keys = ["cancer", "instrument_rsid", "phenotype"]
pd.testing.assert_frame_equal(
    screen.sort_values(keys).reset_index(drop=True),
    raw.sort_values(keys).reset_index(drop=True), check_dtype=False,
)
assert not screen.duplicated(keys).any()
counts = table("TableS1_").groupby("cancer").rsid.nunique()
assert set(screen.cancer) == set(counts.index)
assert screen.groupby(keys[:2]).size().eq(19).all()
assert screen.groupby("cancer").size().eq(counts * 19).all()
assert screen.pheno_p.dropna().between(0, 1).all()
screen["within_threshold"] = 0.05 / (19 * screen.cancer.map(counts))
screen["protocol_threshold"] = screen.within_threshold / 6
screen["within_hit"] = screen.pheno_p.lt(screen.within_threshold)
screen["protocol_hit"] = screen.pheno_p.lt(screen.protocol_threshold)
screen.to_csv(out / "S18_phewas_protocol_all.csv", index=False)
by_endpoint = screen.assign(tested=screen.pheno_p.notna()).groupby("cancer").agg(
    planned=("phenotype", "size"), observed=("tested", "sum"),
    original_hits=("within_hit", "sum"), protocol_hits=("protocol_hit", "sum"),
    original_alpha=("within_threshold", "first"), protocol_alpha=("protocol_threshold", "first"),
)
by_endpoint.to_csv(out / "phewas_counts.csv")

pair = ["cancer", "phenotype"]
gates = screen.groupby(pair)[["within_hit", "protocol_hit"]].sum().reset_index()
ldsc = table("TableS3_full")
selected_ldsc = table("TableS3_original")
assert not ldsc.duplicated(pair).any()
gates = gates.merge(ldsc[pair + ["p", "intercept"]], on=pair, how="left")
gates["original_ldsc_selected"] = gates.within_hit.gt(0) & gates.p.notna()
assert set(map(tuple, gates.loc[gates.original_ldsc_selected, pair].values)) == set(map(tuple, selected_ldsc[pair].values))
gates["protocol_ldsc_selected"] = gates.protocol_hit.gt(0) & gates.p.notna()
gates["within_ldsc_alpha"] = 0.05 / gates.original_ldsc_selected.sum()
gates["protocol_ldsc_alpha"] = 0.05 / gates.protocol_ldsc_selected.sum()
gates["original_lava_pair"] = gates.original_ldsc_selected & gates.p.lt(gates.within_ldsc_alpha)
gates["protocol_lava_pair"] = gates.protocol_ldsc_selected & gates.p.lt(gates.protocol_ldsc_alpha)
gates["complete_matrix_lava_pair"] = gates.protocol_hit.gt(0) & gates.p.lt(0.05 / len(ldsc))
gates.to_csv(out / "S19_phewas_ldsc_gates.csv", index=False)

targets = pd.read_table(opts.target_blocks)
loci = pd.read_csv(opts.blocks, sep=r"\s+")
assert not targets.duplicated(pair + ["LOC"]).any()
targets = targets.merge(loci, on="LOC", validate="many_to_one")
targets = targets.merge(screen[keys + ["pheno_p", "within_hit", "protocol_hit"]], on=keys, validate="one_to_one")
assert len(targets) == 39 and targets.within_hit.all()
# Assign every instrument eligible under the discovery thresholds to a GRCh37
# reference block. The stored target list records only one instrument per block.
ref = pd.read_table(opts.screen_ref, sep=r"\s+", header=None,
                    names=["CHR","rsid","pos37","a1","a2"])
elig_hits = screen.merge(gates[pair+["original_lava_pair"]],on=pair)
elig_hits = elig_hits[elig_hits.original_lava_pair & elig_hits.within_hit]
mapped = elig_hits.merge(ref, left_on="instrument_rsid", right_on="rsid").merge(loci,on="CHR")
mapped = mapped[mapped.pos37.between(mapped.START,mapped.STOP)]
assert set(map(tuple, mapped[keys].values)) == set(map(tuple, elig_hits[keys].values))
block_hits = mapped.groupby(pair+["LOC"]).protocol_hit.any()
assert set(block_hits.index) == set(map(tuple, targets[pair+["LOC"]].values))
targets = targets.merge(block_hits.rename("protocol_block_hit"),on=pair+["LOC"],validate="one_to_one")
targets = targets.merge(gates[pair + ["original_lava_pair", "protocol_lava_pair", "complete_matrix_lava_pair"]], on=pair)
assert targets.original_lava_pair.all()
assert not set(map(tuple, gates.loc[gates.protocol_lava_pair, pair].values)) - set(map(tuple, targets[pair].values)), "New pairs require block mapping"
lava = table("TableS4a_").rename(columns={"locus_chr":"CHR", "locus_start":"START", "locus_end":"STOP"})
targets = targets.merge(lava, on=pair + ["CHR", "START", "STOP"], how="left", validate="one_to_one")
anomalies = table("TableS4b_").rename(columns={"n_snps":"anomaly_n_snps"})
targets = targets.merge(anomalies, on=pair + ["LOC"], how="left", validate="one_to_one")
assert (targets.p.notna() ^ targets.issue.notna()).all()
for label, elig in {
    "protocol": targets.protocol_block_hit & targets.protocol_lava_pair,
    "complete_matrix": targets.protocol_block_hit & targets.complete_matrix_lava_pair,
}.items():
    targets[label + "_included"] = elig
    targets[label + "_alpha"] = 0.05 / elig.sum()
    targets[label + "_significant"] = elig & targets.p.lt(0.05 / elig.sum())
    print(label, "hypotheses", int(elig.sum()), "valid", int((elig & targets.p.notna()).sum()),
          "significant", int(targets[label + "_significant"].sum()))
targets.to_csv(out / "S20_lava_original_vs_corrected.csv", index=False)
print(by_endpoint.to_string())
print("PheWAS pairs:", gates.within_hit.gt(0).sum(), gates.protocol_hit.gt(0).sum())
print("LDSC pairs:", gates.original_ldsc_selected.sum(), gates.protocol_ldsc_selected.sum())
print("LAVA pairs:", gates.original_lava_pair.sum(), gates.protocol_lava_pair.sum())
print(targets.loc[targets.LOC.eq(1766), ["cancer","phenotype","pheno_p","p","protocol_significant","complete_matrix_significant"]].to_string(index=False))
