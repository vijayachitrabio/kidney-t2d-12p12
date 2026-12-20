#!/usr/bin/env python3
"""Recompute PheWAS selection, multiple-testing corrections and TWAS summaries from aggregate discovery outputs."""

from pathlib import Path
import argparse

import numpy as np
import pandas as pd

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("inputs", type=Path,
                    help="directory with the bundled summary inputs and TableS5b_complete_TWAS_results.csv.gz")
parser.add_argument("output", type=Path, help="directory for the recomputed tables")
args = parser.parse_args()
args.output.mkdir(parents=True, exist_ok=True)
data, out = args.inputs, args.output


def read(name, **kwargs):
    return pd.read_csv(data / name, **kwargs)


def write(df, name):
    df.to_csv(out / f"{name}.csv", index=False)


def adjusted_bh(p, planned=None):
    """BH with planned missing tests counted as p=1."""
    values = np.asarray(p, dtype=float)
    orders = np.argsort(values, kind="stable")
    sequence = np.arange(1, len(values) + 1)
    adjusted = np.minimum.accumulate((values[orders] * (planned or len(values)) / sequence)[::-1])[::-1]
    result = np.empty(len(values), dtype=float)
    result[orders] = np.minimum(1, adjusted)
    return result


screen = read("S18_phewas_protocol_all.csv")
ld = read("TableS3_full.csv")
original_lava = read("S20_lava_original_vs_corrected.csv")
refitted_lava = read("lava_replay.csv")[["cancer", "phenotype", "LOC", "replay_p", "replay_rho"]]
blocks = read("lava_blocks.tsv", sep=r"\s+")
refs = read("screen_ref.tsv", sep=r"\s+", header=None, names=["CHR","instrument_rsid","pos37","a1","a2"])
pair = ["cancer", "phenotype"]
keys = pair + ["LOC"]

assert len(ld) == 119 and not ld.duplicated(pair).any()
assert len(screen) == 8398 and screen.pheno_p.notna().sum() == 7515
assert not screen.duplicated(pair[:1] + ["instrument_rsid", "phenotype"]).any()
assert screen.groupby(["cancer", "instrument_rsid"]).size().eq(19).all()
endpoint_size = screen.groupby("cancer").instrument_rsid.nunique()
alpha_within = .05 / (19 * screen.cancer.map(endpoint_size))
assert np.allclose(alpha_within, screen.within_threshold)
assert np.allclose(alpha_within / 6, screen.protocol_threshold)
alpha = {
    "within_endpoint": alpha_within,
    "protocol_six_types": alpha_within / 6,
    "seven_endpoints": alpha_within / 7,
    "global_8398": .05 / len(screen),
}
for label, threshold in alpha.items():
    screen[label] = screen.pheno_p.lt(threshold)
assert screen.within_endpoint.equals(screen.within_hit)
assert screen.protocol_six_types.equals(screen.protocol_hit)
write(screen.loc[screen.protocol_six_types & ~screen.seven_endpoints,
                 ["cancer","phenotype","instrument_rsid","instrument_chr","instrument_pos","pheno_p"]],
      "seven_endpoint_removed_hits")
assert screen.loc[(screen.instrument_rsid=="rs11534749") & (screen.cancer=="Renal") &
                  (screen.phenotype=="T2D"),"seven_endpoints"].item()

archived_lava = original_lava[keys+["p","rho","issue"]].merge(refitted_lava,on=keys,validate="one_to_one")
selection = []
pair_results = []
local_results = []
for label in alpha:
    g = screen.groupby(pair,as_index=False)[label].sum().rename(columns={label:"selected_hits"})
    g = g.merge(ld[pair+["p","intercept"]],on=pair,how="left",validate="one_to_one")
    g["PheWAS_gate"] = g.selected_hits.gt(0)
    g["LDSC_eligible"] = g.PheWAS_gate & g.p.notna()
    n_ld = int(g.LDSC_eligible.sum())
    # Discovery route: LDSC alpha over the PheWAS-selected pairs. Complete route: alpha over all 119 LDSC tests.
    g["historical_route_LAVA"] = g.LDSC_eligible & g.p.lt(.05/n_ld)
    g["complete_route_LAVA"] = g.PheWAS_gate & g.p.lt(.05/len(ld))
    g["family"] = label
    g["selection_adjusted_LDSC_alpha"] = .05/n_ld
    pair_results.append(g)
    for route in ["historical_route_LAVA","complete_route_LAVA"]:
        tested = set(map(tuple,g.loc[g[route],pair].values))
        eligible = screen.merge(g[pair+[route]],on=pair)
        eligible = eligible[eligible[route] & eligible[label]]
        mapped = eligible.merge(refs,on="instrument_rsid",how="left").merge(blocks,on="CHR",how="left")
        mapped = mapped[mapped.pos37.between(mapped.START,mapped.STOP)]
        mapping = ["cancer","phenotype","instrument_rsid"]
        assert set(map(tuple,mapped[mapping].values)) == set(map(tuple,eligible[mapping].values))
        hypotheses = mapped.groupby(keys,as_index=False).instrument_rsid.agg(lambda x: ";".join(sorted(set(x))))
        assert set(map(tuple,hypotheses[pair].values)) == tested
        hypotheses = hypotheses.merge(archived_lava,on=keys,how="left",indicator=True,validate="one_to_one")
        hypotheses["archived_hypothesis"] = hypotheses.pop("_merge").eq("both")
        hypotheses["family"] = label
        hypotheses["route"] = route
        hypotheses["LAVA_alpha"] = .05 / len(hypotheses)
        for state, p in (("archived","p"),("nominal_replay","replay_p")):
            hypotheses[f"{state}_pass"] = hypotheses[p].lt(hypotheses.LAVA_alpha)
        local_results.append(hypotheses)
        selection.append(dict(family=label,route=route,PheWAS_hits=int(screen[label].sum()),
            PheWAS_pairs=int(g.PheWAS_gate.sum()),eligible_LDSC_pairs=n_ld,
            LAVA_pairs=len(tested),local_hypotheses=len(hypotheses),archived_estimated=int(hypotheses.p.notna().sum()),
            new_hypotheses=int((~hypotheses.archived_hypothesis).sum()),
            archived_significant=int(hypotheses.archived_pass.sum()),
            replay_significant=int(hypotheses.nominal_replay_pass.sum())))
write(pd.concat(pair_results,ignore_index=True),"selection_pairs")
write(pd.concat(local_results,ignore_index=True),"selection_local_hypotheses")
write(pd.DataFrame(selection),"selection_summary")
assert list(pd.DataFrame(selection).iloc[::2].PheWAS_hits) == [433,369,366,373]
lookup= pd.concat(local_results,ignore_index=True)
assert lookup.loc[(lookup.family=="seven_endpoints") & (lookup.LOC==1766),"nominal_replay_pass"].all()
assert lookup[(lookup.family=="seven_endpoints") & (lookup.LOC==1766)].shape[0] == 4

missing = screen.assign(observed=screen.pheno_p.notna()).groupby(pair)["observed"].agg(available="sum",planned="size").reset_index()
for group, name in [(missing,"missingness_by_cancer_phenotype"),(
    missing.groupby("phenotype",as_index=False)[["available","planned"]].sum(),"missingness_by_phenotype")]:
    group["missing_fraction"] = 1 - group.available/group.planned
    write(group,name)

cell = read("TableS17_12p12_genes.csv")
p_cell = cell["Exact paired Wilcoxon p"]
assert len(cell)==8 and p_cell.between(0,1).all()
cell["BH across eight comparisons"] = adjusted_bh(p_cell)
cell["Passes 5% FDR"] = cell["BH across eight comparisons"].le(.05)
write(cell, "single_cell_eight_test_BH")
assert not cell["Passes 5% FDR"].any()

twas = read("TableS5b_complete_TWAS_results.csv.gz",low_memory=False)
assert len(twas)==398756 and twas.pvalue.notna().sum()==397988
assert not twas.duplicated(["cancer_gwas","gene","tissue"]).any()
valid = twas.pvalue.notna()
bh = adjusted_bh(twas.loc[valid,"pvalue"],planned=len(twas))
bonf = (twas.loc[valid,"pvalue"]*len(twas)).clip(upper=1)
assert np.allclose(bh,twas.loc[valid,"bh_q"],rtol=1e-10,atol=0.0)
assert np.allclose(bonf,twas.loc[valid,"bonferroni_p"],rtol=1e-10,atol=0.0)
assert (bh<=.05).sum()==4929 and (bonf<=.05).sum()==936
twas["single_SNP"] = twas.n_snps_used.eq(1)
twas["multi_SNP"] = twas.n_snps_used.gt(1)
twas["original_bonf_pass"] = twas.bonferroni_p.le(.05)
twas["one_SNP_significant"] = twas.original_bonf_pass & twas.single_SNP
twas["multi_SNP_significant"] = twas.original_bonf_pass & twas.multi_SNP
assert twas.one_SNP_significant.sum()==559 and twas.multi_SNP_significant.sum()==377
write(twas.groupby("cancer_gwas",as_index=False)[["one_SNP_significant","multi_SNP_significant",
                                                  "original_bonf_pass","multi_SNP"]].sum(),
      "TWAS_single_vs_multi_SNP")
candidate = twas[twas.gene_name.isin(["BHLHE41","SSPN","ITPR2","RASSF8"])].sort_values(
    ["pvalue","cancer_gwas","gene_name","tissue"],kind="mergesort")
write(candidate,"TWAS_candidate_models")
print(pd.DataFrame(selection).to_string(index=False))
print("PASS: 8,398 PheWAS tests, four selection routes, eight single-cell tests and 398,756 TWAS rows recomputed; all assertions held.")
