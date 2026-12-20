"""Harmonize the verified public MVP region and the retained European T2D discovery cut."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("--mvp-region", required=True, type=Path,
                 help="MVP chr12 regional extract written by extract_mvp.py")
cli.add_argument("--chr12-sequence", required=True, type=Path,
                 help="JSON with the GRCh38 chr12 reference sequence of the window (keys dna, start)")
cli.add_argument("--discovery-effects", required=True, type=Path,
                 help="CSV of discovery regional effects (columns trait, rsid, aligned_beta, se) from the "
                      "Purdue kidney cancer and DIAMANTE releases")
cli.add_argument("--t2d-regional", required=True, type=Path,
                 help="DIAMANTE T2D regional file T2D.grch38.tsv from prepare_regional.py")
cli.add_argument("--dosage", required=True, type=Path,
                 help="1000 Genomes European chr12 dosages (eur_dosage.tsv.gz from prepare_regional.py)")
cli.add_argument("--credible-sets", required=True, type=Path,
                 help="discovery chr12 credible-set table (TSV, column rsid)")
cli.add_argument("--tables-dir", required=True, type=Path, help="output directory for the harmonized tables")
cli.add_argument("--work-dir", required=True, type=Path, help="output directory for the LD matrix mvp_eur_ld.tsv")
opts = cli.parse_args()
raw, tables, work = opts.mvp_region, opts.tables_dir, opts.work_dir
tables.mkdir(exist_ok=True,parents=True)
work.mkdir(exist_ok=True,parents=True)
m = pd.read_csv(raw,sep="\t")
lo,hi=25837880,26805123
m=m[m.pos.between(lo,hi)].copy()
meta=json.loads(opts.chr12_sequence.read_text())
ref = pd.Series([meta["dna"][p-meta["start"]-1].upper() for p in m.pos],index=m.index)

valid_base=set("ACGT")
qa = {
    "source_rows":len(m),
    "source_ref_label_matches_grch38":int(ref.eq(m.ref).sum()),
    "source_alt_label_matches_grch38":int(ref.eq(m.alt).sum()),
}
biallelic=m.ref.isin(valid_base)&m.alt.isin(valid_base)&m.ref.ne(m.alt)
qa["biallelic_snvs_with_swapped_reference_labels"]=int((biallelic&ref.eq(m.alt)).sum())
candidate=m.loc[biallelic&(ref.eq(m.ref)|ref.eq(m.alt))&(m.ea.eq(m.alt)|m.ea.eq(m.ref))].copy()
candidate["grch38_ref"]=ref.loc[candidate.index]
candidate["grch38_alt"]=np.where(candidate.grch38_ref.eq(candidate.ref),candidate.alt,candidate.ref)
qa["reference_consistent_biallelic_snv"]=len(candidate)
candidate=candidate.loc[candidate.af.between(.01,.99)&candidate.r2.ge(.8)&candidate["or"].gt(0)]
limits=candidate.ci.str.split(",",expand=True).apply(pd.to_numeric)
candidate["log_or"]=np.log(candidate["or"])
candidate["se"]=np.log(limits[1]/limits[0])/(2*norm.isf(.025))
candidate=candidate.loc[np.isfinite(candidate.se)&candidate.se.gt(0)&candidate.pval.gt(0)&candidate.pval.le(1)].copy()
qa["maf_info_and_numeric_pass"]=len(candidate)
candidate=candidate.loc[~candidate.pos.duplicated(keep=False)].copy()
qa["no_ambiguous_mvp_position"]=len(candidate)
ordered=np.sort(candidate[["ref","alt"]].to_numpy(dtype=str),axis=1)
candidate["a1"],candidate["a2"]=ordered.T
candidate["key"]=candidate.pos.astype(str)+":"+candidate.a1+":"+candidate.a2
candidate["beta"]=np.where(candidate.ea.eq(candidate.a1),candidate.log_or,-candidate.log_or)
candidate["af_a1"]=np.where(candidate.ea.eq(candidate.a1),candidate.af,1-candidate.af)
candidate["p_from_ci_wald"]=2*norm.sf(abs(candidate.beta/candidate.se))
candidate["log10_p_difference"]=abs(np.log10(candidate.pval)-np.log10(candidate.p_from_ci_wald))
candidate.sort_values("pos").to_csv(tables/"mvp_kidney_region.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})

lead=candidate.loc[candidate.SNP_ID.eq("rs11534749")].iloc[0]
assert (lead.pos,lead.ref,lead.alt,lead.ea)==(26312579,"G","T","T")
assert (lead.grch38_ref,lead.grch38_alt)==("T","G") and lead.case_af>lead.control_af
assert (lead.num_cases,lead.num_controls)==(5875,443897)
qa["anchor_log10_provider_vs_wald_p_difference"] = float(lead.log10_p_difference)
original=pd.read_csv(opts.discovery_effects)
euro=original.loc[(original.trait=="Renal")&(original.rsid=="rs11534749")].iloc[0]
delta=lead.log_or-euro.aligned_beta
se_delta=float(np.hypot(lead.se,euro.se))
neff=4/(1/lead.num_cases+1/lead.num_controls)
power=[]
for scenario in (.50,.75,1.0):
    mu=scenario*abs(euro.aligned_beta)/lead.se
    p=norm.sf(norm.isf(.025)-mu)+norm.cdf(-norm.isf(.025)-mu)
    power.append(dict(scenario_fraction_of_discovery_log_or=scenario,power_observed_se=p,alpha=.05))
pd.DataFrame(power).to_csv(tables/"mvp_lead_power.csv",index=False)
pd.DataFrame([dict(marker=lead.SNP_ID,EA=lead.ea,grch38=lead.pos,cases=lead.num_cases,controls=lead.num_controls,
    eff_n=neff,eaf=lead.af,OR=lead["or"],CI_low=float(lead.ci.split(",")[0]),CI_high=float(lead.ci.split(",")[1]),
    beta=lead.log_or,SE_from_CI=lead.se,p=lead.pval,p_from_ci_wald=lead.p_from_ci_wald,info_r2=lead.r2,
    discovery_beta=euro.aligned_beta,discovery_se=euro.se,difference_log_odds=delta,
    difference_ci_low=delta-1.959964*se_delta,difference_ci_high=delta+1.959964*se_delta,
    difference_p=2*norm.sf(abs(delta/se_delta)))]).to_csv(tables/"mvp_lead_replication.csv",index=False)

t=pd.read_csv(opts.t2d_regional,sep="\t")
t=t.loc[t.af.between(.01,.99)&~t.pos.duplicated(keep=False)].copy()
raw_overlap=candidate[["key","pos","SNP_ID","beta","se","af_a1","pval"]].merge(
    t[["key","rsid","beta","se","af","p"]],on="key",suffixes=("_mvp","_t2d"),validate="1:1")
ld=pd.read_csv(opts.dosage,sep="\t",index_col=0)
ld=ld.loc[ld.ge(0).all(axis=1)&ld.var(axis=1).gt(0)]
af=ld.mean(axis=1)/2
maf=af.between(.01,.99)
usable=af.index[maf]
pair=raw_overlap.loc[raw_overlap.key.isin(usable)].copy()
freq=pair.key.map(af)
pal=pair.key.str.endswith((":A:T",":C:G"))
# Palindromic SNVs are kept only when both study frequencies clearly favor the reference orientation.
well_signed=lambda a: (abs(a-freq)<.12)&(abs(a-freq)+.045<abs(1-a-freq))
pair=pair.loc[~pal|(well_signed(pair.af_a1)&well_signed(pair.af))].sort_values("pos")
qa.update(T2D_maf_filter_rows=len(t),overlap_before_LD_and_palindrome_QC=len(raw_overlap),
          MVP_reference_supported=int(candidate.key.isin(usable).sum()),
          T2D_reference_supported=int(t.key.isin(usable).sum()),
          overlap_after_LD_and_palindrome_QC=len(pair),
          reference_n=ld.shape[1])
qa["reference_supported_overlap_fraction_mvp"]=len(pair)/qa["MVP_reference_supported"]
qa["reference_supported_overlap_fraction_t2d"]=len(pair)/qa["T2D_reference_supported"]
credible=pd.read_csv(opts.credible_sets,sep="\t")
qa["covered_historical_rsids"]=int(credible.rsid.isin(set(pair.SNP_ID)|set(pair.rsid)).sum())
qa["exploratory_comparison_gate"]=(
    len(pair)>=500 and min(qa["reference_supported_overlap_fraction_mvp"],qa["reference_supported_overlap_fraction_t2d"])>=.70
    and {"rs11534749","rs1872992"}<=set(pair.SNP_ID) and qa["covered_historical_rsids"]>=10
)
pair.to_csv(tables/"mvp_vs_discovery_t2d_shared.tsv",sep="\t",index=False)
if qa["exploratory_comparison_gate"]:
    ld_matrix=np.corrcoef(ld.loc[pair.key].to_numpy(dtype=float))
    pd.DataFrame(ld_matrix,index=pair.key,columns=pair.key).to_csv(work/"mvp_eur_ld.tsv",sep="\t",float_format="%.13g")
(tables/"mvp_harmonization_qc.json").write_text(json.dumps(qa,indent=2)+"\n")
print(json.dumps(qa,indent=2))
