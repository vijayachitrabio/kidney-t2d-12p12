#!/usr/bin/env python3
"""Check the reported model results against the packaged analytical tables."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("tables", type=Path, help="folder with the analytical result tables (supplementary/analytical_tables)")
root = cli.parse_args().tables
def t(name):
    return pd.read_csv(root / f"{name}.csv")

s = t("selection_summary")
full = s[s.route.eq("complete_route_LAVA")].set_index("family")
assert full.loc["seven_endpoints",["PheWAS_hits","PheWAS_pairs","local_hypotheses","replay_significant"]].tolist() == [366,94,20,6]
assert full.loc["protocol_six_types",["PheWAS_hits","PheWAS_pairs","local_hypotheses","replay_significant"]].tolist() == [369,94,21,6]
lost = t("seven_endpoint_removed_hits")
assert set(lost.instrument_rsid) == {"rs12653202","rs10127983","rs179784"}
local = t("selection_local_hypotheses")
assert local[(local.family=="seven_endpoints") & (local.LOC==1766)].nominal_replay_pass.all()
assert not local[(local.family=="seven_endpoints")].archived_hypothesis.eq(False).any()

g = t("ungated_lava_4990_tests")
assert len(g) == 4990 and not g.duplicated(["cancer","LOC"]).any()
assert set(g.CHR)==set(range(1,23)) and g.groupby("cancer").size().to_dict()=={"Renal":2495,"ccRCC":2495}
assert g[g.p.notna()].groupby("cancer").size().to_dict()=={"Renal":75,"ccRCC":57}
assert not g.status.str.startswith("error:").any()
passed = g[g.significant]
assert len(passed)==1 and (passed.iloc[0].cancer,passed.iloc[0].LOC)==("Renal",1766)
row = g[g.LOC==1766].set_index("cancer").loc[["Renal","ccRCC"]]
assert np.allclose(row.adjusted_p,[.023395615,.067999728],atol=1e-12)
assert row.n_snps.tolist()==[592,592] and np.allclose(row.rho,[.756602,.743064])
ex = t("LAVA_12p12_1_intercept_sensitivity")
assert ex[ex.cancer=="Renal"].scan_adjusted_p.lt(.05).all()
assert ex[ex.cancer=="ccRCC"].scan_adjusted_p.gt(.05).all()

orig = t("discovery_coloc_abf_prior_grid")
assert np.allclose(orig.loc[orig.p12.eq(5e-6),"PP.H4.abf"],[.9709684,.9699539],atol=1e-7)
a = t("common_panel_abf").query("p12==5e-6 and window=='fixed_block'").set_index("comparison")
b = t("common_panel_pairwise").query("p12==5e-6 and L==5 and window=='fixed_block'").set_index("comparison")
assert a.nsnps.eq(2194).all() and b.nsnps.eq(2194).all()
assert np.allclose(a.loc[["discovery","estonian"],"PP.H4.abf"],[.956727,.822129],atol=1e-6)
assert np.allclose(b.loc[["discovery","estonian"],"PP.H4.abf"],[.961385,.155903],atol=1e-6)
assert np.isclose(b.loc["estonian","PP.H3.abf"],.795745,atol=1e-6)
assert b.loc[["discovery","estonian"],"overlap"].tolist()==[12,0]

vhl = t("VHL_diagnostics")
assert len(vhl)==6 and vhl.n_snp.eq(3353).all()
assert not vhl[(vhl.L>1) & (vhl.trait=="kidney")].converged.any()
assert vhl.loc[(vhl.L==1) & (vhl.trait=="bmi"),"credible_sets"].item()==0
q = t("cross_ancestry_two_study_heterogeneity")
assert np.allclose(q.z**2,q.Q_1df)
ld = t("cross_ancestry_anchor_and_credible_set_LD")
assert ld.groupby("panel").sample_n.max().to_dict()=={"AFR":661,"CHB+CHS":208,"EUR":503,"JPT":104}

cell = t("single_cell_eight_test_BH")
assert len(cell)==8 and np.isclose(cell["BH across eight comparisons"].min(),.0625)
assert not cell["Passes 5% FDR"].any()
tw = t("TWAS_single_vs_multi_SNP")
assert tw[["one_SNP_significant","multi_SNP_significant","original_bonf_pass"]].sum().tolist()==[559,377,936]
m = t("candidate_gene_evidence_matrix")
assert len(m)==22
h = m[m.gene.eq("BHLHE41")].iloc[0]
assert (h.kidney_TWAS_Bonferroni_significant,h.kidney_TWAS_significant_using_multiple_SNPs)==(2,0)

tcga = t("paired_TCGA_BHLHE41").set_index("project").loc[["TCGA-KIRC","TCGA-KIRP"]]
assert tcga.paired_cases.tolist()==[72,32] and tcga.direction_tumor_higher.tolist()==[70,30]
assert np.allclose(tcga.log2_fold_change,[3.12293864153659,2.3767409461052],atol=1e-8)
assert tcga.BH_edgeR_two_cohorts.lt(.05).all() and tcga.BH_Wilcoxon_two_cohorts.lt(.05).all()
print("PASS: PheWAS selection, all 4,990 local tests, VHL convergence checks, common-panel colocalization, marker LD and heterogeneity, eight single-cell tests, TWAS, and matched TCGA.")
