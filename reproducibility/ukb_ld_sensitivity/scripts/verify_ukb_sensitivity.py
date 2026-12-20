#!/usr/bin/env python3
"""Check the UK Biobank LD-reference sensitivity outputs (Table S36).

The repository is located from this file, so the script can be run from any directory:
python3 reproducibility/ukb_ld_sensitivity/scripts/verify_ukb_sensitivity.py
"""
import argparse
import hashlib
import subprocess, sys, tempfile
from pathlib import Path
import numpy as np
import pandas as pd

argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
U = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[3]
R, S = U / 'results', U / 'scripts'
scans = {'1000 Genomes EUR': REPO / 'supplementary' / 'analytical_tables' / 'ungated_lava_4990_tests.csv',
         'UK Biobank v1.1': R / 'ukb_ungated_lava_4990_tests.csv'}
logs = {'1000 Genomes EUR': U / 'logs/lava_scan_1000G_stdout.log',
        'UK Biobank v1.1': U / 'logs/lava_scan_UKB_stdout.log'}
alpha = 0.05 / 4990
keys = None
for ref, f in scans.items():
    s = pd.read_csv(f)
    assert len(s) == 4990 and not s.duplicated(['cancer', 'LOC']).any(), ref
    k = set(zip(s.cancer, s.LOC)); keys = keys or k; assert k == keys, 'planned keys differ'
    est = s.p.notna()
    assert np.allclose(s.loc[est, 'adjusted_p'], np.minimum(1, s.loc[est, 'p'] * 4990), rtol=1e-6), ref
    assert (s.significant == (est & (s.p < alpha))).all(), ref
    assert (est == (s.status == 'estimated')).all(), ref
hits = {ref: pd.read_csv(f).query('significant') for ref, f in scans.items()}
assert len(hits['1000 Genomes EUR']) == 1 and hits['1000 Genomes EUR'][['cancer', 'LOC']].values.tolist() == [['Renal', 1766]]
assert hits['UK Biobank v1.1'].empty

# detailed dispositions regenerate exactly from the LAVA stdout logs
detail = pd.read_csv(R / 'lava_scan_detailed_dispositions.csv')
with tempfile.TemporaryDirectory() as tmp:
    parts = []
    for ref in scans:
        out = Path(tmp) / 'd.csv'
        subprocess.run([sys.executable, '-I', str(S / 'classify_lava_dispositions.py'), '--label', ref,
                        '--scan', str(scans[ref]), '--log', str(logs[ref]), '--out', str(out)],
                       check=True, capture_output=True)
        parts.append(pd.read_csv(out))
regen = pd.concat(parts, ignore_index=True)
assert regen[['reference', 'cancer', 'LOC', 'detailed_disposition']].equals(
    detail[['reference', 'cancer', 'LOC', 'detailed_disposition']]), 'dispositions differ from log-derived classification'
summary = pd.read_csv(R / 'block_disposition_comparison.csv')
counts = detail.groupby(['reference', 'cancer', 'detailed_disposition']).size().rename('n').reset_index()
m = summary.merge(counts, left_on=['reference', 'cancer', 'disposition'], right_on=['reference', 'cancer', 'detailed_disposition'], how='outer')
assert (m.n_x == m.n_y).all(), 'disposition summary does not match per-test table'
assert (summary.groupby(['reference', 'cancer']).n.sum() == 2495).all()

# coverage: no model uses more SNPs than its reference holds in the block
cov = pd.read_csv(R / 'reference_coverage_by_block.csv')
assert len(cov) == 2495 and (cov['1000G_reference_SNPs'] > 0).sum() >= 2490 and (cov['UKB_reference_SNPs'] > 0).all()
for ref, col in (('1000 Genomes EUR', '1000G_reference_SNPs'), ('UK Biobank v1.1', 'UKB_reference_SNPs')):
    x = pd.read_csv(scans[ref]).merge(cov[['LOC', col]], on='LOC')
    assert not (x.n_snps.notna() & (x.n_snps > x[col])).any(), ref

# focal block 1766 agrees with the scans and Table S36
f = pd.read_csv(R / 'focal_lava_reference_comparison.csv')
assert len(f) == 16
for ref in scans:
    s = pd.read_csv(scans[ref]).set_index(['cancer', 'LOC'])
    for cancer in ('Renal', 'ccRCC'):
        row = f[(f['LD reference'] == ref) & (f['SNP panel'] == 'HapMap3') & (f['Kidney outcome'] == cancer) & (f['Diabetes GWAS'] == 'T2D')].iloc[0]
        assert int(row['SNPs used']) == int(s.loc[(cancer, 1766), 'n_snps']), (ref, cancer)
        assert np.isclose(row['Diabetes h2 p'], s.loc[(cancer, 1766), 'univ_p_T2D'], rtol=1e-4), (ref, cancer)
ukb = f[f['LD reference'] == 'UK Biobank v1.1']
assert (ukb[ukb['Diabetes GWAS'] == 'T2D'].status != 'estimated').all()
assert np.allclose(sorted(ukb[ukb['Diabetes GWAS'] == 'T2DGGI'].rho.round(3)), [0.723, 0.766, 0.801, 0.803])

# block 1766 on the SNPs retained with both references
c = pd.read_csv(R / 'block1766_common_snp_set.csv')
cs = c[c.snp_set == 'common']
assert len(cs) == 8 and (cs.n_snps == 572).all() and (cs.n_common == 572).all()
snps = (R / 'block1766_common_snps.txt').read_text().split()
assert len(snps) == 572 and hashlib.sha256(('\n'.join(snps) + '\n').encode()).hexdigest() == cs.common_set_sha256.iloc[0]
d1 = cs[cs.diabetes == 'T2D']
assert (d1[d1.reference == 'UK Biobank v1.1'].h2p_2 > 1e-4).all() and not d1[d1.reference == 'UK Biobank v1.1'].gate.any()
assert (d1[d1.reference == '1000 Genomes EUR'].h2p_2 < 1e-4).all() and (d1[d1.reference == '1000 Genomes EUR'].status == 'estimated').all()
assert (cs[cs.diabetes == 'T2DGGI'].status == 'estimated').all()

# 29 targeted tests of the corrected selection with both references
t = pd.read_csv(R / 'targeted_29_by_reference.csv')
alpha29 = 0.05 / 29
for ref, x in t.groupby('reference'):
    assert len(x) == 29 and x[['cancer', 'trait', 'LOC']].drop_duplicates().shape[0] == 29, ref
    assert (x.significant == (x.p.notna() & (x.p < alpha29))).all(), ref
r1 = t[t.reference.str.startswith('1000')].set_index(['cancer', 'trait', 'LOC'])
ru = t[t.reference.str.startswith('UK')].set_index(['cancer', 'trait', 'LOC']).loc[r1.index]
assert (r1.significant == r1.archived_significant).all() and int(r1.significant.sum()) == 11
assert np.allclose(r1.rho.dropna(), r1.archived_rho.dropna(), atol=1e-4) and (r1.rho.isna() == r1.archived_rho.isna()).all()
assert int(ru.significant.sum()) == 6 and not (ru.significant & ~r1.significant).any()
assert not ru.loc[[('Renal', 'T2D', 1766), ('ccRCC', 'T2D', 1766)]].significant.any()

# SuSiE colocalization at 12p12.1 with UK Biobank LD versus 1000 Genomes LD on the same SNPs
q = pd.read_csv(R / 'susie_ld_quality.csv')
assert (q.ukb_diag_min == 1).all() and (q.ukb_diag_max == 1).all() and (q.ukb_max_asymmetry < 1e-12).all() and q.leads_in_panel.all()
assert (q.max_abs_change_psd < 0.01).all() and (q.strong_pairs_same_sign == 1).all()
f = pd.read_csv(R / 'susie_ukb_vs_1kg_fits.csv')
assert len(f) == 12 and (f.status == 'estimated').all() and f.converged_t2d.all() and f.converged_kidney.all() and (f.snps == q.snps.iloc[0]).all()
g = pd.read_csv(R / 'susie_ukb_vs_1kg_signals.csv').groupby(['trait', 'panel', 'ld', 'p12'])['PP.H4.abf'].max().unstack('ld')
assert (g.loc[g.index.get_level_values('p12') == 5e-6] > 0.95).all().all()
assert ((g['UK Biobank v1.1'] - g['1000 Genomes EUR']).abs() < 0.02).all() and ((g['UK Biobank v1.1'] - g['UK Biobank v1.1 PSD']).abs() < 1e-3).all()
c = pd.read_csv(R / 'susie_ukb_vs_1kg_credible_sets.csv')
c = c[c.trait == 'T2D']
sets = {k: set(x.snp) for k, x in c.groupby(['panel', 'side', 'ld'])}
for (panel, side, ld), v in sets.items():
    assert v == sets[(panel, side, '1000 Genomes EUR')], (panel, side, ld)

# SuSiE QC outputs: ordered manifest/hashes, pre-filter leads, allele check, PSD ordering, kriging residuals, signal pairs
ld_order = ['UK Biobank v1.1 PSD', 'UK Biobank v1.1', '1000 Genomes EUR']
ld_roles = ['primary_large_ld_sensitivity', 'diagnostic_raw', 'reference_1kg']
pm = pd.read_csv(R / 'susie_panel_manifest.csv')
assert len(pm) == int(q.snps.iloc[0]) and pm['key'].is_unique and pm['pos_grch38'].is_monotonic_increasing
assert (pm['panel_index'].to_numpy() == np.arange(1, len(pm) + 1)).all()
id_sha = hashlib.sha256(('\n'.join(pm['key']) + '\n').encode()).hexdigest()
ht = pd.read_csv(R / 'susie_panel_hashes.tsv', sep='\t')
assert ht['ld'].tolist() == ld_order and ht['role'].tolist() == ld_roles
assert (ht['n_snps'] == len(pm)).all() and (ht['id_list_sha256'] == id_sha).all() and ht['matrix_sha256'].nunique() == 3
psd_row = ht.iloc[0]; raw_row = ht.iloc[1]
assert psd_row['min_eigen'] > -1e-10 and int(psd_row['eigen_over_1e6']) == int(raw_row['eigen_over_1e6']) == 2207
assert raw_row['min_eigen'] < 0

pl = pd.read_csv(R / 'susie_prefilter_leads.csv')
assert set(pl['trait']) == {'T2D', 'Renal', 'ccRCC', 'T2DGGI'} and pl['in_final_panel'].all()
pm_idx = pm.set_index('panel_index')['key']
for _, lr in pl.iterrows():
    assert pm_idx.loc[int(lr['panel_index'])] == lr['key'], lr['trait']

ac = pd.read_csv(R / 'susie_allele_check.csv')
assert len(ac) == 1 and ac.iloc[0]['rsid'] == 'rs11534749' and bool(ac.iloc[0]['passed'])
assert float(ac.iloc[0]['beta_for_T']) > 0 and abs(float(ac.iloc[0]['or_for_T']) - 1.168) < 0.002

kr = pd.read_csv(R / 'susie_kriging_residuals.csv')
assert len(kr) == 4 * 3 * len(pm)
for tr_name, grp in kr.groupby('trait'):
    assert grp['ld'].drop_duplicates().tolist() == ld_order, tr_name
ko = pd.read_csv(R / 'susie_kriging_outliers.csv')
kr_sub = kr[kr['z_std_diff'].abs() > 3].reset_index(drop=True)
assert len(ko) == len(kr_sub) and (ko['key'].values == kr_sub['key'].values).all()
assert not ko['in_cs'].any(), 'kriging outlier found inside a credible set'

ss = pd.read_csv(R / 'susie_signal_pairs_summary.csv')
assert len(ss) == 18
for (_, _), grp in ss.groupby(['trait', 'panel']):
    assert grp['ld'].drop_duplicates().tolist() == ld_order
sig_all = pd.read_csv(R / 'susie_ukb_vs_1kg_signals.csv')
cs_all = pd.read_csv(R / 'susie_ukb_vs_1kg_credible_sets.csv')
cs_sizes = cs_all.groupby(['trait', 'panel', 'ld', 'side', 'set']).size()
for _, sr in ss.iterrows():
    m5 = sig_all[(sig_all.trait == sr.trait) & (sig_all.panel == sr.panel) & (sig_all.ld == sr.ld) &
                 (sig_all.p12 == 5e-6) & (sig_all.idx1 == sr.idx1) & (sig_all.idx2 == sr.idx2)]
    m1 = sig_all[(sig_all.trait == sr.trait) & (sig_all.panel == sr.panel) & (sig_all.ld == sr.ld) &
                 (sig_all.p12 == 1e-6) & (sig_all.idx1 == sr.idx1) & (sig_all.idx2 == sr.idx2)]
    assert len(m5) == 1 and len(m1) == 1
    assert np.isclose(sr.PP_H3_p12_5e6, m5['PP.H3.abf'].iloc[0], rtol=0, atol=1e-12)
    assert np.isclose(sr.PP_H4_p12_5e6, m5['PP.H4.abf'].iloc[0], rtol=0, atol=1e-12)
    assert np.isclose(sr.PP_H3_p12_1e6, m1['PP.H3.abf'].iloc[0], rtol=0, atol=1e-12)
    assert np.isclose(sr.PP_H4_p12_1e6, m1['PP.H4.abf'].iloc[0], rtol=0, atol=1e-12)
    assert int(sr.cs1_size) == int(cs_sizes.loc[(sr.trait, sr.panel, sr.ld, sr.trait, f'L{int(sr.idx1)}')])
    assert int(sr.cs2_size) == int(cs_sizes.loc[(sr.trait, sr.panel, sr.ld, sr.panel, f'L{int(sr.idx2)}')])
t2_sec = ss[(ss.trait == 'T2DGGI') & (ss.idx1 == 2) & (ss.idx2 == 1)]
assert len(t2_sec) == 6 and (t2_sec.PP_H3_p12_5e6 > 0.98).all() and (t2_sec.PP_H4_p12_5e6 < 0.001).all()

# archive manifest records matching checksums
man = pd.read_csv(R / 'ukb_reference_manifest.csv')
assert (man.expected_md5 == man.actual_md5).all() and (man.source_size_bytes == man.downloaded_size_bytes).all()
print('PASS: UK Biobank LD sensitivity, 4,990 planned tests per reference, adjusted p values, '
      'log-derived dispositions, reference coverage, focal block 1766, the common-SNP refit, the 29 targeted tests, SuSiE with UK Biobank LD and archive checksums.')
