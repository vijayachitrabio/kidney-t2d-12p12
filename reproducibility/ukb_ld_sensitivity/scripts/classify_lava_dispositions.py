#!/usr/bin/env python3
"""Classify every non-estimable LAVA scan test from the scan CSV and LAVA's printed messages.

LAVA 0.1.5 process.locus() prints (not warns) when it drops a phenotype with a negative local
variance estimate, returns NULL when all phenotypes fail or too few SNPs remain, and process.input
prints when no SNP IDs of a block are in the reference. This script reconciles those messages
with the scan table, one reference at a time, and fails if any count does not reconcile.

usage: classify_lava_dispositions.py --label NAME --scan SCAN.csv --log SCAN.log --out OUT.csv
"""
import argparse, re, sys
from collections import Counter
import pandas as pd

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('--label', required=True, help='reference label written to the reference column')
ap.add_argument('--scan', required=True, help='scan table ungated_lava_4990_tests.csv for this reference')
ap.add_argument('--log', required=True, help='standard output captured from the LAVA scan for this reference')
ap.add_argument('--out', required=True, help='output CSV of per-test dispositions')
a = ap.parse_args()

scan = pd.read_csv(a.scan)
assert len(scan) == 4990 and not scan.duplicated(['cancer', 'LOC']).any()
text = open(a.log, encoding='utf-8', errors='replace').read()
drop = Counter((p, int(l)) for p, l in re.findall(r"Negative variance estimate for phenotype\(s\) '([^']+)' in locus (\d+)", text))
both = Counter(int(l) for l in re.findall(r"Negative variance estimate for all phenotypes in locus (\d+)", text))
few = Counter(int(l) for l in re.findall(r"Fewer than \d+ (?:SNPs|PCs) in locus (\d+)", text))
nosnp = len(re.findall(r"none of specified SNP IDs are present in reference data", text))
assert all(',' not in p for p, _ in drop), 'multi-phenotype drop message'

reason = []
t2d_used = Counter(); both_used = Counter(); few_used = Counter(); nosnp_used = 0
for r in scan.itertuples():
    s, loc = r.status, int(r.LOC)
    if s == 'estimated':
        x = 'estimated'
    elif s == 'univariate gate':
        x = 'failed local heritability gate'
    elif s == 'insufficient shared SNPs or usable phenotypes':
        if drop[(r.cancer, loc)] > 0:
            x = 'negative local variance: kidney cancer phenotype dropped'
        elif drop[('T2D', loc)] - t2d_used[loc] > 0:
            x = 'negative local variance: T2D dropped'; t2d_used[loc] += 1
        elif pd.notna(r.n_snps) and r.n_snps < 3:
            x = 'fewer than three shared SNPs'
        else:
            x = 'unexplained: no LAVA message'
    elif s == 'no usable locus':
        if both[loc] - both_used[loc] > 0:
            x = 'negative local variance: both phenotypes'; both_used[loc] += 1
        elif few[loc] - few_used[loc] > 0:
            x = 'too few SNPs or PCs after processing'; few_used[loc] += 1
        else:
            x = 'no block SNP IDs in reference'; nosnp_used += 1
    else:
        x = 'other: ' + s
    reason.append(x)
scan['reference'] = a.label
scan['detailed_disposition'] = reason

# reconciliation: every printed message accounted for, and nothing assigned without a message
cancer_drops = sum(v for (p, _), v in drop.items() if p != 'T2D')
assert cancer_drops == (scan.detailed_disposition == 'negative local variance: kidney cancer phenotype dropped').sum(), 'cancer drop mismatch'
t2d_msgs = Counter({l: v for (p, l), v in drop.items() if p == 'T2D'})
assert t2d_msgs == t2d_used, 'T2D drop messages do not match T2D-drop assignments'
assert both == both_used, 'all-phenotype failures do not match'
assert few == few_used, 'too-few-SNP messages do not match'
assert nosnp == nosnp_used, f'no-SNP messages {nosnp} vs rows {nosnp_used}'
assert not scan.detailed_disposition.str.startswith(('unexplained', 'other')).any(), 'unclassified rows'
scan[['reference', 'cancer', 'LOC', 'CHR', 'START', 'STOP', 'status', 'detailed_disposition', 'n_snps', 'K',
      'univ_p_cancer', 'univ_p_T2D', 'rho', 'p', 'adjusted_p', 'significant']].to_csv(a.out, index=False)
print(a.label); print(scan.groupby(['cancer', 'detailed_disposition']).size().to_string())
