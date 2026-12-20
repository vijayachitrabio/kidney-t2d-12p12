#!/usr/bin/env python3
"""Count 1000 Genomes and UK Biobank LAVA-reference markers per GRCh37 LAVA block.

The 1000 Genomes input must be the genome-wide PLINK .bim used for the 4,990-test scan; the
UK Biobank input is the directory of lava-ukb-v1.1_chr*.info files. The script checks that no
scan model used more SNPs than its reference holds in that block, and fails otherwise.

usage: compare_reference_coverage.py --blocks LOCFILE --bim-1kg REF.bim --ukb-info-dir DIR
       --scan-1kg SCAN.csv --scan-ukb SCAN.csv --out OUT.csv
"""
import argparse, bisect, csv, hashlib
from collections import defaultdict
from pathlib import Path
import pandas as pd

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for k, text in (('blocks', 'GRCh37 LAVA block file (blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile)'),
                ('bim-1kg', 'genome-wide 1000 Genomes PLINK .bim used for the 4,990-test scan'),
                ('ukb-info-dir', 'directory with the UK Biobank lava-ukb-v1.1_chr*.info files'),
                ('scan-1kg', 'scan table from the 1000 Genomes reference'),
                ('scan-ukb', 'scan table from the UK Biobank reference'),
                ('out', 'output CSV; input fingerprints are written next to it with suffix .inputs.tsv')):
    ap.add_argument('--' + k, required=True, help=text)
a = ap.parse_args()

blocks = []
for line in Path(a.blocks).read_text().splitlines()[1:]:
    loc, chrom, start, stop = map(int, line.split()[:4]); blocks.append((loc, chrom, start, stop))
assert len(blocks) == 2495
bychr = defaultdict(list)
for b in blocks: bychr[b[1]].append(b)
starts = {c: [b[2] for b in v] for c, v in bychr.items()}

def locate(c, pos):
    if c not in bychr: return None
    j = bisect.bisect_right(starts[c], pos) - 1
    if j >= 0 and bychr[c][j][2] <= pos <= bychr[c][j][3]: return bychr[c][j][0]

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''): h.update(chunk)
    return h.hexdigest()

pos1, posu = defaultdict(dict), defaultdict(dict)
with open(a.bim_1kg) as f:
    for line in f:
        x = line.split()
        loc = locate(int(x[0]), int(x[3]))
        if loc: pos1[loc][x[1]] = int(x[3])
fingerprints = [('1000G bim', a.bim_1kg, sha(a.bim_1kg))]
for c in range(1, 23):
    p = Path(a.ukb_info_dir) / f'lava-ukb-v1.1_chr{c}.info'
    fingerprints.append((f'UKB chr{c} info', str(p), sha(p)))
    with p.open() as f:
        next(f)
        for line in f:
            x = line.rstrip('\n').split('\t')
            loc = locate(int(x[1]), int(x[2]))
            if loc: posu[loc][x[0]] = int(x[2])

rows = []
for loc, chrom, lo, hi in blocks:
    shared = pos1[loc].keys() & posu[loc].keys()
    rows.append(dict(LOC=loc, CHR=chrom, START_GRCh37=lo, STOP_GRCh37=hi,
                     **{'1000G_reference_SNPs': len(pos1[loc]), 'UKB_reference_SNPs': len(posu[loc]),
                        'shared_rsIDs': len(shared),
                        'shared_rsIDs_same_position': sum(pos1[loc][s] == posu[loc][s] for s in shared)}))
cov = pd.DataFrame(rows)
for col, scan in (('1000G_reference_SNPs', a.scan_1kg), ('UKB_reference_SNPs', a.scan_ukb)):
    s = pd.read_csv(scan).merge(cov[['LOC', col]], on='LOC')
    bad = s[s.n_snps.notna() & (s.n_snps > s[col])]
    assert bad.empty, f'{len(bad)} scan rows exceed {col}'
cov.to_csv(a.out, index=False)
with open(Path(a.out).with_suffix('.inputs.tsv'), 'w') as f:
    f.write('input\tpath_name\tsha256\n')
    for n, p, h in fingerprints: f.write(f'{n}\t{Path(p).name}\t{h}\n')
print('blocks with 1000G markers:', (cov['1000G_reference_SNPs'] > 0).sum(), '| UKB:', (cov['UKB_reference_SNPs'] > 0).sum())
print(cov[cov.LOC == 1766].to_string(index=False))
