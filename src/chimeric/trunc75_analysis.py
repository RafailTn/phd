#!/usr/bin/env python3
"""Read-length control: DKC1/GAR1 with raw reads cut to 75 nt against the 75-nt HEK293T C/D baits.

Reads calls.tsv.gz of crossbait_compute.py (run on results/chimeric_trunc75) and prints tables.
"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import binomtest
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, '..')]
from make_report import read_counts, share_ci
from paths import proj
out = os.path.join(proj(), 'results', 'chimeric_trunc75')
S = pd.read_csv(f'{out}/samples.tsv', sep='\t').set_index('pair_id')
d = pd.read_csv(f'{out}/calls.tsv.gz', sep='\t', low_memory=False); d = d[d.reference_target != 'chrM']
have = [p for p in S.index if p in set(d.pair_id)]
ARMD = 'arm3_hg19_merged'
dep = {p: [read_counts(f'{out}/pairs/{p}/{ARMD}/{S.loc[p, c]}', S.loc[p, c])['trimmed'] for c in ('ip_srr', 'input_srr')] for p in have}
d['tl'] = d.target_arm.str.len(); d['gl'] = d.guide_arm.str.len()
K = {'AluACA unique': (d.cls == 'AluACA') & (d.prov == 'unique'), 'AluACA elsewhere': (d.cls == 'AluACA') & (d.prov == 'elsewhere'),
     'AluACA all': d.cls == 'AluACA', 'H/ACA unique': (d.cls == 'H/ACA') & (d.prov == 'unique'), 'H/ACA all': d.cls == 'H/ACA', 'C/D': d.cls == 'C/D'}
def n(m, p, r): return int((m & (d.pair_id == p) & (d.role == r)).sum())
print(pd.DataFrame([[p, *dep[p], d[(d.pair_id == p) & (d.role == 'IP')].gl.median(), d[(d.pair_id == p) & (d.role == 'IP')].tl.median(),
      d[(d.pair_id == p) & (d.role == 'IP') & (d.cls == 'AluACA')].gl.median()] for p in have],
      columns=['lib', 'IP reads', 'input reads', 'guide arm med', 'target arm med', 'AluACA guide arm med']).to_string())
for k, m in K.items():
    rows = []
    for p in have:
        x, y = n(m, p, 'IP'), n(m, p, 'input'); a, b = dep[p]
        sh = share_ci(x, y, a, b) if x else (np.nan,) * 3
        rows.append([p, x, y, x / a * 1e6, y / b * 1e6, sh[0], sh[1], sh[2]])
    print('\n##', k); print(pd.DataFrame(rows, columns=['lib', 'IP', 'input', 'IP/M', 'in/M', 'FPshare', 'lo', 'hi']).round(3).to_string())
def ratio(m, a, b):
    """pooled IP rate ratio of libraries a over b, exact CI (conditional binomial)"""
    xa, xb = sum(n(m, p, 'IP') for p in a), sum(n(m, p, 'IP') for p in b)
    ta, tb = sum(dep[p][0] for p in a), sum(dep[p][0] for p in b)
    if xa + xb == 0: return None
    c = binomtest(xa, xa + xb).proportion_ci(); f = lambda q: q / (1 - q) * tb / ta if q < 1 else np.inf
    return xa, xb, (xa / ta) / (xb / tb) if xb else np.inf, f(c.low), f(c.high)
HA = [p for p in ('DKC1_75nt', 'GAR1_75nt') if p in have]; CD = [p for p in ('FBL_75nt', 'NOP56_75nt', 'NOP58_75nt') if p in have]
print('\n## IP rate ratio, H/ACA baits over C/D baits')
for k, m in K.items():
    print(k, '75nt', ratio(m, HA, CD), '| 150nt', ratio(m, ['DKC1_150nt', 'GAR1_150nt'], CD))
