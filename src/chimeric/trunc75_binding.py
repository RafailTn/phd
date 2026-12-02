#!/usr/bin/env python3
"""Read-length control for AluACA binding: non-chimeric IP/input over loci, DKC1/GAR1 cut to 75 nt
against the 75-nt HEK293T C/D baits. Reads the coverage tables of
  crossbait_compute.py --only coverage --samples results/chimeric_trunc75/samples_all.tsv \\
      --pipeline results/chimeric_trunc75/pairs --out results/chimeric_trunc75
and prints tables. Intervals resample loci (2,000 draws): they carry locus-to-locus variation,
not library-to-library variation.
"""
import os
import re
import sys
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..')]
from make_crossbait_report import load_coverage              # noqa: E402
from paths import find_input, proj                           # noqa: E402

OUT = sys.argv[1] if len(sys.argv) > 1 and os.path.isdir(sys.argv[1]) else os.path.join(proj(), 'results', 'chimeric_trunc75')
B = 2000
rng = np.random.default_rng(1)
ipc, inc, size = load_coverage(OUT)
anti = {}
for p in ipc.columns:
    t = pd.read_csv(f'{OUT}/coverage/{p}.tsv', sep='\t').set_index('name')
    anti[p] = (t.IP_opposite_unique, t.input_opposite_unique)
bed = pd.read_csv(find_input('guide_loci.hg19.bed'), sep='\t', header=None).drop_duplicates(subset=[0, 1, 2, 5])
bed = bed[bed[3].isin(ipc.index)].set_index(3)


def cls(n):
    if 'novel-ACA' in n or n.startswith('AluACA'):
        return 'AluACA'
    if re.match(r'(SNORA|ACA\d|SCARNA)', n):
        return 'H/ACA'
    return 'C/D' if re.match(r'(SNORD|snoU|U3|U8)', n) else None


lc = pd.Series({k: cls(k) for k in bed.index})
libs = [p for p in ('DKC1_75nt', 'GAR1_75nt', 'FBL_75nt', 'NOP56_75nt', 'NOP58_75nt', 'DKC1_150nt', 'GAR1_150nt',
                    'FBL_HepG2_rep1', 'FBL_HepG2_rep2') if p in ipc.columns]
alu = np.array(lc.index[lc == 'AluACA'])


def enr(idx, p):
    d = inc[p].loc[idx].sum() / size[p][1]
    return (ipc[p].loc[idx].sum() / size[p][0]) / d if d else np.nan


def boot(p, idx):
    n = len(idx)
    x, y = ipc[p].loc[idx].values, inc[p].loc[idx].values
    w = rng.multinomial(n, np.full(n, 1 / n), size=B)
    den = w @ y / size[p][1]
    return (w @ x / size[p][0]) / np.where(den > 0, den, np.nan)


ci = lambda v: np.nanpercentile(v, [2.5, 97.5])
print('mapped reads (M), IP / input; unique same-strand AluACA reads, IP / input; loci with any read')
for p in libs:
    print(f'{p:15s} {size[p][0]:.2f} / {size[p][1]:.2f}   {int(ipc[p].loc[alu].sum()):6d} / {int(inc[p].loc[alu].sum()):5d}   '
          f'{int(((ipc[p].loc[alu] + inc[p].loc[alu]) > 0).sum())}')
print(f'\nIP over input per M mapped ({len(alu)} AluACA loci); 95% CI resamples loci')
for p in libs:
    lo, hi = ci(boot(p, alu))
    top = ipc[p].loc[alu].sort_values(ascending=False).index[10:]
    a_ip, a_in = (anti[p][k].reindex(alu).fillna(0).sum() / size[p][k] for k in (0, 1))
    print(f'{p:15s} AluACA {enr(alu, p):6.2f} ({lo:.2f}-{hi:.2f})  no top 10 {enr(top, p):6.2f}  antisense {a_ip / a_in if a_in else float("nan"):5.2f}'
          f'  H/ACA {enr(lc.index[lc == "H/ACA"], p):6.2f}  C/D {enr(lc.index[lc == "C/D"], p):6.2f}')
# the same locus draw is used for both libraries, so the ratio interval is paired
print('\nAluACA enrichment, H/ACA bait over C/D bait (paired locus bootstrap)')
sh = lambda h, c: (enr(alu, h) / enr(alu, c))


def rat(h, c):
    n = len(alu)
    w = rng.multinomial(n, np.full(n, 1 / n), size=B)
    f = lambda p: (w @ ipc[p].loc[alu].values / size[p][0]) / np.where((q := w @ inc[p].loc[alu].values / size[p][1]) > 0, q, np.nan)
    return ci(f(h) / f(c))


for h in ('DKC1_75nt', 'GAR1_75nt', 'DKC1_150nt', 'GAR1_150nt'):
    cs = ('FBL_75nt', 'NOP56_75nt', 'NOP58_75nt') if h.endswith('_75nt') else ('FBL_75nt', 'NOP56_75nt', 'NOP58_75nt', 'FBL_HepG2_rep1', 'FBL_HepG2_rep2')
    for c in (c for c in cs if c in libs):
        lo, hi = rat(h, c)
        print(f'{h:11s} / {c:15s} {sh(h, c):5.1f} ({lo:.1f}-{hi:.1f})')
