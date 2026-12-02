#!/usr/bin/env python3
"""Tables for H1 step 3 from locus_context_control.py's window counts."""
import os
import sys
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..')]
from paths import proj                                        # noqa: E402
D = os.path.join(proj(), 'results', 'chimeric_trunc75', 'context')
W = pd.read_csv(f'{D}/window_counts.tsv.gz', sep='\t')
M = pd.read_csv(f'{D}/loci.tsv', sep='\t').set_index('locus')
rng = np.random.default_rng(1)
LIBS = sorted({c.split('|')[0] for c in W.columns if '|' in c}, key=lambda p: ('75' not in p, 'HepG2' in p, not p.startswith(('DKC1', 'GAR1')), p))
B = 2000


def tab(kind, loci, lib, role):
    """per-locus mean count over that locus's windows of one kind"""
    w = W[(W.kind == kind) & W.locus.isin(loci)]
    return w.groupby('locus')[f'{lib}|{role}'].mean().reindex(loci)


def ratio_ci(loci, ctl, lib):
    """locus(IP/in) over control(IP/in), gene-resampled"""
    g = M.gene[loci].where(M.gene[loci] != '', pd.Series(loci, index=loci)).values
    codes, _ = pd.factorize(g)
    lx = [tab('locus', loci, lib, r).values for r in ('IP', 'in')]
    cx = [tab(ctl, loci, lib, r).fillna(0).values for r in ('IP', 'in')]
    raw = [int(W[(W.kind == ctl) & W.locus.isin(loci)][f'{lib}|{r}'].sum()) for r in ('IP', 'in')]
    w = rng.multinomial(codes.max() + 1, np.full(codes.max() + 1, 1 / (codes.max() + 1)), size=B)
    ag = lambda v: np.bincount(codes, weights=v, minlength=codes.max() + 1)
    S = [w @ ag(v) for v in (*lx, *cx)]
    with np.errstate(all='ignore'):
        bt = (S[0] / S[1]) / (S[2] / S[3])
        pt = (lx[0].sum() / lx[1].sum()) / (cx[0].sum() / cx[1].sum())
    bt = bt[np.isfinite(bt)]
    return pt, np.percentile(bt, 2.5), np.percentile(bt, 97.5), int(lx[0].sum()), int(lx[1].sum()), raw


sets = {'all intronic': M.index[M.intronic & (M.len <= 300)]}
for ctl in ('flank', 'alu'):
    k = 'nflank' if ctl == 'flank' else 'nalu'
    loci = np.array(M.index[M.intronic & (M.len <= 300) & (M[k] > 0)])
    print(f'\n== control: {ctl}; {len(loci)} loci with at least one {ctl} window; locus enrichment / control enrichment (95% CI over genes)')
    print('                  locus IP / in    control IP / in (raw)    locus enr/control enr')
    for lib in LIBS:
        pt, lo, hi, a, b, raw = ratio_ci(loci, ctl, lib)
        print(f'{lib:15s} {a:8d} / {b:5d}   {raw[0]:8d} / {raw[1]:5d}    {pt:7.2f} ({lo:.2f}-{hi:.2f})')
# without the 10 loci with most IP reads in that library
print('\n== same, without each library\'s 10 highest-IP loci')
for ctl, k in (('flank', 'nflank'), ('alu', 'nalu')):
    loci = np.array(M.index[M.intronic & (M.len <= 300) & (M[k] > 0)])
    print(ctl, '; '.join(f'{lib} {r[0]:.2f} ({r[1]:.2f}-{r[2]:.2f})' for lib in LIBS
          for r in [ratio_ci(np.setdiff1d(loci, tab('locus', loci, lib, 'IP').sort_values(ascending=False).index[:10]), ctl, lib)]))

# how far the host transcript itself differs between baits (per M mapped), and what is left of the contrast
from make_crossbait_report import load_coverage               # noqa: E402
_, _, size = load_coverage(os.path.join(proj(), 'results', 'chimeric_trunc75', 'blocks'))
print('\n== IP/input per M mapped: loci, flanks, same-gene Alus (pooled counts, loci with each control)')
for lib in LIBS:
    r = []
    for ctl, k in (('flank', 'nflank'), ('alu', 'nalu')):
        loci = np.array(M.index[M.intronic & (M.len <= 300) & (M[k] > 0)])
        s = size[lib][1] / size[lib][0]
        c = [W[(W.kind == ctl) & W.locus.isin(loci)][f'{lib}|{x}'].sum() for x in ('IP', 'in')]
        r += [c[0] / c[1] * s]
    L = np.array(M.index[M.intronic & (M.len <= 300)])
    x = [tab('locus', L, lib, q).sum() for q in ('IP', 'in')]
    print(f'{lib:15s} loci {x[0] / x[1] * s:6.2f}   flank {r[0]:5.2f}   alu {r[1]:5.2f}')
print('\n== H/ACA bait over C/D bait of (locus enr / control enr); paired gene bootstrap')


def did(loci, ctl, h, c):
    g = M.gene[loci].where(M.gene[loci] != '', pd.Series(loci, index=loci)).values
    codes, _ = pd.factorize(g)
    n = codes.max() + 1
    w = rng.multinomial(n, np.full(n, 1 / n), size=B)
    ag = lambda v: w @ np.bincount(codes, weights=v, minlength=n)
    f = {}
    for p in (h, c):
        v = [ag(tab(k, loci, p, r).fillna(0).values) for k, r in (('locus', 'IP'), ('locus', 'in'), (ctl, 'IP'), (ctl, 'in'))]
        with np.errstate(all='ignore'):
            f[p] = v[0] / v[1] / (v[2] / v[3])
    q = f[h] / f[c]
    q = q[np.isfinite(q)]
    pt = np.prod([1]) * (ratio_ci(loci, ctl, h)[0] / ratio_ci(loci, ctl, c)[0])
    return pt, np.percentile(q, 2.5), np.percentile(q, 97.5)


for ctl, k in (('flank', 'nflank'), ('alu', 'nalu')):
    loci = np.array(M.index[M.intronic & (M.len <= 300) & (M[k] > 0)])
    for h in ('DKC1_75nt', 'GAR1_75nt'):
        print(ctl, h, '; '.join(f'{c[:-5]} {r[0]:.2f} ({r[1]:.2f}-{r[2]:.2f})' for c in ('FBL_75nt', 'NOP56_75nt', 'NOP58_75nt') for r in [did(loci, ctl, h, c)]))
