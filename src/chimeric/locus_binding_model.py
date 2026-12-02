#!/usr/bin/env python3
"""Which loci do the H/ACA baits bind more than the C/D baits? (H1, step 2)

Per locus, IP | IP+input is beta-binomial in each 75-nt HEK293T library (results/chimeric_trunc75),
offset by the mapped-read sizes:  logit p = log(size_IP/size_input) + a_group.  Groups: H/ACA baits
(DKC1, GAR1) and C/D baits (FBL, NOP56, NOP58). Overdispersion rho is shared by all loci and
chosen so that the Pearson statistic equals its residual degrees of freedom. One-sided LRT of the
group difference (log fold b) against b <= log(F). BH over AluACA loci with >= --min-reads reads.
A locus with no input reads in a deep IP carries little information: p sits near its offset's limit.
"""
import argparse
import os
import re
import sys
import numpy as np
import pandas as pd
from scipy.special import gammaln
from scipy.stats import chi2
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..')]
from make_crossbait_report import load_coverage              # noqa: E402
from paths import find_input, proj                           # noqa: E402

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('--cov', default=os.path.join(proj(), 'results', 'chimeric_trunc75'))
ap.add_argument('--out', default=os.path.join(proj(), 'results', 'chimeric_trunc75', 'locus_model.tsv'))
ap.add_argument('--min-reads', type=int, default=10)
a = ap.parse_args()
ipc, inc, size = load_coverage(a.cov)
HA, CD = ['DKC1_75nt', 'GAR1_75nt'], ['FBL_75nt', 'NOP56_75nt', 'NOP58_75nt']
bed = pd.read_csv(find_input('guide_loci.hg19.bed'), sep='\t', header=None).drop_duplicates(subset=[0, 1, 2, 5])
bed = bed[bed[3].isin(ipc.index)].set_index(3)


def cls(n):
    if 'novel-ACA' in n or n.startswith('AluACA'):
        return 'AluACA'
    if re.match(r'(SNORA|ACA\d|SCARNA)', n):
        return 'H/ACA'
    return 'C/D' if re.match(r'(SNORD|snoU|U3|U8)', n) else None


lc = pd.Series({k: cls(k) for k in bed.index}).dropna()
G = np.arange(-9, 9.001, 0.03)                                # grid of group effects (natural log)


def grid_ll(x, n, off, rho):
    """log-likelihood (no constant) per locus, library and grid value: shape (loci, libs, grid)"""
    p = 1 / (1 + np.exp(-(G[None, :] + off[:, None])))        # libs x grid
    if rho < 1e-6:
        return x[:, :, None] * np.log(p) + (n - x)[:, :, None] * np.log1p(-p)
    s = (1 - rho) / rho
    A, Bb = p * s, (1 - p) * s
    X, N = x[:, :, None], n[:, :, None]
    return gammaln(X + A) + gammaln(N - X + Bb) - gammaln(N + s) + gammaln(s) - gammaln(A) - gammaln(Bb)


def data(libs, idx):
    x = np.stack([ipc[p].loc[idx].values for p in libs], 1).astype(float)
    y = np.stack([inc[p].loc[idx].values for p in libs], 1).astype(float)
    return x, x + y, np.array([np.log(size[p][0] / size[p][1]) for p in libs])


def pearson(rho, libs, groups, idx):
    """Pearson X2 and its df, with per-group MLEs."""
    x, n, off = data(libs, idx)
    X2 = df = 0.0
    for g in groups:
        j = [libs.index(p) for p in g]
        k = grid_ll(x[:, j], n[:, j], off[j], rho).sum(1).argmax(1)
        p = 1 / (1 + np.exp(-(G[k][:, None] + off[j][None, :])))
        var = n[:, j] * p * (1 - p) * (1 + (n[:, j] - 1) * rho)
        ok = (n[:, j] > 0) & (p > 1e-3) & (p < 1 - 1e-3)
        X2 += (((x[:, j] - n[:, j] * p) ** 2 / np.where(var > 0, var, 1)) * ok).sum()
        df += np.maximum(ok.sum(1) - 1, 0).sum()
    return X2, df


def fit_rho(libs, groups, idx):
    lo, hi = 1e-6, 0.9
    for _ in range(25):
        m = np.sqrt(lo * hi)
        X2, df = pearson(m, libs, groups, idx)
        lo, hi = (m, hi) if X2 > df else (lo, m)
    return np.sqrt(lo * hi)


def test(g1, g2, idx, rho, folds=(1, 2, 4)):
    libs = g1 + g2
    x, n, off = data(libs, idx)
    L = grid_ll(x, n, off, rho)
    l1, l2 = L[:, :len(g1)].sum(1), L[:, len(g1):].sum(1)
    b = G[l1.argmax(1)] - G[l2.argmax(1)]
    alt = l1.max(1) + l2.max(1)
    out = {}
    for F in folds:
        k = int(round(np.log(F) / 0.03))
        z = l1[:, k:] + l2[:, :l2.shape[1] - k] if k else l1 + l2
        lr = np.maximum(2 * (alt - z.max(1)), 0)
        out[F] = np.where(b > np.log(F), 0.5 * chi2.sf(lr, 1), 1 - 0.5 * chi2.sf(lr, 1))
    return b, out, n.sum(1)


def bh(p):
    o = np.argsort(p)
    q = np.empty(len(p))
    q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    return np.minimum(q, 1)


allidx = lc.index
n5 = sum(ipc[p].loc[allidx] + inc[p].loc[allidx] for p in HA + CD)
use = n5 >= a.min_reads
print('loci with >=%d reads over the five libraries:' % a.min_reads, lc[use].value_counts().to_dict(), 'of', lc.value_counts().to_dict())
alu = np.array(lc.index[(lc == 'AluACA') & use])
rho = fit_rho(HA + CD, (HA, CD), alu)
print('overdispersion rho (AluACA loci, two groups): %.4f' % rho)
for lab in ('AluACA', 'H/ACA', 'C/D'):
    idx = np.array(lc.index[(lc == lab) & use])
    b, p, n = test(HA, CD, idx, rho)
    print(f'{lab:7s} {len(idx):4d} loci: median log2 fold {np.median(b) / np.log(2):5.2f}; ' +
          '; '.join(f'fold>{F}: {int((bh(v) < .05).sum())} at 5% FDR' for F, v in p.items()))
idx = alu
b, p, n = test(HA, CD, idx, rho)
res = pd.DataFrame({'locus': idx, 'reads': n.astype(int), 'log2fold': b / np.log(2), **{f'q_fold>{F}': bh(v) for F, v in p.items()}})
for q in HA + CD:
    res[q + '_IP'] = ipc[q].loc[idx].values.astype(int)
    res[q + '_in'] = inc[q].loc[idx].values.astype(int)
for h in HA:                                                   # each H/ACA bait alone against the C/D baits
    bb, pp, _ = test([h], CD, idx, rho)
    res['q1_' + h], res['lf_' + h] = bh(pp[1]), bb / np.log(2)
res.sort_values('q_fold>1').to_csv(a.out, sep='\t', index=False)
sig = res['q_fold>1'] < .05
print('\nfold>1 loci: %d; of these q<0.05 alone in DKC1 %d, in GAR1 %d, in both %d' % (
    sig.sum(), (sig & (res['q1_DKC1_75nt'] < .05)).sum(), (sig & (res['q1_GAR1_75nt'] < .05)).sum(),
    (sig & (res['q1_DKC1_75nt'] < .05) & (res['q1_GAR1_75nt'] < .05)).sum()))
print('loci with any DKC1 input read: %d of %d tested' % ((res['DKC1_75nt_in'] > 0).sum(), len(res)))
print('\nempirical null, splits inside the C/D baits (2 v 1), same rho, AluACA loci: share p<0.05, BH discoveries (fold>1)')
for k in range(3):
    one, two = [CD[k]], [c for c in CD if c != CD[k]]
    for g1, g2 in ((one, two), (two, one)):
        m = sum(ipc[c].loc[idx] + inc[c].loc[idx] for c in CD).values >= a.min_reads
        bb, pp, _ = test(g1, g2, idx[m], rho)
        print(f'  {"+".join(g1):22s} v {"+".join(g2):22s} n={m.sum()}  p<0.05 {(pp[1] < .05).mean():.3f}  BH {int((bh(pp[1]) < .05).sum())}')
# rho fitted inside the C/D baits only, for comparison
m = sum(ipc[c].loc[idx] + inc[c].loc[idx] for c in CD).values >= a.min_reads
print('rho inside C/D baits only: %.4f' % fit_rho(CD, (CD,), idx[m]))
for r in (rho / 3, rho * 3):
    bb, pp, _ = test(HA, CD, idx, r)
    print(f'sensitivity rho={r:.4f}: ' + '; '.join(f'fold>{F}: {int((bh(v) < .05).sum())}' for F, v in pp.items()))
