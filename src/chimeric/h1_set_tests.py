#!/usr/bin/env python3
"""H1 steps 3-5 on the locus set of step 2 (q_fold>1 < 0.05), and on an independent split.

The full set was chosen using all five 75-nt libraries, so all its contrasts are biased upward, DKC1's included.
The split selects loci with GAR1 against NOP56+NOP58 only and tests DKC1 against FBL, which it never saw
(the overdispersion is the one estimate shared). Rules fixed before running:
  3  every H/ACA-over-C/D contrast of (locus / control) has a lower bound > 1, flank and same-gene Alu
  4  every difference of the mature-5'-start share (H/ACA bait minus C/D bait) has a lower bound > 0
  5  a feature is positively associated with set membership (BH 5%) and, positively, with DKC1 reads given C/D reads
     and length (one-sided p<0.05); features failing step 5's positive control do not count
  (c) step 3 and (4 or 5) on the full set AND on the split (split: DKC1 vs FBL only; step 5 is the same test in the split)
"""
import contextlib
import io
import os
import runpy
import sys
import tempfile
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..')]
from box_fold_test import FEATS, partial                     # noqa: E402
from paths import proj                                       # noqa: E402
T = os.path.join(proj(), 'results', 'chimeric_trunc75')
D = f'{T}/context'
HA, CD = ['DKC1_75nt', 'GAR1_75nt'], ['FBL_75nt', 'NOP56_75nt', 'NOP58_75nt']
W5, MINR, B = 5, 5, 2000


def quiet(script, argv):
    old, sys.argv = sys.argv, [script] + argv
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            return runpy.run_path(os.path.join(HERE, script), run_name='h1')
    finally:
        sys.argv = old


def main():
    rng = np.random.default_rng(1)
    lm = pd.read_csv(f'{T}/locus_model.tsv', sep='\t').set_index('locus')
    L = quiet('locus_binding_model.py', ['--out', os.path.join(tempfile.mkdtemp(), 'x.tsv')])
    C = quiet('locus_context_report.py', [])
    full = np.array(lm.index[lm['q_fold>1'] < .05])
    rest = np.array(lm.index[lm['q_fold>1'] >= .05])
    ipc, inc = L['ipc'], L['inc']
    s3 = ['GAR1_75nt', 'NOP56_75nt', 'NOP58_75nt']
    pool = np.array([k for k in L['lc'].index[L['lc'] == 'AluACA']])
    n3 = sum(ipc[p].loc[pool] + inc[p].loc[pool] for p in s3).values
    pool = pool[n3 >= 10]
    _, p, _ = L['test'](['GAR1_75nt'], ['NOP56_75nt', 'NOP58_75nt'], pool, L['rho'])
    q = L['bh'](p[1])
    split, srest = pool[q < .05], pool[q >= .05]
    M = C['M']
    print(f'full set {len(full)} of {len(lm)} loci (step 2); split set {len(split)} of {len(pool)} testable with GAR1, NOP56 and NOP58 only; overlap {len(set(full) & set(split))}')
    for lab, s in (('full', full), ('full rest', rest), ('split', split), ('split rest', srest)):
        s = [x for x in s]
        print(f'  {lab:10s} {len(s):4d} loci; IP/input reads: ' + ', '.join(f'{l[:-5]} {int(ipc[l].loc[s].sum())}/{int(inc[l].loc[s].sum())}' for l in HA + CD))

    print('\n== step 3: H/ACA over C/D of (locus enr / control enr), gene bootstrap')
    ok3 = {}
    for lab, s, pairs in (('full', full, [(h, c) for h in HA for c in CD]), ('full rest', rest, [(h, c) for h in HA for c in CD]),
                          ('split', split, [('DKC1_75nt', 'FBL_75nt')]), ('split rest', srest, [('DKC1_75nt', 'FBL_75nt')])):
        lows = []
        for ctl, k in (('flank', 'nflank'), ('alu', 'nalu')):
            loci = np.array([x for x in s if x in M.index and M.intronic[x] and M.len[x] <= 300 and M[k][x] > 0])
            out = []
            for h, c in pairs:
                with np.errstate(all='ignore'):
                    pt, lo, hi = C['did'](loci, ctl, h, c)
                lows.append(lo)
                out.append(f'{h[:-5]} vs {c[:-5]} {pt:.2f} ({lo:.2f}-{hi:.2f})')
            print(f'  {lab:10s} {ctl:5s} {len(loci):3d} loci  ' + '; '.join(out))
        ok3[lab] = min(lows) > 1
    print('  pass: ' + ', '.join(f'{k} {v}' for k, v in ok3.items()))

    print("\n== step 4: share of reads starting within 5 nt of the annotated 5' end, NapRNAdb-backed loci with >= 5 reads")
    t = pd.read_csv(f'{D}/end_offsets.tsv.gz', sep='\t')
    t = t[t.id.str.contains('novel-ACA') & (t.role == 'IP')]

    def share(s, lib):
        x = t[t.id.isin(s) & (t.lib == lib)]
        n = x.groupby('id').size()
        n = n[n >= MINR]
        x = x[x.id.isin(n.index)]
        return (x.o5.abs() <= W5).groupby(x.id).mean().values
    bt = lambda v: rng.choice(v, (B, len(v))).mean(1)
    ok4 = {}
    for lab, s, pairs in (('full', full, [(h, c) for h in HA for c in CD]), ('full rest', rest, [(h, c) for h in HA for c in CD]),
                          ('split', split, [('DKC1_75nt', 'FBL_75nt')])):
        V = {l: share(s, l) for l in HA + CD}
        print(f'  {lab:10s} ' + ', '.join(f'{l[:-5]} {v.mean():.2f} [{len(v)}]' if len(v) else f'{l[:-5]} none' for l, v in V.items()))
        lows, out = [], []
        for h, c in pairs:
            if min(len(V[h]), len(V[c])) < 3:
                out.append(f'{h[:-5]} vs {c[:-5]} n/a')
                lows.append(-1)
                continue
            lo, hi = np.percentile(bt(V[h]) - bt(V[c]), [2.5, 97.5])
            lows.append(lo)
            out.append(f'{h[:-5]} vs {c[:-5]} {V[h].mean() - V[c].mean():+.3f} ({lo:+.3f},{hi:+.3f})')
        print('             ' + '; '.join(out))
        ok4[lab] = min(lows) > 0
    print('  pass: ' + ', '.join(f'{k} {v}' for k, v in ok4.items()))

    print('\n== step 5: features, NapRNAdb-backed loci; membership and DKC1 reads, partial Spearman')
    F = pd.read_csv(f'{D}/box_fold.tsv', sep='\t')
    F = F[F.kind == 'AluACA'].set_index('id')
    import re
    unin = re.findall(r'^\s+(\w+) .*UNINFORMATIVE', open(f'{T}/box_fold.txt').read(), re.M)
    ok5 = {}
    for lab, s, r, libs in (('full', full, rest, HA + CD), ('split', split, srest, s3)):
        ids = [x for x in [*s, *r] if x in F.index]
        x = F.loc[ids]
        y = np.isin(ids, s).astype(float)
        reads = sum(ipc[l].loc[ids] + inc[l].loc[ids] for l in libs).values
        cd = sum(ipc[c].loc[ids] + inc[c].loc[ids] for c in (CD if lab == 'full' else ['FBL_75nt'])).values
        d = ipc['DKC1_75nt'].loc[ids].values
        fs = [f for f in FEATS if x[f].nunique() > 1]
        R = {f: (partial(x[f].values, y, [np.log1p(reads), x.L.values], rng), partial(x[f].values, d, [np.log1p(cd), x.L.values], rng)) for f in fs}
        ps = np.array([R[f][0][1] for f in fs])
        o = np.argsort(ps)
        qv = np.empty(len(ps))
        qv[o] = np.minimum.accumulate((ps[o] * len(ps) / np.arange(1, len(ps) + 1))[::-1])[::-1]
        print(f'  {lab}: {int(y.sum())} in the set, {int((1 - y).sum())} not')
        hit = []
        for f, qq in zip(fs, qv):
            (a, pa, _), (b, _, pb) = R[f]
            good = qq < .05 and a > 0 and pb < .05 and b > 0 and f not in unin
            hit.append(good)
            print(f'    {f:5s} membership {a:+.2f} p={pa:.4f} q={qq:.3f} | DKC1 {b:+.2f} p1={pb:.4f}{"  (uninformative)" if f in unin else ""} -> {"PASS" if good else "no"}')
        ok5[lab] = any(hit)
    print('  pass: ' + ', '.join(f'{k} {v}' for k, v in ok5.items()))
    c = {k: ok3[k] and (ok4[k] or ok5[k]) for k in ('full', 'split')}
    print(f'\nrule (c): full set {c["full"]}, split {c["split"]} -> {"MET" if all(c.values()) else "NOT MET"}')


if __name__ == '__main__':
    main()
