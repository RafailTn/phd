#!/usr/bin/env python3
"""Do H/ACA box and fold features predict which AluACA loci GAR1 and DKC1 bind? (H1, step 5)

Rules fixed before any association was computed.
Loci: NapRNAdb-backed AluACAs with >= MINBG background reads (inputs of all five 75-nt libraries plus the
C/D IPs, any start). Response: reads starting within 5 nt of the annotated 5' end (IP).
Features (transcript sequence from hg19 at the annotated interval):
  aca      ACA box 3 nt from the 3' end (+-1)            hbox     an ANANNA with >= 30 nt on both sides
  hh       best hairpin-hinge-hairpin energy per nt, MINUS sign so larger = more H/ACA-like
  gap      MFE minus best hairpin-hinge-hairpin energy (<= 0; 0 = nothing lost; no box = the whole MFE, i.e. worst)
  z        hh versus 50 dinucleotide shuffles (same length; ANANNA searched again in each shuffle)
Sequences with no valid ANANNA get energy 0 for hh, so absence counts as worst. The catalogue may itself require a box, see
the range check. Association: partial Spearman given log background and length; permutation p of the
residual ranks (10,000), two-sided in GAR1, one-sided in the H/ACA direction (positive) in the others.
Pass: BH q<0.05 in GAR1 with positive sign, p<0.05 in DKC1, p>=0.05 in FBL, NOP56 and NOP58; and canonical H/ACA
snoRNAs must beat C/D snoRNAs and control Alus on that feature (AUC > 0.65 each), else uninformative.
"""
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.stats import rankdata
import RNA
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..')]
from paths import find_input, proj                           # noqa: E402
D = os.path.join(proj(), 'results', 'chimeric_trunc75', 'context')
MINBG, NSH, NPERM = 3, 50, 10000
FEATS = ['aca', 'hbox', 'hh', 'gap', 'z']
BOX = re.compile('(?=A.A..A)')


def hh_energy(s):
    """best E(5' part) + E(3' part) over ANANNA boxes; None if no box. 3' part excludes the last 6 nt."""
    best = None
    for m in BOX.finditer(s):
        i = m.start()
        if i < 30 or len(s) - i - 6 - 6 < 30:
            continue
        e = RNA.fold(s[:i])[1] + RNA.fold(s[i + 6:-6])[1]
        best = e if best is None else min(best, e)
    return best


def dishuffle(s, rng):
    """Altschul-Erickson dinucleotide shuffle"""
    nt = sorted(set(s))
    for _ in range(50):
        edges = {c: [s[k + 1] for k in range(len(s) - 1) if s[k] == c] for c in nt}
        last = {}
        for c in nt:
            if c != s[-1] and edges[c]:
                last[c] = edges[c][rng.integers(len(edges[c]))]
        ok = True
        for c in last:
            x, seen = c, set()
            while x != s[-1]:
                if x in seen or x not in last:
                    ok = False
                    break
                seen.add(x)
                x = last[x]
            if not ok:
                break
        if ok:
            break
    else:
        return s
    for c in nt:
        l = edges[c]
        if c in last:
            l.remove(last[c])
        rng.shuffle(l)
        if c in last:
            l.append(last[c])
    out, x = [s[0]], s[0]
    while edges[x]:
        x = edges[x].pop(0)
        out.append(x)
    return ''.join(out)


def feats(job):
    i, s = job
    rng = np.random.default_rng(i)
    e, mfe = hh_energy(s), RNA.fold(s)[1]
    aca = float(any(s[len(s) - 6 + d:len(s) - 3 + d] == 'ACA' for d in (-1, 0, 1)))
    if e is None:
        return i, aca, 0.0, 0.0, mfe, 0.0, mfe      # energy 0: gap is the whole MFE, the worst value
    sh = [hh_energy(dishuffle(s, rng)) for _ in range(NSH)]
    sh = np.array([0.0 if v is None else v for v in sh])
    return i, aca, 1.0, -e / len(s), mfe - e, float((sh.mean() - e) / max(sh.std(), .5)), mfe


def rc(s):
    return s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))


def auc(a, b):
    r = rankdata(np.r_[a, b])
    return (r[:len(a)].sum() - len(a) * (len(a) + 1) / 2) / (len(a) * len(b))


def resid(y, Z):
    return y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0]


def partial(f, y, cov, rng, n=NPERM):
    Z = np.column_stack([np.ones(len(f))] + [rankdata(c) for c in cov])
    a, b = resid(rankdata(f), Z), resid(rankdata(y), Z)
    r = np.corrcoef(a, b)[0, 1]
    a, b = (a - a.mean()) / a.std(), (b - b.mean()) / b.std()
    null = np.array([a[rng.permutation(len(a))] @ b / len(a) for _ in range(n)])
    return r, ((np.abs(null) >= abs(r)).sum() + 1) / (n + 1), ((null >= r).sum() + 1) / (n + 1)


def main():
    import pysam
    w = pd.read_csv(f'{D}/end_windows.tsv', sep='\t')
    fa = pysam.FastaFile(os.path.join(proj(), 'ref', 'chimeric', 'hg19_main.fa'))
    rng = np.random.default_rng(1)
    nap = w[(w.kind == 'AluACA') & w.id.str.contains('novel-ACA')]
    ctl = w[(w.kind == 'ctlAlu') & w.parent.isin(nap.id)].groupby('parent').head(1)     # one control Alu per locus
    sel = pd.concat([nap, ctl, w[w.kind == 'H/ACA'], w[w.kind == 'C/D']])
    sel = sel[(sel.e - sel.s).between(60, 300)].drop_duplicates('id').reset_index(drop=True)
    sel['seq'] = [(rc if r.strand == '-' else str)(fa.fetch(r.c, r.s, r.e).upper()) for r in sel.itertuples()]
    sel = sel[~sel.seq.str.contains('N')].reset_index(drop=True)
    with ProcessPoolExecutor(10) as ex:
        F = pd.DataFrame(ex.map(feats, zip(sel.index, sel.seq), chunksize=20), columns=['i'] + FEATS + ['mfe']).set_index('i')
    sel = sel.join(F)
    sel['L'] = sel.e - sel.s
    t = pd.read_csv(f'{D}/end_offsets.tsv.gz', sep='\t')
    t = t[t.lib.str.endswith('_75nt')]
    ms = t[(t.role == 'IP') & t.o5.abs().le(5)].groupby(['id', 'lib']).size().unstack(fill_value=0)
    bg = t[(t.role == 'in') | t.lib.isin(['FBL_75nt', 'NOP56_75nt', 'NOP58_75nt'])].groupby('id').size()
    sel['bg'] = sel.id.map(bg).fillna(0)
    for l in ('DKC1_75nt', 'GAR1_75nt', 'FBL_75nt', 'NOP56_75nt', 'NOP58_75nt'):
        sel[l] = sel.id.map(ms[l]).fillna(0)
    sel.drop(columns='seq').to_csv(f'{D}/box_fold.tsv', sep='\t', index=False)

    print('== positive control: mean feature by class, and AUC of canonical H/ACA against each')
    cl = {k: sel[sel.kind == k] for k in ('H/ACA', 'C/D', 'ctlAlu', 'AluACA')}
    print('  n: ' + ', '.join(f'{k} {len(v)} (median length {v.L.median():.0f})' for k, v in cl.items()))
    ok = {}
    for f in FEATS:
        au = {k: auc(cl['H/ACA'][f], cl[k][f]) for k in ('C/D', 'ctlAlu', 'AluACA')}
        ok[f] = au['C/D'] > .65 and au['ctlAlu'] > .65
        print(f'  {f:5s} ' + ' '.join(f'{k} {v[f].mean():7.3f}' for k, v in cl.items()) + '  AUC vs ' +
              ', '.join(f'{k} {v:.2f}' for k, v in au.items()) + ('' if ok[f] else '   UNINFORMATIVE'))
    print('  AluACA versus control Alu AUC: ' + ', '.join(f'{f} {auc(cl["AluACA"][f], cl["ctlAlu"][f]):.2f}' for f in FEATS))

    print(f'\n== association with mature-start reads, AluACA (background >= {MINBG}), partial Spearman | log bg, length')
    for lab, k in (('AluACA', cl['AluACA']), ('H/ACA snoRNA', cl['H/ACA']), ('control Alu', cl['ctlAlu'])):
        x = k[k.bg >= MINBG]
        cov = [np.log1p(x.bg.values), x.L.values]
        libs = ['GAR1_75nt', 'DKC1_75nt', 'FBL_75nt', 'NOP56_75nt', 'NOP58_75nt']
        res = {(f, l): partial(x[f].values, x[l].values, cov, rng) if x[f].nunique() > 1 and x[l].nunique() > 1 else (np.nan,) * 3
               for f in FEATS for l in libs}
        ps = np.array([res[f, 'GAR1_75nt'][1] for f in FEATS])
        ok_p = np.flatnonzero(~np.isnan(ps))                          # constant features have no p
        o = ok_p[np.argsort(ps[ok_p])]
        q = np.full(len(ps), np.nan)
        q[o] = np.minimum.accumulate((ps[o] * len(o) / np.arange(1, len(o) + 1))[::-1])[::-1]
        print(f'  {lab}: {len(x)} loci; with any GAR1 mature-start read {(x.GAR1_75nt > 0).sum()}, DKC1 {(x.DKC1_75nt > 0).sum()}, FBL {(x.FBL_75nt > 0).sum()}')
        for f, qq in zip(FEATS, q):
            line = ' | '.join(f'{l[:-5]} {res[f, l][0]:+.2f} p={res[f, l][1 if l.startswith("GAR1") else 2]:.4f}' for l in libs)
            g, d, others = res[f, 'GAR1_75nt'], res[f, 'DKC1_75nt'], [res[f, l][2] for l in libs[2:]]
            v = 'PASS' if ok[f] and qq < .05 and g[0] > 0 and d[2] < .05 and min(others) >= .05 else 'no'
            print(f'    {f:5s} {line} | GAR1 q={qq:.3f} -> {v if lab == "AluACA" else "-"}')
    x = cl['AluACA']
    x = x[x.bg >= MINBG]
    n = len(x)
    print(f'\n== range and power (AluACA, {n} loci): partial r detectable at 80% power, two-sided 5%: {np.tanh((1.96 + .84) / np.sqrt(n - 5)):.2f}')
    print('  SD, AluACA / H/ACA snoRNA: ' + ', '.join(f'{f} {x[f].std():.3f}/{cl["H/ACA"][f].std():.3f}' for f in FEATS))
    print('  share of AluACA / H/ACA with a hairpin-hinge-hairpin box: ' + f'{x.hbox.mean():.2f} / {cl["H/ACA"].hbox.mean():.2f}')
    for f in FEATS:
        if x[f].nunique() > 1:
            rr = partial(x[f].values, x.GAR1_75nt.values, [np.log1p(x.bg.values), x.L.values], rng, 10)[0]
            lo, hi = np.tanh(np.arctanh(rr) + np.array([-1.96, 1.96]) / np.sqrt(n - 5))
            print(f'  {f:5s} GAR1 partial r {rr:+.2f} ({lo:+.2f},{hi:+.2f})')
    y = x[x.hbox == 1]
    print(f'\n== loci with a box only ({len(y)}): GAR1 and DKC1')
    for f in ('hh', 'gap', 'z'):
        a_ = [partial(y[f].values, y[l].values, [np.log1p(y.bg.values), y.L.values], rng) for l in ('GAR1_75nt', 'DKC1_75nt', 'FBL_75nt')]
        print(f'  {f:5s} GAR1 {a_[0][0]:+.2f} p2={a_[0][1]:.3f} | DKC1 {a_[1][0]:+.2f} p1={a_[1][2]:.3f} | FBL {a_[2][0]:+.2f} p1={a_[2][2]:.3f}')
    lm = pd.read_csv(os.path.join(D, '..', 'locus_model.tsv'), sep='\t').set_index('locus')
    z = cl['AluACA'][cl['AluACA'].id.isin(lm.index)].copy()
    z['lf'], z['qq'] = z.id.map(lm.log2fold), z.id.map(lm['q_fold>1'])
    z['bg2'] = z.id.map(lm.reads)
    print(f'\n== post hoc: step 2 log2 fold (H/ACA over C/D baits), {len(z)} loci ({(z.qq < .05).sum()} significant)')
    for f in FEATS:
        if z[f].nunique() > 1:
            a_ = partial(z[f].values, z.lf.values, [np.log1p(z.bg2.values), z.L.values], rng)
            print(f'  {f:5s} partial r {a_[0]:+.2f} p2={a_[1]:.3f}')
    print(f'\n== GAR1-defined (>= 5 mature-start reads) versus other expressed loci')
    b, u = x[x.GAR1_75nt >= 5], x[x.GAR1_75nt < 5]
    print(f'  {len(b)} bound, {len(u)} other; background median {b.bg.median():.0f} / {u.bg.median():.0f}; length {b.L.median():.0f} / {u.L.median():.0f}')
    for f in FEATS:
        print(f'  {f:5s} mean {b[f].mean():.3f} / {u[f].mean():.3f}; AUC {auc(b[f], u[f]):.2f}')
    print('  loci < 100 nt (cannot hold two hairpins): ' + f'{(b.L < 100).mean():.2f} of bound, {(u.L < 100).mean():.2f} of other')


if __name__ == '__main__':
    main()
