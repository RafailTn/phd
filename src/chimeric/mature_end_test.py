#!/usr/bin/env python3
"""Do reads start and end at the annotated ends of AluACAs? (H1, step 4)

Non-chimeric reads: unique, same strand, unspliced, UMI-deduplicated, >= 10 nt on the locus. Offsets are
in transcript direction from the annotated 5' end (read starts) and 3' end (read ends). Read ends are only
real where the read reached the adapter, so the 3' test uses the 150-nt libraries. See the docstring of
mature_end_report for the statistics. Writes one offset table; mature_end_test.py --report prints.
"""
import bisect
import os
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..')]
from locus_context_control import LIBS                        # noqa: E402
from paths import find_input, proj                            # noqa: E402
D = os.path.join(proj(), 'results', 'chimeric_trunc75', 'context')
W5 = 5


def windows():
    """intervals to profile: catalogue AluACA / H/ACA / C/D loci, and same-gene Alu control windows"""
    bed = pd.read_csv(find_input('guide_loci.hg19.bed'), sep='\t', header=None).drop_duplicates(subset=[0, 1, 2, 5])
    rows = []
    for c, s, e, nm, _, st in bed[[0, 1, 2, 3, 4, 5]].itertuples(index=False):
        if 'novel-ACA' in nm or nm.startswith('AluACA'):
            k = 'AluACA'
        elif nm.startswith(('SNORA', 'SCARNA')) or nm.startswith('ACA'):
            k = 'H/ACA'
        elif nm.startswith(('SNORD', 'snoU', 'U3', 'U8')):
            k = 'C/D'
        else:
            continue
        rows.append((c, s, e, nm, st, k, nm))
    w = pd.read_csv(f'{D}/windows.tsv', sep='\t')
    for r in w[w.kind == 'alu'].itertuples():
        rows.append((r.c, r.s, r.e, r.wid, r.strand, 'ctlAlu', r.locus))
    return pd.DataFrame(rows, columns='c s e id strand kind parent'.split())


def count(job):
    import pysam
    key, bam, idx = job
    out, seen = [], set()
    with pysam.AlignmentFile(bam, 'rb', check_sq=False) as fh:
        for a in fh:
            if a.is_unmapped or a.is_secondary or a.is_supplementary or a.get_tag('NH') != 1 or a.reference_name not in idx:
                continue
            if any(op == 3 for op, _ in a.cigartuples):
                continue
            rows, starts = idx[a.reference_name]
            st = '-' if a.is_reverse else '+'
            s, e = a.reference_start, a.reference_end
            umi = a.query_name.rsplit('_', 1)[-1]
            for r in reversed(rows[:bisect.bisect_left(starts, e)]):
                if r[0] + 3000 < s:
                    break
                if r[3] != st or min(r[1], e) - max(r[0], s) < 10:
                    continue
                k = (umi, s, e, r[2])
                if k in seen:
                    continue
                seen.add(k)
                if st == '+':
                    o5, o3 = s - r[0], e - r[1]
                else:
                    o5, o3 = r[1] - e, r[0] - s
                out.append((r[2], o5, o3))
    return key, out


def main():
    w = windows()
    w.to_csv(f'{D}/end_windows.tsv', sep='\t', index=False)
    idx = {}
    for c, g in w.groupby('c'):
        rows = sorted((int(r.s), int(r.e), r.id, r.strand) for r in g.itertuples())
        idx[c] = (rows, [r[0] for r in rows])
    jobs = [((l, role), os.path.join(d, l, 'arm3_hg19_merged', srr, f'{srr}.genome.map', 'Aligned.out.bam'), idx)
            for l, (d, ip, inp) in LIBS.items() for role, srr in (('IP', ip), ('in', inp))]
    parts = []
    with ProcessPoolExecutor(9) as px:
        for (l, role), o in px.map(count, jobs):
            t = pd.DataFrame(o, columns=['id', 'o5', 'o3'])
            t['lib'], t['role'] = l, role
            parts.append(t)
            print('  ', l, role, len(t), flush=True)
    pd.concat(parts).to_csv(f'{D}/end_offsets.tsv.gz', sep='\t', index=False)


def report(MINR=5, B=2000):
    """share of reads whose start (5') or end (3') lies within W5 nt of the annotated end.

    Per locus with >= MINR reads; mean over loci. Null: the mean over shifted windows of the same width,
    15-100 nt off the end on either side. Intervals resample loci."""
    w = pd.read_csv(f'{D}/end_windows.tsv', sep='\t').set_index('id')
    t = pd.read_csv(f'{D}/end_offsets.tsv.gz', sep='\t')
    t['kind'] = t.id.map(w.kind)
    t['L'] = t.id.map(w.e - w.s)
    t['parent'] = t.id.map(w.parent)
    rng = np.random.default_rng(1)
    shifts = np.r_[np.arange(-100, -14, 5), np.arange(15, 101, 5)]

    def stat(x, col):
        g = x.groupby('parent')[col]
        n = g.size()
        n = n[n >= MINR]
        x = x[x.parent.isin(n.index)]
        hit = lambda c: (x[col].sub(c).abs() <= W5).groupby(x.parent).mean().reindex(n.index).values
        obs = hit(0)
        null = np.mean([hit(c) for c in shifts], 0)
        return obs, null, int(n.sum())

    def boot(v):
        if len(v) < 3:
            return np.full(B, np.nan)
        return rng.choice(v, (B, len(v))).mean(1)
    cache = {}

    def get(kind, lib, role, col, jady_ok):
        k = (kind, lib, role, col)
        if k not in cache:
            x = t[(t.kind == kind) & (t.lib == lib) & (t.role == role)]
            if kind == 'AluACA' and not jady_ok:
                x = x[x.id.str.contains('novel-ACA')]
            if kind == 'ctlAlu' and not jady_ok:
                x = x[x.parent.str.contains('novel-ACA')]
            cache[k] = stat(x, col) if len(x) else (np.array([]), np.array([]), 0)
        return cache[k]
    l75 = ['DKC1_75nt', 'GAR1_75nt', 'FBL_75nt', 'NOP56_75nt', 'NOP58_75nt']
    l150 = ['DKC1_150nt', 'GAR1_150nt', 'FBL_HepG2_rep1', 'FBL_HepG2_rep2']
    ci = lambda v: np.nanpercentile(v, [2.5, 97.5])
    for col, libs, jady, lab in (('o5', l75, False, "5' starts, 75 nt, NapRNAdb-backed loci"), ('o5', l150, False, "5' starts, 150 nt, NapRNAdb-backed loci"),
                                 ('o3', l150, True, "3' ends, 150 nt, all loci")):
        print(f'\n== {lab}: mean share within {W5} nt of the annotated end (loci with >= {MINR} reads); shifted null')
        for kind in ('AluACA', 'ctlAlu', 'H/ACA', 'C/D'):
            for lib in libs:
                o = []
                for role in ('IP', 'in'):
                    ob, nu, n = get(kind, lib, role, col, jady)
                    if len(ob) < 3:
                        o.append(f'{role}: {len(ob)} loci'.ljust(52))
                        continue
                    lo, hi = ci(boot(ob))
                    o.append(f'{role}: {ob.mean():.3f} ({lo:.3f}-{hi:.3f}) null {nu.mean():.3f} [{len(ob)} loci, {n} reads]'.ljust(62))
                print(f'  {kind:7s} {lib:15s} ' + ' | '.join(o))
        if col == 'o5' and libs is l75:
            print('  AluACA differences (independent bootstrap):')
            for h in ('DKC1_75nt', 'GAR1_75nt'):
                a = boot(get('AluACA', h, 'IP', col, jady)[0])
                r = [f'vs {c[:-5]} {(get("AluACA", h, "IP", col, jady)[0].mean() - get("AluACA", c, "IP", col, jady)[0].mean()):+.3f} ({ci(a - boot(get("AluACA", c, "IP", col, jady)[0]))[0]:+.3f},{ci(a - boot(get("AluACA", c, "IP", col, jady)[0]))[1]:+.3f})'
                     for c in l75[2:]]
                i = get('AluACA', h, 'in', col, jady)[0]
                r.append(f'vs own input {len(i)} loci ' + (f'{get("AluACA", h, "IP", col, jady)[0].mean() - i.mean():+.3f} ({ci(a - boot(i))[0]:+.3f},{ci(a - boot(i))[1]:+.3f})' if len(i) >= 3 else 'n/a'))
                print('   ', h, '; '.join(r))


if __name__ == '__main__':
    if not os.path.exists(f'{D}/end_offsets.tsv.gz') or '--force' in sys.argv:
        main()
    report()
