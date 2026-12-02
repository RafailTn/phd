#!/usr/bin/env python3
"""AluACA binding against stable non-H/ACA, non-C/D RNAs (H1, the background check after step 3).

Families counted in the masking BAM (primary alignments, same strand, UMI-deduplicated, any family
member; functional genes only, so that Alu-like 7SL pseudogenes are out). Yardstick per library = the
geometric mean over families of IP/input per M mapped. Families need >= --min-input input reads in
every 75-nt library's input. Statistic: AluACA enrichment / yardstick; contrast: H/ACA bait / C/D bait.
AluACA counts are the unique same-strand locus counts of locus_context_control.py. Intervals resample
host genes (numerator) and families (yardstick). Fixed before the result was seen.
"""
import bisect
import gzip
import os
import re
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..')]
from locus_context_control import LIBS                        # noqa: E402
from make_crossbait_report import load_coverage               # noqa: E402
from paths import find_input, proj                            # noqa: E402

D = os.path.join(proj(), 'results', 'chimeric_trunc75', 'context')
MIN_INPUT = 20
FAM = [('7SK', r'RN7SK$'), ('7SL', r'RN7SL[123]$'), ('U1', r'RNU1-\d+$'), ('U2', r'RNU2-\d+$'), ('U4', r'RNU4-\d+$'),
       ('U5', r'RNU5[A-F]-\d+$'), ('U6', r'RNU6-\d+$'), ('U11', r'RNU11$'), ('U12', r'RNU12$'), ('U4atac', r'RNU4ATAC$'),
       ('U6atac', r'RNU6ATAC$'), ('U7', r'RNU7-1$'), ('Y1', r'RNY1$'), ('Y3', r'RNY3$'), ('Y4', r'RNY4$'), ('Y5', r'RNY5$'),
       ('vault', r'VTRNA'), ('RMRP', r'RMRP$'), ('RPPH1', r'RPPH1$')]


def build():
    rows = defaultdict(list)
    ex = defaultdict(list)
    f = find_input('gencode.v47lift37.annotation.gtf')
    for line in (gzip.open(f, 'rt') if f.endswith('.gz') else open(f)):
        if line[0] == '#':
            continue
        F = line.rstrip('\n').split('\t')
        if F[2] == 'exon' and 'gene_type "protein_coding"' in F[8] and 'transcript_type "protein_coding"' in F[8]:
            ex[(F[0], F[6])].append((int(F[3]) - 1, int(F[4])))
        if F[2] != 'gene':
            continue
        nm = re.search(r'gene_name "([^"]*)"', F[8]).group(1)
        for fam, rx in FAM:
            if re.match(rx, nm):
                rows[(F[0], F[6])].append((int(F[3]) - 1, int(F[4]), fam))
    for line in open(find_input('rmsk.hg19.bed')):
        F = line.rstrip('\n').split('\t')
        if re.search(r'\|tRNA\|tRNA$|\|tRNA\|', F[3]) and 'SINE' not in F[3]:
            rows[(F[0], F[5])].append((int(F[1]), int(F[2]), 'tRNA'))
    for k in rows:
        rows[k].sort()
    M = {}
    for k, v in ex.items():
        m = []
        for s, e in sorted(v):
            if m and s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        M[k] = ([x[0] for x in m], [x[1] for x in m])
    return dict(rows), M


def count(job):
    import pysam
    key, bam, rows, ex = job
    c, seen = Counter(), set()
    starts = {k: [r[0] for r in v] for k, v in rows.items()}
    with pysam.AlignmentFile(bam, 'rb', check_sq=False) as fh:
        for a in fh:
            if a.is_unmapped or a.is_secondary or a.is_supplementary:
                continue
            st = '-' if a.is_reverse else '+'
            k = (a.reference_name, st)
            b = a.get_blocks()
            fam = None
            if k in rows:
                i = bisect.bisect_left(starts[k], b[-1][1])
                for s, e, f in reversed(rows[k][max(0, i - 6):i]):
                    if e - s < 5000 and sum(max(0, min(e, y) - max(s, x)) for x, y in b) >= 15:
                        fam = f
                        break
            if fam is None and k in ex:
                i = bisect.bisect_right(ex[k][0], b[0][0]) - 1
                if i >= 0 and ex[k][1][i] >= b[0][0] + 15:
                    fam = 'mRNA exon'
            if fam is None:
                continue
            d = (a.query_name.rsplit('_', 1)[-1], a.reference_name, a.reference_start, st)
            if d in seen:
                continue
            seen.add(d)
            c[fam] += 1
    return key, dict(c)


def main():
    rows, ex = build()
    jobs = []
    for lib, (d, ip, inp) in LIBS.items():
        for role, srr in (('IP', ip), ('in', inp)):
            jobs.append(((lib, role), os.path.join(d, lib, 'arm3_hg19_merged', srr, f'{srr}.genome.map', 'Aligned.out.bam'), rows, ex))
    with ProcessPoolExecutor(9) as px:
        C = dict(px.map(count, jobs))
    t = pd.DataFrame({f'{l}|{r}': C[(l, r)] for l, r in C}).fillna(0).astype(int)
    t.to_csv(os.path.join(D, 'stable_counts.tsv'), sep='\t')


def report():
    t = pd.read_csv(os.path.join(D, 'stable_counts.tsv'), sep='\t', index_col=0)
    W = pd.read_csv(f'{D}/window_counts.tsv.gz', sep='\t')
    M = pd.read_csv(f'{D}/loci.tsv', sep='\t').set_index('locus')
    _, _, size = load_coverage(os.path.join(proj(), 'results', 'chimeric_trunc75', 'blocks'))
    libs = list(LIBS)
    l75 = [l for l in libs if '75' in l]
    fam = [f for f in t.index if f != 'mRNA exon' and (t.loc[f, [f'{l}|in' for l in l75]] >= MIN_INPUT).all()]
    print('families passing the input floor:', fam, '; excluded:', [f for f in t.index if f not in fam and f != 'mRNA exon'])
    s = {l: size[l][1] / size[l][0] for l in libs}
    print('\nIP/input per M mapped (counts IP/in for the families)')
    print('family        ' + ' '.join(f'{l[:13]:>15s}' for l in libs))
    for f in fam + ['mRNA exon']:
        print(f'{f:12s}  ' + ' '.join(f'{(t.loc[f, l + "|IP"] / max(t.loc[f, l + "|in"], 1) * s[l]):15.2f}' for l in libs) +
              '   in: ' + ' '.join(str(t.loc[f, l + '|in']) for l in l75))
    E = {l: np.log([t.loc[f, l + '|IP'] / t.loc[f, l + '|in'] * s[l] for f in fam]) for l in libs}
    print('geomean      ' + ' '.join(f'{np.exp(E[l].mean()):15.2f}' for l in libs))
    loci = np.array(M.index[M.intronic & (M.len <= 300)])
    lw = W[W.kind == 'locus'].set_index('locus').loc[loci]
    codes, _ = pd.factorize(M.gene[loci].values)
    n, nf = codes.max() + 1, len(fam)
    rng = np.random.default_rng(1)
    B = 2000
    wg = rng.multinomial(n, np.full(n, 1 / n), size=B)
    wf = rng.integers(0, nf, size=(B, nf))
    ag = lambda v: wg @ np.bincount(codes, weights=v, minlength=n)
    alu, yard, pt = {}, {}, {}
    for l in libs:
        x, y = lw[l + '|IP'].values, lw[l + '|in'].values
        alu[l] = ag(x) / ag(y) * s[l]
        yard[l] = np.exp(E[l][wf].mean(1))
        pt[l] = (x.sum() / y.sum() * s[l], np.exp(E[l].mean()))
    ci = lambda v: np.percentile(v[np.isfinite(v)], [2.5, 97.5])
    print('\nAluACA loci enrichment / yardstick')
    for l in libs:
        lo, hi = ci(alu[l] / yard[l])
        print(f'{l:15s} loci {pt[l][0]:6.2f}  yardstick {pt[l][1]:5.2f}   ratio {pt[l][0] / pt[l][1]:6.2f} ({lo:.2f}-{hi:.2f})')
    print('\nH/ACA bait over C/D bait of that ratio')
    for h in ('DKC1_75nt', 'GAR1_75nt'):
        o = []
        for c in ('FBL_75nt', 'NOP56_75nt', 'NOP58_75nt'):
            q = (alu[h] / yard[h]) / (alu[c] / yard[c])
            lo, hi = ci(q)
            o.append(f'{c[:-5]} {pt[h][0] / pt[h][1] / (pt[c][0] / pt[c][1]):.2f} ({lo:.2f}-{hi:.2f})')
        print(f'{h:11s} ' + '; '.join(o))
    ex = {l: t.loc['mRNA exon', l + '|IP'] / t.loc['mRNA exon', l + '|in'] * s[l] for l in libs}
    print('\nsame contrast with mRNA exons as yardstick (no family resampling)')
    for h in ('DKC1_75nt', 'GAR1_75nt'):
        print(h, '; '.join(f'{c[:-5]} {pt[h][0] / ex[h] / (pt[c][0] / ex[c]):.2f}' for c in ('FBL_75nt', 'NOP56_75nt', 'NOP58_75nt')))


if __name__ == '__main__':
    if not os.path.exists(os.path.join(D, 'stable_counts.tsv')):
        main()
    report()
