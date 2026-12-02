#!/usr/bin/env python3
"""Is an AluACA locus bound, or is its host transcript? (H1, step 3)

Non-chimeric reads (unique, same strand, aligned blocks, UMI-deduplicated; nonchimeric_coverage.count_bam)
over four window types, IP and input, per library:
  locus   the catalogue AluACA interval
  flank   200-1000 nt up- and downstream, same strand, cut where it touches a catalogue locus or exon
  alu     up to --k non-catalogue Alus of the same gene, same orientation relative to the locus as the
          locus's own Alu, a window of the locus's length at the same offset from the Alu's 5' end,
          intronic, >= 1 kb from any catalogue locus
IP/input at loci over IP/input at controls cancels library size and the transcript's own binding.
Controls are averaged within a locus (weight 1/windows), so every locus counts once. Intervals resample
host genes (2,000 draws). Loci without both a same-strand gene and an intronic position are left out
of the primary set. All choices were fixed before the result was seen.
"""
import argparse
import os
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..')]
import nonchimeric_coverage as N                              # noqa: E402
from paths import find_input, proj                            # noqa: E402
N.MAX_LOCUS = 3000
SMALL = {'snoRNA', 'scaRNA', 'snRNA', 'miRNA', 'misc_RNA', 'vault_RNA', 'rRNA', 'rRNA_pseudogene', 'Mt_tRNA', 'ribozyme'}

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('--k', type=int, default=10)
ap.add_argument('--out', default=os.path.join(proj(), 'results', 'chimeric_trunc75', 'context'))
ap.add_argument('--cpus', type=int, default=9)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
T = os.path.join(proj(), 'results', 'chimeric_trunc75', 'pairs')
Q = os.path.join(proj(), 'results', 'chimeric_pairs')
LIBS = {'DKC1_75nt': (T, 'SRR30692552', 'SRR30692553'), 'GAR1_75nt': (T, 'SRR30692550', 'SRR30692551'),
        'FBL_75nt': (T, 'SRR30692558', 'SRR30692559'), 'NOP56_75nt': (T, 'SRR30692556', 'SRR30692557'),
        'NOP58_75nt': (T, 'SRR30692554', 'SRR30692555'), 'DKC1_150nt': (T, 'SRR30692552', 'SRR30692553'),
        'GAR1_150nt': (T, 'SRR30692550', 'SRR30692551'), 'FBL_HepG2_rep1': (Q, 'SRR30692536', 'SRR30692537'),
        'FBL_HepG2_rep2': (Q, 'SRR30692534', 'SRR30692535')}
rng = np.random.default_rng(1)


def build():
    bed = pd.read_csv(find_input('guide_loci.hg19.bed'), sep='\t', header=None)
    cat = defaultdict(list)                                   # every catalogue locus, any strand
    for c, s, e in bed[[0, 1, 2]].itertuples(index=False):
        cat[c].append((s, e))
    loci = bed[bed[3].str.contains('novel-ACA') | bed[3].str.startswith('AluACA')]
    loci = loci.drop_duplicates(subset=[0, 1, 2, 5]).reset_index(drop=True)
    ivs = {c: (np.array(sorted(v))) for c, v in cat.items()}
    genes, exons = defaultdict(list), defaultdict(list)
    import gzip
    f = find_input('gencode.v47lift37.annotation.gtf')
    for line in (gzip.open(f, 'rt') if f.endswith('.gz') else open(f)):
        if line[0] == '#':
            continue
        F = line.rstrip('\n').split('\t')
        if F[2] not in ('gene', 'exon'):
            continue
        at = dict(p.strip().split(' ', 1) for p in F[8].split(';') if ' ' in p.strip())
        if at.get('gene_type', '').strip('"') in SMALL:
            continue
        (genes if F[2] == 'gene' else exons)[(F[0], F[6])].append((int(F[3]) - 1, int(F[4]), at['gene_name'].strip('"')))
    ex = {}
    for k, v in exons.items():                                # merged exon intervals per strand
        v = sorted((s, e) for s, e, _ in v)
        m = []
        for s, e in v:
            if m and s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        ex[k] = np.array(m)

    def hits(arr, s, e):
        """does [s,e) overlap any row of a sorted disjoint interval array"""
        if arr is None or not len(arr):
            return False
        i = np.searchsorted(arr[:, 0], e)
        return bool(i and arr[:i][-1, 1] > s)

    def catnear(c, s, e, d=0):
        v = ivs.get(c)
        return v is not None and bool(((v[:, 0] < e + d) & (v[:, 1] > s - d)).any())

    alus = defaultdict(list)
    for line in open(find_input('rmsk.hg19.bed')):
        F = line.rstrip('\n').split('\t')
        if F[3].endswith('|SINE|Alu'):
            alus[F[0]].append((int(F[1]), int(F[2]), F[5]))
    alus = {c: np.array(sorted((s, e, 1 if st == '+' else -1) for s, e, st in v)) for c, v in alus.items()}
    win, meta = [], []
    for r in loci.itertuples():
        c, s, e, nm, st = r[1], r[2], r[3], r[4], r[6]
        L = e - s
        cand = [g for g in genes[(c, st)] if g[0] <= s and g[1] >= e]
        gene = max(cand, key=lambda g: g[1] - g[0]) if cand else None
        exon = hits(ex.get((c, st)), s, e)
        win.append((c, s, e, nm, st, 'locus', nm))
        nfl = nal = 0
        if gene and not exon:
            for fs, fe in ((s - 1000, s - 200), (e + 200, e + 1000)):
                fs, fe = max(fs, gene[0]), min(fe, gene[1])
                if fe - fs >= 200 and not hits(ex.get((c, st)), fs, fe) and not catnear(c, fs, fe):
                    win.append((c, fs, fe, nm, st, 'flank', f'F{nm}:{fs}')); nfl += 1
            A = alus.get(c)
            ov = np.minimum(A[:, 1], e) - np.maximum(A[:, 0], s) if A is not None else np.array([0])
            if A is not None and ov.max() >= 0.5 * L:
                own = A[ov.argmax()]
                ori = own[2]
                off = s - own[0] if ori == 1 else own[1] - e  # offset from the Alu's own 5' end
                rel = ori * (1 if st == '+' else -1)
                m = (A[:, 0] >= gene[0]) & (A[:, 1] <= gene[1]) & (A[:, 2] == ori)
                opts = []
                for x in A[m]:
                    ws = x[0] + off if ori == 1 else x[1] - off - L
                    if off < -20 or off + L > x[1] - x[0] + 20 or ws < 0:
                        continue
                    if hits(ex.get((c, st)), ws, ws + L) or catnear(c, ws, ws + L, 1000):
                        continue
                    opts.append(int(ws))
                for ws in (rng.choice(opts, min(a.k, len(opts)), replace=False) if opts else []):
                    win.append((c, int(ws), int(ws) + L, nm, st, 'alu', f'A{nm}:{ws}')); nal += 1
        meta.append((nm, c, st, gene[2] if gene else '', bool(gene and not exon), exon, nfl, nal, L))
    return pd.DataFrame(win, columns='c s e locus strand kind wid'.split()), \
        pd.DataFrame(meta, columns='locus chrom strand gene intronic exonic nflank nalu len'.split())


def count(job):
    lib, bam, idx = job
    per, _, _ = N.count_bam(bam, idx)
    return lib, {nm: d['unique'] for (nm, cls, o), d in per.items() if o == 'same' and d['unique']}


def main():
    win, meta = build()
    meta.to_csv(os.path.join(a.out, 'loci.tsv'), sep='\t', index=False)
    win.to_csv(os.path.join(a.out, 'windows.tsv'), sep='\t', index=False)
    print('AluACA loci %d; same-strand gene and intronic %d; exonic %d; no same-strand gene %d; with >=1 flank %d; with >=1 control Alu %d (windows %d)' % (
        len(meta), meta.intronic.sum(), meta.exonic.sum(), (meta.gene == '').sum(), (meta.nflank > 0).sum(), (meta.nalu > 0).sum(), (win.kind == 'alu').sum()))
    idx = {}
    for c, g in win.groupby('c'):
        rows = sorted((int(r.s), int(r.e), r.wid, r.strand, r.kind) for r in g.itertuples())
        idx[c] = (rows, [r[0] for r in rows])
    jobs = []
    for lib, (d, ip, inp) in LIBS.items():
        for role, srr in (('IP', ip), ('in', inp)):
            jobs.append(((lib, role), os.path.join(d, lib, 'arm3_hg19_merged', srr, f'{srr}.genome.map', 'Aligned.out.bam'), idx))
    cnt = {}
    with ProcessPoolExecutor(a.cpus) as ex:
        for key, d in ex.map(count, jobs):
            cnt[key] = d
            print('  counted', key, flush=True)
    W = win.copy()
    for (lib, role), d in cnt.items():
        W[f'{lib}|{role}'] = W.wid.map(d).fillna(0)
    W.to_csv(os.path.join(a.out, 'window_counts.tsv.gz'), sep='\t', index=False)


if __name__ == '__main__':
    main()
