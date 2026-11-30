#!/usr/bin/env python3
"""Cross-bait tables: where do AluACA guide arms really come from, in every chimeric
eCLIP library that has been run through arm3 (hg19 + merged catalogue)?

Reads the per-pair arm3 outputs (14 IP/input pairs, mapped with the default catalogue) and
writes, into --out, the tables make_crossbait_report.py turns into RESULTS.hg19.md. Nothing is
re-mapped and no existing table is modified.

  calls       usable AluACA / H/ACA / C/D calls of every library -> calls.tsv.gz
  provenance  each guide arm aligned genome-wide (bowtie -v 3 --best --strata -k K)
              -> `prov` column of calls.tsv.gz:
                unique     the only best-stratum hit is a catalogue locus, same strand
                tied       a catalogue locus is among several best-stratum hits
                elsewhere  other loci match strictly better; no catalogue locus is best
                truncated  hit cap reached, so undecided
                nohit      more than 3 mismatches or a gap, so undecided
              A flag, not a filter. An arm must overlap a locus by >= half its length.
  coverage    nonchimeric_coverage.py per pair -> coverage/<pair>.tsv
  context     sampled unique non-chimeric reads per library: Alu / intron / exon share
              -> context.tsv

Every stage is skipped when its output exists; --force reruns it.

  python3 src/chimeric/build_guide_table.py && python3 src/chimeric/crossbait_compute.py
"""

import argparse
import bisect
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
sys.path.insert(0, HERE)
from make_report import usable                              # noqa: E402
from paths import find_input, find_tool, proj, require      # noqa: E402

ARM = 'arm3_hg19_merged'
GTAG = 'hg19'
COLS = ['read_name', 'reference_snoRNA', 'sequence', 'map_to_snoRNA_read_start',
        'map_to_snoRNA_read_stop', 'map_to_snoRNA_ref_start', 'map_to_snoRNA_ref_stop',
        'reference_target', 'map_to_target_read_start', 'map_to_target_read_stop',
        'map_to_target_ref_start', 'map_to_target_ref_stop', 'map_to_target_strand',
        'target_class', 'guide_class', 'gene_name', 'gene_type', 'feature',
        'target_in_repeat', 'guide_low_complexity', 'target_arm_short',
        'target_arm_aligned', 'read_contiguous', 'guide_near_target', 'genome_contiguity']


def read_fasta(p):
    d, k = {}, None
    with open(p) as fh:
        for line in fh:
            if line.startswith('>'):
                k = line[1:].split()[0]
                d[k] = []
            else:
                d[k].append(line.strip())
    return {k: ''.join(v).upper().replace('U', 'T') for k, v in d.items()}


def libraries(samples):
    for r in samples.itertuples(index=False):
        yield r.pair_id, 'IP', r.ip_srr
        yield r.pair_id, 'input', r.input_srr


def build_calls(a, samples):
    cat = read_fasta(a.catalogue)
    gt = pd.read_csv(a.guides, sep='\t').set_index('guide').guide_type.to_dict()
    out = []
    for pair, role, srr in libraries(samples):
        d = pd.read_csv(os.path.join(a.pipeline, pair, ARM, f'{srr}.annotated.tsv'),
                        sep='\t', usecols=COLS, low_memory=False)
        d = d[usable(d, GTAG)].copy()
        d['pair_id'], d['role'] = pair, role
        out.append(d)
        print(f'[calls] {pair} {role}: {len(d):,} usable', flush=True)
    d = pd.concat(out, ignore_index=True)
    d = d[d.guide_class.isin(['AluACA', 'snoRNA'])]
    d['guide'] = d.reference_snoRNA.str.split('|').str[0]
    d['n_guides'] = d.reference_snoRNA.str.count(r'\|') + 1
    L = {k: len(v) for k, v in cat.items()}
    d['glen'] = [max(L[g] for g in s.split('|')) for s in d.reference_snoRNA]
    d['cls'] = np.where(d.guide_class == 'AluACA', 'AluACA', d.guide.map(gt))
    d.loc[(d.cls == 'AluACA') & (d.glen > a.max_len), 'cls'] = 'AluACA_long'
    d = d[d.cls.isin(['AluACA', 'AluACA_long', 'H/ACA', 'C/D'])].copy()
    # read coordinates are 1-based inclusive
    d['guide_arm'] = [s[i - 1:j].upper() for s, i, j in zip(
        d.sequence, d.map_to_snoRNA_read_start, d.map_to_snoRNA_read_stop)]
    d['target_arm'] = [s[i - 1:j].upper() for s, i, j in zip(
        d.sequence, d.map_to_target_read_start, d.map_to_target_read_stop)]
    # ungapped comparison with the called record; -1 marks a gapped alignment
    mm, ag, ga = [], [], []
    for g, arm, s, e in zip(d.guide, d.guide_arm, d.map_to_snoRNA_ref_start,
                            d.map_to_snoRNA_ref_stop):
        ref = cat[g][s - 1:e]
        if len(ref) != len(arm):
            mm.append(-1), ag.append(0), ga.append(0)
            continue
        pr = [(x, y) for x, y in zip(ref, arm) if x != y]
        mm.append(len(pr))
        ag.append(pr.count(('A', 'G')))
        ga.append(pr.count(('G', 'A')))
    d['mm_own'], d['mm_own_AG'], d['mm_own_GA'] = mm, ag, ga
    return d.drop(columns=['sequence', 'guide_low_complexity', 'target_arm_short',
                           'target_arm_aligned', 'read_contiguous', 'guide_near_target',
                           'genome_contiguity'])


def load_loci(bed):
    b = pd.read_csv(bed, sep='\t', header=None)
    loc = {}
    for c, s, e, n, st in b[[0, 1, 2, 3, 5]].itertuples(index=False):
        loc.setdefault((c, st), []).append((s, e, n))
    idx = {}
    for k, v in loc.items():
        v.sort()
        idx[k] = (v, [x[0] for x in v], max(e - s for s, e, _ in v))
    return idx


def locus_hits(idx, c, st, p, n):
    """Names of same-strand loci overlapping [p, p+n) by at least half of n."""
    if (c, st) not in idx:
        return []
    v, starts, widest = idx[(c, st)]
    i = bisect.bisect_left(starts, p + n)
    j = bisect.bisect_left(starts, p - widest)
    return [nm for s, e, nm in v[j:i] if min(e, p + n) - max(s, p) >= n / 2]


def name_tokens(n):
    return set(re.sub(r'\.id\d+$', '', n).replace('|', '_').split('_'))


def provenance(a, d):
    arms = pd.Series(d.guide_arm.unique())
    fa, hits = os.path.join(a.out, 'arms.fa'), os.path.join(a.out, 'arms.hits.tsv')
    with open(fa, 'w') as fh:
        fh.writelines(f'>{i}\n{s}\n' for i, s in arms.items())
    subprocess.run([a.bowtie, '-x', a.bowtie_index, '-f', '-v', '3', '-k', str(a.max_hits),
                    '--best', '--strata', '-p', str(a.cpus), '--quiet', fa, hits], check=True)
    idx = load_loci(a.loci_bed)
    n, mm, own, first = {}, {}, {}, {}
    with open(hits) as fh:
        for line in fh:
            q, st, c, p, seq, *_, m = line.rstrip('\n').split('\t')
            q, p = int(q), int(p)
            n[q] = n.get(q, 0) + 1
            mm[q] = 0 if not m else m.count(',') + 1
            h = locus_hits(idx, c, st, p, len(seq))
            if h:
                own.setdefault(q, set()).update(h)
            first.setdefault(q, f'{c}:{p}-{p + len(seq)}:{st}')
    os.remove(hits)
    rows = []
    for q, arm in arms.items():
        k = n.get(q, 0)
        pv = ('nohit' if k == 0 else 'truncated' if k >= a.max_hits else
              'elsewhere' if q not in own else 'unique' if k == 1 else 'tied')
        rows.append((arm, pv, k, mm.get(q, -1), '|'.join(sorted(own.get(q, ()))),
                     first.get(q, '') if k == 1 else ''))
    t = pd.DataFrame(rows, columns=['guide_arm', 'prov', 'n_hits', 'mm_best',
                                    'locus', 'hit'])
    d = d.merge(t, on='guide_arm', how='left', validate='m:1')
    # stricter: is it the locus of the record the read was actually assigned to?
    strict = {}
    for s, l in set(zip(d.reference_snoRNA, d.locus)):
        g = set().union(*[name_tokens(x) for x in s.split('|')])
        strict[(s, l)] = bool(l) and any(name_tokens(x) & g for x in l.split('|'))
    d['locus_is_called_guide'] = [strict[k] for k in zip(d.reference_snoRNA, d.locus)]
    return d


def coverage(a, samples):
    od = os.path.join(a.out, 'coverage')
    os.makedirs(od, exist_ok=True)

    def one(r):
        out = os.path.join(od, r.pair_id + '.tsv')
        if os.path.exists(out) and not a.force:
            return
        with open(out[:-4] + '.log', 'w') as log:
            subprocess.run([sys.executable, os.path.join(HERE, 'nonchimeric_coverage.py'),
                            '--resdir', os.path.join(a.pipeline, r.pair_id, ARM),
                            '--ip', r.ip_srr, '--input', r.input_srr, '--gtag', GTAG,
                            '--loci-bed', a.loci_bed, '--out', out],
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        print(f'[coverage] {r.pair_id}', flush=True)
    with ThreadPoolExecutor(min(a.cpus, 14)) as ex:
        list(ex.map(one, samples.itertuples(index=False)))


def context(a, samples):
    """Sampled uniquely mapped non-chimeric reads: share in Alu, intron, exon."""
    wd = os.path.join(a.out, 'context_work')
    os.makedirs(wd, exist_ok=True)
    gene, exon, alu = (os.path.join(wd, x) for x in ('gene.bed', 'exon.bed', 'alu.bed'))
    with open(a.gtf) as fh, open(gene, 'w') as g, open(exon, 'w') as x:
        for line in fh:
            f = line.split('\t', 8)
            if len(f) > 8 and f[2] in ('gene', 'exon'):
                (g if f[2] == 'gene' else x).write(
                    f'{f[0]}\t{int(f[3]) - 1}\t{f[4]}\t.\t0\t{f[6]}\n')
    with open(a.rmsk) as fh, open(alu, 'w') as o:
        o.writelines(l for l in fh if l.split('\t')[3].endswith('|Alu'))
    if not os.path.getsize(alu):
        sys.exit(f'no Alu rows recognised in {a.rmsk} (expected names ending |Alu)')

    def count(q, b, *opt):
        r = subprocess.run([a.bedtools, 'intersect', '-u', *opt, '-a', q, '-b', b],
                           check=True, capture_output=True, text=True).stdout
        return {l.split('\t')[3] for l in r.splitlines()}

    def one(lib):
        pair, role, srr = lib
        bam = os.path.join(a.pipeline, pair, ARM, srr, f'{srr}.genome.map', 'Aligned.out.bam')
        q = os.path.join(wd, f'{srr}.bed')
        sam = subprocess.run(f'{a.samtools} view -b -q 255 -s {a.seed}.{a.sample} {bam} | '
                             f'{a.bedtools} bamtobed -i - | grep -v ^chrM > {q}',
                             shell=True, executable='/bin/bash')
        if sam.returncode:
            sys.exit(f'sampling failed: {bam}')
        with open(q) as fh:
            n = len({l.split('\t')[3] for l in fh})
        ge, ex = count(q, gene, '-s'), count(q, exon, '-s')
        al, als = count(q, alu), count(q, alu, '-s')
        os.remove(q)
        return (pair, role, srr, n, len(al) / n, len(als) / n, len(ge - ex) / n, len(ex) / n)
    with ThreadPoolExecutor(8) as ex:
        rows = list(ex.map(one, libraries(samples)))
    pd.DataFrame(rows, columns=['pair_id', 'role', 'srr', 'reads', 'alu', 'alu_sense',
                                'intronic', 'exonic']).to_csv(
        os.path.join(a.out, 'context.tsv'), sep='\t', index=False)


def hit_context(a, d):
    """What the better-matching loci are, for elsewhere arms with a single best hit."""
    wd = os.path.join(a.out, 'context_work')
    h = d.loc[(d.prov == 'elsewhere') & (d.hit != ''), 'hit'].drop_duplicates()
    q = os.path.join(wd, 'elsewhere.bed')
    with open(q, 'w') as fh:
        for x in h:
            c, r, st = x.rsplit(':', 2)
            fh.write(f'{c}\t{r.replace("-", chr(9))}\t{x}\t0\t{st}\n')

    def names(b, *opt):
        r = subprocess.run([a.bedtools, 'intersect', '-u', *opt, '-a', q, '-b',
                            os.path.join(wd, b)], check=True, capture_output=True, text=True)
        return {l.split('\t')[3] for l in r.stdout.splitlines()}
    ge, ex = names('gene.bed', '-s'), names('exon.bed', '-s')
    al, als = names('alu.bed'), names('alu.bed', '-s')
    pd.DataFrame([(x, x in al, x in als, 'exonic' if x in ex else 'intronic' if x in ge
                   else 'intergenic/antisense') for x in h],
                 columns=['hit', 'alu', 'alu_sense', 'feature']).to_csv(
        os.path.join(a.out, 'elsewhere_hits.tsv'), sep='\t', index=False)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    env = os.environ.get
    p.add_argument('--samples', default=env('SAMPLES'), help='[$PROJ/results/chimeric_pairs/samples.tsv]')
    p.add_argument('--pipeline', default=env('PIPELINE'), help='per-pair arm3 outputs [$PROJ/results/chimeric_pairs]')
    p.add_argument('--guides', default=env('GUIDES') or find_input('guide_table.tsv'),
                   help='guide types, from build_guide_table.py [guide_table.tsv]')
    p.add_argument('--catalogue', default=env('CATALOGUE') or find_input('AluACA_snoRNA_merged_nr.fasta'))
    p.add_argument('--loci-bed', default=env('LOCI_BED') or find_input('guide_loci.hg19.bed'))
    p.add_argument('--rmsk', default=env('RMSK') or find_input('rmsk.hg19.bed'))
    p.add_argument('--gtf', default=env('GTF') or find_input('gencode.v47lift37.annotation.gtf'))
    p.add_argument('--genome-fa', default=env('GENOME_FA') or find_input('GRCh37.chr25.fa'),
                   help='only used to build a missing bowtie index')
    p.add_argument('--bowtie-index', default=env('BOWTIE_INDEX') or os.path.join(
        proj(), 'ref', 'chimeric', 'hg19_chr25_bowtie_index', 'hg19'))
    p.add_argument('--out', default=env('OUT') or os.path.join(proj(), 'results', 'chimeric_crossbait'))
    p.add_argument('--max-len', type=int, default=int(env('MAX_LEN') or 300),
                   help='longest AluACA record kept as AluACA [%(default)s]')
    p.add_argument('--max-hits', type=int, default=int(env('MAX_HITS') or 400))
    p.add_argument('--sample', default='02', help='decimals of the read sampling fraction [%(default)s]')
    p.add_argument('--seed', type=int, default=3)
    p.add_argument('--cpus', type=int, default=int(env('CPUS') or os.cpu_count()))
    p.add_argument('--only', default='calls,coverage,context',
                   help='stages to run; calls includes provenance [%(default)s]')
    p.add_argument('--force', action='store_true')
    a = p.parse_args()
    a.samples = a.samples or os.path.join(proj(), 'results', 'chimeric_pairs', 'samples.tsv')
    a.pipeline = a.pipeline or os.path.join(proj(), 'results', 'chimeric_pairs')
    for t in ('bowtie', 'bedtools', 'samtools'):
        setattr(a, t, find_tool(t))
    for k in ('samples', 'pipeline', 'guides', 'catalogue', 'loci_bed', 'rmsk', 'gtf', 'out', 'bowtie_index'):
        setattr(a, k, os.path.abspath(getattr(a, k)))
    require([('--samples', a.samples), ('--pipeline', a.pipeline), ('--guides', a.guides),
             ('--catalogue', a.catalogue), ('--loci-bed', a.loci_bed), ('--rmsk', a.rmsk),
             ('--gtf', a.gtf), ('bowtie', a.bowtie), ('bedtools', a.bedtools), ('samtools', a.samtools)])
    os.makedirs(a.out, exist_ok=True)
    samples = pd.read_csv(a.samples, sep='\t')
    only = a.only.split(',')
    calls = os.path.join(a.out, 'calls.tsv.gz')
    if 'coverage' in only:
        coverage(a, samples)
    if 'context' in only and (a.force or not os.path.exists(os.path.join(a.out, 'context.tsv'))):
        context(a, samples)
    if 'calls' in only and (a.force or not os.path.exists(calls)):
        if not os.path.exists(a.bowtie_index + '.rev.1.ebwt'):
            require([('--genome-fa', a.genome_fa)])
            os.makedirs(os.path.dirname(a.bowtie_index), exist_ok=True)
            subprocess.run([find_tool('bowtie-build'), '--threads', str(a.cpus), '-q',
                            a.genome_fa, a.bowtie_index], check=True)
        d = provenance(a, build_calls(a, samples))
        d.to_csv(calls, sep='\t', index=False)
        print(pd.crosstab(d.cls, d.prov, normalize='index').round(3))
    hc = os.path.join(a.out, 'elsewhere_hits.tsv')
    if os.path.exists(calls) and os.path.exists(os.path.join(a.out, 'context_work', 'gene.bed')) \
            and (a.force or not os.path.exists(hc)):
        d = pd.read_csv(calls, sep='\t', low_memory=False, keep_default_na=False,
                        usecols=['prov', 'hit', 'cls'])
        hit_context(a, d[d.cls == 'AluACA'])
    samples.to_csv(os.path.join(a.out, 'samples.tsv'), sep='\t', index=False)


if __name__ == '__main__':
    main()
