#!/usr/bin/env python3
"""Write results/chimeric_crossbait/RESULTS.hg19.md from crossbait_compute.py's tables.

Every number, including those in the prose and the verdicts, is recomputed here. Rerun it
after any rerun; do not edit the report by hand.

  python3 src/chimeric/make_crossbait_report.py --previous results/chimeric_crossbait_unfiltered
"""

import argparse
import glob
import os
import re
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.stats import binomtest, fisher_exact, rankdata, spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
sys.path.insert(0, HERE)
from make_report import (CD_BAITS, HACA_BAITS, SRC_NOTE, poisson_ci, read_counts,  # noqa: E402
                         share_ci, verdict)
from h1_controls import have as h1_missing, section as h1_section  # noqa: E402
from crossbait_compute import ARM, read_fasta               # noqa: E402
from paths import find_input, find_tool, proj, require      # noqa: E402

SEED = 1
PROV = ['unique', 'tied', 'elsewhere', 'truncated', 'nohit']
LEN_BINS = [0, 25, 35, 50, 70, 1000]


def md(df):
    o = ['| ' + ' | '.join(map(str, df.columns)) + ' |', '|' + '---|' * len(df.columns)]
    for r in df.itertuples(index=False):
        o.append('| ' + ' | '.join('' if x is None or (isinstance(x, float) and x != x)
                                   else f'{x:,}' if isinstance(x, (int, np.integer)) else str(x).replace('|', '\\|')
                                   for x in r) + ' |')
    return '\n'.join(o) + '\n'


def pc(x, n=1):
    return f'{100 * x:.{n}f}%'


def perm_p(x, y, rng, n=10000):
    """Two-sided permutation p for a Spearman correlation."""
    rx, ry = rankdata(x), rankdata(y)
    obs = abs(np.corrcoef(rx, ry)[0, 1])
    hit = sum(abs(np.corrcoef(rng.permutation(rx), ry)[0, 1]) >= obs - 1e-12 for _ in range(n))
    return (hit + 1) / (n + 1)


def partial_spearman(x, y, z):
    a, b, c = (spearmanr(u, v)[0] for u, v in ((x, y), (x, z), (y, z)))
    return (a - b * c) / np.sqrt((1 - b * b) * (1 - c * c))


def load_coverage(out):
    """Per-locus unique same-strand non-chimeric counts for each pair, plus library sizes."""
    ip, inp, size = {}, {}, {}
    for f in sorted(glob.glob(os.path.join(out, 'coverage', '*.tsv'))):
        p = os.path.basename(f)[:-4]
        t = pd.read_csv(f, sep='\t')
        t = t[t.name != 'name'].set_index('name')
        ip[p], inp[p] = t.IP_same_unique.astype(float), t.input_same_unique.astype(float)
        m = re.search(r'genome-mapped reads\s+IP\s+([\d,]+)\s+input\s+([\d,]+)',
                      open(f[:-4] + '.log').read())
        size[p] = [int(x.replace(',', '')) / 1e6 for x in m.groups()]
    return (pd.DataFrame(ip).fillna(0), pd.DataFrame(inp).fillna(0), size)


def main():
    env = os.environ.get
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', default=env('OUT') or os.path.join(proj(), 'results', 'chimeric_crossbait'))
    ap.add_argument('--pipeline', default=env('PIPELINE'), help='per-pair arm3 results, for depth [$PROJ/results/chimeric_pairs]')
    ap.add_argument('--guides', default=env('GUIDES') or find_input('guide_table.tsv'),
                    help='guide table with known_targets, from build_guide_table.py [guide_table.tsv]')
    ap.add_argument('--loci-bed', default=env('LOCI_BED') or find_input('guide_loci.hg19.bed'))
    ap.add_argument('--max-len', type=int, default=int(env('MAX_LEN') or 300))
    ap.add_argument('--previous', default=env('PREVIOUS'),
                    help='output directory of an earlier catalogue, for the before/after table')
    ap.add_argument('--report', default=None)
    a = ap.parse_args()
    a.pipeline = a.pipeline or os.path.join(proj(), 'results', 'chimeric_pairs')
    require([('--pipeline', a.pipeline), ('--guides', a.guides), ('--loci-bed', a.loci_bed),
             ('calls', os.path.join(a.out, 'calls.tsv.gz'))])
    rng = np.random.default_rng(SEED)
    a.lens = {k: len(v) for k, v in read_fasta(find_input('AluACA_snoRNA_merged_nr.fasta')).items()}
    S = pd.read_csv(os.path.join(a.out, 'samples.tsv'), sep='\t').set_index('pair_id')
    d = pd.read_csv(os.path.join(a.out, 'calls.tsv.gz'), sep='\t', low_memory=False)
    d = d[d.reference_target != 'chrM'].copy()
    d['alen'] = d.guide_arm.str.len()
    d['name'] = d.guide.str.replace(r'\.id\d+$', '', regex=True)
    dep = pd.DataFrame({p: {r: read_counts(os.path.join(a.pipeline, p, ARM, s), s)['trimmed']
                            for r, s in (('IP', S.ip_srr[p]), ('input', S.input_srr[p]))}
                        for p in S.index}).T
    pairs = list(S.index)
    hk = [p for p in pairs if S.cell_line[p] == 'HEK293T']
    HA = [p for p in hk if S.bait[p] in HACA_BAITS]
    CD = [p for p in hk if S.bait[p] in CD_BAITS]
    nl = [p for p in pairs if S.bait[p] == 'NOLC1']
    # read class from the data: the longest guide + target arm a library yields
    d['tlen'] = d.target_arm.str.len()
    ipd = d[d.role == 'IP']
    longest_arm = (ipd.alen + ipd.tlen).groupby(ipd.pair_id).max().reindex(pairs)
    short = [p for p in pairs if longest_arm[p] < 80]           # 75-nt runs
    full = [p for p in pairs if p not in short]

    def n(x, p, role='IP'):
        return int(((x.pair_id == p) & (x.role == role)).sum())

    def cnt(x, role='IP'):
        return x[x.role == role].groupby('pair_id').size().reindex(pairs, fill_value=0)

    def rate(x, role='IP'):
        return cnt(x, role) / dep[role] * 1e6

    A = d[d.cls == 'AluACA']
    U = A[A.prov == 'unique']
    E = A[A.prov == 'elsewhere']
    H = d[d.cls == 'H/ACA']
    C = d[d.cls == 'C/D']
    Uip = U[U.role == 'IP']
    tot_ip, tot_in = dep.IP.sum(), dep.input.sum()
    o = ['# AluACA-guided chimeras across all chimeric eCLIP baits (hg19)\n',
         'Generated by `src/chimeric/make_crossbait_report.py` from the tables of '
         '`crossbait_compute.py`; re-run it rather than editing numbers here. Libraries: '
         f'{SRC_NOTE}; {len(pairs)} IP/input pairs, {S.bait.nunique()} baits, '
         f'{S.cell_line.nunique()} cell lines, all run through `{ARM}`. The existing '
         '[DKC1 report](../chimeric_chr25/RESULTS.hg19.md) uses the same calls without the provenance flag.\n']
    body = []

    # ---- 1 catalogue length
    L = d[d.cls.isin(['AluACA', 'AluACA_long']) & (d.role == 'IP')]
    nl_rec = len({g for s in L.reference_snoRNA for g in s.split('|') if '.id3' in g and a.lens.get(g, 0) > a.max_len})
    first_long = (L.guide.map(a.lens) > a.max_len).mean()
    top = L.groupby(['guide', 'glen']).size().sort_values(ascending=False).head(6).reset_index(name='usable IP calls')
    n_cat, longest = sum('.id3' in k and int(k.rsplit('.id', 1)[1]) >= 3001 for k in a.lens), \
        max(v for k, v in a.lens.items() if int(k.rsplit('.id', 1)[1]) >= 3001)
    body += ['## 1. The catalogue\n',
             f'{n_cat} AluACA records, longest {longest} nt. '
             + (f'{nl_rec} records above {a.max_len} nt were called; **{pc(first_long)}** of usable AluACA IP calls '
                f'have one as their first best hit and {pc((L.cls == "AluACA_long").mean())} have one anywhere; the '
                'latter are excluded below.' if nl_rec else
                f'Intervals of {a.max_len} nt or more, which cannot be single AluACA RNAs, are not in it, so reads were '
                'assigned without them competing.')
             + ' Most-called records (usable IP calls):\n', md(top)]
    if a.previous:
        o_ = pd.read_csv(os.path.join(a.previous, 'calls.tsv.gz'), sep='\t', low_memory=False)
        o_ = o_[o_.reference_target != 'chrM']
        oa, na = o_[o_.cls.isin(['AluACA', 'AluACA_long'])], d[d.cls.isin(['AluACA', 'AluACA_long'])]
        ou = o_[(o_.cls == 'AluACA') & (o_.prov == 'unique')]
        rows = [[p, n(oa, p), n(na, p), n(oa, p, 'input'), n(na, p, 'input'), n(ou, p), n(U, p),
                 n(ou, p, 'input'), n(U, p, 'input')] for p in pairs]
        rows.append(['all'] + [sum(r[i] for r in rows) for i in range(1, 9)])
        body += [f'Effect of the remap, usable AluACA calls (`old`: catalogue in `{os.path.relpath(a.previous, proj())}`; '
                 '`unique` old counts are restricted to records at or below the cut):\n',
                 md(pd.DataFrame(rows, columns=['pair', 'IP old', 'IP new', 'input old', 'input new',
                                                'unique IP old', 'unique IP new', 'unique input old', 'unique input new']))]

    # ---- 2 provenance
    body += ['## 2. Where the guide arms come from\n',
             'Each guide arm was aligned to the whole genome (<=3 mismatches, ungapped, best stratum). '
             '`unique`: the only best hit is a catalogue locus. `tied`: a catalogue locus is one of '
             'several. `elsewhere`: other loci match strictly better. `truncated` (hit cap) and `nohit` '
             '(more than 3 mismatches or a gap) are undecided. Shares of reads, IP and input together:\n']
    t = pd.crosstab(d.cls, d.prov, normalize='index')[PROV].reindex(['AluACA', 'AluACA_long', 'H/ACA', 'C/D']).dropna()
    body.append(md(t.map(pc).reset_index().rename(columns={'cls': 'guide class'})))
    q = d[d.cls.isin(['AluACA', 'H/ACA'])].copy()
    q['arm length (nt)'] = pd.cut(q.alen, LEN_BINS, labels=['<=25', '26-35', '36-50', '51-70', '>70'])
    t = q.groupby(['arm length (nt)', 'cls'], observed=True).prov.value_counts(normalize=True).unstack(fill_value=0)
    t = t[['unique', 'elsewhere']].unstack('cls')
    t.columns = [f'{c} {p}' for p, c in t.columns]
    body += ['Short arms are ambiguous for any guide, so the same split by arm length:\n',
             md(t.map(pc).reset_index())]
    st = pd.crosstab(U.role, U.locus_is_called_guide)
    ok = U.locus_is_called_guide.mean()
    ed = {}
    for c, x in (('AluACA', E), ('H/ACA', H[H.prov == 'elsewhere'])):
        y = x[x.mm_own >= 0]
        ed[c] = (len(y), ((y.mm_own - y.mm_own_AG) <= y.mm_best).mean(),
                 ((y.mm_own - y.mm_own_GA) <= y.mm_best).mean(), (y.mm_own <= y.mm_best).mean())
    body += [f'Of the unique AluACA calls, {pc(ok)} hit the locus of the record the pipeline called; the '
             'rest hit another catalogue locus.\n',
             '**A-to-I editing check.** Alu RNA is heavily edited, and editing (read as A>G) could make a '
             'true AluACA arm match another locus better. Forgiving every A>G difference from the called '
             f'record, {pc(ed["AluACA"][1])} of the `elsewhere` AluACA arms (ungapped ones, n = {ed["AluACA"][0]:,}) '
             f'would no longer match elsewhere better; forgiving G>A, a class editing does not produce, '
             f'{pc(ed["AluACA"][2])} would. {pc(ed["AluACA"][3])} already match the called record as well. '
             'The difference between the first two is the most that editing could explain. '
             '(`mm_best` is the number of mismatches at the better locus, so this ignores gapped arms.)\n']
    ed_max = max(0, ed['AluACA'][1] - ed['AluACA'][2])

    # ---- 3 per library
    md_arm = lambda p, k: int(ipd.loc[ipd.pair_id == p, k].median())
    body += ['## Read length\n',
             f'The libraries differ in read length, which changes how arms are called. {len(short)} pairs '
             f'({", ".join(short)}) are short-read libraries; the other {len(full)} are long-read. IP against input '
             '**within** a pair is unaffected. Chimera rates of the two groups are never compared with each other below (except in the equal-length test), and '
             'short-read libraries are left out of every correlation across libraries or baits.\n',
             md(pd.DataFrame([[p, 'short' if p in short else 'long', int(longest_arm[p]), md_arm(p, 'alen'), md_arm(p, 'tlen')]
                              for p in pairs], columns=['pair', 'reads', 'longest guide + target arm (nt)',
                                                        'median guide arm', 'median target arm']))]
    rows = []
    for p in pairs:
        ui, uc = n(U, p), n(U, p, 'input')
        sh, lo, hi = share_ci(ui, uc, dep.IP[p], dep.input[p])
        rows.append([p, 'short' if p in short else 'long', ui, uc, f'{rate(U)[p]:.2f}',
                     'n/a' if ui == 0 else f'{pc(sh)} ({pc(lo)} - {pc(hi)})', verdict(hi),
                     f'{rate(E)[p]:.1f}', f'{rate(E, "input")[p]:.1f}',
                     f'{rate(H[H.prov == "unique"])[p]:.0f}', f'{rate(C)[p]:.0f}'])
    body += ['## 3. Per-library rates\n',
             'Per million trimmed reads, all target classes, chrM removed. The false-positive share is '
             'the input rate over the IP rate (exact interval, as in the DKC1 report).\n',
             md(pd.DataFrame(rows, columns=['pair', 'reads', 'AluACA unique IP', 'input', 'unique per M',
                                            'false-positive share (95% CI)', 'verdict', 'elsewhere IP per M',
                                            'elsewhere input per M', 'H/ACA unique per M', 'C/D per M']))]
    uf = U[U.pair_id.isin(full)]
    x, y = int((uf.role == 'IP').sum()), int((uf.role == 'input').sum())
    psh = share_ci(x, y, dep.IP[full].sum(), dep.input[full].sum())
    body.append(f'Pooled over the long-read pairs: **{x} IP and {y} input** unique calls, false-positive share {pc(psh[0])} '
                f'({pc(psh[1])} - {pc(psh[2])}). H/ACA and C/D baits of HEK293T are not compared here: the H/ACA baits are '
                'long-read and the C/D baits short-read.\n')
    t75 = os.path.join(proj(), 'results', 'chimeric_trunc75')
    if os.path.exists(os.path.join(t75, 'calls.tsv.gz')) and os.path.exists(os.path.join(t75, 'samples_all.tsv')):
        S7 = pd.read_csv(os.path.join(t75, 'samples_all.tsv'), sep='\t').set_index('pair_id')
        d7 = pd.read_csv(os.path.join(t75, 'calls.tsv.gz'), sep='\t', low_memory=False)
        d7 = d7[(d7.reference_target != 'chrM') & (d7.role == 'IP')]
        n7 = {p: read_counts(os.path.join(t75, 'pairs', p, ARM, S7.ip_srr[p]), S7.ip_srr[p])['trimmed'] for p in S7.index}
        ha7, cd7 = ['DKC1_75nt', 'GAR1_75nt'], ['FBL_75nt', 'NOP56_75nt', 'NOP58_75nt']
        rows = []
        for lab, m in (('AluACA unique', (d7.cls == 'AluACA') & (d7.prov == 'unique')),
                       ('AluACA elsewhere', (d7.cls == 'AluACA') & (d7.prov == 'elsewhere')),
                       ('H/ACA unique (positive control)', (d7.cls == 'H/ACA') & (d7.prov == 'unique')),
                       ('C/D (should favour C/D baits)', d7.cls == 'C/D')):
            ka, kc = (int((m & d7.pair_id.isin(g)).sum()) for g in (ha7, cd7))
            na_, nc_ = sum(n7[q] for q in ha7), sum(n7[q] for q in cd7)
            ci_ = binomtest(ka, ka + kc).proportion_ci()
            f_ = lambda q: q / (1 - q) * nc_ / na_ if q < 1 else float('inf')
            rows.append([lab, ka, kc, f'{f_(ka / (ka + kc)):.2f}x ({f_(ci_.low):.2f} - {f_(ci_.high):.2f})'])
        body += ['**Equal-length test.** DKC1 and GAR1 reads cut to 75 nt and remapped, against the short-read C/D baits of '
                 'HEK293T: pooled IP rate ratio (exact interval on read counts, which ignores library-to-library variation).\n',
                 md(pd.DataFrame(rows, columns=['calls', 'H/ACA baits', 'C/D baits', 'rate ratio (95% CI)']))]

    # ---- 4 correlation
    R = pd.DataFrame({'hu': rate(H[H.prov == 'unique']), 'u': rate(U), 'e': rate(E), 'cd': rate(C)})
    R = R.loc[full]                                             # no short-read libraries
    g = R.groupby(S.bait.reindex(R.index)).mean()
    rows = []
    cor = {}
    for k, lab in (('u', 'AluACA unique'), ('e', 'AluACA elsewhere')):
        for zz, w in ((R, 'libraries'), (g, 'baits (replicates averaged)')):
            r1 = spearmanr(zz[k], zz.hu)[0]
            r2 = spearmanr(zz[k], zz.cd)[0]
            pt = partial_spearman(zz[k], zz.hu, zz.cd)
            pv = perm_p(zz[k].values, zz.hu.values, rng)
            cor[(k, w)] = (r1, r2, pt, pv)
            rows.append([lab, f'{len(zz)} {w}', f'{r1:.2f}', f'{r2:.2f}', f'{pt:.2f}', f'{pv:.4f}'])
    body += ['## 4. Do AluACA calls track H/ACA guides across baits?\n',
             md(pd.DataFrame(rows, columns=['AluACA calls', 'over', 'rho vs H/ACA guides', 'rho vs C/D guides',
                                            'partial rho vs H/ACA given C/D', 'permutation p (vs H/ACA)'])),
             'Long-read libraries only. Libraries share baits and cell lines, so the per-library p is optimistic; the bait-level row is '
             'the fairer one.\n']

    # ---- 5 binding
    ipc, inc, size = load_coverage(a.out)
    full_bed = pd.read_csv(a.loci_bed, sep='\t', header=None)
    bed = full_bed.drop_duplicates(subset=[0, 1, 2, 5])
    bed = bed[bed[3].isin(ipc.index)].set_index(3)
    ln = bed[2] - bed[1]

    def lcls(nm):
        if 'novel-ACA' in nm or nm.startswith('AluACA'):
            return 'AluACA' if ln[nm] <= a.max_len else None
        if re.match(r'(SNORA|ACA\d|SCARNA)', nm):
            return 'H/ACA'
        return 'C/D' if re.match(r'(SNORD|snoU|U3|U8)', nm) else None
    lc = pd.Series({k: lcls(k) for k in bed.index})

    def ratio(idx, p):
        den = inc[p].loc[idx].sum() / size[p][1]
        return (ipc[p].loc[idx].sum() / size[p][0]) / den if den else float('nan')
    alu = lc.index[lc == 'AluACA']
    rows = []
    bind = {}
    old = {}
    if a.previous and os.path.isdir(os.path.join(a.previous, 'coverage')):
        o_ip, o_in, o_sz = load_coverage(a.previous)
        oi = [k for k in alu if k in o_ip.index]
        old = {p: (o_ip[p].loc[oi].sum() / o_sz[p][0]) / (o_in[p].loc[oi].sum() / o_sz[p][1]) for p in pairs if p in o_ip}
    for p in pairs:
        r = ratio(alu, p)
        boot = [ratio(rng.choice(alu, len(alu)), p) for _ in range(300)]
        lo, hi = np.nanpercentile(boot, [2.5, 97.5])
        drop = ipc[p].loc[alu].sort_values(ascending=False).index[10:]
        bind[p] = (r, lo, hi, ratio(drop, p))
        rows.append([p, 'short' if p in short else 'long', f'{r:.2f} ({lo:.2f} - {hi:.2f})',
                     f'{old[p]:.2f}' if p in old else '', f'{ratio(drop, p):.2f}',
                     f'{ratio(lc.index[lc == "H/ACA"], p):.2f}', f'{ratio(lc.index[lc == "C/D"], p):.2f}'])
    body += ['## 5. Is AluACA RNA bound? (non-chimeric reads, no ligation involved)\n',
             'IP over input, uniquely mapped same-strand reads over loci, per million genome-mapped reads. '
             'The interval resamples loci, since a few loci hold much of the signal. snoRNA loci classed by name.\n',
             md(pd.DataFrame(rows, columns=['pair', 'reads', f'AluACA <={a.max_len} nt (95% CI)', 'old', 'without top 10 loci',
                                            'H/ACA', 'C/D'])),
             '`old`: same loci from the previous output, which overlapped loci with the whole span of an alignment '
             'and so counted spliced reads for loci inside their introns. Fixed in `nonchimeric_coverage.py` '
             '(aligned blocks). Counting changed, not only the catalogue. The interval resamples loci, not '
             'libraries, and does not carry the Poisson noise of a shallow input (DKC1).\n']
    D = ipc.loc[alu] / pd.Series({p: size[p][0] for p in ipc.columns})
    I = inc.loc[alu] / pd.Series({p: size[p][1] for p in inc.columns})
    bound = [l for l in alu if all(D.loc[l, p] >= 2 and D.loc[l, p] >= 4 * I.loc[l, p] for p in HA)]
    # names of every locus at a bound locus's coordinates (two loci are coordinate duplicates)
    co = set(full_bed[full_bed[3].isin(bound)][[0, 1, 2, 5]].itertuples(index=False, name=None))
    bnames = {t[3].replace('|', '_') for t in full_bed.itertuples(index=False, name=None)
              if (t[0], t[1], t[2], t[5]) in co}
    inb = lambda z: z.name.isin(bnames)
    share_b = lambda z: inb(z).mean() if len(z) else float('nan')
    out_l = Uip[~Uip.pair_id.isin(HA)]
    e_out = E[(E.role == 'IP') & ~E.pair_id.isin(HA)]
    # mappability/abundance control: bound loci need unique reads to be called bound, and so do
    # unique calls. What share of unique NON-chimeric reads on AluACA loci do they hold elsewhere?
    oth = [p for p in pairs if p not in HA]
    cov_ip = ipc.loc[bound, oth].values.sum() / ipc.loc[alu, oth].values.sum()
    cov_in = inc.loc[bound, oth].values.sum() / inc.loc[alu, oth].values.sum()
    seen = int(((ipc.loc[alu, oth] + inc.loc[alu, oth]).sum(axis=1) > 0).sum())
    uo_in = U[(U.role == 'input') & ~U.pair_id.isin(HA)]
    k_in, k_out = int(inb(uo_in).sum()), int(inb(out_l).sum())
    lo_b, hi_b = binomtest(k_out, len(out_l)).proportion_ci()
    indep = lo_b > max(cov_ip, cov_in)
    top = pd.DataFrame({p: D.loc[bound, p] for p in HA + CD[:1]}).sort_values(HA[-1], ascending=False).head(15).round(1)
    body += [f'Bound set: **{len(bound)} of {len(alu)}** loci with >=2 reads per M and >=4x input in every '
             f'H/ACA bait ({", ".join(HA)}). Bound guides give {pc(share_b(Uip))} of unique IP calls and '
             f'{pc(share_b(E[E.role == "IP"]))} of `elsewhere` calls; the catalogue share is '
             f'{pc(len(bound) / len(alu))}. The set was defined in {", ".join(HA)}, so the independent '
             f'check leaves those libraries out: **{pc(share_b(out_l))}** of {len(out_l)} unique calls against '
             f'{pc(share_b(e_out))} of `elsewhere` calls.\n',
             '**Mappability and abundance control.** A locus needs uniquely mapped reads to count as bound, and '
             'a unique call needs a uniquely mappable arm, so some overlap is expected whatever the biology, '
             'and the `elsewhere` comparison does not control for it. In the same non-H/ACA libraries the bound '
             f'loci hold {pc(cov_in)} of unique non-chimeric input reads and {pc(cov_ip)} of IP reads on AluACA loci '
             f'({seen} loci with any read), against {pc(share_b(out_l))} ({pc(lo_b)} - {pc(hi_b)}) of unique chimeric '
             f'IP calls and {k_in} of {len(uo_in)} in the inputs. Only the excess over those figures is attributable '
             'to the RNA being in an RNP, and the IP figure is the stricter of the two. '
             + ('The chimeric share exceeds both.' if indep else '**The chimeric share does not exceed the IP figure, so the overlap of '
                'unique calls with bound loci is no evidence for H1.**') + '\n',
             'Most-bound loci (reads per M):\n', md(top.rename_axis('locus').reset_index())]

    # ---- 6 source of elsewhere
    eh = pd.read_csv(os.path.join(a.out, 'elsewhere_hits.tsv'), sep='\t')
    z = E[(E.role == 'IP') & E.hit.notna()].merge(eh, on='hit')
    z['lab'] = z.alu.map({True: 'Alu, ', False: 'not Alu, '}) + z.feature_y if 'feature_y' in z else ''
    tab = z.groupby('lab').size().sort_values(ascending=False)
    n_e = int((E.role == 'IP').sum())
    body += ['## 6. What the better-matching loci are\n',
             f'{len(z):,} of {n_e:,} `elsewhere` IP calls have a single best locus and can be placed '
             f'(GENCODE, same strand). {pc(z.alu.mean())} lie in an annotated Alu, '
             f'{pc(z.alu_sense.mean())} in a sense Alu.\n',
             md(pd.DataFrame({'better-matching locus': tab.index, 'calls': tab.values,
                              'share': [pc(v / len(z)) for v in tab.values]}))]
    intr = (z.feature_y == 'intronic').mean()

    # ---- 7 context
    cx = pd.read_csv(os.path.join(a.out, 'context.tsv'), sep='\t')
    cp = cx.pivot(index='pair_id', columns='role', values=['alu_sense', 'alu', 'intronic'])
    er = rate(E)
    rows = [[p, S.cell_line[p], pc(cp.alu_sense['IP'][p]), pc(cp.alu_sense['input'][p]),
             pc(cp.intronic['IP'][p]), pc(cp.intronic['input'][p]), f'{er[p]:.1f}'] for p in pairs]
    h3 = {}
    for k in ('alu_sense', 'intronic'):
        v, er_ = cp[k]['IP'].reindex(full), er[full]
        h3[k] = (spearmanr(v, er_)[0], perm_p(v.values, er_.values, rng))
        v2 = v.groupby(S.bait.reindex(full)).mean()
        e2 = er_.groupby(S.bait.reindex(full)).mean()
        h3[k + '_bait'] = (spearmanr(v2, e2)[0], perm_p(v2.values, e2.values, rng))
    body += ['## 7. Does Alu-rich background in the library predict `elsewhere` calls?\n',
             'Share of sampled uniquely mapped non-chimeric reads in sense Alus and in introns.\n',
             md(pd.DataFrame(rows, columns=['pair', 'cell line', 'sense Alu, IP', 'sense Alu, input',
                                            'intronic, IP', 'intronic, input', '`elsewhere` IP per M'])),
             f'Across the {len(full)} long-read libraries, `elsewhere` rate against IP sense-Alu share: rho = {h3["alu_sense"][0]:.2f} '
             f'(p = {h3["alu_sense"][1]:.4f}; bait level {h3["alu_sense_bait"][0]:.2f}, '
             f'p = {h3["alu_sense_bait"][1]:.4f}); against IP intronic share: {h3["intronic"][0]:.2f} '
             f'(p = {h3["intronic"][1]:.4f}; bait level {h3["intronic_bait"][0]:.2f}). Bait and cell line are '
             'confounded outside HEK293T, so a correlation here cannot be assigned to the bait.\n']

    # ---- 8 rRNA
    gd = pd.read_csv(a.guides, sep='\t')
    psi = set()
    for s in gd.loc[gd.guide_type == 'H/ACA', 'known_targets'].dropna():
        psi |= {int(k.split(':')[1]) for k in s.split(';') if '45S' in k}
    psi = np.array(sorted(psi))

    def hits_psi(x):
        s = x.map_to_target_ref_start.values
        e = x.map_to_target_ref_stop.values
        return np.searchsorted(psi, e, 'right') > np.searchsorted(psi, s, 'left')
    rr = {}
    rows = []
    sets = (('AluACA unique', Uip), ('AluACA elsewhere', E[E.role == 'IP']),
            ('H/ACA unique', H[(H.role == 'IP') & (H.prov == 'unique')]), ('C/D', C[C.role == 'IP']))
    for lab, x in sets:
        x = x[(x.target_class == 'rRNA') & x.reference_target.str.contains('45S')]
        # one row per guide x 50-nt site, so one abundant pair is not counted many times
        v = x.assign(b=x.map_to_target_ref_start // 50).drop_duplicates(['guide', 'b'])
        k = hits_psi(v)
        rr[lab] = (int(k.sum()), len(v))
        rows.append([lab, len(x), len(v), f'{pc(k.mean())}'])
    # background: the same arms shifted to random 45S positions
    x = Uip[(Uip.target_class == 'rRNA') & Uip.reference_target.str.contains('45S')]
    xlen = (x.map_to_target_ref_stop - x.map_to_target_ref_start + 1)
    mlo, mhi = int(psi.min()), int(psi.max())
    sh = [((np.searchsorted(psi, (s0 := rng.integers(mlo, mhi, len(x))) + xlen.values, 'right'))
           > np.searchsorted(psi, s0, 'left')).mean() for _ in range(200)]
    fp = lambda i, j: fisher_exact([[rr[i][0], rr[i][1] - rr[i][0]], [rr[j][0], rr[j][1] - rr[j][0]]])[1]
    p_hb, p_eb = fp('AluACA unique', 'C/D'), fp('AluACA unique', 'AluACA elsewhere')
    body += ['## 8. rRNA arms and known pseudouridines\n',
             f'{len(psi)} distinct 45S positions are known H/ACA targets in snoDB. Share of distinct '
             'guide x 50-nt sites whose target arm covers one of them:\n',
             md(pd.DataFrame(rows, columns=['calls', '45S calls', 'distinct sites', 'cover a known H/ACA site'])),
             f'Random placement of the unique AluACA arms within the span of the known sites covers one '
             f'{pc(np.mean(sh))} of the time. Fisher, AluACA unique vs C/D: p = {p_hb:.3g}; vs AluACA `elsewhere`: '
             f'p = {p_eb:.3g}. H/ACA guides are the positive control and are in the table. Abundant rRNA '
             'stretches collect arms from any guide, so the C/D and `elsewhere` rows are the relevant '
             'backgrounds, not random placement. ' + (
                 '**The positive control fails to separate: H/ACA guides cover known sites no more often than AluACA '
                 '`elsewhere` arms, so this test cannot decide H4.**\n'
                 if rr['H/ACA unique'][0] / rr['H/ACA unique'][1] <= rr['AluACA elsewhere'][0] / rr['AluACA elsewhere'][1] else '\n')]

    # ---- 9 sites
    def sites(x, p):
        y = x[(x.pair_id == p) & (x.role == 'IP')]
        return list(zip(y.name, y.reference_target, y.map_to_target_strand, y.map_to_target_ref_start // 200))
    w = Uip.assign(k=list(zip(Uip.name, Uip.reference_target, Uip.map_to_target_strand,
                              Uip.map_to_target_ref_start // 200)))
    per = w.groupby('k').pair_id.nunique()
    prs = [('FBL_HepG2_rep1', 'FBL_HepG2_rep2'), ('NOLC1_HepG2_rep1', 'NOLC1_HepG2_rep2'),
           ('DKC1_HEK293T', 'GAR1_HEK293T'), ('SMNDC1_K562', 'UTP18_K562'), ('LARP7_HepG2', 'SMNDC1_K562')]
    prs = [q for q in prs if q[0] in pairs and q[1] in pairs]
    G = d[(d.target_class == 'hg19') & (d.target_in_repeat.astype(str) == 'False')]
    rows = []
    for lab, x in (('AluACA unique', G[(G.cls == 'AluACA') & (G.prov == 'unique')]),
                   ('AluACA elsewhere', G[(G.cls == 'AluACA') & (G.prov == 'elsewhere')]),
                   ('H/ACA', G[G.cls == 'H/ACA']), ('C/D', G[G.cls == 'C/D'])):
        for p1, p2 in prs:
            s1, s2 = list(dict.fromkeys(sites(x, p1))), set(sites(x, p2))
            f = np.array([k[0] for k in s1], dtype=object)
            nul = [len({(g,) + k[1:] for g, k in zip(rng.permutation(f), s1)} & s2) for _ in range(20)]
            rows.append([lab, f'{p1} / {p2}', len(s1), len(s2), len(set(s1) & s2), f'{np.mean(nul):.1f}'])
    body += ['## 9. Do guide-site pairs repeat?\n',
             f'{len(per)} distinct unique-AluACA guide x 200-nt sites; **{int((per > 1).sum())}** occur in two or '
             'more libraries. Genomic, non-repeat sites; `null` permutes guide labels among the first '
             "library's sites, so a shared count near it means shared places, not shared guide-site pairs.\n",
             md(pd.DataFrame(rows, columns=['guide calls', 'libraries', 'sites A', 'sites B', 'shared', 'null']))]
    rep_u = [r for r in rows if r[0] == 'AluACA unique']

    # ---- 10 ends and duplex
    rows = []
    for lab, x in (('AluACA unique', Uip), ('AluACA elsewhere', E[E.role == 'IP']),
                   ('H/ACA unique', H[(H.role == 'IP') & (H.prov == 'unique')])):
        e3 = x.glen - x.map_to_snoRNA_ref_stop
        ex = np.minimum(1, 6 / (x.glen - x.alen + 1).clip(lower=1)).mean()
        rows.append([lab, len(x), pc((x.map_to_snoRNA_ref_start <= 5).mean()), pc((e3 <= 5).mean()), pc(ex)])
    body += ['## 10. Do arms sit at mature RNA ends?\n',
             'Share of guide arms starting within 5 nt of the record\'s 5\' end or ending within 5 nt of its 3\' '
             'end; the last column is the rate per end for arms placed uniformly. Jady records are '
             '3\'-partial, so an AluACA deficit at the 3\' end is partly the catalogue.\n',
             md(pd.DataFrame(rows, columns=['calls', 'IP calls', 'at 5\' end', 'at 3\' end', 'uniform, per end']))]
    end_u = rows[0]

    # ---- 11 H1 controls
    miss = h1_missing(t75)
    if miss:
        body += ['## 11. H1 controls (steps 1-5)\n', f'Not run: {", ".join(miss)} missing from `results/chimeric_trunc75` (see `h1_controls.sh`).\n']
        h1txt = 'the step 1-5 controls (section 11) have not been run'
    else:
        sec, h1c = h1_section(t75, md)
        body += sec
        passed = lambda k: 'passes' if h1c[k] else 'fails'
        h1txt = (f'The rule fixed for the controls of section 11 is {"met" if h1c["met"] else "not met"}: step 1 (equal-length binding) {passed("a")}, step 2 (a per-locus set) {passed("b")}, '
                 f'step 3 (host context) {passed("s3")}, step 4 (mature ends) {passed("s4")}, step 5 (box and fold) {passed("s5")} on AluACA loci in general; on the step 2 set rule (c) is {"met" if h1c["c"] else "not met"}. AluACA RNA as a class is enriched in DKC1 and GAR1'
                 + ('' if h1c['met'] else ', but no defined *subset* is shown to be'))

    # ---- verdicts
    h1_chim = psh[2] < 0.5 and cor[('u', 'baits (replicates averaged)')][0] > cor[('e', 'baits (replicates averaged)')][0]
    cdall = [p for p in pairs if S.bait[p] in CD_BAITS]
    h1_bind = min(bind[p][1] for p in HA) > max(bind[p][2] for p in cdall)
    h1_top = all(bind[p][3] > 2 for p in HA)
    ends_ok = float(end_u[2][:-1]) > 2 * float(end_u[4][:-1])
    v = {
        'H1': 'suggestive' if h1_bind and h1_top else 'not supported',   # never 'supported' here, see the note
        'H2': 'supported' if (A.prov == 'elsewhere').mean() > 0.5 and ed_max < 0.25 else 'uncertain',
        'H3': 'consistent, confounded with cell line' if h3['alu_sense_bait'][0] > 0.5 and h3['alu_sense_bait'][1] < 0.05 else 'not supported at bait level',
        'H4': 'supported' if p_hb < 0.05 and p_eb < 0.05 and rr['AluACA unique'][0] / rr['AluACA unique'][1] > max(rr['C/D'][0] / rr['C/D'][1], rr['AluACA elsewhere'][0] / rr['AluACA elsewhere'][1]) else 'not established',
        'H5': 'suggestive' if nl and min(bind[p][1] for p in nl) > max(bind[p][0] for p in pairs if p not in HA + nl)
              else 'weak: other non-H/ACA baits bind as much' if nl and all(bind[p][1] > 1 for p in nl) else 'not established',
    }
    summ = pd.DataFrame([
        ['H1 a subset of AluACAs forms H/ACA RNPs', v['H1'],
         f'bound {" and ".join(f"{bind[p][0]:.1f}x" for p in HA)} over input in {"/".join(S.bait[p] for p in HA)}; '
         f'{x_(Uip)} unique IP calls; bound share outside {len(HA)} defining libraries {pc(share_b(out_l))} vs {pc(cov_ip)} (IP) / {pc(cov_in)} (input) of non-chimeric reads; {end_u[2]} of arms at the 5\' end vs {end_u[4]} uniform'],
        ['H2 most AluACA calls are other Alu RNA', v['H2'],
         f'{pc((A.prov == "elsewhere").mean())} of arms match another locus better, {pc((A.prov.isin(["truncated", "nohit"])).mean())} undecided; editing explains at most {pc(ed_max)}; '
         f'better loci {pc(intr)} intronic'],
        ['H3 Alu-rich background in the library drives them', v['H3'],
         f'bait-level rho {h3["alu_sense_bait"][0]:.2f} with sense-Alu share'],
        ['H4 unique AluACA calls hit known H/ACA rRNA sites', v['H4'],
         f'{pc(rr["AluACA unique"][0] / rr["AluACA unique"][1])} of sites on a known H/ACA position vs '
         f'{pc(rr["C/D"][0] / rr["C/D"][1])} C/D, {pc(rr["H/ACA unique"][0] / rr["H/ACA unique"][1])} H/ACA'],
        ['H5 NOLC1 carries AluACA RNPs', v['H5'],
         'binding ' + ', '.join(f'{bind[p][0]:.2f}x ({bind[p][1]:.2f} - {bind[p][2]:.2f})' for p in nl)
         + '; highest other non-H/ACA bait ' + (lambda m: f'{m} {bind[m][0]:.2f}x')(max((p for p in pairs if p not in HA + nl), key=lambda q: bind[q][0]))],
        ['guide-site pairs are specific', 'not supported',
         f'{int((per > 1).sum())} of {len(per)} unique sites recur'],
    ], columns=['hypothesis', 'verdict (computed)', 'numbers'])
    o += ['## Summary\n', md(summ),
          '**These hypotheses were formed while looking at these data, so the p-values are descriptive and '
          'uncorrected, and nothing here is a confirmation.** The independent-library checks (section 5) are the '
          'strongest guard available. **H1 is capped at "suggestive" in this report.** '
          + h1txt + '. H/ACA baits exist only in '
          f'{", ".join(sorted(set(S.cell_line[HA])))} ({len(HA)} libraries); replicated baits: '
          + ', '.join(f'{b} {c}' for (b, c), k in S.groupby(['bait', 'cell_line']).size().items() if k > 1) + '.\n']
    path = a.report or os.path.join(a.out, 'RESULTS.hg19.md')
    with open(path, 'w') as fh:
        fh.write('\n'.join(o + body))
    print(path)


def x_(u):
    return f'{len(u):,}'


if __name__ == '__main__':
    main()
