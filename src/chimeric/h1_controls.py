#!/usr/bin/env python3
"""Section 11 of the cross-bait report: the H1 controls, read from the tables of h1_controls.sh.

Nothing is typed in: every number and every pass/fail is parsed from those tables, and a table whose
layout changed raises instead of leaving a stale sentence. Rule (fixed before step 1 ran): (a) equal-length
binding above every C/D bait, (b) a per-locus set at 5% FDR, (c) the set passes step 3 and step 4 or 5.
(c) is judged on h1_set_tests.py, which also requires an independent split to agree."""
import os
import re

HA, CD = ('DKC1_75nt', 'GAR1_75nt'), ('FBL', 'NOP56', 'NOP58')
NUM = r'([-+]?[\d.]+)'
TABLES = 'binding75 locus_model locus_holdout context stable_rna mature_ends mature_start_enrichment box_fold set_tests'.split()


def have(d):
    return [t for t in TABLES if not os.path.exists(os.path.join(d, t + '.txt'))]


def need(rx, s, what):
    m = re.search(rx, s, re.M)
    if not m:
        raise ValueError(f'h1_controls: cannot read {what}; rerun h1_controls.sh or fix the pattern')
    return [float(x) for x in m.groups()]


def after(s, head):
    i = s.find(head)
    if i < 0:
        raise ValueError(f'h1_controls: no block {head!r}')
    return s[i:]


def contrasts(block, lab, what):
    """'<lab> DKC1_75nt FBL 2.07 (1.21-4.24); NOP56 ...' -> {bait: {cd: (point, lo, hi)}}"""
    r = {}
    for h in HA:
        ln = re.search(rf'^{lab}{h}\s+(.*)$', block, re.M)
        if not ln:
            raise ValueError(f'h1_controls: no {what} line for {h}')
        r[h] = {c: tuple(need(rf'{c} {NUM} \({NUM}-{NUM}\)', ln.group(1), what)) for c in CD}
    return r


def rng_(d):
    v = [x[0] for b in d.values() for x in b.values()]
    return f'{min(v):.1f}-{max(v):.1f}x'


def load(d):
    T = {t: open(os.path.join(d, t + '.txt')).read() for t in TABLES}
    r = {}
    b = T['binding75']
    r['bind'] = {p: need(rf'^{p}\s+AluACA\s+{NUM} \({NUM}-{NUM}\)', b, 'binding ' + p) for p in HA + ('FBL_75nt', 'NOP56_75nt', 'NOP58_75nt', 'FBL_HepG2_rep1', 'FBL_HepG2_rep2')}
    r['dkc1_in'] = int(need(r'^DKC1_75nt\s+[\d.]+ / [\d.]+\s+\d+ /\s+(\d+)', b, 'DKC1 input')[0])
    r['dkc1_in150'] = int(need(r'^DKC1_150nt\s+[\d.]+ / [\d.]+\s+\d+ /\s+(\d+)', b, 'DKC1 150 input')[0])
    r['bc'] = {h: {c: tuple(need(rf'^{h}\s+/ {c}_75nt\s+{NUM} \({NUM}-{NUM}\)', b, 'binding contrast')) for c in CD} for h in HA}
    m = T['locus_model']
    r['nloc'], r['f1'], r['f2'], r['f4'] = map(int, need(r'^AluACA\s+(\d+) loci:.*fold>1: (\d+) at.*fold>2: (\d+) at.*fold>4: (\d+) at', m, 'locus model'))
    r['fd'], r['fg'] = map(int, need(r'^fold>1 loci: \d+; of these q<0.05 alone in DKC1 (\d+), in GAR1 (\d+)', m, 'locus model by bait'))
    s = [int(x) for x in re.findall(r'^sensitivity rho=[\d.]+: fold>1: (\d+)', m, re.M)]
    if len(s) < 2:
        raise ValueError('h1_controls: no sensitivity lines')
    r['sens'] = (min(s), max(s))
    h = T['locus_holdout']
    r['fp'] = need(rf'pvalue=np.float64\({NUM}\)', h, 'held-out Fisher')[0]
    r['hs'] = need(rf'GAR1-selected, exact Poisson CI {NUM} \[np.float64\({NUM}\), np.float64\({NUM}\)\]', h, 'held-out')
    r['hn'] = need(rf'non-selected {NUM} \[np.float64\({NUM}\), np.float64\({NUM}\)\]', h, 'held-out, rest')
    c = after(T['context'], '== H/ACA bait over C/D bait')
    r['flank'], r['alu'] = contrasts(c, 'flank ', 'context'), contrasts(c, 'alu ', 'context')
    c = after(T['context'], '== IP/input per M mapped')
    r['flk'] = {p: need(rf'^{p}\s+loci\s+[\d.]+\s+flank\s+{NUM}', c, 'flank')[0] for p in HA + ('FBL_75nt',)}
    c = after(T['context'], '== control: flank')
    r['lf'] = {p: need(rf'^{p}\s.*?{NUM} \({NUM}-{NUM}\)', c, 'loci over flank') for p in HA + ('FBL_75nt',)}
    s = T['stable_rna']
    r['stab'] = contrasts(after(s, 'H/ACA bait over C/D bait of that ratio'), '', 'stable RNA')
    e = [float(x) for x in re.search(r'^mRNA exon\s+([\d. ]+?)\s+in:', s, re.M).group(1).split()]
    r['exon'] = e[:5]                                             # DKC1, GAR1, FBL, NOP56, NOP58 at 75 nt
    x = {}
    for ln in re.findall(r'^\s+(DKC1_75nt|GAR1_75nt) (vs FBL .*)$', T['mature_ends'], re.M):
        x[ln[0]] = {k: tuple(need(rf'vs {k} {NUM} \({NUM},{NUM}\)', ln[1], 'mature ends')) for k in CD}
    if set(x) != set(HA):
        raise ValueError('h1_controls: mature-end differences missing')
    r['ends'] = x
    c = after(T['mature_ends'], "== 5' starts, 75 nt")
    r['share'] = {p: need(rf'^\s+AluACA\s+{p}_75nt\s+IP: {NUM} \(.*?\) null {NUM}', c, 'mature start share') for p in ('DKC1', 'GAR1') + CD}
    c = T['mature_start_enrichment'].split('H/ACA')[0]
    r['msi'] = {p: need(rf'^\s+{p}_75nt\s+mature-start\s+{NUM} \(', c, 'mature-start enrichment')[0] for p in ('DKC1', 'GAR1') + CD}
    f = T['box_fold']
    r['bn'] = int(need(r'^\s+AluACA: (\d+) loci;', f, 'box/fold loci')[0])
    c = after(f, '  AluACA: ').split('  H/ACA snoRNA:')[0]
    r['bf'] = [(k, float(a_), float(b_), q) for k, a_, b_, q in re.findall(r'^\s+(\w+)\s+GAR1 ([-+][\d.]+|[-+]?nan) p=\S+ \| DKC1 ([-+][\d.]+|[-+]?nan) .*GAR1 q=\S+ -> (\w+)', c, re.M)]
    c2 = after(f, '  H/ACA snoRNA:').split('  control Alu:')[0]
    r['bs'] = {k: float(v) for k, v in re.findall(r'^\s+(\w+)\s+GAR1 ([-+][\d.]+|[-+]?nan) ', c2, re.M)}
    if len(r['bf']) != 5 or len(r['bs']) != 5:
        raise ValueError('h1_controls: box/fold rows missing')
    c = after(f, '== post hoc: step 2')
    r['ph'] = need(rf'gap\s+partial r {NUM} p2={NUM}', c, 'post hoc gap') + need(rf'z\s+partial r {NUM} p2={NUM}', c, 'post hoc z')
    r['unin'] = re.findall(r'^\s+(\w+) .*UNINFORMATIVE', f, re.M)
    r['det'] = need(rf'two-sided 5%: {NUM}', f, 'power')[0]
    r['rhi'] = max(float(x) for x in re.findall(r'GAR1 partial r [-+][\d.]+ \([-+][\d.]+,([-+][\d.]+)\)', f))
    g = T['set_tests']
    r['nfull'], _, r['nsplit'], r['npool'], r['ovl'] = map(int, need(r'^full set (\d+) of (\d+) loci.*split set (\d+) of (\d+) testable.*overlap (\d+)', g, 'set sizes'))
    r['sdk'] = tuple(tuple(map(int, need(rf'^  {k}\s+\d+ loci; IP/input reads: DKC1 (\d+)/(\d+)', g, 'set reads'))) for k in ('full', 'split'))
    f3, f4, f5 = after(g, '== step 3').split('== step 4')[0], after(g, '== step 4').split('== step 5')[0], after(g, '== step 5')
    r['st3'], r['st3s'] = {}, {}
    for k, name in (('flank', 'flank'), ('alu', 'alu')):
        ln = re.search(rf'^  full       {name}\s+\d+ loci\s+(.*)$', f3, re.M)
        if not ln:
            raise ValueError('h1_controls: set step 3 lines missing')
        r['st3'][k] = {(h, c): tuple(need(rf'{h} vs {c} {NUM} \({NUM}-{NUM}\)', ln.group(1), 'set step 3')) for h in ('DKC1', 'GAR1') for c in CD}
        r['st3s'][k] = tuple(need(rf'^  split      {name}\s+\d+ loci\s+DKC1 vs FBL {NUM} \({NUM}-{NUM}\)', f3, 'split step 3'))
    ln = re.search(r'^  full       DKC1 .*\n\s+(.*)$', f4, re.M)
    if not ln:
        raise ValueError('h1_controls: set step 4 lines missing')
    r['st4'] = {(h, c): tuple(need(rf'{h} vs {c} {NUM} \({NUM},{NUM}\)', ln.group(1), 'set step 4')) for h in ('DKC1', 'GAR1') for c in CD}
    r['st4s'] = tuple(need(rf'^  split      DKC1 .*\n\s+DKC1 vs FBL {NUM} \({NUM},{NUM}\)', f4, 'split step 4'))
    p5 = r'^\s+(\w+)\s+membership ([-+][\d.]+) p=\S+ q=([\d.]+) \| DKC1 ([-+][\d.]+) p1=([\d.]+).*-> (\w+)'
    cut = f5.index('  split:')
    r['st5'], r['st5s'] = re.findall(p5, f5[:cut], re.M), re.findall(p5, f5[cut:], re.M)
    if min(len(r['st5']), len(r['st5s'])) < 4:
        raise ValueError('h1_controls: set step 5 rows missing')
    r['sc'] = []
    for x in (f3, f4, f5):
        m_ = re.search(r'pass: full (True|False),.*split (True|False)', x)
        if not m_:
            raise ValueError('h1_controls: set pass lines missing')
        r['sc'].append(tuple(v == 'True' for v in m_.groups()))
    m_ = re.search(r'^rule \(c\):.*-> (MET|NOT MET)$', g, re.M)
    if not m_:
        raise ValueError('h1_controls: set verdict missing')
    r['c'] = m_.group(1) == 'MET'
    lo = lambda q: min(v[1] for b_ in q.values() for v in b_.values())
    top = max(r['bind'][p][2] for p in ('FBL_75nt', 'NOP56_75nt', 'NOP58_75nt'))
    r['a'] = min(r['bind'][h_][1] for h_ in HA) > max(1, top) and lo(r['bc']) > 1
    r['b'] = r['f1'] > 0
    r['s3'] = lo(r['flank']) > 1 and lo(r['alu']) > 1
    r['s4'] = lo(r['ends']) > 0
    r['s5'] = any(q == 'PASS' for *_, q in r['bf'])
    r['met'] = r['a'] and r['b'] and r['c']
    return r


def set_rows(r, w, ci):
    x = r['sc']
    one = lambda d, k=2: ', '.join(f'{h} vs {c} {ci(v, k)}' for (h, c), v in d.items())
    reach = {k: {a: v for a, v in d.items() if v[1] <= 1} for k, d in r['st3'].items()}
    s5 = lambda q: '; '.join(f'{f} membership {a} (q {b}), DKC1 {c} (p {p})' for f, a, b, c, p, _ in q)
    return [
        ['3 host context', w(x[0][0]), 'intervals reaching 1: flank ' + (one(reach['flank']) or 'none') + '; same-gene Alu ' + (one(reach['alu']) or 'none'),
         w(x[0][1]), f'flank {ci(r["st3s"]["flank"], 2)}; same-gene Alu {ci(r["st3s"]["alu"], 2)}'],
        ['4 mature 5\' ends', w(x[1][0]), 'share difference ' + one(r['st4'], 3), w(x[1][1]), ci(r['st4s'], 3)],
        ['5 box and fold', w(x[2][0]), s5(r['st5']), w(x[2][1]), s5(r['st5s'])]]


def section(d, md):
    import pandas as pd
    r = load(d)
    w = lambda x: 'pass' if x else 'fail'
    ci = lambda t, k=1: f'{t[0]:.{k}f} ({t[1]:.{k}f} - {t[2]:.{k}f})'
    B = r['bind']
    nofail = lambda q: ', '.join(f'{h[:-5]} vs {c} {ci(v, 2)}' for h in HA for c, v in q[h].items() if v[1] <= 1) or 'none'
    rows = [
        ['1 equal-length binding (`trunc75_binding.py`)', w(r['a']),
         f'IP/input DKC1 {ci(B[HA[0]])}, GAR1 {ci(B[HA[1]])}; FBL {B["FBL_75nt"][0]:.1f}, NOP56 {B["NOP56_75nt"][0]:.1f}, NOP58 {B["NOP58_75nt"][0]:.1f}; H/ACA over C/D bait {rng_(r["bc"])}'],
        ['2 per-locus set (`locus_binding_model.py`)', w(r['b']),
         f'{r["f1"]} of {r["nloc"]} loci above the C/D baits at 5% FDR ({r["f2"]} above 2x, {r["f4"]} above 4x); {r["fd"]} in DKC1 alone, {r["fg"]} in GAR1 alone; {r["sens"][0]}-{r["sens"][1]} if the overdispersion is 3x larger or smaller'],
        ['3 host context (`locus_context_control.py`)', w(r['s3']),
         f'H/ACA over C/D of (locus / flank): DKC1 {rng_({"x": r["flank"][HA[0]]})}, GAR1 {rng_({"x": r["flank"][HA[1]]})}; contrasts whose interval reaches 1: flank {nofail(r["flank"])}; same-gene Alu {nofail(r["alu"])}'],
        ['extra: stable RNA yardstick (`stable_rna_yardstick.py`)', 'not in the rule', f'H/ACA over C/D: {rng_(r["stab"])}, {"every" if min(v[1] for b in r["stab"].values() for v in b.values()) > 1 else "not every"} interval above 1'],
        ['4 mature 5\' ends (`mature_end_test.py`)', w(r['s4']),
         'share of AluACA reads starting within 5 nt of the annotated 5\' end: ' + ', '.join(f'{p} {v[0]:.2f}' for p, v in r['share'].items()) + f' (shifted null {r["share"]["DKC1"][1]:.3f})'],
        ['5 box and fold (`box_fold_test.py`)', w(r['s5']),
         f'{r["bn"]} loci; ' + '; '.join(f'{k} GAR1 {a:+.2f}, DKC1 {b:+.2f}' for k, a, b, _ in r['bf'] if a == a) + '; constant and untestable: ' + (', '.join(k for k, a, *_ in r['bf'] if a != a) or 'none')]]
    o = ['## 11. H1 controls (steps 1-5)\n',
         'Run after H1 was formed, on the corrected coverage and, for steps 1-5, on reads of equal length (DKC1 and GAR1 cut to 75 nt '
         'against the 75-nt C/D baits of HEK293T). The rule was fixed before step 1 ran: (a) step 1, (b) step 2 finds a set, (c) the set passes step 3 and at '
         f'least one of steps 4 and 5. **Rule met: {"yes" if r["met"] else "no"}.** Steps 3, 4 and 5 were first run on AluACA loci in general (first table), then on the step 2 set (second table); (c) is judged on the set. Tables: `results/chimeric_trunc75/`, rerun with `h1_controls.sh`.\n',
         md(pd.DataFrame(rows, columns=['step', 'result', 'numbers'])),
         f'**The step 2 set ({r["nfull"]} loci), steps 3-5 again (`h1_set_tests.py`).** The set was chosen with all five libraries, so all its contrasts are biased upward, DKC1 included. The split '
         f'({r["nsplit"]} of {r["npool"]} loci; {r["ovl"]} shared) was chosen by GAR1 against NOP56+NOP58 and is tested on DKC1 against FBL only, which it never saw. The rules for both were fixed before running; (c) needs both to pass.\n',
         md(pd.DataFrame(set_rows(r, w, ci), columns=['step', 'full set', 'numbers (full set)', 'split', 'numbers (split)'])),
         f'DKC1 rests on {r["sdk"][0][1]} input reads in the set and {r["sdk"][1][1]} in the split, so its intervals are wide: a failure is no demonstration of a bound subset, and not evidence that there is none.\n',
         '**What each step shows.**\n',
         f'- *Step 1:* AluACA RNA as a class is enriched in the H/ACA baits. DKC1 rests on {r["dkc1_in"]} input reads on AluACA loci ({r["dkc1_in150"]} uncut), and its interval resamples loci only.\n'
         f'- *Step 2:* {r["fg"]} of the {r["f1"]} loci reach 5% FDR in GAR1 alone and {r["fd"]} in DKC1 alone' + ('; the set comes from GAR1' if r['fg'] > 10 * max(r['fd'], 1) else '') + f'. In DKC1, loci selected by GAR1 are enriched {ci(r["hs"])} against {ci(r["hn"])} for the rest; '
         f'Fisher p {r["fp"]:.3f}, counting reads as independent. The rest are themselves {"enriched" if r["hn"][1] > 1 else "not enriched"} there, so this separates stronger from weaker binding'
         f'{", not bound from unbound" if r["hn"][1] > 1 else ""}.\n'
         f'- *Step 3:* loci against their host introns, C/D baits included ({r["lf"]["DKC1_75nt"][0]:.1f}x DKC1, {r["lf"]["GAR1_75nt"][0]:.1f}x GAR1, {r["lf"]["FBL_75nt"][0]:.1f}x FBL). '
         f'Introns differ a lot between libraries ({r["flk"]["FBL_75nt"]:.2f} IP/input in FBL, {r["flk"]["GAR1_75nt"]:.2f} in GAR1), mRNA exons much less ({r["exon"][2]:.2f} FBL, {r["exon"][0]:.2f} DKC1, {r["exon"][1]:.2f} GAR1), so the flank control carries an intron-specific difference. '
         'The stable RNA yardstick avoids introns but rests on its few RNA families and is noisy.\n'
         f'- *Step 4:* reads begin at annotated 5\' ends more than at shifted positions in every bait above, C/D baits included, so the differences between baits are what the rule tests (all intervals above 0: {"yes" if r["s4"] else "no"}). The annotation is NapRNAdb\'s, so it is also circular. '
         f'Post hoc, IP/input of those reads: ' + ', '.join(f'{p} {v:.1f}' for p, v in r['msi'].items()) + '. The 3\' end test is uninformative because H/ACA and C/D snoRNAs fail it.\n'
         f'- *Step 5:* features with a positive association in GAR1: {", ".join(k for k, g, *_ in r["bf"] if g > 0) or "none"}. The test detects a partial r of about {r["det"]:.2f}; the GAR1 intervals reach at most {r["rhi"]:+.2f}, against '
         + ', '.join(f'{k} {v:+.2f}' for k, v in r['bs'].items()) + f' in H/ACA snoRNAs. Those snoRNA associations also appear in the C/D baits, so part of them is not bait-specific. Uninformative by the preset control: {", ".join(r["unin"]) or "none"}. '
         f'Post hoc, outside the rule: the step 2 fold correlates with gap {r["ph"][0]:+.2f} (p {r["ph"][1]:.3f}) and z {r["ph"][2]:+.2f} (p {r["ph"][3]:.3f}), uncorrected, and that response was chosen after the null was seen. '
         'A constant feature (the 3\' ACA box) probably reflects how NapRNAdb was built; its criteria were not checked.\n',
         '**Reading.** ' + ('The rule is met.' if r['met'] else 'The class is bound (step 1), but no defined subset of AluACAs is shown to be bound, so H1, which claims a subset, stays at "suggestive".') + '\n']
    return o, r
