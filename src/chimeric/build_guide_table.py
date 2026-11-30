#!/usr/bin/env python3
"""Guide type and known targets of every catalogue record -> guide_table.tsv.

Ported from chimeric-ml's build_dataset.py (its guides stage, without the family clustering).
snoDB 2.0 is joined by SEQUENCE (exact, else contained at >=90 % of the longer), never by
name or id; records it does not match are typed by name. Known rRNA targets are converted
from snoRNABase numbering to the 45S reference with rrna_numbering.tsv.

  python3 src/chimeric/build_guide_table.py
"""

import argparse
import os
import re
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..')]
from crossbait_compute import read_fasta                    # noqa: E402
from paths import find_input, proj, require                 # noqa: E402

RRNA_45S = 'NR_146117.1-45S'
SNRNA_RECORD = {'U1': 'RNU1-1', 'U2': 'RNU2-1', 'U4': 'RNU4-1', 'U4atac': 'RNU4atac',
                'U5': 'RNU5A-1', 'U6': 'RNU6-1', 'U6atac': 'RNU6atac', 'U11': 'RNU11', 'U12': 'RNU12'}
BOX_TO_TYPE = {'C/D': 'C/D', 'SNORD-like': 'C/D', 'H/ACA': 'H/ACA', 'AluACA': 'H/ACA'}


def name_type(name, guide_class):
    b = name.split('.id')[0]
    if guide_class == 'AluACA' or b.startswith(('SNORA', 'ACA', 'AluACA')):
        return 'H/ACA'
    if b.startswith(('SNORD', 'snoU', 'snoZ')) or b in ('U3', 'U8', 'U13') or b.startswith(('U3-', 'U8-', 'U13-')):
        return 'C/D'
    return 'unknown'


def parse_targets(tokens, rmap, snrna):
    """snoDB target tokens -> [(reference, 1-based position)]; tokens that fit neither are dropped."""
    out, bad = [], []
    for t in tokens:
        m = re.fullmatch(r'(18S|28S|5\.8S)-(\d+)', t)
        if m and (m.group(1), int(m.group(2))) in rmap:
            out.append((RRNA_45S, rmap[(m.group(1), int(m.group(2)))]))
            continue
        m = re.fullmatch(r'(U\d+(?:atac)?)(?:\.\d+)?-(\d+)', t)
        if m and SNRNA_RECORD.get(m.group(1)) in snrna:
            out.append((snrna[SNRNA_RECORD[m.group(1)]], int(m.group(2))))
            continue
        bad.append(t)
    return out, bad


def main():
    env = os.environ.get
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for flag, name in (('--catalogue', 'AluACA_snoRNA_merged_nr.fasta'), ('--alu-fasta', 'AluACA_union_nr.fasta'),
                       ('--snodb', 'snoDB_All_V2.0.tsv'), ('--rrna-map', 'rrna_numbering.tsv'),
                       ('--rrna', 'rRNA.fa'), ('--snrna', 'snRNA.fa')):
        p.add_argument(flag, default=env(flag[2:].upper().replace('-', '_')) or find_input(name), help=f'[{name}]')
    p.add_argument('--out', default=env('GUIDE_TABLE') or os.path.join(proj(), 'results', 'guide_table.tsv'))
    a = p.parse_args()
    require([(f'--{k.replace("_", "-")}', v) for k, v in vars(a).items() if k != 'out'])
    cat, alu = read_fasta(a.catalogue), set(read_fasta(a.alu_fasta))
    # the merged catalogue may carry a snoDB sequence under a union name, never a different name
    if not alu <= set(cat):
        sys.exit(f'{len(alu - set(cat))} names of {a.alu_fasta} are missing from {a.catalogue}')
    m = pd.read_csv(a.rrna_map, sep='\t')
    rmap = {(r.mature, r.mature_pos): r.pos_45s for r in m.itertuples()}
    small = read_fasta(a.rrna) | read_fasta(a.snrna)
    snrna = {n.split('.ENST')[0]: n for n in read_fasta(a.snrna)}
    db = pd.read_csv(a.snodb, sep='\t', dtype=str).fillna('')
    db['seq'] = db.sequence.str.upper().str.replace('U', 'T')
    by_seq = {s: g for s, g in db.groupby('seq')}
    longs = [(s, g) for s, g in by_seq.items() if len(s) >= 30]
    rows, unresolved = [], []
    for name, seq in cat.items():
        gclass = 'AluACA' if name in alu else 'snoRNA'
        hit, how = by_seq.get(seq), 'exact'
        if hit is None:
            c = [g for s, g in longs if (seq in s and len(seq) >= 0.9 * len(s))
                 or (s in seq and len(s) >= 0.9 * len(seq))]
            hit, how = (pd.concat(c), 'contained') if c else (None, 'none')
        toks, sid, box = [], '', ''
        if hit is None:
            gtype = name_type(name, gclass)
        else:
            box = hit.box_type.mode().iat[0]
            gtype = BOX_TO_TYPE.get(box, 'unknown')
            toks = sorted({t for col in ('rrna_targets', 'snrna_targets') for v in hit[col]
                           for t in re.split(r'[;,]\s*', v) if t})
            sid = ','.join(sorted(set(hit.snodb_id)))
        tgt, bad = parse_targets(toks, rmap, snrna)
        unresolved += bad
        rows.append(dict(guide=name, len=len(seq), guide_class=gclass, snodb_match=how, snodb_id=sid, box_type=box,
                         guide_type=gtype, known_targets=';'.join(f'{r}:{q}' for r, q in sorted(set(tgt)))))
    g = pd.DataFrame(rows)
    g.to_csv(a.out, sep='\t', index=False)
    print(f'{len(g):,} records -> {a.out}; snoDB match {g.snodb_match.value_counts().to_dict()}; '
          f'type {g.guide_type.value_counts().to_dict()}; {len(unresolved)} unresolved target tokens')
    t = g[g.known_targets != ''].assign(t=lambda x: x.known_targets.str.split(';')).explode('t')
    t[['ref', 'pos']] = t.t.str.rsplit(':', n=1, expand=True)
    t['nt'] = [small[r][int(q) - 1] if r in small and int(q) <= len(small[r]) else '?' for r, q in zip(t.ref, t.pos)]
    for k in ('H/ACA', 'C/D'):
        x = t[t.guide_type == k]
        print(f'[check] {k}: {len(x)} targets on {x.guide.nunique()} guides; nt {x.nt.value_counts().to_dict()}'
              + ('  (pseudouridines: should be ~all T)' if k == 'H/ACA' else ''))
    h = t[(t.guide_type == 'H/ACA') & (t.ref == RRNA_45S)]
    print(f'[check] distinct H/ACA 45S positions: {h.pos.nunique()}')


if __name__ == '__main__':
    main()
