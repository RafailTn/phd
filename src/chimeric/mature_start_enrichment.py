#!/usr/bin/env python3
"""H1 step 4, post hoc: IP/input of reads starting at the annotated 5' end against other reads.
Needs mature_end_test.py's offsets. Intervals resample host genes (AluACA) or loci."""
import os
import sys
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..')]
from make_crossbait_report import load_coverage              # noqa: E402
from paths import proj                                       # noqa: E402
T = os.path.join(proj(), 'results', 'chimeric_trunc75')
D = T + '/context/'
w=pd.read_csv(D+'end_windows.tsv',sep='\t').set_index('id'); t=pd.read_csv(D+'end_offsets.tsv.gz',sep='\t'); t['kind']=t.id.map(w.kind)
_,_,size=load_coverage(T + '/blocks')
M=pd.read_csv(D+'loci.tsv',sep='\t').set_index('locus')
rng=np.random.default_rng(1)
libs=['DKC1_75nt','GAR1_75nt','FBL_75nt','NOP56_75nt','NOP58_75nt','DKC1_150nt','GAR1_150nt','FBL_HepG2_rep1','FBL_HepG2_rep2']
def tab(kind,lib,end):
    x=t[(t.kind==kind)&(t.lib==lib)]
    if kind=='AluACA': x=x[x.id.str.contains('novel-ACA')]
    if end: x=x[x.o5.abs()<=5]
    else: x=x[(x.o5.abs()>5)]
    return {r:x[x.role==r].groupby('id').size() for r in ('IP','in')}
B=2000; keep={}
for kind in ('AluACA','H/ACA','C/D'):
    print(kind)
    for l in libs:
        s=size[l][1]/size[l][0]; o=[]
        for end in (True,False):
            c=tab(kind,l,end); ids=sorted(set(c['IP'].index)|set(c['in'].index))
            x=c['IP'].reindex(ids).fillna(0).values; y=c['in'].reindex(ids).fillna(0).values
            g=np.array([M.gene.get(i,i) or i for i in ids]) if kind=='AluACA' else np.array(ids)
            codes,_=pd.factorize(g); n=codes.max()+1; W=rng.multinomial(n,np.full(n,1/n),size=B)
            bt=(W@np.bincount(codes,x,n))/(W@np.bincount(codes,y,n))*s; bt=bt[np.isfinite(bt)]
            o.append(f"{'mature-start' if end else 'other'} {x.sum()/max(y.sum(),1)*s:6.2f} ({np.percentile(bt,2.5):.2f}-{np.percentile(bt,97.5):.2f}) [{int(x.sum())}/{int(y.sum())}]")
        print('  %-15s'%l,' | '.join(o))
