#!/usr/bin/env python3
"""H1 step 2, held-out check: loci selected by GAR1 over the C/D baits (locus_binding_model.py), read in DKC1.
Intervals are exact on the DKC1 IP/input counts and ignore locus-to-locus variation."""
import os
import sys
import numpy as np
import pandas as pd
from scipy.stats import binomtest, fisher_exact
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..')]
from make_crossbait_report import load_coverage              # noqa: E402
from paths import proj                                       # noqa: E402
T = os.path.join(proj(), 'results', 'chimeric_trunc75')
ipc,inc,size=load_coverage(T)
r=pd.read_csv(os.path.join(T, 'locus_model.tsv'),sep='\t').set_index('locus')
CD=['FBL_75nt','NOP56_75nt','NOP58_75nt']
S=r['q1_GAR1_75nt']<.05
def enr(p,ix): return (ipc[p].loc[ix].sum()/size[p][0])/(inc[p].loc[ix].sum()/size[p][1]), int(ipc[p].loc[ix].sum()), int(inc[p].loc[ix].sum())
for lab,ix in (('GAR1-selected',r.index[S]),('not selected',r.index[~S])):
    print(lab,len(ix),{p:tuple(round(float(v),2) for v in enr(p,ix)) for p in ['DKC1_75nt','GAR1_75nt']+CD})
ix=r.index[S]; oth=r.index[~S]
a,b=int(ipc['DKC1_75nt'].loc[ix].sum()),int(inc['DKC1_75nt'].loc[ix].sum()); c,d=int(ipc['DKC1_75nt'].loc[oth].sum()),int(inc['DKC1_75nt'].loc[oth].sum())
print('DKC1 table sel IP/in, non-sel IP/in',a,b,c,d,fisher_exact([[a,b],[c,d]]))
ci=binomtest(a,a+b).proportion_ci(); k=size['DKC1_75nt'][1]/size['DKC1_75nt'][0]
print('DKC1 enrichment on GAR1-selected, exact Poisson CI',a/b*k,[v/(1-v)*k for v in (ci.low,ci.high)])
ci=binomtest(c,c+d).proportion_ci(); print('  non-selected',c/d*k if d else None,[v/(1-v)*k for v in (ci.low,ci.high)])
# per-locus DKC1 IP density (no input): selected vs not, and relative to C/D IPs
D=ipc['DKC1_75nt']/size['DKC1_75nt'][0]; C=sum(ipc[c] for c in CD)/sum(size[c][0] for c in CD)
print('median DKC1 IP/M selected %.2f not %.2f ; share of selected with DKC1 IP/M > C/D IP/M: %.2f not-selected %.2f'%(D[ix].median(),D[oth].median(),(D[ix]>C[ix]).mean(),(D[oth]>C[oth]).mean()))
print('selected with >=2 DKC1 IP/M: %d; >=3 reads in DKC1 IP: %d of %d'%((D[ix]>=2).sum(),(ipc['DKC1_75nt'].loc[ix]>=3).sum(),len(ix)))
