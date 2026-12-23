"""Exact reduced inertia tests on rounded high-order hard angular Ritz trials.
Uses R26 exact disk moment and upper stiffness construction, not numerical residuals."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial,ceil
from pathlib import Path
import json, numpy as np
from scipy.linalg import eigh
# Import only the documented reusable pure functions from R26, without its executable tests.
src=Path(__file__).with_name('r26_certificate.py').read_text()
a=src.index('@lru_cache(None)\ndef mom(');b=src.index('\nhard=[];',a)
exec(compile(src[a:b], 'r26_reused_disk_moments','exec'))
def gram(A,C):
    N=len(A);k=len(C);D=[[sum((A[i][j]*C[t][j] for j in range(N)),F(0)) for i in range(N)] for t in range(k)]
    return [[sum((C[i][a]*D[j][a] for a in range(N)),F(0)) for j in range(k)] for i in range(k)]
old=json.loads(Path('results/r26_certificate.json').read_text());old_up=list(map(F,old['all_kappa_ordered_upper_first8']))
all_up=[];rows=[]
for n in map(F,['1/2','3/2','5/2','7/2']):
    K,M=ritz(n,5);N=len(K)
    ev,V=eigh(np.array(K,float),np.array(M,float),subset_by_index=[0,2])
    coeff=[[F(round(float(x)*10**12),10**12) for x in V[:,i]] for i in range(3)]
    Kr,Mr=gram(K,coeff),gram(M,coeff)
    cs=[]
    for j in range(1,4):
        threshold=F(ceil(float(ev[j-1])*10**9)+3,10**9)
        for q in range(9):
            try:cnt=inertia([[Kr[r][c]-threshold*Mr[r][c] for c in range(j)] for r in range(j)])
            except ArithmeticError:cnt=-1
            if cnt==j:break
            threshold+=F(10**(q+1),10**9)
        assert cnt==j
        cs.append(str(threshold));all_up.extend([threshold,threshold])
    rows.append({'angular_n':str(n),'full_dimension':N,'reduced_columns':[[str(x) for x in c] for c in coeff],'certified_upper':cs,'numerical_proposals':ev.tolist()});print(n,cs,flush=True)
all_up.sort();uppers=[min(a,b) for a,b in zip(old_up,all_up[:8])]
ref=json.loads(Path('results/r29_spectral_certificate.json').read_text());intervals=[]
for row in ref['rows']:
    low=list(map(F,row['lower_exact']));up=[min(a,b) for a,b in zip(map(F,row['upper_exact']),uppers)];assert all(0<a<=b for a,b in zip(low,up))
    intervals.append({'kappa':row['kappa'],'lower_exact':[str(x) for x in low],'upper_exact':[str(x) for x in up]})
out={'scope':__doc__,'hard_sector_rows':rows,'old_upper_first8':list(map(str,old_up)),'new_upper_first8':list(map(str,uppers)),'intervals':intervals,'warning':'Upper thresholds only. Lower bounds inherited from R29; no narrow general stiffness enclosure or crossing location asserted.'}
Path('results/r30_hard_ritz.json').write_text(json.dumps(out,indent=2)+'\n');print('all kappa first eight upper',list(map(float,uppers)))
