#!/usr/bin/env python3
"""Exact integer support evolution, pair counts, and diagnostic spectra."""
import json, math, platform, csv
from pathlib import Path
from fractions import Fraction as F
from collections import deque
import numpy as np
import scipy
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
models=[(4,'ring4',[(i,(i+1)%4) for i in range(4)]),(6,'ring6',[(i,(i+1)%6) for i in range(6)]),(8,'ring8',[(i,(i+1)%8) for i in range(8)]),(8,'torus222',[(i,i^(1<<k)) for i in range(8) for k in range(3) if i<i^(1<<k)])]
steps=120
results=[]; curves=[]
for n,name,edges in models:
    d=1<<n;m=len(edges); den=5*m; rows={}; visits=0
    for s in range(1,d):
        row={}
        for i,j in edges:
            a,b=1<<i,1<<j
            opts=[(s,5)] if not s&(a|b) else [((s&~(a|b))|z,w) for z,w in [(a,1),(b,1),(a|b,3)]]
            for t,w in opts: row[t]=row.get(t,0)+w
        assert sum(row.values())==den
        rows[s]=row
    for s,row in rows.items():
        for t,w in row.items():
            assert 3**s.bit_count()*w==3**t.bit_count()*rows[t].get(s,0)
            visits+=1
    seen={1};q=deque([1])
    while q:
        for t in rows[q.popleft()]:
            if t not in seen: seen.add(t);q.append(t)
    assert len(seen)==d-1
    # Symmetric matrix similar to K, floating spectral diagnostic only.
    a=[]; ii=[]; jj=[]
    for s,row in rows.items():
        for t,w in row.items():
            ii.append(s-1);jj.append(t-1);a.append(w/den*3**((s.bit_count()-t.bit_count())/2))
    sym=csr_matrix((a,(ii,jj)),shape=(d-1,d-1))
    ev=np.sort(eigsh(sym,k=2,which='LA',v0=np.ones(d-1),tol=1e-13,return_eigenvectors=False))
    keep=(1<<(n//2))-1
    p=F(4**(n//2)-1,4**n-1); q0=p*F(4**(n//2),4**n)
    stationary=[0]+[3**s.bit_count() for s in range(1,d)]
    assert sum(stationary)==4**n-1
    x=[0]*d;x[1]=1; scale=1
    exact=[]
    for t in range(steps+1):
        assert sum(x)==scale
        keep_w=F(sum(x[s] for s in range(1,d) if s&~keep==0),scale)
        tv=sum(abs(F(x[s],scale)-F(stationary[s],4**n-1)) for s in range(1,d))/2
        fe=(1+3*keep_w)/4
        exact.append((t,float(keep_w),float(fe),float(tv),str(keep_w.numerator),str(keep_w.denominator)))
        if t<steps:
            y=[0]*d
            for s in range(1,d):
                for z,w in rows[s].items(): y[z]+=x[s]*w
            x=y;scale*=den
    curves.append((name,exact,p))
    results.append(dict(model=name,n=n,edges=m,states=d-1,transitions=visits,checks='exact integer row sums, detailed balance, reachability, normalization',stationary_w=str(p),stationary_fe=str((1+3*p)/4),stationary_perfect=str(q0),stationary_one=str(3*(p-q0)),stationary_none=str(1-3*p+2*q0),w120=exact[-1][1],fe120=exact[-1][2],tv120=exact[-1][3],spectral_gap=float(1-ev[-2]),top_eigen_residual=float(abs(ev[-1]-1))))
# independently count anticommuting ordered pairs on qubits up to n=4
pair_counts=[]
for n in range(1,5):
    d=1<<n; mask=d-1
    def anticomm(a,b): return (((a&mask)&(b>>n)).bit_count()+((b&mask)&(a>>n)).bit_count())%2
    count=sum(anticomm(a,b) for a in range(1,d*d) for b in range(1,d*d))
    assert count==(4**n-1)*2**(2*n-1)
    pair_counts.append([n,count])
# General recovery SDP, exact rational primal/dual certificates for Pauli channels.
# In Bell basis M has eigenvalues p_i/2, J=2 projector on argmax, Y=(pmax/2)I_2.
pauli=[]
for probs in [[F(1),F(0),F(0),F(0)],[F(1,4)]*4,[F(1,2),F(0),F(0),F(1,2)],[F(7,10),F(1,10),F(1,10),F(1,10)],[F(1,10),F(6,10),F(2,10),F(1,10)]]:
    assert sum(probs)==1
    pmax=max(probs); dual=[(pmax-p)/2 for p in probs]
    assert min(dual)==0 and all(x>=0 for x in dual)
    pauli.append(dict(probabilities=list(map(str,probs)),primal=str(pmax),dual=str(pmax),dual_slack=list(map(str,dual))))
report=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),support=results,pair_counts=pair_counts,pauli_channel_exact_certificates=pauli)
(ROOT/'data/r02_exact.json').write_text(json.dumps(report,indent=2)+'\n')
with (ROOT/'data/r02_support.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['model','steps','support_float','reverse_Fe_float','TV_float','support_num','support_den'])
    for name,exact,_ in curves:
        for row in exact:w.writerow([name,*row])
fig,ax=plt.subplots(1,2,figsize=(9,3.5),layout='constrained')
for name,exact,p in curves:
    x,y,fe,tv,_,_=zip(*exact)
    ax[0].plot(x,fe,label=name);ax[1].semilogy(x,np.maximum(tv,1e-30),label=name)
ax[0].set(xlabel='Random edge updates',ylabel='Mean reverse-decoder fidelity',ylim=(.24,1.02));ax[1].set(xlabel='Random edge updates',ylabel='Total variation distance')
for a in ax:a.grid(alpha=.2);a.legend(fontsize=8)
fig.savefig(ROOT/'figures/r02_markov.pdf');plt.close(fig)
print(json.dumps(report,indent=2))
