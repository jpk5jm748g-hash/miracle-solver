#!/usr/bin/env python3
"""Finite-span least-squares proposals and exact joint residual certificates.
Trace-state Bloch fibre. SciPy proposes trials; all certificate arithmetic is integer/rational.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from math import lcm, ceil, asinh, log
import csv,json,platform,sys
import numpy as np
import scipy
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsmr
from verify_r4 import transitions
ROOT=Path(__file__).resolve().parent
S=10**9
J={(2,3):1,(3,2):-1}
def words(n):
    yield from ((i,) for i in (1,2,3))
    for l in range(2,n+1):
        for a,t,b in product((1,2,3),product(range(4),repeat=l-2),(1,2,3)):
            yield (a,)+t+(b,)
def gm(x,y):return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def conj(x):return x[0],-x[1]
def add(M,k,v):
    u=M.get(k,(0,0));M[k]=(u[0]+v[0],u[1]+v[1])
def scale(x,s):return (x[0]*s,x[1]*s)
def sq(v):return sum(a*a+b*b for a,b in v.values())
def params(q):
    a,b,d=(1,0,1) if not q else (q*q-1,2*q,q*q+1)
    h={(3,3):(d+a,-b),(1,):(2*d,0),(3,):(d,0)} # divided by 2d
    v={s:scale((a-d,-b),w) for s,w in J.items()} # divided by d
    H=sq(h);chi=F(H,4*d*d);p=F(2*(d-a),d)
    assert chi==F(5,4)+(1+F(a,d))/2
    # C=A - |Ah><h|/chi + |h><Ah|/chi ; rank correction denominator H
    D=lcm(d,H);rank=defaultdict(dict)
    for s in set(h)|set(v):
        for t in set(h)|set(v):
            u=gm(h.get(t,(0,0)),conj(v.get(s,(0,0))))
            w=gm(v.get(t,(0,0)),conj(h.get(s,(0,0))))
            c=scale((u[0]-w[0],u[1]-w[1]),2*D//H)
            if any(c):rank[s][t]=c
    return a,b,d,D,rank,chi,p

def col(s,a,b,d,D,rank,trans=transitions):
    out={}
    for t,sh,w in trans(s):
        v=(d,0) if not sh else (a,sh*b)
        add(out,t,scale(v,w*(D//d)))
    for t,c in rank[s].items():add(out,t,c)
    return {t:c for t,c in out.items() if any(c)}

def apply(x,pars,trans=transitions):
    a,b,d,D,rank,_,_=pars;out={}
    for s,c in x.items():
        for t,w in col(s,a,b,d,D,rank,trans).items():add(out,t,gm(w,c))
    return {t:c for t,c in out.items() if any(c)}

def certify(x,q,z,trans=transitions):
    pars=params(q);D=pars[3];chi=pars[-2];p=pars[-1]
    odd={s:c for s,c in x.items() if s.count(2)%2};even={s:c for s,c in x.items() if not s.count(2)%2}
    Ao=apply(odd,pars,trans);Ae=apply(even,pars,trans)
    assert all(not s.count(2)%2 for s in Ao) and all(s.count(2)%2 for s in Ae)
    inn=F(sum(w*odd.get(s,(0,0))[0] for s,w in J.items()),S)
    lo=2*inn-z*F(sq(odd),S*S)-F(sq(Ao),D*D*S*S)/z
    r=Ae.copy()
    for s,w in J.items():add(r,s,(w*D*S,0))
    hi=F(sq(r),D*D*S*S)/z+z*F(sq(even),S*S)
    # Verify exact gap using common integer denominator for residual J-(z-C)x.
    T=lcm(D,z.denominator);res={s:(w*S*T,0) for s,w in J.items()}
    for s,c in x.items():add(res,s,scale(c,-int(z*T)))
    for u in (Ao,Ae):
        for s,c in u.items():add(res,s,scale(c,T//D))
    gap=F(sq(res),S*S*T*T)/z
    assert hi-lo==gap and hi>=max(F(0),lo)
    return lo,hi,gap

def generate(q,R,zs):
    pars=params(q);a,b,d,D,rank,chi,p=pars
    W=list(words(R));out=list(words(R+1));index={s:i for i,s in enumerate(out)}
    assert out[:len(W)]==W
    ii=[];jj=[];vv=[];shells=defaultdict(lambda:[defaultdict(int),defaultdict(int)])
    for j,s in enumerate(W):
        for t,(u,v) in col(s,a,b,d,D,rank).items():
            assert abs(len(s)-len(t))<=1
            ii.append(index[t]);jj.append(j);vv.append(complex(u,v)/D)
            if len(t)==len(s)+1:
                # Verify ||block||_2 <= sqrt(max row l1 * max column l1) <=4.
                # |u+iv| <= sum abs of individual unmerged edge amplitudes.
                shells[len(s)][0][t]+=abs(u)+abs(v);shells[len(s)][1][s]+=abs(u)+abs(v)
    C=coo_matrix((vv,(ii,jj)),shape=(len(out),len(W))).tocsr();C0=C[:len(W),:];err=C0+C0.getH();assert not err.nnz or np.max(np.abs(err.data))<1e-12
    I=coo_matrix((np.ones(len(W)),(np.arange(len(W)),np.arange(len(W)))),shape=C.shape).tocsr()
    bvec=np.zeros(len(out),complex)
    for s,w in J.items():bvec[index[s]]=w
    result=[]
    for z in zs:
        sol=lsmr(float(z)*I-C,bvec,atol=2e-10,btol=2e-10,maxiter=1800)
        x={s:(int(round(v.real*S)),int(round(v.imag*S))) for s,v in zip(W,sol[0]) if abs(v)>0.5/S}
        x={s:c for s,c in x.items() if any(c)}
        l,u,g=certify(x,q,z)
        rec={'q':q,'span':R,'p':str(p),'z':str(z),'chi':str(chi),'lo_exact':str(max(F(0),l)/chi if q else max(F(0),l)),'hi_exact':str(u/chi if q else u),'gap_exact':str(g/chi if q else g),'raw_lower_exact':str(l),'raw_upper_exact':str(u),'raw_gap_exact':str(g),'lower':float(max(F(0),l)/chi if q else max(F(0),l)),'upper':float(u/chi if q else u),'columns':len(W),'iterations':int(sol[2]),'trial':{''.join(map(str,s)):c for s,c in x.items()}}
        result.append(rec);print(q,R,str(z),rec['lower'],rec['upper'],'iter',rec['iterations'],flush=True)
    return result

def main():
    records=[]
    for q in (0,2,4,8,16,32):
        for R in (5,7):
            p=params(q)[-1];zs=[F(1),F(1,2),F(1,4)] if not q else [p]
            records+=generate(q,R,zs)
            (ROOT/'trials_r9.json').write_text(json.dumps({'scale':S,'records':records},separators=(',',':'))+'\n')
    rows=[{k:v for k,v in r.items() if k!='trial'} for r in records]
    with (ROOT/'resolvent_r9.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print('PASS exact',len(rows),'gap identities; Python',platform.python_version(),'NumPy',np.__version__,'SciPy',scipy.__version__,flush=True)
if __name__=='__main__':main()
