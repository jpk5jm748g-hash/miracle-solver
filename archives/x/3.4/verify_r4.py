#!/usr/bin/env python3
"""Exact nonzero-momentum Pauli algebra and compressed-memory moments.
All certificates use Python integers and fractions. No external solver.
"""
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
from verify_r2 import check_positive,quadratic,act
import json,csv,sys,platform
ROOT=Path(__file__).resolve().parent

def transitions(s):
    l=len(s)
    for x in range(-1,l):
        for q,w in [((3,3),2),((1,),2),((3,),1)]:
            lo=min(0,x); hi=max(l,x+len(q)); a=[0]*(hi-lo); b=a.copy()
            a[-lo:l-lo]=s;b[x-lo:x-lo+len(q)]=q
            phase=0;t=[]
            for u,v in zip(b,a):
                if not u or not v:t.append(u or v)
                elif u==v:t.append(0)
                else:t.append(6-u-v);phase+=1 if (u,v) in ((1,2),(2,3),(3,1)) else -1
            if phase%2:
                while not t[0]:t.pop(0);lo+=1
                while not t[-1]:t.pop()
                assert -1<=lo<=1
                yield tuple(t),lo,(-1 if phase%4==1 else 1)*w

def step(p,a,b,d):
    out=defaultdict(lambda:[0,0])
    for s,(u,v) in p.items():
        for t,shift,w in transitions(s):
            x,y=(d,0) if shift==0 else (a,shift*b)
            out[t][0]+=w*(u*x-v*y);out[t][1]+=w*(u*y+v*x)
    return {s:tuple(c) for s,c in out.items() if any(c)}

def moments(a,b,d,N):
    assert a*a+b*b==d*d
    # h_x=1/2(ZZ_{x-1,x}+ZZ_{x,x+1})+X_x+Z_x/2
    p={(3,3):(d+a,-b),(1,):(2*d,0),(3,):(d,0)};den=2*d;ms=[]
    for r in range(N+1):
        ms.append(F(sum(u*u+v*v for u,v in p.values()),den*den))
        if r<N:p=step(p,a,b,d);den*=d
    return ms

def tail_moments(ms):
    a=[m/ms[0] for m in ms]; inv=[F(1)]
    for n in range(1,len(a)):inv.append(-sum(a[j]*inv[n-j] for j in range(1,n+1)))
    assert a[1]>0
    return [-v/a[1] for v in inv[1:]]

def bounds(ms,z,n):
    q=[]
    for s in (0,1):
        mat=[[z*z*ms[i+j+s]+ms[i+j+s+1] for j in range(n)] for i in range(n)]
        check_positive(mat);q.append(quadratic(mat,ms[s:s+n]))
    l=z*q[0];u=(ms[0]-q[1])/z
    assert 0<=l<=u
    return l,u

def main():
    # z=e^{ik} for k=2 atan(1/q); p=4sin^2(k/2)=2(1-cos k).
    rows=[];records=[]
    for q in (2,4,8,16,32):
        a,b,d=q*q-1,2*q,q*q+1; p=F(2*(d-a),d)
        ms=moments(a,b,d,19); ts=tail_moments(ms)
        assert ms[0]==F(5,4)+F(1+a/F(d),2)
        assert ms[1]==2*p # continuity and symmetrized bond current norm
        rec={'q':q,'phase':[a,b,d],'p':str(p),'density_moments':list(map(str,ms)),'memory_moments':list(map(str,ts))};records.append(rec)
        for lam in (F(1,2),F(1),F(2)):
            z=p*lam;prev=(F(0),ts[0]/z)
            for n in range(1,10):
                lo,hi=bounds(ts,z,n);assert prev[0]<=lo<=hi<=prev[1];prev=lo,hi
                # M(z)/p = (m2/m0)/p * normalized tail response
                scale=ms[1]/ms[0]/p;lo*=scale;hi*=scale
                rows.append({'q':q,'p':str(p),'lambda':str(lam),'degree':n,'lower_exact':str(lo),'upper_exact':str(hi),'lower':float(lo),'upper':float(hi)})
        print('q',q,'chi',ms[0], 'last',[(r['lambda'],r['lower'],r['upper']) for r in rows if r['q']==q and r['degree']==9],flush=True)
    with (ROOT/'memory_r4.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (ROOT/'verification_r4.json').write_text(json.dumps({'status':'PASS exact finite momentum moments and rational Schur certificate','python':sys.version,'platform':platform.platform(),'records':records,'best':[r for r in rows if r['degree']==9]},indent=2)+'\n')
if __name__=='__main__':main()
