#!/usr/bin/env python3
"""Exact finite-field rank certificate for the R18 Grassl fiducial.
All 24 solutions of the reduced triangular real-coordinate system are checked.
The Main proof uses integrality and reduction at 421 to transfer rank to characteristic zero.
"""
from pathlib import Path
import contextlib, io, json, runpy
from fractions import Fraction
root=Path(__file__).resolve().parents[1]
with contextlib.redirect_stdout(io.StringIO()):
    src=runpy.run_path(str(root/'code/verify_r18_exact_d6.py'))
p=421; d=6
assert all(p%k for k in range(2,21))
def inv(x): return pow(x%p,-1,p)
def roots(fn): return [t for t in range(p) if fn(t)%p==0]
ii=roots(lambda t:t*t+1)[0]
rr=roots(lambda t:t*t-3); ss=roots(lambda t:t*t-7)
assert len(rr)==len(ss)==2

def coords(pt):
    out=[]
    for f in src['v']:
        xy=[0,0]
        for m,c in f.items():
            c=Fraction(str(c)); assert c.denominator%p
            val=c.numerator*inv(c.denominator)
            for v,k in zip(pt,m[:4]): val=val*pow(v,k,p)%p
            assert m[4] in (0,1)
            xy[m[4]]=(xy[m[4]]+val)%p
        out.append(xy)
    return out

def rank(A):
    A=[list(row) for row in A]; r=0
    for j in range(len(A[0])):
        k=next((k for k in range(r,len(A)) if A[k][j]%p),None)
        if k is None: continue
        A[r],A[k]=A[k],A[r]
        A[r]=[x*inv(A[r][j])%p for x in A[r]]
        for k in range(r+1,len(A)):
            c=A[k][j]%p
            if c: A[k]=[(a-c*b)%p for a,b in zip(A[k],A[r])]
        r+=1
    return r

def jac(xy):
    x=[a for a,b in xy]; y=[b for a,b in xy]
    N=sum(a*a+b*b for a,b in xy)%p; assert N
    z=[(a+ii*b)%p for a,b in xy]; w=[(a-ii*b)%p for a,b in xy]
    def cf(P,K,z,w,dz=None,dw=None):
        S=0
        for j in range(d):
            a,b,c,e=j,(j+P)%d,(j+K)%d,(j+P+K)%d
            if dz is None: S+=z[a]*w[b]*w[c]*z[e]
            else: S+=dz[a]*w[b]*w[c]*z[e]+z[a]*dw[b]*w[c]*z[e]+z[a]*w[b]*dw[c]*z[e]+z[a]*w[b]*w[c]*dz[e]
        return S%p
    A=[]
    for P in range(d):
      for K in range(d):
        s=int(P==0)+int(K==0)
        c=cf(P,K,z,w); cc=cf(P,K,w,z)
        assert ((d+1)*c-s*N*N)%p==0 and ((d+1)*cc-s*N*N)%p==0
        rowr=[];rowi=[]
        for j in range(2*d):
            k=j%d; dz=[0]*d; dw=[0]*d
            dz[k]=1 if j<d else ii; dw[k]=1 if j<d else -ii
            dN=2*(x[k] if j<d else y[k])
            c=cf(P,K,z,w,dz,dw); cc=cf(P,K,w,z,dw,dz)
            rowr.append(((d+1)*(c+cc)*inv(2)-2*s*N*dN)%p)
            rowi.append(((d+1)*(c-cc)*inv(2*ii))%p)
        A.extend([rowr,rowi])
    for row in A:
        assert sum(a*b for a,b in zip(row,x+y))%p==0
        assert sum(a*b for a,b in zip(row,[-a for a in y]+x))%p==0
    return rank(A)

results=[]
for r in rr:
 for s in ss:
    aa=roots(lambda a:224*a*a-3*r*s-9); assert len(aa)==2
    for a in aa:
        bb=roots(lambda b:252*b**3-9*(r*s-3)*b+2*(21-5*r*s)*a); assert len(bb)==3
        for b in bb:
            pt=(b,a,s,r); k=jac(coords(pt)); assert k==10,(pt,k)
            results.append({'b_a_s_r':list(pt),'rank':k})
assert len(results)==24
cert={'prime':p,'matrix_shape':[72,12],'complete_reduced_real_coordinate_points':len(results),'results':results,'status':'PASS: rank 10 at every reduced point; characteristic-zero rank transfer is proved in Main R19'}
(root/'certificates/r19_d6_local_exact.json').write_text(json.dumps(cert,indent=2)+'\n')
print(json.dumps(cert,indent=2))
