#!/usr/bin/env python3
"""Exact combinatorial/normalization regressions and numerical alternating projections.
Numerical search is NOT an existence proof. Candidate variance is subsequently evaluated
exactly on integer Gaussian coordinates (normalization is rational in the quartics).
"""
import json, math
from fractions import Fraction
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]

def exact_regression(d):
    g=math.gcd(d,2); r=g*(d+1)//2
    counts=[[0]*d for _ in range(d)]; dims=[]
    for e in range(g):
        dims.append(sum(j<=(e-j)%d for j in range(d)))
        for j in range(d):
            for t in range(d): counts[(j+t)%d][(e-j+t)%d]+=1
    assert sum(dims)==r and all(x==g for row in counts for x in row)
    # Exact uncompressed inner-product identity for symmetric Gaussian-integer matrices.
    A=lambda a,b:(a+b+1, a*b-2); B=lambda a,b:(a*a+b*b+2,a+b-1)
    def dot(a,b):return (a[0]*b[0]+a[1]*b[1],a[0]*b[1]-a[1]*b[0])
    def add(seq):return tuple(map(sum,zip(*seq)))
    inn=add(dot(A(a,b),B(a,b)) for a in range(d) for b in range(d))
    lifted=add(dot(A((j+t)%d,(e-j+t)%d),B((j+t)%d,(e-j+t)%d)) for e in range(g) for j in range(d) for t in range(d))
    assert lifted==tuple(g*x for x in inn)
    # Coefficient height bound and threshold recipe (factorized: no huge exponentiation).
    H=2048*d**6; n=2*d; base=16*H*8**n; exponent=n*16**n
    assert 16*d*(d+1)+8*d*d<=32*d*d and H>=2*n+2
    return {'d':d,'block_dimensions':dims,'pair_multiplicity':g,'exact_inner_product':'PASS','height_bound':H,'gap_base':str(base),'gap_exponent':str(exponent)}

def variance_integer(x,y):
    d=len(x); N=sum(a*a+b*b for a,b in zip(x,y)); assert N
    # Exact integer pair arithmetic, then normalize by N^2 in quartics.
    z=list(zip(x,y)); w=[(a,-b) for a,b in z]
    def mul(u,v):return (u[0]*v[0]-u[1]*v[1],u[0]*v[1]+u[1]*v[0])
    G=0
    for p in range(d):
      for k in range(d):
        a=b=0
        for j in range(d):
            u,v=mul(mul(z[j],w[(j+p)%d]),mul(w[(j+k)%d],z[(j+p+k)%d])); a+=u;b+=v
        a=(d+1)*a-(int(p==0)+int(k==0))*N*N; b*=d+1
        G+=a*a+b*b
    return Fraction(d*G,(d+1)**2*N**4)

class Geometry:
    def __init__(self,d):
        self.d=d;self.g=math.gcd(d,2); self.r=self.g*(d+1)//2; self.blocks=[]
        j=np.arange(d)[:,None];t=np.arange(d)[None,:]
        for e in range(self.g):
            Q=[]
            for a in range(d):
                b=(e-a)%d
                if a>b:continue
                v=np.zeros(d);v[a]=1
                if a!=b:v[b]=1;v/=np.sqrt(2)
                Q.append(v)
            self.blocks.append((np.array(Q).T,(j+t)%d,(e-j+t)%d))
    def lift(self,M):return [Q.T@M[a,b]/np.sqrt(self.g) for Q,a,b in self.blocks]
    def adjoint(self,Y):
        M=np.zeros((self.d,self.d),complex)
        for y,(Q,a,b) in zip(Y,self.blocks):np.add.at(M,(a,b),Q@y/np.sqrt(self.g))
        return (M+M.T)/2
    def polar(self,T):
        Y=[]; sig=[]
        for t in T:
            u,s,vh=np.linalg.svd(t,full_matrices=False);Y.append(u@vh/np.sqrt(self.r));sig.extend(s)
        return Y,np.array(sig)
    def step(self,z):
        T=self.lift(np.outer(z,z)); Y,s=self.polar(T)
        M=self.adjoint(Y); A=M.real;B=M.imag
        vals,vecs=np.linalg.eigh(np.block([[A,B],[B,-A]]));v=vecs[:,-1];z1=v[:self.d]+1j*v[self.d:]
        return z1,np.sum((s-1/np.sqrt(self.r))**2)
    def metrics(self,z):
        T=self.lift(np.outer(z,z));Y,s=self.polar(T)
        D=float(np.sum((s-1/np.sqrt(self.r))**2))
        V=float(self.d*self.g*sum(np.linalg.norm(t@t.conj().T-np.eye(t.shape[0])/self.r)**2 for t in T))
        return D,V

def run(d):
    geo=Geometry(d); rng=np.random.default_rng(19000+d);j=np.arange(d)
    base=np.exp(-np.log(4*d)*j*j+1j*np.pi*j/(2*d));base/=np.linalg.norm(base)
    best=None
    for k in range(8):
        z=base.copy() if k==0 else base+0.25*(rng.normal(size=d)+1j*rng.normal(size=d));z/=np.linalg.norm(z)
        start=geo.metrics(z)[0];old=start;max_inc=0
        for it in range(1500):
            znew,dist=geo.step(z); z=znew; current,V=geo.metrics(z)
            max_inc=max(max_inc,current-old);assert current<=old+2e-12
            if current<1e-28 or (it>30 and abs(current-old)<1e-15*max(current,1e-15)):break
            old=current
        D,V=geo.metrics(z)
        if best is None or D<best[0]:best=(D,V,k,it+1,start,max_inc,z.copy())
        if D<1e-28:break
    D,V,k,it,start,inc,z=best
    scale=10**15;x=[int(round(v.real*scale)) for v in z];y=[int(round(v.imag*scale)) for v in z]
    exact=variance_integer(x,y)
    # Direct rational residual calculation is independent of numerical SVD.
    assert exact>=0
    # Bound compares squared distances, no promise of universal convergence.
    assert (d*geo.g/geo.r)*D<=V+1e-12 and V<=d*geo.g*(1+1/np.sqrt(geo.r))**2*D+1e-12
    return {'d':d,'start_index':k,'iterations':it,'initial_distance_squared':start,'final_distance_squared':D,'numerical_variance':V,'maximum_observed_step_increase':inc,'integer_real':x,'integer_imag':y,'exact_variance_numerator':str(exact.numerator),'exact_variance_denominator':str(exact.denominator),'exact_variance_display':float(exact),'scope':'rationally evaluated near-SIC candidate, not existence certificate'}

if __name__=='__main__':
    reg=[exact_regression(d) for d in range(2,33)]
    (root/'certificates/r19_structure_exact.json').write_text(json.dumps(reg,indent=2)+'\n')
    print('PASS: exact structure/height regressions d=2,...,32',flush=True)
    data=[]
    for d in range(2,13):
        v=run(d);data.append(v);print(d,v['start_index'],v['iterations'],v['exact_variance_display'],flush=True)
    (root/'certificates/r19_projection_diagnostics.json').write_text(json.dumps(data,indent=2)+'\n')
