#!/usr/bin/env python3
"""Exact rational Gaussian reweighting certificates for the ORIGINAL quartic lattice.
No numerical dynamics, no external solver. All reported intervals use Fraction.
"""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from pathlib import Path
from random import Random
import json, math, platform

def inv(A):
    n=len(A); M=[list(map(F,row))+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        k=next(k for k in range(i,n) if M[k][i]); M[k],M[i]=M[i],M[k]
        v=M[i][i]; M[i]=[x/v for x in M[i]]
        for k in range(n):
            if k!=i and M[k][i]:
                v=M[k][i]; M[k]=[x-v*y for x,y in zip(M[k],M[i])]
    C=[row[n:] for row in M]
    assert all(sum(A[i][k]*C[k][j] for k in range(n))==int(i==j) for i in range(n) for j in range(n))
    return C

def strinterval(a,b,places=12):
    t=10**places; lo=(a*t).__floor__(); hi=(b*t).__ceil__()
    def fmt(k):return f'{k//t}.{k%t:0{places}d}'
    assert F(lo,t)<=a<=b<=F(hi,t)
    return {'lower_exact':str(a),'upper_exact':str(b),'outward_decimal':[fmt(lo),fmt(hi)]}

def certify(twist, g=F(1,1000)):
    # nu^2=Omega^2=T=1. Same graph and Hamiltonian as V205.
    N=3; X=list(product(range(N),repeat=3)); I={x:i for i,x in enumerate(X)}; V=len(X)
    def step(x,a):
        i,j,k=x
        if a==0:return ((i+1)%N,(-j)%N if twist and i==N-1 else j,k)
        if a==1:return (i,(j+1)%N,k)
        return (i,j,(k+1)%N)
    S=[I[step(x,0)] for x in X]; Si=[S.index(x) for x in range(V)]
    edges=sorted({tuple(sorted((I[x],I[step(x,a)]))) for x in X for a in range(3)})
    adj=[[] for _ in X]
    for x,y in edges:adj[x].append(y);adj[y].append(x)
    assert len(edges)==3*V and all(len(a)==6 for a in adj)
    K=[[int(x==y)*(1+len(adj[x]))-int(y in adj[x]) for y in range(V)] for x in range(V)]
    assert all(K[S[x]][S[y]]==K[x][y] for x in range(V) for y in range(V))
    C=inv(K)
    forms=[]; index={}
    def form(v):
        v=tuple(sorted((i,F(c)) for i,c in v.items() if c))
        if v not in index:index[v]=len(forms);forms.append(v)
        return index[v]
    def b(x,y):return form({x:-1,y:1})
    B=[b(x,S[x]) for x in range(V)]
    Q=[b(x,y) for x,y in edges]
    G4=[[b(y,x) for y in adj[x]] for x in range(V)]
    G0=[form({i:K[x][i]+K[S[x]][i] for i in range(V)}) for x in range(V)]
    @lru_cache(None)
    def cov(i,j):return sum(a*c*C[x][y] for x,a in forms[i] for y,c in forms[j])
    @lru_cache(None)
    def wick(t):
        if not t:return F(1)
        if len(t)%2:return F(0)
        # Group equal indices, preserving their multiplicities.
        u=t[0]; rem=t[1:]; ans=F(0)
        for v in set(rem):
            k=rem.index(v); ans+=rem.count(v)*cov(min(u,v),max(u,v))*wick(rem[:k]+rem[k+1:])
        return ans
    def ex(*ids):return wick(tuple(sorted(ids)))
    def dotpoly(A,B,extra=()):
        return sum(a*c*ex(*(u+v+extra)) for a,u in A for c,v in B)
    # Integrate p exactly: m0=T/(4V) sum E[(W(b_x)+W(b_prev))^2].
    meanQ=sum(ex(*([b0]*4)) for b0 in Q)/4
    zlo=1-g*meanQ; assert zlo>0
    h=[]; correction=[]
    for x in range(V):
        A=[(F(1),(b0,)) for b0 in (B[x],B[Si[x]])]+[(g,(b0,)*3) for b0 in (B[x],B[Si[x]])]
        h.append(dotpoly(A,A)); correction.append(sum(dotpoly(A,A,(b0,)*4) for b0 in Q)/4)
    m0_ref=sum(h)/(4*V); qj2=sum(correction)/(4*V)
    mlo=max(F(0),m0_ref-g*qj2); mhi=m0_ref/zlo; assert mlo>0
    # LJ/g = (sum_x B_x + 3 sum_x (b_x^2-b_prev^2)p_x^2)/(2 sqrt V).
    # Sum of conditional means of the p-term vanishes identically.
    # Cauchy bounds (sum B_x)^2 <= V sum B_x^2; no sign cancellation assumed.
    B2=F(0); p2=F(0)
    for x in range(V):
        y=S[x]; b0=B[x]; b1=B[Si[x]]
        A=[(F(1),(G0[x],)+(b0,)*3)]
        for v in G4[x]+G4[y]:
            A += [(F(1),(v,)*3+(b0,)),(g,(v,)*3+(b0,)*3)]
        B2+=dotpoly(A,A)
        p2+=ex(*(b0,)*4)+ex(*(b1,)*4)-2*ex(b0,b0,b1,b1)
    m2hi=g*g*(V*B2+18*p2)/(4*V*zlo); assert m2hi>0
    # Independent rational pointwise check of the LJ decomposition; no Gaussian assumption.
    rng=Random(206+int(twist)); checks=0
    for _ in range(12):
        q=[F(rng.randrange(-7,8),5) for x in X]; p=[F(rng.randrange(-7,8),3) for x in X]
        bv=[q[S[x]]-q[x] for x in range(V)]
        Gq=[sum(K[x][y]*q[y] for y in range(V)) for x in range(V)]
        Gc=[sum((q[x]-q[y])**3 for y in adj[x]) for x in range(V)]
        G=[a+g*b for a,b in zip(Gq,Gc)]
        direct=F(1,2)*sum((G[x]+G[S[x]])*(bv[x]+g*bv[x]**3)-(1+3*g*bv[x]**2)*(p[S[x]]**2-p[x]**2) for x in range(V))
        reduced=g/2*sum((Gq[x]+Gq[S[x]])*bv[x]**3+(Gc[x]+Gc[S[x]])*(bv[x]+g*bv[x]**3)+3*(bv[x]**2-bv[Si[x]]**2)*p[x]**2 for x in range(V))
        assert direct==reduced; checks+=1
    for x in B:
        assert ex(x,x,x,x)==3*ex(x,x)**2; checks+=1
        assert ex(*([x]*6))==15*ex(x,x)**3; checks+=1
    vals={}
    for r in [F(1),F(1,10),F(1,100)]:
        lo=mlo*mlo*r*r/(mlo*r*r+m2hi)
        vals[str(r)]={'rK':strinterval(lo,mhi),'K':strinterval(lo/r,mhi/r)}
    return {'N':N,'sites':V,'geometry':'M' if twist else 'T','nu_squared':1,'Omega_squared':1,'T':1,'g':str(g), 'Zg_over_Z0':strinterval(zlo,F(1)), 'm0':strinterval(mlo,mhi),'m2_upper_exact':str(m2hi),'m2_upper_decimal':strinterval(F(0),m2hi)['outward_decimal'][1], 'abel':vals,'wick_cache':str(wick.cache_info()),'verified_inverse_entries':V*V,'exact_pointwise_and_wick_checks':checks,'scope':'Exact rational Gaussian expectations and nonperturbative reweight inequalities, no approximate Gibbs samples or ODE trajectories.'}

if __name__=='__main__':
    result={'version':'V206','python':platform.python_version(),'cases':[certify(False),certify(True)],'status':'PASS'}
    Path(__file__).with_name('V206_VERIFICATION.json').write_text(json.dumps(result,indent=2)+'\n')
    for x in result['cases']:
        print(x['geometry'],'m0',x['m0']['outward_decimal'],'m2 upper',x['m2_upper_decimal'],'Z',x['Zg_over_Z0']['outward_decimal'])
        for r,v in x['abel'].items():print('r',r,'rK',v['rK']['outward_decimal'],'K',v['K']['outward_decimal'])
