#!/usr/bin/env python3
"""Exact integer walk counts and rational certificates for unchanged pinned quartic lattice.
No stochastic dynamics, floating-point quadrature, or external solver. NumPy object arrays
only store Python integers for the exact adjacency recurrence. See V207 theorem proofs.
"""
from fractions import Fraction as F
from math import factorial
from itertools import product
from random import Random
import json, platform, hashlib
from pathlib import Path
import numpy as np
from verify_v206 import inv, strinterval

M=128
T=nu2=om2=F(1)
g=F(1,1000)
RHO=6*om2/(nu2+6*om2)
TAIL=T/nu2*RHO**(M+1)

def green_table(shape, points):
    points=sorted(set(tuple(v%l for v,l in zip(p,shape)) for p in points))
    a=np.zeros(shape,dtype=object); a[(0,0,0)]=1
    sums={p:0 for p in points}
    # For our T=nu2=om2=1: common denominator 7^(M+1).
    for k in range(M+1):
        factor=7**(M-k)
        for p in points:sums[p]+=int(a[p])*factor
        if k<M:
            a=sum(np.roll(a,s,axis=i) for i in range(3) for s in (-1,1))
            assert a.dtype==object
    return {p:F(v,7**(M+1)) for p,v in sums.items()}

def step(x,a,N,tw,sgn=1):
    i,j,k=x
    if a==0:
        return ((i+sgn)%N,(-j)%N if tw and not 0<=i+sgn<N else j,k)
    if a==1:return (i,(j+sgn)%N,k)
    return (i,j,(k+sgn)%N)

def finite_forms(N,tw):
    # S and z translations are graph automorphisms; average over transverse j.
    reps=[(0,j,0) for j in range(N if tw else 1)]
    sds=[]; bonds=[]
    for x in reps:
        p=step(x,0,N,tw,1); m=step(x,0,N,tw,-1)
        assert len({x,p,m})==3
        sds.append(({p:1,m:-1},{p:1,x:-2,m:1}))
        bonds.extend([{x:-1,step(x,a,N,tw):1} for a in range(3)])
    forms=[f for pair in sds for f in pair]+bonds
    shape=(2*N if tw else N,N,N)
    def disps(x,y):
        ys=[y]
        if tw:ys.append((y[0]+N,-y[1],y[2]))
        return [tuple((b-a)%l for a,b,l in zip(x,z,shape)) for z in ys]
    points=[d for f in forms for x in f for y in f for d in disps(x,y)]
    tab=green_table(shape,points)
    def qform(f):
        v=sum(a*b*sum(tab[d] for d in disps(x,y)) for x,a in f.items() for y,b in f.items())
        err=sum(a*a for a in f.values())*TAIL
        return max(F(0),v-err),v+err
    sds_v=[(qform(s),qform(d)) for s,d in sds]
    b_v=[qform(b) for b in bonds]
    # Independent exact matrix calculation for N=3: validate cover and all signed forms.
    checks=0
    if N==3:
        xs=list(product(range(N),repeat=3)); I={x:i for i,x in enumerate(xs)}
        adj=[{I[step(x,a,N,tw,sgn)] for a in range(3) for sgn in (-1,1)} for x in xs]
        assert all(len(a)==6 for a in adj)
        S=[I[step(x,0,N,tw)] for x in xs]
        assert all({S[y] for y in adj[i]}==adj[S[i]] for i in range(len(xs)))
        K=[[7*int(i==j)-int(j in adj[i]) for j in range(len(xs))] for i in range(len(xs))]
        C=inv(K)
        for f in forms:
            exact=sum(a*b*C[I[x]][I[y]] for x,a in f.items() for y,b in f.items())
            l,u=qform(f); assert l<=exact<=u; checks+=1
    return sds_v,b_v,checks

def bulk_forms():
    fact=[factorial(k) for k in range(M+1)]
    def count(k,d):
        if k<d or (k-d)%2:return 0
        n=(k-d)//2
        return sum(fact[k]//(fact[a]*fact[a+d]*fact[b]**2*fact[n-a-b]**2) for a in range(n+1) for b in range(n-a+1))
    G=[sum(F(count(k,d),7**(k+1)) for k in range(M+1)) for d in range(3)]
    # Norm-squared tail for s,d,b respectively; exact adjacency operator norm <=6.
    sv=2*(G[0]-G[2]); dv=6*G[0]-8*G[1]+2*G[2]; bv=2*(G[0]-G[1])
    return [((sv-2*TAIL,sv+2*TAIL),(dv-6*TAIL,dv+6*TAIL))],[(bv-2*TAIL,bv+2*TAIL)]*3,0

def cert(sds,bonds):
    vmax=min(2*T/(nu2+2*om2),max(b[1] for b in bonds))
    fac=1+3*g*vmax/om2
    ml=mu=h0=over=F(0)
    for (sl,su),(dl,du) in sds:
        ell=sl/fac
        ml+=om2**2*ell+om2*g/2*ell**2+g*g/16*ell**3
        mu+=om2**2*su+om2*g/2*(3*su**2+9*su*du)+g*g/16*(15*su**3+90*su**2*du+135*su*du**2)
        h0+=om2**2*su
        over+=om2*(om2*ell+g/4*ell**2)
    ml,mu,h0,over=[T*x/(4*len(sds)) for x in (ml,mu,h0,over)]
    # Each representative contributes three bonds; sum/number reps is per site.
    force=240*T*om2*g*g*sum(min(vmax,u)**3 for l,u in bonds)/len(sds)
    assert 0<ml<=mu and 0<over<=mu and force>0
    ans={'m0':strinterval(ml,mu),'harmonic_trial_mass_upper':str(h0),'overlap_lower':str(over),'trial_force_mass_upper':str(force),'max_harmonic_bond_variance_upper':str(vmax),'K':{}}
    for r in [F(1),F(1,10),F(1,100)]:
        lo=r*over**2/(r*r*h0+force); hi=mu/r
        assert 0<lo<=hi
        ans['K'][str(r)]=strinterval(lo,hi)
    return ans

def check_force(tw):
    # Exact polynomial derivative and harmonic cancellation; omit common sqrt(V).
    N=3; xs=list(product(range(N),repeat=3)); I={x:i for i,x in enumerate(xs)}
    V=len(xs); S=[I[step(x,0,N,tw)] for x in xs]; Si=[S.index(i) for i in range(V)]
    edges=sorted({tuple(sorted((I[x],I[step(x,a,N,tw)]))) for x in xs for a in range(3)})
    adj=[[] for x in xs]
    for x,y in edges:adj[x].append(y);adj[y].append(x)
    def A(q):return [-(q[S[i]]-q[Si[i]])/2 for i in range(V)]
    def D(q):return [q[y]-q[x] for x,y in edges]
    def force(q):return sum(b**3*c for b,c in zip(D(q),D(A(q))))
    rng=Random(207+tw); checks=0
    for _ in range(12):
        q=[F(rng.randint(-7,7),5) for x in xs]; p=[F(rng.randint(-7,7),7) for x in xs]; v=[F(rng.randint(-5,5),3) for x in xs]
        aq=A(q); ap=A(p); Kq=[7*q[i]-sum(q[j] for j in adj[i]) for i in range(V)]
        assert sum(p[i]*ap[i] for i in range(V))==0 and sum(Kq[i]*aq[i] for i in range(V))==0; checks+=2
        G4=[sum((q[i]-q[j])**3 for j in adj[i]) for i in range(V)]
        assert -sum((Kq[i]+g*G4[i])*aq[i] for i in range(V))==-g*force(q); checks+=1
        h=F(1,11)
        exact_fd=(force([a-2*h*b for a,b in zip(q,v)])-8*force([a-h*b for a,b in zip(q,v)])+8*force([a+h*b for a,b in zip(q,v)])-force([a+2*h*b for a,b in zip(q,v)]))/(12*h)
        formula=sum(3*b*b*c*d+b**3*e for b,c,d,e in zip(D(q),D(v),D(aq),D(A(v))))
        assert exact_fd==formula; checks+=1
    return checks

def main():
    base=json.load(open('MANIFEST_V206.json'))
    # The delivered slim archive replaces only these two V206 payloads.
    superseded={'DIRECT_HAMILTONIAN_THERMAL_V206_CUMULATIVE_SOURCE.tex','DIRECT_HAMILTONIAN_THERMAL_V206_INTEGRATED_20261211.pdf'}
    kept=[e for e in base['entries'] if Path(e['name']).exists() or e['name'] not in superseded]
    assert all(hashlib.sha256(Path(e['name']).read_bytes()).hexdigest()==e['sha256'] for e in kept)
    print('Prior manifest verified entries:',len(kept),'of',len(base['entries']))
    rows=[]; checks=0
    for N in (3,5,9,17):
        for tw in (False,True):
            a,b,c=finite_forms(N,tw); checks+=c
            row={'N':N,'geometry':'M' if tw else 'T',**cert(a,b)}; rows.append(row)
            print(N,row['geometry'],row['m0']['outward_decimal'],row['K']['1/10']['outward_decimal'],row['K']['1/100']['outward_decimal'],flush=True)
    row={'N':'infinity','geometry':'common bulk',**cert(*bulk_forms()[:2])}; rows.append(row)
    print('bulk',row['m0']['outward_decimal'],row['K']['1/10']['outward_decimal'],row['K']['1/100']['outward_decimal'])
    # Explicit rational log-Sobolev weighted-form constants for B=U/T (degree six).
    a0=nu2/T; b1=1/T; deg=6
    # log 2 <=1 gives safe rational A.
    A=deg*b1*(om2+12*g/a0); B=deg*b1*48*g/a0**2
    alpha=min(F(1),a0/(2*A),1/(2*B))
    assert alpha**2*A<=a0/2 and alpha**2*B<=F(1,2)
    # Weighted-edge identity checked with rational ratios (not a numeric proof of form bound).
    for u,v,w in product(range(-3,4),range(-3,4),[F(1,2),F(1),F(3,2),F(2)]):
        cosh=(w+1/w)/2
        lhs=(u/w-v)*(w*u-v)
        rhs=(u-v)**2-(cosh-1)*(u*u+v*v)
        assert lhs>=rhs; checks+=1
    checks+=check_force(False)+check_force(True)
    # Compare exact interval endpoints, not rounded displays.
    old=json.load(open('V206_VERIFICATION.json'))['cases'][0]['abel']['1/10']['K']; a=rows[0]['K']['1/10']; b=rows[1]['K']['1/10']
    assert F(a['lower_exact'])>=F(old['lower_exact']) and F(a['upper_exact'])<=F(old['upper_exact'])
    assert F(a['upper_exact'])<F(b['lower_exact']); checks+=2
    print('PASS',checks,'exact enclosure, edge-form, force and interval checks; manifest',len(kept))
    data={'version':'V207','python':platform.python_version(),'numpy':np.__version__,'T':str(T),'nu_squared':str(nu2),'Omega_squared':str(om2),'g':str(g),'neumann_order':M,'entry_tail_upper_exact':str(TAIL),'alpha_certified_exact':str(alpha),'exact_checks':checks,'cases':rows,'scope':'analytic inequalities for actual original Hamiltonian, not trajectory or DC values'}
    Path('V207_VERIFICATION.json').write_text(json.dumps(data,indent=2)+'\n')

if __name__=='__main__':main()
