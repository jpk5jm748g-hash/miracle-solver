#!/usr/bin/env python3
"""Exact local PTM, graph gauge, and archived experimental histogram certificates.
No network or external solver. Run from any directory. Integer/rational arithmetic.
"""
import itertools as it, json, sys, hashlib
from fractions import Fraction as F
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'data'

def subsets(n,k):
    return [s for m in range(k+1) for s in it.combinations(range(n),m)]

def embed(a,S,n):
    # Pauli-transfer indices per site: I,X,Y,Z; identity superoperator outside S.
    rest=tuple(i for i in range(n) if i not in S)
    order=S+rest
    b=np.kron(a,np.eye(4**len(rest),dtype=np.int64))
    axes=[order.index(i) for i in range(n)]
    return b.reshape([4]*(2*n)).transpose(axes+[n+j for j in axes]).reshape(4**n,4**n)

def extract(A,S,n):
    # trace output and prepare maximally mixed input on all spectators
    r=tuple(i for i in range(n) if i not in S);order=S+r
    b=A.reshape([4]*(2*n)).transpose(list(order)+[n+j for j in order])
    d=4**len(S);e=4**len(r)
    return b.reshape(d,e,d,e)[:,0,:,0].copy()

def recover(A,n,k):
    ss=subsets(n,k); raw={S:extract(A,S,n) for S in ss}; ans=np.zeros_like(A)
    pieces={}
    for S in ss:
        q=np.zeros_like(raw[S]);m=len(S)
        for T in subsets(m,m):
            labels=tuple(S[j] for j in T)
            q+=(-1)**(m-len(T))*embed(raw[labels],T,m)
        pieces[S]=q;ans+=embed(q,S,n)
        # centered component: any spectator extraction on a site in S vanishes
        for j in range(m):
            assert not extract(q,tuple(i for i in range(m) if i!=j),m).any()
        assert not q[0].any() # trace annihilating
    return ans,pieces,raw

# Exact synthetic maps, arbitrary local trace-annihilating Hermiticity-preserving maps
# (not all such maps are GKSL); plus physical Pauli Hamiltonian/dephasing examples.
rng=np.random.default_rng(20261201)
checks=[]
for n,k in [(3,1),(4,2),(4,3),(5,2)]:
    A=np.zeros((4**n,4**n),np.int64)
    for S in subsets(n,k)[1:]:
        a=rng.integers(-3,4,(4**len(S),4**len(S)),dtype=np.int64);a[0]=0
        A+=embed(a,S,n)
    ans,pieces,raw=recover(A,n,k)
    assert np.array_equal(A,ans)
    # E_S E_T = E_(S intersect T) on each pair of sampled sets
    sample=subsets(n,min(k,2));cnt=0
    for S in sample:
        for T in sample:
            U=tuple(sorted(set(S)&set(T)))
            # evaluate on small extracted S with T spectators removed, no large multiply
            R=tuple(i for i,s in enumerate(S) if s in T)
            assert np.array_equal(extract(raw[S],R,len(S)),raw[U]);cnt+=1
    checks.append({'n':n,'k':k,'entries':int(A.size),'intersection_checks':cnt,'kind':'synthetic real HP/TA'})
# Exact physical GKSL using Pauli multiplication phases
# matrices act on Hermitian Pauli basis with normalized trace coefficients.
prod={(1,2):(1j,3),(2,3):(1j,1),(3,1):(1j,2),(2,1):(-1j,3),(3,2):(-1j,1),(1,3):(-1j,2)}
def mul(p,q):
    ph=1;out=[]
    for a,b in zip(p,q):
        if a==0:c=b
        elif b==0:c=a
        elif a==b:c=0
        else:w,c=prod[a,b];ph*=w
        out.append(c)
    return ph,tuple(out)
def physical(p,h,g):
    B=list(it.product(range(4),repeat=len(p)));ix={b:i for i,b in enumerate(B)}
    a=np.zeros((len(B),len(B)),np.int64)
    for j,q in enumerate(B):
        u,r=mul(p,q);v,s=mul(q,p);assert r==s
        c=-1j*h*(u-v);assert c.imag==0;a[ix[r],j]+=int(c.real)
        w,z=mul(r,p);assert z==q and (u*w).imag==0
        a[j,j]+=g*(int((u*w).real)-1)
    return a
n=4;A=np.zeros((4**n,4**n),np.int64)
for S,p,h,g in [((0,),(1,),2,1),((1,3),(1,2),-3,2),((0,2),(3,3),4,1),((0,1,3),(2,1,3),1,3)]:
    A+=embed(physical(p,h,g),S,n)
ans,pieces,raw=recover(A,n,3);assert np.array_equal(A,ans)
checks.append({'n':n,'k':3,'entries':int(A.size),'kind':'exact Pauli Hamiltonian + positive Pauli jump rates'})
# Graph Z2 gauge invariants on complete graph K5, all edge assignments / all gauge orbits
n=5; edges=list(it.combinations(range(n),2)); trees=[(0,i) for i in range(1,n)]
idx={e:i for i,e in enumerate(edges)}; cycles=[(idx[(0,i)],idx[(0,j)],idx[(i,j)]) for i,j in edges if i!=0]
def sig(b):return tuple(sum((b>>k)&1 for k in cyc)%2 for cyc in cycles)
def gauge(b,v):
    return b ^ sum((((v>>i)^(v>>j))&1)<<k for k,(i,j) in enumerate(edges))
groups={};cnt=0
for b in range(1<<len(edges)):
    orbit={gauge(b,v) for v in range(1<<(n-1))}
    assert len(orbit)==2**(n-1)
    assert all(sig(z)==sig(b) for z in orbit);cnt+=len(orbit)
    representative=min(orbit);s=sig(b)
    if s in groups:assert groups[s]==representative
    else:groups[s]=representative
assert len(groups)==2**(len(edges)-n+1)
# Graph ranks by incidence dimensions; geometry examples explicitly finite graphs.
graphs={}
for name,n,es in [('K51',51,list(it.combinations(range(51),2))),('T3_L3',27,[]),('Mobius_ladder_L5',10,[]),('solid_torus_C5_times_P3_times_P3',45,[])]:
    if name=='T3_L3':
        vs=list(it.product(range(3),repeat=3));vi={v:i for i,v in enumerate(vs)}
        es=list({tuple(sorted((vi[v],vi[tuple((x+1)%3 if j==d else x for j,x in enumerate(v))]))) for v in vs for d in range(3)})
    elif name=='Mobius_ladder_L5':
        es=[(2*x,2*x+1) for x in range(5)]+[(2*x+y,2*(x+1)+y) for x in range(4) for y in range(2)]+[(8,1),(9,0)]
    elif name=='solid_torus_C5_times_P3_times_P3':
        es=[(9*x+3*y+z,9*((x+1)%5)+3*y+z) for x in range(5) for y in range(3) for z in range(3)]
        es += [(9*x+3*y+z,9*x+3*(y+1)+z) for x in range(5) for y in range(2) for z in range(3)]
        es += [(9*x+3*y+z,9*x+3*y+z+1) for x in range(5) for y in range(3) for z in range(2)]
    p=list(range(n))
    def root(i):
        while p[i]!=i:i=p[i]
        return i
    rank=0
    for i,j in es:
        a,b=root(i),root(j)
        if a!=b:p[a]=b;rank+=1
    graphs[name]={'vertices':n,'edges':len(es),'incidence_rank':rank,'cycle_dimension':len(es)-rank}
# Archived exact experimental charge histograms from previously completed GitHub run
source=D/'r5_github_results.json';old=json.loads(source.read_text());h=old['neel_charge_hist']
P=[[F(hist.get(str(i),0),1000) for i in range(52)] for hist in h]
assert all(sum(p)==1 for p in P)
def tv(a,b):return sum(abs(x-y) for x,y in zip(a,b))/2
mid=[(x+y)/2 for x,y in zip(P[0],P[-1])];r=tv(P[0],P[-1])/2
radii=[tv(p,mid) for p in P];assert max(radii)==r==F(173,1000)
# lower certificate: endpoint triangle inequality; upper: feasible midpoint
assert tv(P[0],P[-1])==F(346,1000)
# Strict rational Hoeffding check: 20 exp(-1000*0.088^2)< 0.01
x=1000*F(88,1000)**2
exp_partial=sum(x**k/F(__import__('math').factorial(k)) for k in range(32));assert exp_partial>2000
# Fixed charge-sector complement and all 10 nonzero times, independent endpoint samples
outside=[1-p[26] for p in P];assert outside[-1]-outside[0]==F(344,1000)
observed_lower=outside[-1]-outside[0]-F(88,1000)
# no cross-time independence needed, within-time independent common mean:
# 22 exp(-2*1000*0.063^2)<0.01
x2=2000*F(63,1000)**2;assert sum(x2**k/F(__import__('math').factorial(k)) for k in range(32))>2200
lower2=outside[-1]-outside[0]-2*F(63,1000)
result={'status':'PASS','python':sys.version,'numpy':np.__version__,'local_map_checks':checks,'ambient_dimension_51_k2':51*12+1275*216,'graph_checks':{'K5_assignments':1024,'K5_orbit_comparisons':cnt,'K5_orbits':len(groups),'geometries':graphs},'archive_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'archive_provenance':'R5 GitHub aggregate replay, not new raw download','empirical_TV_center':{'radius':str(r),'diameter':str(2*r),'midpoint':[str(x) for x in mid],'radii':[str(x) for x in radii]},'conditional_99pct':{'all_pairs_vs_baseline_fixed_sector_independent_pair_margin':'0.088','lower_dynamics_or_readout_TV':str(observed_lower),'equal_readout_radius_if_charge_conserved':str(observed_lower/2),'within_time_only_margin':'0.063','lower_dynamics_or_readout_TV_within_time_only':str(lower2),'equal_readout_radius_within_time_only':str(lower2/2)}}
(D/'r6_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
