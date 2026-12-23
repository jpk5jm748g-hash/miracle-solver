#!/usr/bin/env python3
"""Exact regression checks for V202, not Gibbs integration or transport proof."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
import json, random, platform
counts = Counter()
def check(name, condition):
    if not condition: raise AssertionError(name)
    counts[name] += 1

def graph(n, Y):
    sites = list(product(range(n), repeat=3)); ids = {s:i for i,s in enumerate(sites)}
    succ=[]; transverse=[]; edges=set(); adj=[set() for _ in sites]
    for x,(i,a,c) in enumerate(sites):
        ys = [ids[((i+1)%n, (-a)%n if Y=='M' and i==n-1 else a,c)], ids[(i,(a+1)%n,c)], ids[(i,a,(c+1)%n)]]
        succ.append(ys[0]); transverse.append(ys[2])
        for y in ys: edges.add(tuple(sorted((x,y)))); adj[x].add(y);adj[y].add(x)
    prev=[0]*len(sites)
    for x,y in enumerate(succ): prev[y]=x
    check('original_simple_edge_count',len(edges)==3*len(sites))
    return sites,succ,prev,transverse,adj,edges

def wick_moment(n,T):
    if n%2:return F(0)
    return prod(range(1,n,2))*T**(n//2)

def rank1(poly, n, T):
    """Independent Gaussian moment pairing E[p_i P]/T, no Wick formula assumed."""
    out=[F(0)]*n
    for mon,c in poly.items():
        ex=Counter(mon);odd=[i for i,k in ex.items() if k%2]
        if len(odd)!=1:continue
        i=odd[0]; ex[i]+=1
        out[i]+=c*prod(wick_moment(k,T) for k in ex.values())/T
    return out

def forces(q,nu2,om2,g,edges):
    G=[nu2*v for v in q]
    for x,y in edges:
        d=q[x]-q[y];w=om2*d+g*d**3
        G[x]+=w;G[y]-=w
    return G

rng=random.Random(20261130)
for Y in ('T','M'):
    for n in (3,4,5,6):
        sites,S,P,Yt,adj,edges=graph(n,Y); V=len(sites)
        for x in range(V):
            A={P[x],x,S[x]}; y=Yt[x]
            check('six_distinct_neighbors',len(adj[x])==6)
            check('transverse_site_omitted_from_current',len(A)==3 and y not in A and y in adj[x])
            B=(set().union(*(adj[a] for a in A))|adj[y])-A
            check('external_event_site_count',len(B)<=24)
        for T,nu2,om2,g in [(F(1),F(1),F(2),F(1,3)),(F(3,2),F(7,5),F(4,7),F(2))]:
            q=[F(rng.randint(-9,9),5) for _ in sites]
            G=forces(q,nu2,om2,g,edges)
            d=[q[S[x]]-q[x] for x in range(V)]
            # Independently form sqrt(V)*LQ by differentiating original Q monomials.
            poly=defaultdict(F)
            for x,y in enumerate(S):
                c=-3*g/2; delta=d[x]
                for i,sgn in ((y,1),(x,-1)):
                    for k,ds in ((y,1),(x,-1)):
                        poly[tuple(sorted((k,i,i)))]+=c*2*delta*ds*sgn
                    poly[(i,)]+=-c*2*delta**2*sgn*G[i]
            b=rank1(poly,V,T)
            predicted=[-3*g*(2*T*(d[x]+d[P[x]])+(d[x]**2-d[P[x]]**2)*G[x]) for x in range(V)]
            for x in range(V):check('original_LQ_rank1_coefficient',b[x]==predicted[x])
            # Recompute full physical force after changing one transverse coordinate.
            for x in (0,V//3,V//2,V-1):
                y=Yt[x];q2=q.copy();q2[y]+=F(7,11)
                G2=forces(q2,nu2,om2,g,edges)
                W=lambda t:om2*t+g*t**3
                check('transverse_conditional_force_difference',G2[x]-G[x]==W(q[x]-q2[y])-W(q[x]-q[y]))
                check('longitudinal_current_coefficient_unchanged',q2[S[x]]-q2[x]==d[x] and q2[x]-q2[P[x]]==d[P[x]])
# Polynomial tests of the symmetric rank-two lowering map using independent momentum moment pairing.
for n in (2,3,5,8):
    for _ in range(10):
        T=F(rng.randint(1,7),3);G=[F(rng.randint(-5,5),7) for i in range(n)]
        def symmetric():
            M=[[F(0)]*n for i in range(n)]
            for i in range(n):
                for j in range(i,n):M[i][j]=M[j][i]=F(rng.randint(-4,4),5)
            return M
        B=symmetric();der=[symmetric() for k in range(n)];poly=defaultdict(F)
        for k,i,j in product(range(n),repeat=3):
            v=der[k][i][j];poly[tuple(sorted((k,i,j)))]+=v
            if i==j:poly[(k,)]-=T*v
        for i,j in product(range(n),repeat=2):poly[(i,)]+=-2*B[i][j]*G[j]
        got=rank1(poly,n,T)
        for i in range(n):check('symmetric_tensor_lowering_map',got[i]==2*sum(T*der[j][i][j]-B[i][j]*G[j] for j in range(n)))
# Constant budgets and exact lower-bound algebra (synthetic scalar checks only).
check('triple_pin_budget',3*F(4**2,2)==24)
check('triple_quadratic_budget',18*F(10**2,2)==900)
check('triple_quartic_budget',18*F(10**4,4)==45000)
check('neighbor_event_probability',1-F(24,36)==F(1,3))
check('nonzero_longitudinal_square_difference',F(18,10)**2-F(12,10)**2>=1)
check('single_site_quadratic_budget',6*F(7**2,2)==147)
check('single_site_quartic_budget',6*F(7**4,4)==F(7203,2))
for om2,g in ((F(1,3),F(2,5)),(F(3),F(5,2))):
    for a,b in product((F(-4),F(-1,3),F(0),F(2,3),F(5)),repeat=2):
        W=lambda x:om2*x+g*x**3
        check('strong_monotone_force_variance_integrand',(W(a)-W(b))**2>=om2**2*(a-b)**2)
for m,B,delta in product(range(1,7),range(1,7),range(1,7)):
    if delta>B:continue
    # At extremal allowed squared overlap the residual equals the certified floor.
    check('scalar_projection_floor',F(m)-F(m*(B-delta),B)==F(m*delta,B))
# Finite-state likelihood ratio identity for the entropy event (exact normalized rational toy laws).
for n in (3,5,9):
    for _ in range(20):
        fw=[rng.randint(1,9) for i in range(n)];gw=[rng.randint(1,9) for i in range(n)]
        f=[F(v,sum(fw)) for v in fw];g=[F(v,sum(gw)) for v in gw]
        for c in (F(1,3),F(1,2),F(3,4)):
            A=[i for i in range(n) if f[i]<=c*g[i]]
            check('likelihood_ratio_mass_bound',sum(f[i] for i in A)<=c*sum(g[i] for i in A)<=c)
report={'scope':'Exact rational local polynomial, geometry, lowering-map and scalar-algebra checks; finite-state likelihood checks are synthetic. No positional Gibbs integration, external solver, or dynamical limit certification.', 'python':platform.python_version(),'counts':dict(sorted(counts.items())),'total_pass':sum(counts.values())}
Path(__file__).with_name('V202_VERIFICATION.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
