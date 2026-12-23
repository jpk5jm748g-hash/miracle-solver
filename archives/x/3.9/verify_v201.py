#!/usr/bin/env python3
"""V201 exact checks: genuine momentum polynomials and algebra; not transport limits."""
from collections import Counter, defaultdict, deque
from itertools import product
from fractions import Fraction
from math import factorial
from pathlib import Path
import json
counts=Counter()
def check(name, cond):
    assert cond,name
    counts[name]+=1

def graph(N,Y):
    sites=list(product(range(N), repeat=3)); ids={s:i for i,s in enumerate(sites)}
    adj=[set() for _ in sites]; edges=[]; succ=[]
    for x,(i,a,c) in enumerate(sites):
        steps=[((i+1)%N,(-a)%N if Y=='M' and i==N-1 else a,c), (i,(a+1)%N,c),(i,a,(c+1)%N)]
        succ.append(ids[steps[0]])
        for y0 in steps:
            y=ids[y0]; edges.append(tuple(sorted((x,y)))); adj[x].add(y); adj[y].add(x)
    assert len(set(edges))==3*len(sites)
    return sites,adj,edges,succ

def seed(succ):
    P=defaultdict(int)
    for x,y in enumerate(succ):
        P[tuple(sorted((x,y,y,y)))]+=1
        P[tuple(sorted((x,x,x,y))) ]-=1
    return {m:c for m,c in P.items() if c}

def step_vertex(P,adj):
    out=defaultdict(int)
    for mon,c in P.items():
        for x,a in Counter(mon).items():
            rest=list(mon); rest.remove(x)
            for y in adj[x]:
                for k,b in enumerate((1,-3,3,-1)):
                    key=tuple(sorted(rest+[x]*(3-k)+[y]*k))
                    out[key]+=a*b*c
    return {m:c for m,c in out.items() if c}

def step_edges(P,edges,V):
    deriv=[defaultdict(int) for _ in range(V)]
    for mon,c in P.items():
        for x,n in Counter(mon).items():
            rest=list(mon); rest.remove(x); deriv[x][tuple(rest)]+=n*c
    out=defaultdict(int)
    for x,y in edges:
        delta=Counter(deriv[x]); delta.subtract(deriv[y]);
        for mon,c in delta.items():
            if c:
                for k,b in enumerate((1,-3,3,-1)):
                    out[tuple(sorted(mon+(x,)*(3-k)+(y,)*k))]+=b*c
    return {m:c for m,c in out.items() if c}

def wicksum(P):
    total=0
    for mon,c in P.items():
        fac=1
        for a in Counter(mon).values(): fac*=factorial(a)
        total+=fac*c*c
    return total

# Exact original graph recurrence. Store physical Gaussian squared norms for g=T=1.
results=[]
for Y in ('T','M'):
    for N in (3,4):
        sites,adj,edges,succ=graph(N,Y); V=len(sites); P=seed(succ)
        for d in range(4,11 if N==3 else 9,2):
            check('nonzero_polynomial',bool(P))
            check('consensus_vanishing',sum(P.values())==0)
            for mon,c in P.items(): check('homogeneous_degree',len(mon)==d and c!=0)
            norm=Fraction(6**(d-2)*wicksum(P),V)
            check('positive_exact_wick_norm',norm>0)
            if d==4: check('V181_exact_seed_mass',norm==432)
            if d==6: check('V182_exact_sixth_mass',norm==(190916352 if N==3 and Y=='T' else 186810624 if N==3 else 184757760))
            results.append(dict(Y=Y,N=N,d=d,nonzero_monomials=len(P),wick_norm_g1_T1=str(norm)))
            if d+2 <= (10 if N==3 else 8):
                A=step_vertex(P,adj); B=step_edges(P,edges,V)
                check('independent_vertex_edge_recurrence',A==B); P=A
# Exact residual algebra at both r=0 and r>0; data below test identities, not Gibbs matrices.
for G in range(1,7):
    for A in range(1,8):
        for gap in (Fraction(1,3), Fraction(2), Fraction(9,2)):
            B=Fraction(A*A,G)+gap
            for r in (Fraction(0),Fraction(1,11),Fraction(1),Fraction(3)):
                for cW in (Fraction(-2,5),Fraction(3,7)):
                    cphi=G*cW/(A+r*r*G)
                    beta=-A*cW+(B+r*r*A)*cphi
                    check('exact_entering_pairing',beta==cW*(G*B-A*A)/(A+r*r*G))
                    check('strict_nonzero_pairing',beta!=0)
# Union-graph ball bound for representative starts, including seam reflection.
for N in range(3,10):
    sites,at,_,_=graph(N,'T'); _,am,_,_=graph(N,'M'); V=len(sites)
    adj=[at[x]|am[x] for x in range(V)]
    for x in range(V): check('union_degree_bound',len(adj[x])<=8)
    for x in (0,V//3,V//2,V-1):
        dist={x:0}; Q=deque([x])
        while Q:
            u=Q.popleft()
            for v in adj[u]:
                if v not in dist: dist[v]=dist[u]+1; Q.append(v)
        check('connected_union',len(dist)==V)
        hist=Counter(dist.values()); n=0
        for r in range(max(hist)+1):
            n+=hist[r]; check('union_ball_bound',n<=2*(2*r+1)**3)
# Check rational exponent budgets and exact entropy threshold arithmetic.
check('stopped_walk_rate_time_exponents',2*Fraction(3,8)+Fraction(1,4)==1)
check('coordinate_tail_exponent',Fraction(3,8)*Fraction(2,3)==Fraction(1,4))
for s0 in (Fraction(-3),Fraction(0),Fraction(4,3)):
    for delta in (Fraction(1,11),Fraction(2,3),Fraction(7)):
        a=s0+delta/3; b=s0+delta-delta/3
        check('typical_set_threshold_gap',b-a==delta/3)
report={'scope':'Exact integer polynomial checks on the two original graphs; rational Gram identities and finite geometry. No DC, Drude, or hydrodynamic limit simulation.', 'counts':dict(sorted(counts.items())), 'total_pass':sum(counts.values()), 'exact_momentum_wick_norms':results}
Path(__file__).with_name('V201_VERIFICATION.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
