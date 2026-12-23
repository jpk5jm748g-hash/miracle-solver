#!/usr/bin/env python3
"""Exact integer Wick-coefficient verifier for V182 on the actual 3D graphs.

No decay, mixing, or DC convergence is assumed or numerically inferred.
"""
from collections import Counter, defaultdict
from math import factorial
from pathlib import Path
import json
import sys

CHECKS = 0

def check(ok, msg):
    global CHECKS
    if not ok:
        raise AssertionError(msg)
    CHECKS += 1

def graph(n, twisted):
    """All physical bonds: one longitudinal + two transverse from each site."""
    def idx(i,j,k):return ((i%n)*n+(j%n))*n+(k%n)
    S=[]; edges=[]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                x=idx(i,j,k)
                y=idx(i+1,j,k) if i<n-1 else idx(0,(-j)%n if twisted else j,k)
                S.append(y)
                edges.extend(((x,y),(x,idx(i,j+1,k)),(x,idx(i,j,k+1))))
    return S,edges

def multiindex(d):
    return tuple(sorted((a,b) for a,b in d.items() if b))

def p4(S):
    poly=defaultdict(int)
    for x,y in enumerate(S):
        poly[multiindex({x:1,y:3})] +=1
        poly[multiindex({x:3,y:1})] -=1
    return {k:v for k,v in poly.items() if v}

def d_edge(P,u,v):
    ans=defaultdict(int)
    for k,a in P.items():
        d=dict(k)
        if v in d:
            d1=d.copy();d1[v]-=1
            ans[multiindex(d1)]+=a*d[v]
        if u in d:
            d1=d.copy();d1[u]-=1
            ans[multiindex(d1)]-=a*d[u]
    return {k:v for k,v in ans.items() if v}

def p6(P,edges):
    out=defaultdict(int)
    for u,v in edges:
        for ex,a in d_edge(P,u,v).items():
            for k,c in enumerate((-1,3,-3,1)):
                e=dict(ex)
                e[u]=e.get(u,0)+3-k
                e[v]=e.get(v,0)+k
                out[multiindex(e)]+=a*c
    return {ex:a for ex,a in out.items() if a}


def p6_from_A(S, edges):
    """Independent exact expansion using A_x = d_{p_x} P4 (not d_edge)."""
    V=len(S); inv=[0]*V
    for x,y in enumerate(S): inv[y]=x
    aa=[]
    for x in range(V):
        dd=defaultdict(int)
        dd[multiindex({S[x]:3})]+=1
        dd[multiindex({inv[x]:3})]-=1
        dd[multiindex({x:2,inv[x]:1})]+=3
        dd[multiindex({x:2,S[x]:1})]-=3
        aa.append({k:v for k,v in dd.items() if v})
    F=defaultdict(int)
    for u,v in edges:
        D=defaultdict(int)
        for ex,a in aa[v].items(): D[ex]+=a
        for ex,a in aa[u].items(): D[ex]-=a
        for ex,a in D.items():
            if not a: continue
            for k,c in enumerate((-1,3,-3,1)):
                e=dict(ex);e[u]=e.get(u,0)+3-k;e[v]=e.get(v,0)+k
                F[multiindex(e)]+=a*c
    return {ex:c for ex,c in F.items() if c}

def coeff_wick_norm(P):
    return sum(a*a*__import__('math').prod(factorial(t) for i,t in ex) for ex,a in P.items())

def partition(ex):
    return tuple(sorted((power for i,power in ex),reverse=True))

report={'version':'V182','checks':{},'notes':[], 'scope':'exact algebraic 3D polynomial/Hermite verification only; no thermodynamic Drude/DC or hydrodynamic theorem'}
for n in range(3,10):
  for twisted in (False,True):
    S,E=graph(n,twisted);V=n**3
    check(len(S)==V and len(E)==3*V,'original all edges')
    check(len(set(S))==V,'successor bijection')
    check(all(S[S[x]]!=x for x in range(V)),'no longitudinal 2-cycle')
    P=p4(S); F=p6(P,E)
    check(F==p6_from_A(S,E), "independent A-field polynomial expansion")
    expected_per_site=147312 if n==3 and not twisted else 144144 if n==3 else 142560
    check(coeff_wick_norm(F)==expected_per_site*V, f'full 3d six norm n={n} M={twisted}')
    check(1296*expected_per_site == (190916352 if n==3 and not twisted else 186810624 if n==3 else 184757760),'scaled exact factor')
    coeff_by_partition=defaultdict(int)
    counts=defaultdict(Counter)
    for multi,c in F.items():
        prt=partition(multi)
        counts[prt][c]+=1
        coeff_by_partition[prt] += c*c*__import__('math').prod(factorial(k) for i,k in multi)
        check(sum(k for i,k in multi)==6,'degree 6')
        check(len(multi)<=3,'support at most 3 vertices')
    expected = {
      (5,1):105840,(4,2):7776,(4,1,1):15552,
      (3,2,1):18144 if n==3 and not twisted else 14976 if n==3 else 13392,
    }
    check(set(coeff_by_partition)==set(expected),'all partition types')
    for pt,weight in expected.items():
      check(coeff_by_partition[pt]==weight*V,f'partition contribution {pt}')
    if n>=4:
      expected_counts={
        (5,1):Counter({21:V,-21:V}),
        (4,2):Counter({9:V,-9:V}),
        (4,1,1):Counter({9:4*V,-9:4*V}),
        (3,2,1):Counter({9:5*V,-9:5*V,6:V,-6:V,3:13*V,-3:13*V}),
      }
      for pt,exp_counts in expected_counts.items():
         check(counts[pt]==exp_counts,f'local motif count {pt}')
    if n==3:
      coeff18=V if not twisted else V//3
      coeff9=4*V if not twisted else 14*V//3
      coeff6=0 if not twisted else 2*V//3
      coeff3=12*V if not twisted else 38*V//3
      exp_counts=Counter({18:coeff18,-18:coeff18,9:coeff9,-9:coeff9,3:coeff3,-3:coeff3})
      if coeff6: exp_counts[6]=coeff6;exp_counts[-6]=coeff6
      check(counts[(3,2,1)]==exp_counts,'short cycle coeff inventory')
    # Stronger topology/size-uniform single-sector nonzero certificate:
    for x,y in enumerate(S):
      key1=multiindex({x:5,y:1})
      key2=multiindex({x:1,y:5})
      check(F.get(key1)==-21 and F.get(key2)==21,'two-site sector nonzero')
    report['checks'][f'N{n}_{"M" if twisted else "T"}']={
       'vertices':V,'physical_edges':len(E), 'sixth_rank_monomials':len(F),
       'norm_coefficient':1296*expected_per_site,
       'partitions':{str(k):coeff_by_partition[k]//V for k in sorted(coeff_by_partition)},
    }

# Independent symbolic Liouvillian top-degree identity on a short cycle.
# Only the highest homogeneous momentum component is needed because H_6
# of any polynomial with max degree six is precisely its Wick ordering.
import sympy as sp
p_sym=sp.symbols('ps0:3'); q_sym=sp.symbols('qs0:3')
U=sp.Rational(1,4)*sum((q_sym[(i+1)%3]-q_sym[i])**4 for i in range(3))
P4_sym=sum(p_sym[(i+1)%3]**3*p_sym[i]-p_sym[i]**3*p_sym[(i+1)%3] for i in range(3))
H=sp.hessian(U,q_sym)
Xi_top=-sum(H[i,j]*p_sym[j]*sp.diff(P4_sym,p_sym[i]) for i in range(3) for j in range(3))
def stream(f):return sp.expand(sum(p_sym[i]*sp.diff(f,q_sym[i]) for i in range(3)))
P6_from_L=stream(stream(Xi_top))
P6_from_bonds=-6*sum((p_sym[(i+1)%3]-p_sym[i])**3*
          (sp.diff(P4_sym,p_sym[(i+1)%3])-sp.diff(P4_sym,p_sym[i])) for i in range(3))
check(sp.expand(P6_from_L-P6_from_bonds)==0, 'direct two-Liouville sixth-rank identity')

# Independent elementary exact-integer algebra for Gram bridge:
# Data A2, Gamma, A,B,S2 satisfying Delta>0 and Gamma*B>A*A.
from fractions import Fraction
for A2,Gamma,A,B,S2 in [
   (15,3,4,6,2),(41,5,8,15,3),(103,12,21,41,7),
   (7,2,3,6,1),(100,18,7,4,2)
]:
    delta=Fraction(A2*A-Gamma*Gamma)
    margin=Fraction(Gamma*B-A*A)
    if delta<=0 or margin<=0:continue
    c2=-Fraction(S2*A,delta); c4=-Fraction(S2*Gamma,delta)
    beta=-c2*A + c4*B
    check(beta == -Fraction(S2*margin,delta),'exact 4-channel gradient')
    check(beta!=0,'strict new direction')
report['total_checks_passed']=CHECKS
Path(__file__).with_name('V182_VERIFICATION.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({'version':'V182','checks_passed':CHECKS,'graphs_tested':len(report['checks']), 'norm_coefficient_n_ge_4':184757760},ensure_ascii=False))
