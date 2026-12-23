#!/usr/bin/env python3
"""Exact local/regression checks for V203; not a transport-limit computation."""
from fractions import Fraction as F
from itertools import product
from math import factorial, prod
from collections import defaultdict, Counter
import random, json, sys
from pathlib import Path
rng=random.Random(203)
counts=Counter()
def check(group, cond):
    if not cond: raise AssertionError(group)
    counts[group]+=1

def comps(n,d):
    if d==1:
        yield (n,); return
    for a in range(n+1):
        for b in comps(n-a,d-1): yield (a,)+b

def act(P,d,reverse=False):
    Q=defaultdict(int)
    for z,c in P.items():
        for i in range(d):
            a,b=(d+i,i) if reverse else (i,d+i)
            if z[a]:
                w=list(z); w[a]-=1; w[b]+=1
                Q[tuple(w)]+=z[a]*c
    return {z:c for z,c in Q.items() if c}

def norm(P):
    return sum(c*c*prod(factorial(a) for a in z) for z,c in P.items())

def add(P,Q,fac=1):
    R=defaultdict(int,P)
    for z,c in Q.items(): R[z]+=fac*c
    return {z:c for z,c in R.items() if c}
for d in (1,2,3):
    for n in range(6):
        for m in range(5):
            basis=[a+b for a in comps(n,d) for b in comps(m,d)]
            cases=[{z:1} for z in basis]
            for _ in range(6):
                cases.append({z:rng.choice((-3,-2,-1,1,2,3)) for z in rng.sample(basis,min(8,len(basis)))})
            for P in cases:
                DP=act(P,d); EP=act(P,d,True)
                check('Fischer_norm_identity',norm(DP)-norm(EP)==(n-m)*norm(P))
                comm=add(act(DP,d,True),act(EP,d),-1)
                check('Fischer_commutator',comm=={z:(n-m)*c for z,c in P.items() if (n-m)*c})
                if n>m: check('positive_jet_injectivity',norm(DP)>0)
for R in range(1,101):
    k=2*R+1
    for m in range(2*R,-1,-2):
        check('degree_recursion', k>m and k-1+m<=6*R)
        if m<2*R: check('force_degree_annihilation',(k-4)-1+3<k-1)
        if m==0: check('current_degree_annihilation',k-1>3)
        k+=4

# Actual original graphs and the V09 orbit in rational coordinates.
def graph(N,twist):
    sites=list(product(range(N),repeat=3)); E=[]; long=[]
    for i,j,k in sites:
        x=(i,j,k)
        y=(i+1,j,k) if i+1<N else (0,(-j)%N if twist else j,k)
        long.append((x,y)); E.extend(((x,y),(x,(i,(j+1)%N,k)),(x,(i,j,(k+1)%N))))
    return sites,E,long
for N in (3,6,9):
  for twist in (False,True):
    sites,edges,long=graph(N,twist); degree=Counter(z for e in edges for z in e)
    check('original_graph_simple',len({frozenset(e) for e in edges})==3*N**3)
    check('original_graph_degree',all(degree[x]==6 for x in sites))
    for _ in range(8):
        a,b=rng.randint(1,4),rng.randint(-4,4); q3=[a,b,-a-b]; p3=[q3[(i+1)%3]-q3[(i-1)%3] for i in range(3)]
        nu2,om2,g=(rng.randint(1,4) for _ in range(3)); S2=sum(z*z for z in q3)
        omega2=nu2+3*om2+F(9,2)*g*S2
        q={x:q3[x[0]%3] for x in sites}; p={x:p3[x[0]%3] for x in sites}; G={x:nu2*q[x] for x in sites}
        for x,y in edges:
            delta=q[x]-q[y]; w=om2*delta+g*delta**3; G[x]+=w; G[y]-=w
        for x in sites: check('V09_exact_radial_force',G[x]==omega2*q[x])
        J=-F(1,2)*sum((p[x]+p[y])*(om2*(q[y]-q[x])+g*(q[y]-q[x])**3) for x,y in long)
        check('V09_current_nonzero',J==-F(N**3,6)*(3*om2*S2+F(9,2)*g*S2**2)<0)

# Weighted-potential variance proof: exact directional inequality and Euler virial comparison.
for _ in range(500):
    d=3; q=[rng.randint(-3,3) for i in range(d)]; v=[rng.randint(-3,3) for i in range(d)]
    terms=[]
    for i in range(10):
        a=[rng.randint(-2,2) for _ in range(d)]; power=rng.choice((2,4)); c=F(rng.randint(1,4),rng.randint(1,5)); s=sum(x*y for x,y in zip(a,q)); w=sum(x*y for x,y in zip(a,v))
        val=c*s**power; grad=c*power*s**(power-1)*w; hess=c*power*(power-1)*s**(power-2)*w*w
        check('term_directional_BL_bound',grad*grad<=2*val*hess)
        terms.append((val,grad,hess,power))
    check('sum_directional_BL_bound',sum(t[1] for t in terms)**2<=2*sum(t[0] for t in terms)*sum(t[2] for t in terms))
    check('virial_degree_bound',sum(t[0]*t[3] for t in terms)>=2*sum(t[0] for t in terms))
    a=F(rng.randint(1,20),rng.randint(1,20)); theta=2*a/3
    check('Chernoff_constant',-theta*a+F(3,4)*theta**2==-a*a/3)
    check('delta_quarter_exponent',-(a/4)**2/3==-a*a/48)

# Exact discrete energy-current Cauchy bounds on representative configurations.
for N in (3,4):
  for twist in (False,True):
    sites,edges,_=graph(N,twist)
    for _ in range(40):
      nu2,om2,g=(rng.randint(1,4) for _ in range(3)); q={x:rng.randint(-4,4) for x in sites}; p={x:rng.randint(-4,4) for x in sites}
      vb=[]; w=[]; ps=[]
      for x,y in edges:
        z=q[y]-q[x]; vb.append(F(om2*z*z,2)+F(g*z**4,4)); w.append(om2*z+g*z**3); ps.append(p[x]+p[y])
      H=F(sum(v*v for v in p.values())+nu2*sum(v*v for v in q.values()),2)+sum(vb)
      check('current_kinetic_bound',sum(s*s for s in ps)<=24*H)
      # Equivalent rational check of bound containing sqrt(g)*H^(3/2).
      left=max(F(0),sum(z*z for z in w)-4*om2*H)
      check('current_force_bound',left*left<=256*g*H**3)
      check('current_Cauchy',sum(abs(s*z) for s,z in zip(ps,w))**2<=sum(s*s for s in ps)*sum(z*z for z in w))

report={'version':'V203','method':'Python standard library exact integer and Fraction arithmetic','python':sys.version.split()[0], 'checks':dict(sorted(counts.items())),'total':sum(counts.values()),'scope':'Selected algebra, original finite-graph orbit and energy inequalities only. No actual Gibbs integration, infinite-volume limit, formal proof assistant or external solver execution.'}
Path(__file__).with_name('V203_VERIFICATION.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
