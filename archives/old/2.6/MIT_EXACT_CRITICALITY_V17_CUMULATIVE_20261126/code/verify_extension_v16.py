#!/usr/bin/env python3
"""V16 independent exact certificates: common-dimension flow witnesses,
Born-normalized purity bounds, and the N=2 Haar renewal control.
Finite checks do not certify a thermodynamic positive-order volume law.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from pathlib import Path
import json, math
import networkx as nx
import numpy as np
import sympy as sy
ROOT=Path(__file__).resolve().parents[1]
N=4; LAYERS=[[(0,1),(2,3)],[(0,),(1,2),(3,)]]

# Deterministic singletons are kept as degree-two identity tensors. All
# measured records in this witness use outcome zero, which is compatible.
def network(mask):
    G=nx.Graph(); G.add_nodes_from(['s','t']);
    # Use wire nodes to distinguish parallel wires, with the same unit capacity.
    gsites={}; loc={}
    for t,lay in enumerate(LAYERS):
        for j,sites in enumerate(lay):
            v=('g',t,j); gsites[v]=sites
            for i in sites: loc[t,i]=v
    for i in range(N):
        if not mask[i]:
            w=('w',0,i); G.add_edge(loc[0,i],w,capacity=1);G.add_edge(w,loc[1,i],capacity=1)
        if not mask[N+i]:
            w=('w',1,i); leaf=('o',i); G.add_edge(loc[1,i],w,capacity=1);G.add_edge(w,leaf,capacity=1);G.add_edge(leaf,'s' if i<N//2 else 't',capacity=1)
    m,flow=nx.maximum_flow(G,'s','t')
    D=nx.DiGraph();D.add_nodes_from(G.nodes)
    for u,v in G.edges:
        f=flow[u][v]-flow[v][u]
        if f>0:D.add_edge(u,v)
        if f<0:D.add_edge(v,u)
    paths=[]
    for _ in range(m):
        path=nx.shortest_path(D,'s','t');paths.append(path);D.remove_edges_from(zip(path,path[1:]))
    # Independent cut: enumerate which gate nodes go on each side, including
    # terminal wires. Optimal choice for each wire costs 1 if ends differ.
    best=99
    for bits in product((0,1),repeat=len(gsites)):
        labels=dict(zip(gsites,bits)); c=0
        for i in range(N):
            if not mask[i]:c+=int(labels[loc[0,i]]!=labels[loc[1,i]])
            if not mask[N+i]:c+=int(labels[loc[1,i]]!=int(i>=N//2))
        best=min(c,best)
    assert m==best
    # Build explicit integer tensors (arbitrary matrix witnesses, not gates
    # used physically): delta along each routed path; other indices fixed zero.
    tensors={}
    for v,sites in gsites.items():
        t=v[1];k=len(sites); legs=[]
        for i in sites: legs.append(('w',t-1,i))
        for i in sites: legs.append(('w',t,i))
        pairs=[]; used=set()
        for path in paths:
            if v in path:
                ix=path.index(v); a=legs.index(path[ix-1]);b=legs.index(path[ix+1]);pairs.append((a,b));used.update((a,b))
        M=np.zeros((2**k,2**k),dtype=np.int64)
        for a,b in product(range(2**k),repeat=2):
            vals=[(a>>i)&1 for i in range(k)]+[(b>>i)&1 for i in range(k)]
            if all(vals[i]==vals[j] for i,j in pairs) and all(vals[i]==0 for i in range(2*k) if i not in used):M[b,a]=1
        if k==1: M=np.eye(2,dtype=np.int64) # identity, not free tensor
        tensors[v]=M
    return m,tensors,gsites

def apply(v,M,sites):
    w=[0]*len(v); k=len(sites); sm=sum(1<<i for i in sites)
    for x,c in enumerate(v):
        if not c:continue
        a=sum(((x>>i)&1)<<j for j,i in enumerate(sites))
        for b in range(2**k):
            y=(x&~sm)|sum(((b>>j)&1)<<i for j,i in enumerate(sites));w[y]+=int(M[b,a])*c
    return w

def mask_project(v,record):
    return [c if all(z<0 or ((x>>i)&1)==z for i,z in enumerate(record)) else 0 for x,c in enumerate(v)]

def rank(v):return sy.Matrix(4,4,lambda i,j:v[i+4*j]).rank()

def purity(v):
    # w = norm numerator squared; t = Tr[(Tr_B vv^*)^2] numerator.
    w=sum(c*c for c in v); t=sum(sum(v[i+4*b]*v[j+4*b] for b in range(4))**2 for i,j in product(range(4),repeat=2));return w,t

def finite_witnesses():
    hist=defaultdict(int)
    for mask in product((0,1),repeat=8):
        m,tensors,gsites=network(mask);v=[1]+[0]*15
        for t in range(2):
            for node,sites in gsites.items():
                if node[1]==t:v=apply(v,tensors[node],sites)
            v=mask_project(v,[0 if z else -1 for z in mask[t*4:(t+1)*4]])
        assert rank(v)==2**m;hist[str(m)]+=1
    return dict(sorted(hist.items()))

def exact_record_series():
    # Independently form a dense rational orthogonal gate from a rotation,
    # then CNOT. Actual gate is M/25; three uses -> denominator 25**3.
    R=[[3,-4],[4,3]]; M=np.zeros((4,4),dtype=np.int64)
    for a,b in product(range(4),repeat=2):M[a^(2 if a&1 else 0),b]=R[a&1][b&1]*R[a>>1][b>>1]
    assert np.array_equal(M.T@M,625*np.eye(4,dtype=int))
    masks=defaultdict(list);v=apply(apply([1]+[0]*15,M,(0,1)),M,(2,3));den=25**6
    for r1 in product((-1,0,1),repeat=4):
        y=apply(mask_project(v,r1),M,(1,2))
        for r2 in product((-1,0,1),repeat=4):
            w,t=purity(mask_project(y,r2)); masks[tuple(z>=0 for z in r1+r2)].append((F(w,den),F(t,den*den)))
    n=0;max_width=F(0);exact=[]
    for mask,rows in masks.items():
        assert sum(w for w,t in rows)==1
        target=sum(t/w for w,t in rows if w); lo=F(0)
        for J in (0,1,3,7):
            lower=sum(t*sum((1-w)**j for j in range(J+1)) for w,t in rows if w)
            residual=sum(w*(1-w)**(J+1) for w,t in rows)
            assert lo<=lower<=target<=lower+residual<=1+lower
            assert residual<=min(F(1),F(len(rows),J+2))
            lo=lower;n+=1
            if J==7:max_width=max(max_width,residual)
        exact.append(target)
    return {'masks':len(masks),'records':sum(map(len,masks.values())),'series_brackets':n,'max_J7_residual':str(max_width),'uniform_mask_mean_purity':str(sum(exact)/len(exact))}

def two_qubit_haar():
    # Haar on U(4), initial arbitrary pure, rank-one projections after BOTH
    # layers (second layer is identity). For no selected sites, purity 4/5.
    # For any selected sites, output product. For Haar state, squared
    # amplitudes have Dirichlet(1,1,1,1); block masses Beta(m,4-m).
    # Check exact Born denominator brackets for every one/two-site mask
    # via exact Beta moments, including repeated compatible outcomes.
    rows=[]
    for m in (1,2):
        count=4//m
        mom=lambda k:F(math.prod(range(m,m+k)),math.prod(range(4,4+k)))
        for J in (0,1,3,7,15):
            lower=count*sum(sum(F((-1)**h*math.comb(j,h))*mom(2+h) for h in range(j+1)) for j in range(J+1))
            rem=count*sum(F((-1)**h*math.comb(J+1,h))*mom(1+h) for h in range(J+2))
            assert lower+rem==1 and 0<=lower<=1
            rows.append({'block_size':m,'J':J,'lower':str(lower),'residual':str(rem)})
    renewal=[]
    for p in (F(1,10),F(1,3),F(1,2),F(9,10)):
        r=p*p; exact=1-(1-p)**4/F(5); # reset at end of second layer
        cond=(exact-r)/(1-r)
        for K in (0,1,3,10):
            lower=r+sum(r*(1-r)**j*cond for j in range(1,K+1));tail=(1-r)**(K+1)
            assert lower<=exact<=lower+tail
        renewal.append({'p':str(p),'stationary_purity':str(exact)})
    return {'beta_moment_checks':len(rows),'renewal_checks':16,'rows':rows,'two_qubit_stationary':renewal}

if __name__=='__main__':
    result={'rank_witness_masks':finite_witnesses(),'born_series':exact_record_series(),'haar':two_qubit_haar()}
    (ROOT/'data'/'v16_certificates.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2));print('V16 exact certificates PASS')
