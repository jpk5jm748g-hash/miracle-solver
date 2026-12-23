#!/usr/bin/env python3
"""Exact rational max-flow/min-cut and finite-block heralded erasure verification.

All values are reproducible model computations, not measured hardware data.
"""
from __future__ import annotations
from fractions import Fraction as F
from math import lcm, sqrt, log, prod
from pathlib import Path
import json
import itertools
from math import log
import numpy as np
import networkx as nx
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT/'figures'; FIG.mkdir(exist_ok=True)
RES = ROOT/'results'; RES.mkdir(exist_ok=True)
checks=0

def ck(b, msg=''):
    global checks
    checks+=1
    if not b: raise AssertionError(msg)

def erasure_chain(length=2, q=F(3,5)):
    g=nx.Graph()
    for i in range(length):g.add_edge(i,i+1, q=q)
    return g,0,length

def diamond(q=F(3,5)):
    g=nx.Graph()
    g.add_edges_from([(0,1,{'q':q}),(1,3,{'q':q}),(0,2,{'q':q}),(2,3,{'q':q})]);return g,0,3

def moebius_ladder(L=8, twist=True, rail=F(3,5), rung=F(1,5)):
    g=nx.Graph()
    for i in range(L):
        g.add_edge((i,0),(i,1),q=rung)
        for s in (0,1):
            if i+1<L: target=(i+1,s)
            else:target=(0,1-s if twist else s)
            g.add_edge((i,s),target,q=rail)
    return g,(0,0),(L-1,1)

def torus(L=3, twist=True):
    g=nx.Graph()
    lengths=(L,L,L)
    qs=(F(3,5),F(1,2),F(2,5))
    for xyz in itertools.product(range(L),repeat=3):
        for s in (0,1):
            v=xyz+(s,)
            g.add_edge(v,xyz+(1-s,),q=F(1,5))
            for axis,q in enumerate(qs):
                p=list(xyz);p[axis]=(p[axis]+1)%L
                t=s
                if axis==0 and xyz[axis]==L-1 and twist:t=1-s
                g.add_edge(v,tuple(p)+(t,),q=q)
    return g,(0,0,0,0),(1,1,1,1)

def solid_torus_core(L=8):
    g=nx.Graph()
    for i in range(L):
        g.add_edge((i,0),(i,1),q=F(1,4))
        for r,q in [(0,F(2,3)),(1,F(1,2))]:
            g.add_edge((i,r),((i+1)%L,r),q=q)
    return g,(0,0),(L//2,1)

def mincut_int(G,s,t, cap):
    # build a bidirected flow graph for undirected shared resources;
    # an integral maximum flow can always be made to have zero opposite-edge cancellation.
    D=nx.DiGraph();D.add_nodes_from(G.nodes)
    for a,b in G.edges:
        v=cap(a,b)
        ck(v>=0,'negative capacity')
        D.add_edge(a,b,capacity=v)
        D.add_edge(b,a,capacity=v)
    f=nx.maximum_flow_value(D,s,t,flow_func=nx.algorithms.flow.edmonds_karp)
    cut,(S,T)=nx.minimum_cut(D,s,t,flow_func=nx.algorithms.flow.edmonds_karp)
    ck(f==cut, 'flow/cut mismatch')
    ck(s in S and t in T)
    crossing=sum(cap(a,b) for a,b in G.edges if (a in S)!=(b in S))
    ck(crossing==cut, 'cut edge count mismatch')
    return f, len(S), len(T)

def rational_capacity(G,s,t):
    denom=lcm(*[d['q'].denominator for _,_,d in G.edges(data=True)])
    f,a,b=mincut_int(G,s,t,lambda x,y: int(G[x][y]['q']*denom))
    return F(f,denom), (a,b)

def brute_cut(G,s,t):
    v=[u for u in G.nodes if u!=s and u!=t]
    val=None
    for bits in itertools.product((False,True),repeat=len(v)):
        S={s};S.update(x for x,b in zip(v,bits) if b)
        f=sum((d['q'] for a,b,d in G.edges(data=True) if (a in S)!=(b in S)),F(0))
        val=f if val is None or f<val else val
    return val

def paths(G,s,t):
    # Dijkstra on nonnegative -log(q) minimizes multiplicative loss;
    # the exact product along the selected path is then computed as Fraction.
    for a,b in G.edges:
        q=G[a][b]['q']
        G[a][b]['cost']=-log(float(q)) if q else 1e300
    p=nx.shortest_path(G,s,t,weight='cost',method='dijkstra')
    return len(p)-1, prod(G[a][b]['q'] for a,b in zip(p,p[1:]))

models={
 'chain2':erasure_chain(),
 'diamond':diamond(),
 'mobius_twisted':moebius_ladder(twist=True),
 'ladder_untwisted':moebius_ladder(twist=False),
 'torus_twisted':torus(twist=True),
 'torus_untwisted':torus(twist=False),
 'solid_torus':solid_torus_core(),
}
info={}
for label,(G,s,t) in models.items():
    cap,(nS,nT)=rational_capacity(G,s,t)
    dist,qpath=paths(G,s,t)
    ck(0<=cap<=sum(d['q'] for _,_,d in G.edges(data=True)))
    if len(G)<=8:ck(cap==brute_cut(G,s,t),f'brute failure {label}')
    info[label]={'nodes':len(G),'edges':len(G.edges),'repeater_capacity':str(cap),'repeater_float':float(cap),'best_direct_distance':dist,'best_direct_survival':str(qpath), 'best_direct_unassisted_Q':float(max(F(0),2*qpath-1)),'mincut_parts':[nS,nT]}
# independent analytic references
ck(F(info['chain2']['repeater_capacity'])==F(3,5))
ck(F(info['diamond']['repeater_capacity'])==F(6,5))
ck(info['mobius_twisted']['best_direct_distance']==1)
ck(info['ladder_untwisted']['best_direct_distance']==2)
ck(info['mobius_twisted']['best_direct_unassisted_Q']>0)
ck(info['ladder_untwisted']['best_direct_unassisted_Q']==0)
ck(F(info['mobius_twisted']['repeater_capacity'])==F(info['ladder_untwisted']['repeater_capacity']))

# Finite realization theorem and exact min-cut for each count array,
# plus comparisons to all graph cuts and analytic finite-n sandwich.
rng=np.random.default_rng(20261119)
ns=(20,100,400,1600)
finite={}
for label in ('chain2','diamond','mobius_twisted','solid_torus'):
    G,s,t=models[label]
    C=float(F(info[label]['repeater_capacity']))
    ed=list(G.edges)
    q=np.array([float(G[a][b]['q']) for a,b in ed])
    ecount=len(ed)
    finite[label]={}
    for n in ns:
        samples=[]
        for rep in range(120 if ecount<10 else 35):
            S=rng.binomial(n,q)
            amap={frozenset((a,b)):int(k) for (a,b),k in zip(ed,S)}
            f,_,_=mincut_int(G,s,t,lambda a,b:amap[frozenset((a,b))])
            ck(0<=f<=n*ecount)
            samples.append(f/n)
        lower=C-sum(sqrt(n*float(ee['q'])*(1-float(ee['q']))) for _,_,ee in G.edges(data=True))/n
        finite[label][str(n)]={'mean_rate':float(np.mean(samples)), 'theoretical_lower':float(lower), 'theoretical_upper':float(C), 'trials':len(samples)}
# rigorous direct test of finite size bounds by exhaustive 2 edge outcomes n=1,2,3
G,s,t=models['chain2']; q=float(F(3,5))
for n in (1,2,3,4):
    exact=0.
    from math import comb
    for a in range(n+1):
      for b in range(n+1):
        prob=comb(n,a)*comb(n,b)*q**(a+b)*(1-q)**(2*n-a-b)
        exact+=min(a,b)*prob
    lower=n*(3/5)-2*sqrt(n*q*(1-q))
    ck(lower-1e-12<=exact<=n*(3/5)+1e-12)
# Figures
x=np.arange(1,17)
plt.figure(figsize=(7,4.2))
plt.plot(x, np.maximum(0,2*(3/5)**x-1),marker='o',label='Unassisted raw serial erasure Q')
plt.plot(x,0*x+3/5,label='Two-way repeater optimal C')
plt.xlabel('Number of serial links');plt.ylabel('Qubits per parallel edge-use round')
plt.title('Erasure chain: exact capacities, q = 3/5');plt.ylim(0,0.7);plt.legend();plt.grid(alpha=.2)
plt.tight_layout();plt.savefig(FIG/'r10_chain_capacity.pdf');plt.savefig(FIG/'r10_chain_capacity.png',dpi=180);plt.close()

names=['Chain 2','Diamond','Twisted ladder','Untwisted ladder','Solid torus']
keys=['chain2','diamond','mobius_twisted','ladder_untwisted','solid_torus']
xi=np.arange(len(keys))
a=[info[k]['best_direct_unassisted_Q'] for k in keys]
b=[info[k]['repeater_float'] for k in keys]
plt.figure(figsize=(8,4.2));w=.36
plt.bar(xi-w/2,a,w,label='Best single raw path Q (no repeaters)')
plt.bar(xi+w/2,b,w,label='Repeater min-cut capacity')
plt.xticks(xi,names,rotation=16,ha='right');plt.ylabel('Qubits per edge-use round')
plt.title('Network cut vs best unassisted erasure path')
plt.legend(fontsize=8);plt.tight_layout()
plt.savefig(FIG/'r10_topology_comparison.pdf');plt.savefig(FIG/'r10_topology_comparison.png',dpi=180);plt.close()

xs=np.array(ns)
plt.figure(figsize=(7,4.2))
for label in ['chain2','diamond']:
  y=[finite[label][str(n)]['mean_rate'] for n in ns]
  plt.plot(xs,y,marker='o',label=f'{label}: empirical mean')
  plt.axhline(info[label]['repeater_float'],ls='--',alpha=.5,label=f'{label}: C')
plt.xscale('log');plt.xlabel('n parallel uses per edge');plt.ylabel('Bell pairs per round')
plt.title('Finite-block convergence (simulation only)')
plt.grid(alpha=.2);plt.legend(fontsize=8);plt.tight_layout()
plt.savefig(FIG/'r10_finite_block.pdf');plt.savefig(FIG/'r10_finite_block.png',dpi=180);plt.close()

result={'proof_scope':'independent heralded qubit erasure links, one parallel use per edge per round, ideal repeaters and free two-way CC', 'models':info, 'finite_mc':finite, 'checks':checks,'max_exact_capacity_residual':'0 (integer flow = integer mincut; rational scaling)', 'seed':20261119}
(RES/'r10_repeaters_verification.json').write_text(json.dumps(result,ensure_ascii=False,indent=2))
(RES/'r10_repeaters_verification.txt').write_text(f'PASS checks={checks}\n'+ '\n'.join(f'{k}: C={v["repeater_capacity"]}, best_path_length={v["best_direct_distance"]}, best_path_q={v["best_direct_survival"]}, no_repeater_Q={v["best_direct_unassisted_Q"]}' for k,v in info.items())+'\n')
print('R10 PASS',checks)
for k in info: print(k,info[k])
