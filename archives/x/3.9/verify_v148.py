#!/usr/bin/env python3
"""V148 finite-graph two-strip geometry, conditional Gaussian bound,
and the strictly feasible regulator exponent inequalities.

Verifies finite-dimensional/algebraic premises only; never treats
finite numerics as an infrared dynamical proof.
"""
import json
from collections import deque
from pathlib import Path
import numpy as np

rng = np.random.default_rng(14820261030)
checks = 0
max_conditional_excess = 0.0
min_verified_bfs_gap = float('inf')
records = []

def successors(N, twist):
    nx = N**3
    su = np.empty((nx,3), dtype=np.int32)
    for i in range(N):
        for j in range(N):
            for k in range(N):
                x=(i*N+j)*N+k
                ni, nj = ((i+1)%N, (-j)%N if (twist and i==N-1) else j)
                su[x,0]=(ni*N+nj)*N+k
                su[x,1]=(i*N+(j+1)%N)*N+k
                su[x,2]=(i*N+j)*N+(k+1)%N
    return su

def check_BFS(N,suc,ell,twist):
    global checks,min_verified_bfs_gap,max_conditional_excess
    depth=np.array([min(i,N-1-i) for i in range(N)],dtype=np.int32)
    # All bonds originated in these i-layers. The physical bond footprint
    # has depth reduced by at most one.
    B=[]; far=[]
    for i in range(N):
        for j in range(N):
            for k in range(N):
                u=(i*N+j)*N+k
                if depth[i] <= ell: B.append(u)
                if depth[i] > 3*ell: far.append(u)
    V=N**3
    assert len(B) <= 2*(ell+1)*N*N
    assert len(far) > 0
    size_Bplus = int(sum(depth[i] <= 3*ell for i in range(N))*N*N)
    assert size_Bplus <= 2*(3*ell+1)*N*N
    checks+=3
    # Every undirected original bond is a directed successor edge once;
    # the graph adjacency includes the corresponding reverse edge.
    adj=[set() for _ in range(V)]
    for x in range(V):
        for y in suc[x]:
            y=int(y)
            adj[x].add(y)
            adj[y].add(x)
    assert all(len(adj[x])==6 for x in range(V))
    checks+=1
    # Check layer-distance is Lipschitz on every original edge,
    # including reflected longitudinal seam edges.
    for x in range(V):
        dx=depth[x//(N*N)]
        for y in adj[x]:
            assert abs(int(dx)-int(depth[y//(N*N)]))<=1
            checks+=1
    # Sample B-versus-outside Bplus bond supports and BFS exact distances.
    # Using the coordinate lower bound for all pairs is a symbolic
    # argument; BFS validates representative nontrivial pairs.
    for _ in range(20):
        x=int(rng.choice(B)); z=int(rng.choice(far))
        endpoints1={x,int(suc[x,0])}
        endpoints2={z,int(suc[z,0])}
        q=deque([(a,0) for a in endpoints1]); seen=set(endpoints1)
        distance=None
        while q:
            y,d=q.popleft()
            if y in endpoints2:
                distance=d;break
            for w in adj[y]:
                if w not in seen:
                    seen.add(w);q.append((w,d+1))
        assert distance is not None and distance >= 2*ell-4
        min_verified_bfs_gap=min(min_verified_bfs_gap,distance)
        checks+=1
    # Conditional Gaussian current variance is bounded by T sum force^2,
    # for any subset of longitudinal bonds, no mixing invoked.
    for rep in range(30):
        q=rng.normal(size=V)
        choose=set(int(x) for x in rng.choice(V,size=max(1,V//4),replace=False))
        force=np.zeros(V)
        coef=np.zeros(V)
        for x in choose:
            y=int(suc[x,0]); delta=q[y]-q[x]
            w=1.4**2*delta +.37*delta**3
            force[x]=w
            coef[x]+=w;coef[y]+=w
        T=1.7
        variance=(T/4)*float(coef@coef)
        bound=T*float(force@force)
        error=variance-bound
        max_conditional_excess=max(max_conditional_excess,error)
        assert error < 1e-8
        checks+=1
    return {'N':N,'twist':bool(twist),'layer_width':ell,'B_origins':len(B),'Bplus_origins':size_Bplus,'outside_origins':len(far)}

for N,ell in [(13,1),(17,2),(23,3)]:
    assert N>6*ell+1
    for twist in [False,True]:
        records.append(check_BFS(N,successors(N,twist),ell,twist))

exponents=[]
for p in [0.01,.1,.29,1/3,.4,.49,.499]:
    alpha=.5
    beta=(alpha+1-p)/2
    gamma=(p+1-beta)/2
    assert p<alpha<beta<1-gamma
    assert p<gamma<1-alpha
    # error 1: N^(p-gamma); error 2: N^p exp(-N^(alpha-p))
    assert p-gamma<0 and alpha-p>0
    checks+=4
    exponents.append({'p':p,'alpha':alpha,'beta':beta,'gamma':gamma,'Abel_power':p-gamma})

out={'topic':'V148 two-strip actual-graph geometry and exponent verification',
     'PASS':checks,'geometry_cases':records,'exponent_cases':exponents,
     'min_sample_BFS_gap':min_verified_bfs_gap,
     'max_conditional_variance_excess':max_conditional_excess,
     'limits':['finite-graph geometry and conditional Gaussian algebra only',
               'time-correlation smallness relies on existing analytic V90 theorem',
               'fixed-g DC, Drude-zero, and nonlinear Fourier are not certified']}
Path(__file__).with_name('V148_VERIFICATION.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in out.items() if k not in ('geometry_cases','exponent_cases')},indent=2))
