#!/usr/bin/env python3
"""Exact structural checks of V200 (not a transport-limit calculation)."""
from collections import Counter, defaultdict, deque
from itertools import product, combinations
from fractions import Fraction
from pathlib import Path
import json
counts=Counter(); ranks=[]
def check(name, condition):
    assert condition, name
    counts[name]+=1

def graph(N,Y):
    sites=list(product(range(N),repeat=3)); ids={x:i for i,x in enumerate(sites)}
    def step(x,d):
        i,a,c=x
        if d==0: return ((i+1)%N,(-a)%N if Y=='M' and i==N-1 else a,c)
        if d==1: return(i,(a+1)%N,c)
        return(i,a,(c+1)%N)
    adj=[set() for x in sites]; edges={}
    for x in sites:
        for d in range(3):
            a,b=sorted((ids[x],ids[step(x,d)])); assert a!=b
            assert (a,b) not in edges
            edges[a,b]=d; adj[a].add(b);adj[b].add(a)
    return sites,ids,adj,edges

# Exact check of the graph/clique reconstruction, including reflected N=3.
for Y in ('T','M'):
    for N in range(3,9):
        sites,ids,adj,edges=graph(N,Y); V=N**3
        for x in range(V): check('degree_six',len(adj[x])==6)
        for (x,y),axis in edges.items():
            third=adj[x]&adj[y]
            check('at_most_one_triangle_per_edge',len(third)<=1)
            if N>=4: check('triangle_free',not third)
            if third:
                z=next(iter(third))
                check('triangle_single_axis',edges[tuple(sorted((x,z)))]==axis==edges[tuple(sorted((y,z)))])
                shift=1 if axis==2 else 2
                def shifted(x):
                    u=list(sites[x]);u[shift]=(u[shift]+1)%N;return ids[tuple(u)]
                xp,yp=shifted(x),shifted(y)
                for u,v in ((x,xp),(xp,yp),(yp,y)):
                    check('alternate_clique_path_edge',tuple(sorted((u,v))) in edges)
                    check('alternate_clique_avoids_third_site',z not in ({u,v}|(adj[u]&adj[v])))
        # Covering-ball estimate for representative starting points, all radii.
        for x in (0,V//2,V-1):
            dist={x:0}; queue=deque([x])
            while queue:
                u=queue.popleft()
                for v in adj[u]:
                    if v not in dist:dist[v]=dist[u]+1;queue.append(v)
            check('connected',len(dist)==V)
            hist=Counter(dist.values());cum=0
            for radius in range(max(hist)+1):
                cum+=hist[radius]; check('cubic_cover_ball',cum<=(2*radius+1)**3)

# Independent exact coefficient matrix for (Aq).grad(P4) = 0.
# Fix the last row of A to zero, quotienting the known common-row kernel.
# Full column rank modulo a prime implies full column rank over Q and R.
P=1000003
for Y in ('T','M'):
    for N in (3,4):
        sites,ids,adj,edges=graph(N,Y); V=N**3; ncols=V*(V-1)
        rows=defaultdict(dict)
        for u,v in edges:
            for k in range(V):
                for exp_u,coeff in ((3,1),(2,-3),(1,3),(0,-1)):
                    mon=tuple(sorted([u]*exp_u+[v]*(3-exp_u)+[k]))
                    row=rows[mon]
                    for i,sgn in ((u,1),(v,-1)):
                        if i==V-1:continue
                        col=i*V+k
                        row[col]=row.get(col,0)+sgn*coeff
        piv={}
        for row in rows.values():
            row={j:a%P for j,a in row.items() if a%P}
            while row:
                j=min(row);a=row[j]
                if j not in piv:
                    inv=pow(a,-1,P);piv[j]={k:(b*inv)%P for k,b in row.items()};break
                for k,b in piv[j].items():
                    c=(row.get(k,0)-a*b)%P
                    if c:row[k]=c
                    else:row.pop(k,None)
        check('exact_modular_full_column_rank',len(piv)==ncols)
        ranks.append({'Y':Y,'N':N,'rank_mod_prime':len(piv),'required_rank':ncols,'known_kernel_dimension':V,'prime':P})
        print(ranks[-1],flush=True)

# Spectral-filter bound and algebraic projection tail identity on exact rationals.
for r_i in range(1,13):
    r=Fraction(r_i,7)
    for w_i in range(0,36):
        w=Fraction(w_i,11)
        check('filter_derivative_bound', w*r*r/(r*r+w*w)<=r/2)
for a in range(1,10):
    for b in range(1,10):
        s=Fraction(a,7); C=Fraction(b,9); m=Fraction(5,3)
        d=m/(1+s*s/(C*C))
        check('atom_cap_algebra',d==(1+s*s/(C*C))*d*d/m)
        check('atom_cap_range',0<d<m)
res={'version':'V200','status':'PASS','checks':dict(counts),'total_checks':sum(counts.values()),'exact_coefficient_ranks':ranks,'scope':'Structural and coefficient-rank tests; no Gibbs high-order integrals or dynamical limits computed.'}
Path(__file__).with_name('V200_VERIFICATION.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))
