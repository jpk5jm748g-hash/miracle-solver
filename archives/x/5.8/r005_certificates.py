"""Exact rational certificate benchmarks, not material constants or DFPT results."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

def fs(x): return str(x)
# Reference graph: A--B in each cell (weight b), A--A in 3 primitive directions (weight a).
# Negative B--B nearest neighbor and twice-neighbor along each direction, strengths d and e.
# Each B--B path: B->A, one or two A translations, A->B. Each repeated edge orbit is counted.
rows=[]
for p in map(F,[0,1,2,4,8]):
    a=2+p; b=4+p; d=F(1,10)+p/100; e=F(1,40)+p/200
    C1=2/b+1/a; C2=2/b+2/a
    loads={'AB':6*(d*C1+e*C2),'AA_each':d*C1+2*e*C2}
    rho=max(loads.values()); assert rho<1
    rows.append(dict(p=fs(p),a=fs(a),b=fs(b),d=fs(d),e=fs(e),rho=fs(rho),margin=fs(1-rho),margin_float=float(1-rho),loads={k:fs(v) for k,v in loads.items()}))
# Exact overlap-pencil error formula tested using diagonal rational true and approximate pencils.
# Ahat = diag(-2,1,3); Shat=I. Test perturbations on both matrices.
pencil=[]
for rho in [F(1,1000),F(1,100),F(1,10),F(3,8)]:
    eta=F(1,200); bound=(eta+rho*3)/(1-rho); worst=F(0); count=0
    for se in product([-rho,rho],repeat=3):
      for ae in product([-eta,eta],repeat=3):
        true=sorted((x+y)/(1+z) for x,y,z in zip([-2,1,3],ae,se))
        diff=max(abs(a-b) for a,b in zip(true,[-2,1,3])); worst=max(worst,diff); count+=1
        assert diff<=bound
    assert worst==bound
    pencil.append(dict(rho=fs(rho),eta=fs(eta),bound=fs(bound),worst=fs(worst),corners=count))
# Barrier certificate on U=(x^2-1)^2+y^2 on [-2,2]x[-1,1].
# Boxes exact energy min. For closed-box graph with Chebyshev adjacency,
# a minimax node lower bound follows from connectivity of a continuous path.
from heapq import heappush,heappop
def sqmin(a,b): return F(0) if a<=0<=b else min(a*a,b*b)
def sqmax(a,b): return max(a*a,b*b)
def boxmin(x0,x1,y0,y1):
    a,b=sqmin(x0,x1)-1,sqmax(x0,x1)-1
    return sqmin(a,b)+sqmin(y0,y1)
barriers=[]
for n in [4,8,16,32,64]:
    # Offset grid so saddle x=0 is interior to a column. Uniform x grid with odd count.
    nx=2*n+1; ny=n
    X=[-2+F(4*i,nx) for i in range(nx+1)]; Y=[-1+F(2*j,ny) for j in range(ny+1)]
    lo={(i,j):boxmin(X[i],X[i+1],Y[j],Y[j+1]) for i in range(nx) for j in range(ny)}
    starts=[(i,j) for i,j in lo if X[i]<=-1<=X[i+1] and Y[j]<=0<=Y[j+1]]
    goals={(i,j) for i,j in lo if X[i]<=1<=X[i+1] and Y[j]<=0<=Y[j+1]}
    dist={s:lo[s] for s in starts}; heap=[(d,s) for s,d in dist.items()]; from heapq import heapify; heapify(heap)
    while heap:
        cost,u=heappop(heap)
        if cost!=dist[u]:continue
        if u in goals:break
        for di,dj in product([-1,0,1],repeat=2):
            v=(u[0]+di,u[1]+dj)
            if v not in lo:continue
            new=max(cost,lo[v])
            if v not in dist or new<dist[v]:dist[v]=new;heappush(heap,(new,v))
    assert 0<cost<=1
    assert cost==(1-F(4,nx*nx))**2
    barriers.append(dict(nx=nx,ny=ny,boxes=nx*ny,lower=fs(cost),upper='1',width=fs(1-cost),lower_float=float(cost)))
    
result=dict(scope='exact rational mathematical models only; not fitted materials',signed_spring=rows,pencil=pencil,barriers=barriers)
Path(__file__).with_name('r005_certificates.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
