"""Exact Gaussian Hermite-chaos kernel recurrence (not a dc simulation)."""
from fractions import Fraction as Q
from functools import lru_cache
from collections import defaultdict
from math import factorial, prod
from pathlib import Path
from argparse import ArgumentParser
import json, time, sys
ZERO=(0,0); ONE=(1,0); Z=(ONE,ZERO,ZERO,(-1,0)); ZM=(ZERO,)*4
T=((ONE,(0,-1),(0,-1),(-1,0)),(ONE,(-1,0),ONE,(-1,0)),Z)
PH=((1,0),(0,1),(-1,0),(0,-1)); O=(0,0,0)
DIRS=[(j,s,tuple(s*(i==j) for i in range(3))) for j in range(3) for s in (1,-1)]
def ga(a,b):return (a[0]+b[0],a[1]+b[1])
def gm(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def sc(A,a):return tuple(gm(x,a) for x in A)
def add(A,B):return tuple(ga(a,b) for a,b in zip(A,B))
def neg(A):return tuple((-a,-b) for a,b in A)
def mat(A,B):return tuple(ga(gm(A[2*i],B[j]),gm(A[2*i+1],B[2+j])) for i in range(2) for j in range(2))
def adj(A):return tuple((A[j][0],-A[j][1]) for j in (0,2,1,3))
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
@lru_cache(None)
def hop(x,j,s):
    a=sc(T[j],PH[x%4]) if j==1 else T[j]
    return a if s==1 else adj(a)
@lru_cache(None)
def shift(H,e):return tuple((plus(p,e),n) for p,n in H)
@lru_cache(None)
def mult_xi(H,p):
    d=dict(H); n=d.get(p,0); d[p]=n+1
    out=[(tuple(sorted(d.items())),1)]
    if n:
        if n==1:del d[p]
        else:d[p]=n-1
        out.append((tuple(sorted(d.items())),n))
    return tuple(out)
def insert(D,key,B):
    if B==ZM:return
    A=add(D.get(key,ZM),B)
    if A==ZM:D.pop(key,None)
    else:D[key]=A
def initial():return [{((0,0,s),(),0):sc(Z,(0,s)) for s in (1,-1)} for _ in range(4)]
def advance(rows):
    out=[{} for _ in range(4)]
    for x,row in enumerate(rows):
        for (v,H,d),A in row.items():
            insert(out[x],(v,H,d),sc(add(mat(Z,A),neg(mat(A,Z))),(-4,0)))
            if v!=O:
                for p,sign in [(O,1),(v,-1)]:
                    for H1,m in mult_xi(H,p):insert(out[x],(v,H1,d+1),sc(A,(2*sign*m,0)))
            for j,s,e in DIRS:
                w=plus(v,e)
                insert(out[x],(w,H,d),neg(mat(A,hop(x+v[0],j,s))))
                y=(x-e[0])%4
                insert(out[y],(w,shift(H,e),d),mat(hop(y,j,s),A))
    shift.cache_clear(); mult_xi.cache_clear()
    return out
def norm_poly(rows,n):
    total=defaultdict(int)
    for row in rows:
        groups=defaultdict(list)
        for (v,H,d),A in row.items():groups[(v,H)].append((d,A))
        for (v,H),seq in groups.items():
            weight=prod(factorial(m) for p,m in H)
            for d,A in seq:
                for e,B in seq:total[d+e]+=weight*sum(a*c+b*f for (a,b),(c,f) in zip(A,B))
    den=4*4**(n+1)
    return {d:Q(v,den) for d,v in sorted(total.items()) if v}
def evalpoly(P,s):return sum(a*s**i for i,a in P.items())
def solve(A,b):
    A=[list(row)+[y] for row,y in zip(A,b)]; n=len(b)
    for i in range(n):
        j=next(j for j in range(i,n) if A[j][i]); A[i],A[j]=A[j],A[i]
        a=A[i][i]; A[i]=[x/a for x in A[i]]
        for j in range(n):
            if j==i:continue
            a=A[j][i]; A[j]=[x-a*y for x,y in zip(A[j],A[i])]
    return [row[-1] for row in A]
def main():
    p=ArgumentParser(); p.add_argument('--order',type=int,default=6); args=p.parse_args()
    root=Path(__file__).resolve().parents[1]; start=time.monotonic(); rows=initial(); polys=[]; info=[]
    for n in range(args.order+1):
        P=norm_poly(rows,n); polys.append(P)
        info.append({'n':n,'kernel_terms':sum(map(len,rows)),'polynomial':{str(d):str(a) for d,a in P.items()}})
        print(n,info[-1],flush=True)
        assert all(d%2==0 for d in P)
        assert P[2*n]==2**n*prod(range(1,2*n,2))
        if n==0:assert P=={0:Q(1)}
        if n==1:assert P=={0:Q(4),2:Q(2)}
        if n==2:assert P=={0:Q(104),2:Q(83,2),4:Q(12)}
        if n<args.order:rows=advance(rows)
    certs=[]
    for s in [Q(0),Q(1,4),Q(1),Q(4),Q(128)]:
        m=[evalpoly(P,s) for P in polys]; records=[]
        for d in range(1,args.order//2+1):
            G=[[m[i+j] for j in range(1,d+1)] for i in range(1,d+1)]; v=m[1:d+1]
            x=solve(G,v); R=m[0]-sum(a*b for a,b in zip(v,x))
            assert 0<=R<=(Q(records[-1]['upper_squared']) if records else m[0])
            records.append({'degree_in_C_squared':d,'upper_squared':str(R),'upper_squared_float':float(R),'coefficients':['1']+[str(-y) for y in x]})
        certs.append({'sigma_over_t':str(s),'even_moments':[str(x) for x in m],'corrector_bounds':records})
    result={'method':'Exact Gaussian integers and probabilists Hermite orthogonality; not a simulation of dc.','moments':info,'certificates':certs,'python':sys.version,'runtime_s':time.monotonic()-start}
    (root/'data'/'r24_moments.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
