#!/usr/bin/env python3
"""Exact rational checks of V198 algebra; not Gibbs moment integrations."""
from fractions import Fraction as F
import json, random, math
from pathlib import Path
rng=random.Random(198)
counts={}
def check(name, cond):
    assert cond, name
    counts[name]=counts.get(name,0)+1

def cf(b,r):
    x=1/r
    for a in reversed(b): x=1/(r+a*a*x)
    return x

def eliminate_real_resolvent(b,r):
    # (r-iA) x=e0, x_k=i^k y_k. Real tridiagonal system:
    # -b_k y_{k-1}+r y_k+b_{k+1} y_{k+1}=delta_{k0}.
    n=len(b)+1
    mat=[[F(0) for _ in range(n+1)] for _ in range(n)]
    for i in range(n):
        mat[i][i]=r
        if i: mat[i][i-1]=-b[i-1]
        if i<n-1: mat[i][i+1]=b[i]
    mat[0][-1]=F(1)
    for i in range(n):
        p=mat[i][i]; assert p
        mat[i]=[v/p for v in mat[i]]
        for j in range(i+1,n):
            q=mat[j][i]
            if q: mat[j]=[u-q*v for u,v in zip(mat[j],mat[i])]
    y=[F(0)]*n
    for i in range(n-1,-1,-1):
        y[i]=mat[i][-1]-sum((mat[i][j]*y[j] for j in range(i+1,n)),F(0))
    return y[0]

for rep in range(72):
    R=rng.randrange(1,9)
    b=[F(rng.randrange(1,9),rng.randrange(1,7)) for _ in range(2*R)]
    r=F(rng.randrange(1,9),rng.randrange(1,12))
    c=cf(b,r)
    check('fraction_vs_independent_elimination',c==eliminate_real_resolvent(b,r))
    for k in range(R):
        lo=cf(b[:2*k+1],r); hi=cf(b[:2*k],r)
        check('resolvent_parity_bracket',0<lo<=c<=hi)
        check('inverse_moment_bracket',1/(r*hi)-1<=1/(r*c)-1<=1/(r*lo)-1)
        if k:
            check('nested_bracket',cf(b[:2*k-1],r)<=lo and hi<=cf(b[:2*k-2],r))
    # Exact odd-dimensional zero eigenvector via direct tridiagonal equations.
    v=[F(1), F(0)]
    for k in range(R):
        v.append(-b[2*k]/b[2*k+1]*v[2*k])
        if k<R-1: v.append(F(0))
    check('zero_vector_length',len(v)==2*R+1)
    for i in range(len(v)):
        check('zero_eigenvector_equation',(b[i-1]*v[i-1] if i else 0)+(b[i]*v[i+1] if i<len(b) else 0)==0)
    norm=sum(x*x for x in v)
    prod=F(1); s=F(0)
    for k in range(R):
        prod*=b[2*k]**2/b[2*k+1]**2; s+=prod
    check('alternating_product_mass',norm==1+s)
    # Direct tail Jacobi solve: I_* = b_1^2 ||A_tail^{-1}e0||^2.
    # For even-dimensional tail, solve A_tail w=b_1 e0 by recursion.
    tail=b[1:]; n=2*R; w=[F(0)]*n
    w[1]=b[0]/tail[0]
    for i in range(2,n-1,2): w[i+1]=-tail[i-1]*w[i-1]/tail[i]
    for i in range(n):
        lhs=(tail[i-1]*w[i-1] if i else 0)+(tail[i]*w[i+1] if i<n-1 else 0)
        check('compressed_force_inverse_equation',lhs==(b[0] if i==0 else 0))
    check('compressed_force_inverse_sum',sum(x*x for x in w)==s)

# Exact spectral mixtures with a cutoff and their inverse-moment error.
for _ in range(120):
    r=F(rng.randrange(1,10),rng.randrange(1,10))
    w=F(rng.randrange(0,6),10)
    x,y=F(rng.randrange(0,100),10),F(rng.randrange(0,100),10)
    ae=r*r/(r*r+x); at=r*r/(r*r+y); a=(1-w)*ae+w*at
    A2=(1-w)*x+w*y
    check('cutoff_convex_mixture',abs(a-ae)<=w)
    check('cutoff_inverse_error',abs(1/a-1/ae)<=w*(1+A2/(r*r))*(1+2*A2/(r*r)))

# Independent graph and actual Hamiltonian structural checks.
# Reflection seam: crossing +x reflects the second coordinate a -> -a.
for Y in ('T','M'):
    for N in range(3,7):
        sites=[(i,a,c) for i in range(N) for a in range(N) for c in range(N)]
        def S(x,d):
            i,a,c=x
            if d==0:
                return ((i+1)%N,(-a)%N if Y=='M' and i==N-1 else a,c)
            if d==1:return(i,(a+1)%N,c)
            return(i,a,(c+1)%N)
        adj={x:set() for x in sites}; edges=[]
        for x in sites:
            for d in range(3):
                y=S(x,d); edges.append((x,y)); adj[x].add(y);adj[y].add(x)
        check('graph_bond_count',len(edges)==3*N**3)
        for x in sites: check('six_neighbors',len(adj[x])==6)
        for _ in range(3):
            q={x:F(rng.randrange(-3,4),3) for x in sites}; p={x:F(rng.randrange(-3,4),3) for x in sites}
            h2=sum((p[x]**2+q[x]**2)/2 for x in sites)+sum((q[y]-q[x])**2/2 for x,y in edges)
            h4=sum((q[y]-q[x])**4/4 for x,y in edges)
            # Compare scaling by 2 (rational): H(2z)>=4H(z).
            h2s=sum(((2*p[x])**2+(2*q[x])**2)/2 for x in sites)+sum(((2*q[y]-2*q[x])**2)/2 for x,y in edges)
            h4s=sum(((2*q[y]-2*q[x])**4)/4 for x,y in edges)
            check('quadratic_quartic_scaling',h2s==4*h2 and h4s==16*h4 and h2s+h4s>=4*(h2+h4))
            E=h2+h4
            check('real_energy_momentum_bounds',all(p[x]**2<=2*E and q[x]**2<=2*E for x in sites))
            check('real_energy_bond_bounds',all((q[y]-q[x])**4<=4*E for x,y in edges))

result={'version':'V198','method':'exact Fraction arithmetic (algebra and structural checks only)','counts':counts,'total':sum(counts.values()),'status':'PASS','limitations':['No exact original Gibbs cutoff moment integration was performed.','No infrared divergence or physical long-time decay is certified.','The complex analytic estimates are proved in the manuscript, not inferred from testing.']}
Path(__file__).with_name('V198_VERIFICATION.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
