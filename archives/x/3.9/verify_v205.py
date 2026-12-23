#!/usr/bin/env python3
"""Exact rational finite regression tests; NOT a transport-limit solver."""
from fractions import Fraction as Q
from collections import Counter
from itertools import product
from random import Random
import json, platform
from pathlib import Path
rng=Random(205)
counts=Counter()

def check(category, value):
    if not value: raise AssertionError(category)
    counts[category]+=1

# First-order dual numbers: exact directional derivative (Hamiltonian vector field).
class Jet:
    __slots__=('v','d')
    def __init__(self,v,d=0): self.v,self.d=Q(v),Q(d)
    @staticmethod
    def cast(x): return x if isinstance(x,Jet) else Jet(x)
    def __add__(self,o):
        o=self.cast(o);return Jet(self.v+o.v,self.d+o.d)
    __radd__=__add__
    def __neg__(self):return Jet(-self.v,-self.d)
    def __sub__(self,o):return self+-self.cast(o)
    def __rsub__(self,o):return self.cast(o)+-self
    def __mul__(self,o):
        o=self.cast(o);return Jet(self.v*o.v,self.d*o.v+self.v*o.d)
    __rmul__=__mul__
    def __pow__(self,n):
        assert isinstance(n,int) and n>=0
        return Jet(1) if n==0 else Jet(self.v**n,n*self.v**(n-1)*self.d)

def lattice(N, twisted):
    X=list(product(range(N),repeat=3));I={x:k for k,x in enumerate(X)}
    def forward(x,a):
        i,j,k=x
        if a==0:
            return ((i+1)%N,(-j)%N if twisted and i==N-1 else j,k)
        if a==1:return (i,(j+1)%N,k)
        return (i,j,(k+1)%N)
    S=[I[forward(x,0)] for x in X]
    E={tuple(sorted((I[x],I[forward(x,a)]))) for x in X for a in range(3)}
    return X,S,sorted(E)

lattice_cases=[]
for N,twisted in product((3,4,5),(False,True)):
    X,S,edges=lattice(N,twisted);v=len(X)
    check('physical graph six-neighbour edge count',len(edges)==3*v)
    deg=Counter(x for e in edges for x in e)
    check('physical graph degree',all(deg[x]==6 for x in range(v)))
    for trial in range(8):
        nu2=Q(rng.randint(1,5),3);om2=Q(rng.randint(1,5),2);g=Q(rng.randint(1,5),4)
        q=[Q(rng.randint(-5,5),3) for _ in X];p=[Q(rng.randint(-5,5),2) for _ in X]
        W=lambda b:om2*b+g*b**3
        G=[nu2*x for x in q]
        for a,b in edges:
            force=W(q[b]-q[a]);G[a]-=force;G[b]+=force
        Qj=[Jet(q[i],p[i]) for i in range(v)];Pj=[Jet(p[i],-G[i]) for i in range(v)]
        def H(q,p):return Q(1,2)*sum(x*x for x in p)+Q(1,2)*nu2*sum(x*x for x in q)+sum(Q(1,2)*om2*(q[b]-q[a])**2+Q(1,4)*g*(q[b]-q[a])**4 for a,b in edges)
        # Use sqrt(V) j; normalization is a constant irrelevant to product rule.
        def J(q,p):return -Q(1,2)*sum((p[x]+p[S[x]])*W(q[S[x]]-q[x]) for x in range(v))
        Hval=H(Qj,Pj);Jval=J(Qj,Pj)
        check('exact Hamiltonian directional conservation',Hval.d==0)
        # Independent direct expression for LJ from the product rule.
        direct=-Q(1,2)*sum((-G[x]-G[S[x]])*W(q[S[x]]-q[x])+(p[x]+p[S[x]])*(om2+3*g*(q[S[x]]-q[x])**2)*(p[S[x]]-p[x]) for x in range(v))
        check('true current direct derivative',Jval.d==direct)
        for a in range(5):
            check('energy-current product derivative',(Hval**a*Jval).d==Hval.v**a*direct)
        check('current momentum parity',J(q,[-x for x in p])==-J(q,p))
    lattice_cases.append({'N':N,'geometry':'M' if twisted else 'T','sites':v,'edges':len(edges),'parameter_points':8})

# Finite skew-matrix analogues: exact rational regression of primal/dual and Cayley.
def add(x,y):return [a+b for a,b in zip(x,y)]
def sub(x,y):return [a-b for a,b in zip(x,y)]
def sc(a,x):return [a*z for z in x]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def n2(x):return dot(x,x)
def mv(A,x):return [dot(r,x) for r in A]
def solve(A,b):
    M=[list(row)+[rhs] for row,rhs in zip(A,b)];n=len(M)
    for k in range(n):
        piv=next(i for i in range(k,n) if M[i][k]);M[k],M[piv]=M[piv],M[k]
        x=M[k][k];M[k]=[t/x for t in M[k]]
        for i in range(n):
            if i!=k:
                x=M[i][k];M[i]=sub(M[i],sc(x,M[k]))
    return [row[-1] for row in M]
for n in (2,3,5,8):
    for _ in range(24):
        A=[[Q(0) for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for k in range(i):A[i][k]=Q(rng.randint(-5,5),3);A[k][i]=-A[i][k]
        j,psi,f=([Q(rng.randint(-6,6),4) for _ in range(n)] for _ in range(3))
        r=Q(rng.randint(1,5),4);h=Q(rng.randint(1,5),7)
        R=n2(sub(j,mv(A,psi)))+r*r*n2(psi)
        D=2*r*dot(j,f)-r*r*n2(f)-n2(mv(A,f))
        gap=n2(sub(sub(j,mv(A,psi)),sc(r,f)))+n2(add(sc(r,psi),mv(A,f)))
        check('exact primal-dual gap',R-D==gap)
        B=[[(r*r if i==k else 0)-sum(A[i][a]*A[a][k] for a in range(n)) for k in range(n)] for i in range(n)]
        x=solve(B,j);optpsi=sc(-1,mv(A,x));optf=sc(r,x)
        check('optimal first residual',add(mv(A,optpsi),sc(r,optf))==j)
        check('optimal second residual',add(sc(r,optpsi),mv(A,optf))==[0]*n)
        a=r*r*dot(j,x)
        check('exact two-sided optimum',D<=a<=R)
        C=[[(1 if i==k else 0)-h*A[i][k]/2 for k in range(n)] for i in range(n)]
        rhs=add(j,sc(h/2,mv(A,j)));nextj=solve(C,rhs)
        check('Cayley isometry',n2(nextj)==n2(j))
        residual=sub(mv(C,f),rhs)
        check('Cayley residual contraction',n2(sub(f,nextj))<=n2(residual))

report={'version':'V205','python':platform.python_version(),'seed':205,'checks':dict(counts),'total':sum(counts.values()),'status':'PASS','lattice_cases':lattice_cases,'scope':'Exact rational finite regression, not full Gibbs integration, proof assistant certification, or infinite-volume dynamics.'}
Path(__file__).with_name('V205_VERIFICATION.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
