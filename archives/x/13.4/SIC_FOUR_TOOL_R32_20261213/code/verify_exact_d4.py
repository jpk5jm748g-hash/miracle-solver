#!/usr/bin/env python3
"""Completely exact d=4 SIC certificate, using a 16-dimensional Q-algebra.

Basis: s^a r^b t^c i^e, each exponent 0/1, with
s^2=5, r^2=2, t^2=1+s, i^2=-1.
Chosen complex embedding: s=+sqrt(5), r=+sqrt(2), t=+sqrt(1+sqrt(5)), i=+1j.
No floating-point arithmetic is used to certify the identities.
The phase table is from I. Bengtsson, Found. Phys. 47 (2017), Eq. (7).
"""
from fractions import Fraction
from functools import lru_cache
import json

ZERO_KEY=(0,0,0,0)
@lru_cache(maxsize=None)
def reduction(k):
    a,b,c,e=k
    if a>=2:
        return {n:5*v for n,v in reduction((a-2,b,c,e)).items()}
    if b>=2:
        return {n:2*v for n,v in reduction((a,b-2,c,e)).items()}
    if c>=2:
        left=reduction((a,b,c-2,e)); right=reduction((a+1,b,c-2,e))
        d=dict(left)
        for n,v in right.items(): d[n]=d.get(n,0)+v
        return {n:v for n,v in d.items() if v}
    if e>=2:
        return {n:-v for n,v in reduction((a,b,c,e-2)).items()}
    return {k:1}

class A:
    __slots__=('terms',)
    def __init__(self,terms=None):
        self.terms={k:Fraction(v) for k,v in (terms or {}).items() if v}
    @staticmethod
    def c(value): return A({ZERO_KEY:Fraction(value)})
    def __add__(self,o):
        o=o if isinstance(o,A) else A.c(o)
        out=dict(self.terms)
        for k,v in o.terms.items(): out[k]=out.get(k,Fraction(0))+v
        return A(out)
    __radd__=__add__
    def __neg__(self): return A({k:-v for k,v in self.terms.items()})
    def __sub__(self,o): return self+-toA(o)
    def __rsub__(self,o): return toA(o)+-self
    def __mul__(self,o):
        o=toA(o); out={}
        for k,v in self.terms.items():
            for h,w in o.terms.items():
                kk=tuple(x+y for x,y in zip(k,h))
                for n,c in reduction(kk).items():
                    out[n]=out.get(n,Fraction(0))+v*w*c
        return A(out)
    __rmul__=__mul__
    def __truediv__(self,o):
        if isinstance(o,(int,Fraction)):
            return A({k:v/Fraction(o) for k,v in self.terms.items()})
        raise TypeError('Only rational division permitted in certificate')
    def __pow__(self,n):
        assert n>=0
        z=A.c(1); base=self
        while n:
            if n&1: z=z*base
            base=base*base;n//=2
        return z
    def conjugate(self):
        return A({k:(-v if k[3] else v) for k,v in self.terms.items()})
    def __eq__(self,o): return self.terms == toA(o).terms
    def __repr__(self):
        return str(sorted((str(v),k) for k,v in self.terms.items()))
    def to_json(self):
        return [{'powers':list(k),'coefficient':str(v)} for k,v in sorted(self.terms.items())]

def toA(x): return x if isinstance(x,A) else A.c(x)

z=A.c(0); one=A.c(1)
s=A({(1,0,0,0):1}); r=A({(0,1,0,0):1}); t=A({(0,0,1,0):1}); ii=A({(0,0,0,1):1})
assert s*s==5 and r*r==2 and t*t==1+s and ii*ii==-1
u=(s-1)*r/4+ii*t/2
ubar=u.conjugate()
assert u*ubar==1
assert u**8-2*u**6-2*u**4-2*u**2+1==0
omega=ii
tau=-r*(one+ii)/2
C=[
    [None,u,-one,ubar],
    [u,ubar,-ubar,ubar],
    [-one,-u,-one,ubar],
    [ubar,u,u,u],
]
assert all(c* c.conjugate()==one for row in C for c in row if c is not None)

def mat_zero(n,m): return [[z for _ in range(m)] for __ in range(n)]
def mat_eye(n): return [[one if i==j else z for j in range(n)] for i in range(n)]
def mat_add(a,b): return [[x+y for x,y in zip(ra,rb)] for ra,rb in zip(a,b)]
def mat_mul(a,b): return [[sum(a[i][k]*b[k][j] for k in range(len(b))) for j in range(len(b[0]))] for i in range(len(a))]
def mat_scale(c,a): return [[c*x for x in row] for row in a]
def dagger(a): return [[a[j][i].conjugate() for j in range(len(a))] for i in range(len(a[0]))]
def trace(a): return sum(a[i][i] for i in range(len(a)))
def mat_eq(a,b): return all(x==y for ar,br in zip(a,b) for x,y in zip(ar,br))

def D(p,q):
    out=mat_zero(4,4)
    for j in range(4): out[(j+p)%4][j]=(tau**(p*q))*(omega**(q*j))
    return out
Ds={(p,q):D(p,q) for p in range(4) for q in range(4)}
# Unsymmetrized Weyl operators for the universal phase-convolution identity.
def U(p,q):
    M=mat_zero(4,4)
    for j in range(4): M[(j+p)%4][j]=omega**(q*j)
    return M
Us={(p,q):U(p,q) for p in range(4) for q in range(4)}
P=mat_zero(4,4)
for p in range(4):
    for q in range(4):
        factor=one if (p,q)==(0,0) else (s/5)*C[p][q]
        P=mat_add(P, mat_scale(factor, dagger(Ds[p,q])))
P=mat_scale(Fraction(1,4),P)

checks={}
checks['phase_unit']=all(c*c.conjugate()==one for row in C for c in row if c is not None)
checks['projector_Hermitian']=mat_eq(P,dagger(P))
checks['projector_idempotent']=mat_eq(mat_mul(P,P),P)
checks['projector_trace_one']=trace(P)==one
checks['overlap_phase']=all(trace(mat_mul(P,Ds[p,q])) == (one if (p,q)==(0,0) else s*C[p][q]/5) for p in range(4) for q in range(4))
checks['nonzero_phase_modsq']=all(trace(mat_mul(P,Ds[p,q]))*trace(mat_mul(P,Ds[p,q])).conjugate()==Fraction(1,5) for p in range(4) for q in range(4) if (p,q)!=(0,0))

# Full Gram G_ab = Tr(P D_a^dagger D_b), which is the Gram matrix of D_a psi.
indices=list(Ds)
G=[[trace(mat_mul(P,mat_mul(dagger(Ds[x]),Ds[y]))) for y in indices] for x in indices]
checks['Gram_hermitian']=mat_eq(G,dagger(G))
checks['Gram_diagonal_one']=all(G[i][i]==one for i in range(16))
checks['Gram_offdiagonal_modsq']=all(G[i][j]*G[i][j].conjugate()==Fraction(1,5) for i in range(16) for j in range(16) if i!=j)
checks['Gram_quadratic']=mat_eq(mat_mul(G,G),mat_scale(4,G))
checks['Gram_trace_16']=trace(G)==16
twirl=mat_zero(4,4)
for key,Dg in Ds.items():
    twirl=mat_add(twirl,mat_mul(mat_mul(Dg,P),dagger(Dg)))
checks['normalization_sum_projectors']=mat_eq(twirl,mat_scale(4,mat_eye(4)))
bvals={g:trace(mat_mul(dagger(Ug),P)) for g,Ug in Us.items()}
checks['phase_Hermitian_relation']=all(bvals[(-p)%4,(-q)%4]==(omega**(p*q))*bvals[p,q].conjugate() for p in range(4) for q in range(4))
checks['phase_twisted_convolution']=all(sum(bvals[a]*bvals[((g[0]-a[0])%4,(g[1]-a[1])%4)]*(omega**(a[1]*((g[0]-a[0])%4))) for a in Us)==4*bvals[g] for g in Us)
checks['phase_abs_squared']=all(bvals[g]*bvals[g].conjugate()==Fraction(1,5) for g in Us if g!=(0,0))

if not all(checks.values()):
    raise AssertionError('Exact SIC d=4 certificate FAILED: '+str(checks))

out={'dimension':4,'arithmetic':'exact Fractions in Q[s,r,t,i] with s^2=5, r^2=2, t^2=1+s, i^2=-1, chosen positive real embedding',
     'phase_unit_u': '(s-1)*r/4 + i*t/2', 'phase_minimal_polynomial':'x^8-2x^6-2x^4-2x^2+1',
     'order':'(p,q) lexicographic', 'phase_table':'[[*,u,-1,ubar],[u,ubar,-ubar,ubar],[-1,-u,-1,ubar],[ubar,u,u,u]]',
     'checks':checks,'projector_matrix_algebraic_coefficients':[[v.to_json() for v in row] for row in P],
     'Gram_size':[16,16], 'Gram_rank_from_minpoly_and_trace':4, 'Gram_positive_semidefinite_from_projector':True}
if __name__=='__main__':
    import sys
    if len(sys.argv)>1:
        with open(sys.argv[1],'w') as f: json.dump(out,f,indent=2,ensure_ascii=False)
    print('d=4 EXACT CLOSED:',len(checks),'checks, projector rank=1, Gram rank=4, 16 vectors. All rational-polynomial reductions exactly zero.')
    print(json.dumps(checks,sort_keys=True))
