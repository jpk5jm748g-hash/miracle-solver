#!/usr/bin/env python3
"""Exact R25 regressions, no floating-point sign test or external solver."""
from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
import json
import sympy as sp
from sympy.polys.rings import ring
from sympy import QQ
ROOT=Path(__file__).resolve().parents[1]

def inertia(M):
    A=[[F(str(x)) for x in row] for row in M]; p=n=z=0
    while A:
        d=len(A); i=next((i for i in range(d) if A[i][i]),None)
        if i is not None:
            a=A[i][i];p+=a>0;n+=a<0;J=[j for j in range(d) if j!=i]
            A=[[A[j][k]-A[j][i]*A[i][k]/a for k in J] for j in J]
        else:
            ij=next(((i,j) for i in range(d) for j in range(i+1,d) if A[i][j]),None)
            if ij is None:z+=d;break
            i,j=ij;a=A[i][j];p+=1;n+=1;J=[k for k in range(d) if k not in (i,j)]
            A=[[A[k][l]-(A[k][i]*A[j][l]+A[k][j]*A[i][l])/a for l in J] for k in J]
    return p,n,z

def univar(poly,discs):
    x=poly.gens[0];degree=poly.degree();assert poly.is_irreducible
    rem=lambda p:sp.rem(p,poly.as_expr(),x).expand()
    tr=lambda p:sum(rem(p*x**j).coeff(x,j) for j in range(degree))
    form=lambda b:[[tr(rem(b*x**(i+j))) for j in range(degree)] for i in range(degree)]
    discs=[rem(b) for b in discs];discs=[b for b in discs if b!=0];signs=[]
    for mask in range(1<<len(discs)):
        b=sp.prod(discs[j] for j in range(len(discs)) if mask>>j&1)
        p,n,z=inertia(form(b));signs.append(p-n)
    k=len(discs);N=sum((-1)**mask.bit_count()*s for mask,s in enumerate(signs))
    assert N%(1<<k)==0
    return {'polynomial':str(poly.as_expr()),'discriminants':list(map(str,discs)),'signatures':signs,'good_places':N//(1<<k)}
x=sp.Symbol('x');f=sp.Poly(x*x-x-3,x)
examples=[univar(f,[x*x-4,(1-x)**2-4]),univar(f,[x*x-4,x*x-4]),univar(f,[]),univar(sp.Poly(x**3-2,x),[x*x-4]),univar(sp.Poly(x*x-2,x),[x,-x]),univar(sp.Poly(x*x-2,x),[-1,-1,1])]
assert [r['good_places'] for r in examples]==[0,1,2,1,0,0]
assert inertia([[0,2],[2,0]])==(1,1,0)
print('PASS: six trace-signature place counts and indefinite pivot',flush=True)

# Exact R22 d=8 coordinate field E, using the subfield K fixed by q -> q^-1.
R,q,t=ring('q,t',QQ);mods=[q**8+1,t**4-4*t*t-1]
red=lambda a:R(a).rem(mods)
conj=lambda a:red(sum(co*q**((-i)%16)*t**j for (i,j),co in a.terms()))
s2=q**2+q**14;B=t
w=[R.zero,R.zero,q**11*(1+B),q**11+B*q**3,s2*q**5,B*s2*q**13,-1+B*q**4,1+B*q**4]
u=[R.zero]*8
for r,s0,j in product(range(2),repeat=3):
    a=s0+2*j;k=4*r+2*s0+j;u[a]+=w[k];u[a+4]+=(-1)**r*w[k]
u=list(map(red,u));ub=list(map(conj,u));N=red(sum(a*b for a,b in zip(u,ub)))
assert N==12*(1+t*t)
y=sp.Symbol('y');invpoly=sp.invert(144*(1+y*y)**2,y**4-4*y*y-1,y)
invN2=R.from_expr(invpoly.subs(y,sp.Symbol('t')));assert red(invN2*N*N)==1
K,c,T=ring('c,T',QQ);km=[c**4-4*c*c+2,T**4-4*T*T-1]
kr=lambda a:K(a).rem(km)
def toK(p):
    p=red(p);assert p==conj(p);out=K.zero
    for j in range(4):
        a=[p.get((i,j),0) for i in range(8)]
        assert a[4]==0 and a[7]==-a[1] and a[6]==-a[2] and a[5]==-a[3]
        out+=(a[0]-2*a[2]+(a[1]-3*a[3])*c+a[2]*c*c+a[3]*c**3)*T**j
    return kr(out)
basis=[c**i*T**j for i,j in product(range(4),repeat=2)]
# Disjointness follows from R24; Newton sums for both factors are 4,0,8,0.
tr=lambda a:sum(v*[4,0,8,0][i]*[4,0,8,0][j] for (i,j),v in kr(a).terms())
pre=[[[tr(kr(a*b)*e) for e in basis] for b in basis] for a in basis]
def formK(b):
    v=[b.get((i,j),0) for i,j in product(range(4),repeat=2)]
    return [[sum(a*b for a,b in zip(w,v)) for w in row] for row in pre]
assert inertia(formK(K.one))==(12,4,0)
checks8=[];cache={}
for a,b in product(range(8),repeat=2):
    if not(a or b):continue
    O=red(sum(ub[(j+a)%8]*u[j]*q**(2*b*j) for j in range(8)))
    Ob=conj(O);assert red(9*O*Ob-N*N)==0
    s=toK(red(9*(O*O+Ob*Ob)*invN2));D=kr(s*s-4);key=str(D)
    if key not in cache:cache[key]=inertia(formK(D))
    p,n,z=cache[key]
    assert ((p,n,z)==(0,0,16) if D==0 else (p,n,z)==(4,12,0)),(a,b,key,(p,n,z))
    checks8.append({'label':[a,b],'discriminant':key,'inertia':[p,n,z]})
assert str(kr(64-16*T*T)) in cache  # positive at every imaginary-t embedding, excluding all other E places
print('PASS: d=8 63 discriminants,',len(cache),'distinct forms; 8 good real K places, 16 physical E embeddings',flush=True)

# Orientation classification over rational test spaces.
D1=sp.diag(1,-1,0);D2=sp.diag(0,1,-1)
def off(i,j):
    A=sp.zeros(3);A[i,j]=A[j,i]=1;return A
S12,S13,S23=off(0,1),off(0,2),off(1,2)
def comm(A,B):
    C=A*B-B*A;return sp.Matrix([C[0,1],C[0,2],C[1,2]])
assert comm(D1,D2)==sp.zeros(3,1)
assert comm(D1,S12)!=sp.zeros(3,1)
def bracket(W):return sp.Matrix.hstack(*(comm(A,B) for A,B in combinations(W,2)))
assert bracket([D1,D2,S12]).det()==0
assert abs(bracket([S12,S13,S23]).det())==1
print('PASS: four orientation classification examples',flush=True)

# Read only the exact coordinate construction from R18, leaving earlier certificates unchanged.
src={};code=(ROOT/'code'/'verify_r18_exact_d6.py').read_text().split('cs={}')[0];exec(compile(code,'R18 coordinates','exec'),src)
R=src['R'];red=src['red'];conj=src['conj'];P=src['P'];i=src['i'];wps=src['wps']
eta=QQ(1,7);checks6=[]
for a,b in product(range(3),repeat=2):
    cs=[]
    for k in range(4):
        val=R.zero
        for j in range(6):
            row=j%2;col=j%3;rr=row^(k in (1,2));cc=(col+a)%3
            jp=next(l for l in range(6) if l%2==rr and l%3==cc);phase=wps[(2*b*col)%6]
            if k==2:phase=red(phase*i*(-1)**row)
            if k==3:phase=red(phase*(-1)**row)
            val+=red(P[j][jp]*phase)
        cs.append(red(val))
    assert red(cs[0]*conj(cs[0]))==(eta if a or b else 1)
    G=[[red((cs[k]*conj(cs[l])+conj(cs[k])*cs[l])/2) for l in range(1,4)] for k in range(1,4)]
    assert all(G[k][k]==eta for k in range(3))
    assert sum(G[k][k] for k in range(3))==3*eta
    assert all(G[k][l]==G[l][k] for k,l in product(range(3),repeat=2))
    checks6.append({'label':[a,b],'diagonal':['1/7']*3,'trace':'3/7'})
print('PASS: d=6 eight marginal and 27 Pauli Gram diagonal checks',flush=True)
# Independent Fourier-resolved purity/Pauli defect regressions on Gaussian-integer states.
from math import lcm
fourier=[]
for n in (3,5,7):
    L=lcm(n,4);R,q=ring('q',QQ);X=sp.Symbol('X');ph=R.from_expr(sp.cyclotomic_poly(L,X).subs(X,sp.Symbol('q')))
    red=lambda p:R(p).rem(ph)
    conj=lambda p:red(sum(co*q**((-k[0])%L) for k,co in p.terms()))
    norm=lambda p:red(p*conj(p))
    w={(r,j):red(((2*r+3*j)%7-3)+q**(L//4)*((r*r+2*j)%5-2)) for r,j in product(range(2),range(n))}
    N=red(sum(norm(a) for a in w.values()));assert N.is_ground and N!=0
    N=QQ(N.get((0,),0));eta=QQ(1,2*n+1);labels=list(product(range(n),repeat=2));xs={}
    for a,b in labels:
        vals=[]
        for k in range(4):
            O=R.zero
            for r,j in w:
                rr=r^(k in (1,2));jj=(j+a)%n;phase=q**((L//n*b*j)%L)
                if k==2:phase=red(phase*q**(L//4)*(-1)**r)
                if k==3:phase=red(phase*(-1)**r)
                O+=red(conj(w[rr,jj])*w[r,j]*phase)
            vals.append(norm(red(O))/N**2)
        xs[a,b]=vals
    e={a:(xs[a][0]-eta if a!=(0,0) else R.zero) for a in labels}
    Fe={a:red(sum(e[c]*q**((L//n*(a[1]*c[0]-a[0]*c[1]))%L) for c in labels))/n for a in labels}
    assert all(conj(Fe[a])==Fe[a] for a in labels)
    assert all(red(sum(Fe[c]*q**((L//n*(a[1]*c[0]-a[0]*c[1]))%L) for c in labels))/n==e[a] for a in labels)
    for a in labels:assert red(sum(xs[a][1:])-3*eta)==red(2*Fe[a]-e[a])
    sq=lambda z:red(z*z)
    plus=red(sum(sq((e[a]+Fe[a])/2) for a in labels));minus=red(sum(sq((e[a]-Fe[a])/2) for a in labels))
    orient=red(sum(sq(x-sum(xs[a][1:])/3) for a in labels for x in xs[a][1:]))
    V=red(sum(sq(xs[a][0]-eta) for a in labels if a!=(0,0))+sum(sq(x-eta) for a in labels for x in xs[a][1:]))
    assert V==red(QQ(4,3)*plus+4*minus+orient)
    fourier.append({'dimension':2*n,'labels':n*n,'variance':str(V),'even_F_defect':str(plus),'odd_F_defect':str(minus),'orientation_defect':str(orient)})
print('PASS: three exact Fourier-Pauli residual decompositions; 83 Weyl labels',flush=True)
record={'trace_examples':examples,'d8':{'K_degree':16,'trace_form_one_inertia':[12,4,0],'distinct_discriminants':len(cache),'checks':checks8,'good_real_K_places':8,'physical_E_embeddings':16},'orientation_examples':4,'fourier_regressions':fourier,'d6':{'marginal_nonidentity_checks':8,'pauli_diagonal_checks':27,'matrices':checks6},'scope':'finite exact regressions; no universal SIC existence or external solver claim'}
(ROOT/'certificates'/'r25_exact.json').write_text(json.dumps(record,indent=2)+'\n')
