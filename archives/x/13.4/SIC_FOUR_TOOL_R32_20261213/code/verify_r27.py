#!/usr/bin/env python3
"""R27 exact finite regressions for the all-dimensional Zauner interface.
No numerical double-sine evaluations; no new Lean build. These tests check
integer phase and algebraic identities used in the analytical proof.
"""
from itertools import product
from math import gcd, isqrt
from fractions import Fraction as F
from pathlib import Path
import json, platform
import sympy as sp
from verify_r26 import verify, make_field, R, t
ROOT=Path(__file__).resolve().parents[1]

def mm(A,B):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)) for i in range(2))
def inv(A):
    (a,b),(c,d)=A
    assert a*d-b*c==1
    return ((d,-b),(-c,a))
def mod(A,m):return tuple(tuple(a%m for a in row) for row in A)
def apply(A,p,d):return tuple(sum(A[i][j]*p[j] for j in range(2))%d for i in range(2))
I=((1,0),(0,1)); S=((0,-1),(1,0)); Z=((0,-1),(1,-1))
def phase_exp(d,a,b):return d*(a+b)+a*b+min(d,a+b)
def trip(d,p,q):
    r=(-p-q)%d
    return sorted(((q,p),(p,r),(r,q)))

def low_dimension():
    qubit=verify((-1,2,2),2,((1,0),(0,1),(0,0),(0,-1)))
    qutrit=verify((0,1),3,((0,),(1,),(-1,),(0,),(0,),(0,)))
    assert qubit and qutrit
    # CF without 1/sqrt(d); the qubit eigenvector condition is a complex minor.
    mod2=make_field((-1,2,2)); assert mod2 is not None
    rem=lambda x:R(x).rem([mod2])
    # (1+t-it)(t-it) = t+i(t-1) in the quadratic field.
    assert rem((1+t)*t-t*t-t)==0
    assert rem(-(1+t)*t-t*t-(t-1))==0
    # qutrit CF: the second and third rows are negatives, first row zero.
    x=sp.Symbol('x'); cp=sp.Poly(x*x+x+1,x)
    # Here x is xi=omega^2; omega=xi^2. C=xi^(j^2), not xi^(2j^2).
    vals=[sp.Poly(x**((j*j+2*j)%3)-x**((j*j+4*j)%3),x).rem(cp) for j in range(3)]
    assert vals[0].is_zero and (vals[1]+vals[2]).is_zero and not vals[1].is_zero
    return {'qubit':qubit,'qutrit':qutrit,'eigenvector_certificates':2}

def run():
    rec={}
    nsign=0
    for d in range(4,129):
        for p,q in product(range(d),repeat=2):
            if p==q==0: continue
            r=(-p-q)%d; h=(p+q+r)//d
            assert h in (1,2) and (d-1)*p-q==r+d*(p-h)
            assert trip(d,p,q)==trip(d,r,p)
            transport=(d+1)*p*(p-h)
            assert (phase_exp(d,r,p)-phase_exp(d,p,q)+transport)%2==0
            nsign+=1
    rec['cyclic_product_and_sign_checks']=nsign
    print('PASS:',nsign,'cyclic triple-factor multisets and transported signs (d=4..128)')
    nfield=0
    for d in range(4,513):
        D0=(d+1)*(d-3); m=d if d%2 else 2*d
        assert isqrt(D0)**2!=D0
        squarefree=1
        for p,e in sp.factorint(D0).items():
            if e%2:squarefree*=int(p)
        D=squarefree if squarefree%4==1 else 4*squarefree
        assert D>1 and m%D!=0
        nfield+=1
    rec['quadratic_discriminant_checks']=nfield
    print('PASS:',nfield,'quadratic conductor nondivisibility checks (d=4..512)')
    nmat=0; ngauss=0
    for d in range(2,257):
        m=d if d%2 else 2*d
        L=((d-1,-1),(1,0)); B=((1,0),(d,1)); T=((1,d),(0,1))
        W=inv(S) if d%2 else mm(mm(B,T),inv(S))
        expected=Z if d%2 else tuple(tuple((d+1)*a for a in row) for row in Z)
        assert mod(mm(mm(W,L),inv(W)),m)==mod(expected,m)
        assert mm(mm(Z,Z),Z)==I
        # |Tr(CF)|^2 = sum_{d|3k} xi^(3 k^2). All surviving terms equal one.
        kk=[k for k in range(d) if (3*k)%d==0]
        assert len(kk)==gcd(3,d) and all(3*k*k%m==0 for k in kk)
        nmat+=1; ngauss+=1
    rec.update(modular_conjugacy_checks=nmat,gauss_sum_reduction_checks=ngauss)
    print('PASS:',nmat,'Clifford conjugacies and',ngauss,'Gauss trace reductions (d=2..256)')
    # Unnormalized Fourier matrix and chirp, verify intertwining by root exponents.
    nf=nc=0
    for d in range(2,13):
        m=d if d%2 else 2*d
        for p,q in product(range(m),repeat=2):
            for j,k in product(range(d),repeat=2):
                left=p*q+2*q*k+2*j*((k+p)%d)
                right=-p*q+2*p*((j+q)%d)+2*((j+q)%d)*k
                assert (left-right)%m==0; nf+=1
            for k in range(d):
                j=(k+p)%d
                left=j*j+p*q+2*q*k
                right=p*(p+q)+2*(p+q)*k+k*k
                assert (left-right)%m==0; nc+=1
    rec.update(fourier_phase_checks=nf,chirp_phase_checks=nc)
    print('PASS:',nf,'Fourier and',nc,'chirp intertwining phase equalities (d=2..12)')
    # Enumerate orbits of <Z,-I> and verify the Burnside formula including 2,3 torsion.
    orbit_rows=[]
    for d in range(2,81):
        remaining=set(product(range(d),repeat=2)); remaining.remove((0,0)); hist={}
        while remaining:
            a=next(iter(remaining)); b=apply(Z,a,d); c=apply(Z,b,d)
            orbit={a,b,c,tuple(-x%d for x in a),tuple(-x%d for x in b),tuple(-x%d for x in c)}
            assert orbit<=remaining
            remaining-=orbit; hist[len(orbit)]=hist.get(len(orbit),0)+1
        n=sum(hist.values()); assert 6*n==d*d+gcd(2,d)**2+2*gcd(3,d)-4
        assert sum(k*v for k,v in hist.items())==d*d-1
        assert F(d-1,1)==F(d*d-1,d+1)
        orbit_rows.append({'d':d,'orbits':n,'orbit_size_counts':hist})
    rec['orbit_rows']=orbit_rows
    print('PASS:',len(orbit_rows),'full orbit partitions (d=2..80)')
    rec['low_dimensions']=low_dimension()
    print('PASS: 13 exact SIC quartic identities and 2 exact fixed-ray certificates (d=2,3)')
    # Direct-gradient obstruction at e0: d-1 unit overlaps, d^2-d zero overlaps.
    for d in range(2,257):
        eta=F(1,d+1)
        assert (d-1)*(1-eta)**2+(d*d-d)*eta**2==F(d*(d-1),d+1)>0
    rec['basis_residual_checks']=255
    print('PASS: 255 exact computational-basis residuals (d=2..256)')
    rec['environment']={'python':platform.python_version(),'sympy':sp.__version__}
    rec['scope']='Finite exact regressions of analytical R27 interfaces; no new Lean execution or high-dimensional SIC coordinate search.'
    (ROOT/'certificates'/'r27_exact.json').write_text(json.dumps(rec,indent=2)+'\n')

if __name__=='__main__': run()
