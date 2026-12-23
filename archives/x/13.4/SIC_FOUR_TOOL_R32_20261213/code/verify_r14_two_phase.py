#!/usr/bin/env python3
"""R14 exact arithmetic: odd-dimensional parity phase-doublet cubic moment.

All finite checks are in Z[i,z]/(i^2+1,Phi_d(z)) with NO float tolerances.
The all-odd-dimensional theorem is proved separately in Main.tex using finite
Weyl character orthogonality. Finite checks are not an all-dimensional proof.
"""
from __future__ import annotations
import json, hashlib
from pathlib import Path
import sympy as sp

z=sp.Symbol('z')
PHASES=((1,0),(0,1),(-1,0),(0,-1))

def cmul(u,v):
    return (u[0]*v[0]-u[1]*v[1],u[0]*v[1]+u[1]*v[0])

def cubic_poly(d:int,theta:tuple[int,int],eta:tuple[int,int]):
    half=pow(2,-1,d)
    g=(1,0); ng=(-1%d,0); h=(0,2%d); nh=(0,-2%d)
    labels=[(p,q) for p in range(d) for q in range(d) if (p,q)!=(0,0)]
    u={a:(1,0) for a in labels}
    u[g]=theta;u[ng]=(theta[0],-theta[1])
    u[h]=eta;u[nh]=(eta[0],-eta[1])
    re=[0]*d; im=[0]*d
    for p,q in labels:
        for r,s in labels:
            c=((-p-r)%d,(-q-s)%d)
            v=u.get(c)
            if v is None: continue
            v=cmul(cmul(u[p,q],u[r,s]),v)
            k=(half*(q*r-p*s))%d
            re[k]+=d*v[0];im[k]+=d*v[1]
    return sp.Poly(sum(v*z**k for k,v in enumerate(re)),z,domain='ZZ'),sp.Poly(sum(v*z**k for k,v in enumerate(im)),z,domain='ZZ')

def poly_zero_mod(poly,phi):
    return poly.rem(phi).is_zero

def exact_tests():
    summaries=[]; digest=hashlib.sha256()
    for d in (5,7,9,11,15):
        phi=sp.Poly(sp.cyclotomic_poly(d,z),z,domain='ZZ')
        k=pow(2,-1,d)*(-2)%d # sigma(g,h) with g=(1,0),h=(0,2)
        assert k==d-1
        rsum=sp.Poly(z+z**(d-1),z,domain='ZZ')
        n=0
        for theta in PHASES:
            for eta in PHASES:
                T_real,T_imag=cubic_poly(d,theta,eta)
                s=1-theta[0];t=1-eta[0]
                pred=sp.Poly(-2*d*(d*d-1)+12*d*(s*s+t*t),z,domain='ZZ')+12*d*s*t*rsum
                er=(T_real-pred).rem(phi)
                ei=T_imag.rem(phi)
                assert er.is_zero and ei.is_zero,(d,theta,eta,er,ei)
                digest.update(f'{d}:{theta}:{eta}:'.encode())
                digest.update(str(T_real.rem(phi).as_expr()).encode())
                n+=1
        T_pi,_=cubic_poly(d,(-1,0),(-1,0))
        expected=sp.Poly(-2*d*(d*d-1)+96*d,z,domain='ZZ')+48*d*rsum
        assert poly_zero_mod(T_pi-expected,phi)
        info={'d':d,'tested_phase_pairs':n,
              'parameter_labels':{'g':[1,0],'h':[0,2]},
              'symplectic_determinant':2,
              'maximal_cubic_exact_in_cyclotomic':'-2*d*(d^2-1) + 96*d*(1+cos(2*pi/d))',
              'status':'EXACT_PASS'}
        if d==5:
            # rational algebra identities cos(2pi/5)=(sqrt5-1)/4
            exact_T=sp.Integer(120)*(1+sp.sqrt(5))
            baseline=-2*d*(d*d-1)
            delta0=sp.Rational(12,25)+sp.Rational(8,25)/sp.sqrt(6)
            delta=sp.Rational(12,25)-4*(1+sp.sqrt(5))/(25*sp.sqrt(6))
            assert sp.simplify(exact_T-(baseline+96*d*(1+sp.cos(2*sp.pi/d))))==0
            assert sp.simplify(delta-(delta0-(exact_T-baseline)/(d*d*d*(d+1)**sp.Rational(3,2))))==0
            info.update({'d5_cubic_exact':'120+120*sqrt(5)',
                         'd5_deficit_exact':'12/25 - 4*(1+sqrt(5))/(25*sqrt(6))',
                         'd5_deficit_numerical_check_only':str(sp.N(delta,30))})
        summaries.append(info)
        print(f'R14 d={d}: {n} independent Gaussian-cyclotomic full-cubic checks PASS')
    return summaries,digest.hexdigest()

if __name__=='__main__':
    summary,hexdigest=exact_tests()
    root=Path(__file__).resolve().parents[1]
    target=root/'certificates'/'r14_two_phase_exact.json'
    target.parent.mkdir(parents=True,exist_ok=True)
    certificate={'status':'EXACT_PASS',
        'method':'integer Gaussian-cyclotomic group algebra, complete cubic trace enumerations',
        'theorem':'All odd d>=5, all unimodular (g,h): cubic variation equals 12d(s^2+t^2+2Re(sigma(g,h))*s*t). Optimal d-wide independent two-pair family is det ±2, both flips pi.',
        'full_cubic_checks':sum(q['tested_phase_pairs'] for q in summary),
        'dimensions':summary,
        'moment_digest_sha256':hexdigest,
        'universal_all_d_sic':'NOT CLOSED',
        'warning':'Finite checks corroborate but do not prove the symbolic general-d theorem.'}
    target.write_text(json.dumps(certificate,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print('R14: EXACT PASS',certificate['full_cubic_checks'],'full cubic checks')
    print('certificate',target)
