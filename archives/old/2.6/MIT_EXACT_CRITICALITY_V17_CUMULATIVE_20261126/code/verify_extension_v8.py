#!/usr/bin/env python3
"""V8 reproducibility: exact Boolean certificates and labelled numerical
Hermite/OU checks. This program does not certify numerical quadrature tails.
"""
from __future__ import annotations
import csv, json, math
from pathlib import Path
from fractions import Fraction
from collections import defaultdict
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.special import eval_hermitenorm
from verify_extension_v3 import flags_rhombus, walsh_integer_transform

ROOT=Path(__file__).resolve().parent.parent
OUT=ROOT/'data'; OUT.mkdir(exist_ok=True)

def integer_oracle(L):
    flags=flags_rhombus(L); N=len(flags); n=L*L
    assert sum(flags)*2==N
    w=walsh_integer_transform(flags)
    assert sum(i*i for i in w)==N*N//2
    D=defaultdict(int)
    for mask,c in enumerate(w): D[mask.bit_count()]+=c*c
    piv=[]
    for v in range(n):
        d=sum(flags[mask | (1<<v)]-flags[mask & ~(1<<v)] for mask in range(N))
        assert w[1<<v]==-d//2 and d%2==0
        piv.append(Fraction(d,N))
    exact_b1_over_a1sq=Fraction(D[1],N*N)
    assert exact_b1_over_a1sq == sum(x*x for x in piv)/4
    assert Fraction(sum(v for k,v in D.items() if k),N*N)==Fraction(1,4)
    return D,N*N, {'L':L,'configurations':N,'pivotal_probabilities':[str(v) for v in piv],
                    'first_chaos_coefficient_divided_by_a1_sq':str(exact_b1_over_a1sq),
                    'strong_noise_first_chaos_coefficient':f'(2/pi)*({exact_b1_over_a1sq})',
                    'pass':True}

def single_site_hermite(sigma,deg=31,n_quad=200):
    nodes,w=hermgauss(n_quad); z=np.sqrt(2)*nodes; weights=w/np.sqrt(np.pi)
    u=-np.tanh(sigma*z/2)
    a=np.zeros(deg+1)
    for j in range(1,deg+1,2):
        a[j]=np.dot(weights,u*eval_hermitenorm(j,z)/math.sqrt(math.factorial(j)))
    return a

def get_b(D,denom,aa,cut=80):
    c=aa*aa
    powc=[np.array([1.0])]
    for k in range(1,max(D)+1): powc.append(np.convolve(powc[-1],c)[:cut+1])
    b=np.zeros(cut+1)
    for k,v in D.items():
        if k: b[:len(powc[k])] += (v/denom)*powc[k]
    return b

def variance_ou(b,lmbda):
    m=np.arange(1,len(b)); b=b[1:]
    if lmbda==0: return float(b.sum())
    q=lmbda*m
    return float(np.dot(b,2*(q+np.expm1(-q))/q**2))

def cov_hermite(b,gamma,k):
    return float(np.dot(b[1:],gamma**(k*np.arange(1,len(b)))))

def finite_run(b,gamma,T):
    m=np.arange(1,len(b)); q=gamma**m
    return float(.25+2*np.dot(b[1:],q/(1-q) - q*(1-q**T)/(T*(1-q)**2)))

def main():
    checked=[]; rows=[]
    for L in (2,3,4):
        D,den,cert=integer_oracle(L); checked.append(cert)
        sigma=1.
        aa=single_site_hermite(sigma)
        b=get_b(D,den,aa)
        a1_sq=aa[1]**2
        exact_b1_factor=float(Fraction(D[1],den))
        assert abs(b[1]-a1_sq*exact_b1_factor)<1e-13
        # Independent finite-degree Walsh polynomial covariance at lag 1.
        for gamma in (0.25,0.5,0.9):
            # The one-site correlation is given by the Hermite Mehler expansion.
            eta=float(np.dot(aa[1:]**2,gamma**np.arange(1,len(aa))))
            exact_walsh=float(sum((v/den)*eta**k for k,v in D.items() if k))
            cov=cov_hermite(b,gamma,1)
            assert abs(cov-exact_walsh)<1e-9,(L,gamma,cov,exact_walsh)
            assert 0<=cov<=.25*gamma+1e-12
            for T in (5,20,100):
                exact_short=1/4+2*sum((T-k)*cov_hermite(b,gamma,k) for k in range(1,T))/T
                spectral=finite_run(b,gamma,T)
                assert abs(exact_short-spectral)<1e-11
        # Positive and deterministic scaling of the OU continuum variance.
        previous=.25
        for lam in (0,0.1,1,5,20,100):
            v=variance_ou(b,lam)
            assert v>=0 and v<=previous+1e-12
            previous=v
            rows.append({'L':L,'sigma':sigma,'lambda':lam,
                         'OU_integrated_success_variance_quadrature':v,
                         'Hermite_variance_mass_truncation':float(b.sum()),
                         'Hermite_b1_quadrature':b[1],
                         'Hermite_b1_formula_quadrature':a1_sq*exact_b1_factor})
        print('L',L,'b1',b[1],'Var Q',b.sum(),'OU Var lambda=1',variance_ou(b,1.))
    # Exact checks: 2D coefficient fractions require no simulation.
    assert checked[0]['first_chaos_coefficient_divided_by_a1_sq']=='5/32'
    assert checked[1]['first_chaos_coefficient_divided_by_a1_sq']=='7765/65536'
    assert checked[2]['first_chaos_coefficient_divided_by_a1_sq']=='26516323/268435456'
    with (OUT/'v8_ou_crossover.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    (OUT/'v8_exact_oracle.json').write_text(json.dumps({
        'integer_certificates':checked,
        'method':'complete binary enumeration and unnormalized integer Walsh transform',
        'numerical_status':'Hermite-Gaussian quadrature and truncation checks are approximate, not interval certificates',
        'verified_identities':['Parseval','pivotal_first_chaos','Mehler_to_Walsh_covariance','exact_finite_T_variance','OU_variance_monotonicity']
    },indent=2))
    print('V8 PASS: exact integer certificates; finite-T and OU numerical cross-checks')

if __name__=='__main__': main()
