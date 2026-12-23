#!/usr/bin/env python3
"""V5: rigorous finite-size spectral checks + numerical Gaussian crossover oracle.

Mathematical limit claims in manuscript are proved analytically, relying only
on the explicitly cited 2018 GPS dynamical percolation scaling-limit theorem.
Finite exact fractions are not inferred from floating-point quadrature.
"""
from __future__ import annotations
from fractions import Fraction
from pathlib import Path
import csv, json, math, sys
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.integrate import quad
sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_extension_v4 import spectral_coefficients, spectral_cov

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT/'data'
OUT.mkdir(parents=True,exist_ok=True)


def x_coth_x(x):
    x=np.asarray(x,dtype=float)
    # Analytic removable singularity at zero, with stable even Taylor expansion.
    out=np.empty_like(x)
    small=np.abs(x)<1e-3
    z=x[small]**2
    out[small]=1+z/3-z*z/45+2*z*z*z/945
    out[~small]=x[~small]/np.tanh(x[~small])
    return out


def crossover_H(lam, degree=160):
    """H(lambda)=4phi(0) E[D coth D], D~N(0,lambda/2)."""
    assert lam>=0
    if lam==0: return 4/math.sqrt(2*math.pi)
    x,w=hermgauss(degree)
    d=math.sqrt(lam)*x       # sqrt(lambda/2) * sqrt(2)*x
    return 4/math.sqrt(2*math.pi) * float(np.dot(w,x_coth_x(d))/math.sqrt(math.pi))


def scaled_resampling_defect(sigma,lam,degree=90):
    """Calculate sigma*(1-eta_sigma(1-lam/sigma^2)).

    Adaptive integration over u=sigma*z/2, Gaussian convolution in independent W
    by Hermite nodes. This is a numerical quadrature, not interval arithmetic.
    """
    assert sigma>0 and 0<=lam<=sigma*sigma
    r=1-lam/(sigma*sigma)
    kap=(sigma/2)*math.sqrt(max(0.0,1-r*r))
    x,w=hermgauss(degree)
    w=w/math.sqrt(math.pi)
    warg=math.sqrt(2)*x
    def integrand(u):
        tu=math.tanh(u)
        mean_tup=float(np.dot(w,np.tanh(r*u+kap*warg)))
        return 4/math.sqrt(2*math.pi)*math.exp(-2*u*u/(sigma*sigma))*(1-tu*mean_tup)
    # Even integrand after W-average. Large 45 cutoff handles lambda<=16.
    value,err=quad(integrand,0,45,epsabs=1e-11,epsrel=1e-10,limit=350)
    return value,err


def main():
    ledger={'version':'V5', 'finite_exact':[], 'crossover_numerical':[],
      'mathematical_status': {
        'finite_spectral':'exact rational/integer',
        'crossover_H':'proved exact integral; listed values numerical quadrature',
        'sigma_limit':'proved by dominated convergence (not a numerical fit)',
        'thermodynamic_boundary':'GPS 2018 continuum dynamical-percolation scaling limit + exact two-time coupling',
        'limit_uses':'lambda_L= L^2 alpha_4(1/L,1), not an asserted exact power L^(3/4)'
      }}
    for L in (2,3,4):
        _,W,den=spectral_coefficients(L)
        infl=4*sum((Fraction(k*n,den) for k,n in W.items() if k),Fraction(0))
        S={2:Fraction(3,2),3:Fraction(249,128),4:Fraction(2405,1024)}[L]
        assert infl==S, (L,infl,S)
        # The first derivative of C(q) at q=1 equals I_L/4 exactly.
        eps=Fraction(1,100000)
        cnear=spectral_cov(W,den,1-eps)
        assert Fraction(0)<(Fraction(1,4)-cnear)<eps*infl/4
        # Uniform finite polynomial Lipschitz under two noise couplings.
        q1,q2=Fraction(2,5),Fraction(4,5)
        c1,c2=spectral_cov(W,den,q1),spectral_cov(W,den,q2)
        assert 0<c2-c1<=(q2-q1)*infl/4
        ledger['finite_exact'].append({'L':L,'sites':L*L,
            'sum_fourier_degree_weight_exact':str(infl/4),
            'total_pivotal_influence_exact':str(infl),
            'C_half_exact':str(spectral_cov(W,den,Fraction(1,2))),
            'Lipschitz_test':'PASS exact fractions'})
    lambdas=[0.0,0.25,1.0,4.0,9.0]
    for lam in lambdas:
        H=crossover_H(lam)
        entry={'lambda':lam,'H_numeric':H,
               'H_over_H0':H/crossover_H(0)}
        if lam>0:
            # Independent scalar quadrature of the rescaled original 2-Gaussian integral.
            for sigma in (16.0,32.0,64.0,128.0):
                sdef,error=scaled_resampling_defect(sigma,lam)
                entry[f'sigma_{int(sigma)}_scaled_defect']=sdef
                entry[f'sigma_{int(sigma)}_abs_error_vs_limit']=abs(sdef-H)
                assert 0<sdef<1.1*H
                if sigma==128:
                    assert abs(sdef-H)/H<0.04,(lam,sdef,H)
        else:
            for sigma in (16.0,32.0,64.0,128.0):
                sdef,error=scaled_resampling_defect(sigma,lam)
                entry[f'sigma_{int(sigma)}_scaled_defect']=sdef
                assert abs(sdef-H)/H < 0.04 if sigma==128 else True
        ledger['crossover_numerical'].append(entry)
        print(f'lambda={lam:5.2f} H={H:.12f} sigma128={entry["sigma_128_scaled_defect"]:.12f}')
    assert crossover_H(0)==4/math.sqrt(2*math.pi)
    assert all(ledger['crossover_numerical'][i]['H_numeric'] <
               ledger['crossover_numerical'][i+1]['H_numeric']
               for i in range(len(lambdas)-1))
    (OUT/'v5_certificates.json').write_text(json.dumps(ledger,indent=2,ensure_ascii=False)+'\n')
    with open(OUT/'v5_gaussian_crossover.csv','w',newline='') as f:
        keys=['lambda','H_numeric','H_over_H0','sigma_16_scaled_defect',
              'sigma_32_scaled_defect','sigma_64_scaled_defect',
              'sigma_128_scaled_defect']
        writer=csv.DictWriter(f,fieldnames=keys)
        writer.writeheader()
        for entry in ledger['crossover_numerical']:
            writer.writerow({k:entry[k] for k in keys})
    print('EXACT FINITE SPECTRAL IDENTITY PASS; QUADRATURE CROSSOVER PASS')
    return 0

if __name__=='__main__':
    raise SystemExit(main())
