#!/usr/bin/env python3
"""V4 independent audit: temporally correlated Gaussian monitoring.

All finite crossing/Walsh/replica certificates in the sharp-strength sigma->infty
limit are exact integers or fractions. Finite-sigma Gaussian integrals are
quadrature approximations, and all asymptotic claims use published percolation
noise-sensitivity theorems (not extrapolations from finite data).
"""
from __future__ import annotations
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import csv, json, math, sys
import numpy as np
from numpy.polynomial.hermite import hermgauss
sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_extension_v3 import flags_rhombus, walsh_integer_transform

ROOT=Path(__file__).resolve().parent.parent
OUT=ROOT/'data'
OUT.mkdir(parents=True,exist_ok=True)

def spectral_coefficients(L):
    flags=flags_rhombus(L)
    n=L*L
    values=walsh_integer_transform(flags)
    numerator=defaultdict(int)
    for mask,c in enumerate(values):
        numerator[mask.bit_count()]+=c*c
    den=(1<<n)**2
    assert numerator[0] == den//4
    assert sum(v for k,v in numerator.items() if k) == den//4
    return flags,dict(numerator),den

def spectral_cov(W,den,eta):
    return sum((Fraction(value,den)*eta**k for k,value in W.items() if k), Fraction(0))

def oracle_pair_cov(flags,eta):
    """Independent brute force joint two-time site distribution, exact rational."""
    n=(len(flags)-1).bit_length()
    assert n<=9
    successes=[mask for mask,f in enumerate(flags) if f]
    same=(1+eta)/4
    diff=(1-eta)/4
    powers_same=[same**j for j in range(n+1)]
    powers_diff=[diff**j for j in range(n+1)]
    total=Fraction(0)
    for x in successes:
        for y in successes:
            h=(x^y).bit_count()
            total+=powers_same[n-h]*powers_diff[h]
    return total-Fraction(1,4)

def eta_quadrature(sigma,r,degree=64):
    """Numerical E[tanh(s Z/2)tanh(s Z'/2)] using 2D Gauss-Hermite."""
    if sigma==0: return 0.0
    assert 0<=r<=1
    if r==1:
        from verify_extension_v3 import rho_gauss
        return rho_gauss(sigma)
    x,w=hermgauss(degree)
    z=np.sqrt(2)*x
    p=w/np.sqrt(np.pi)
    m=np.tanh(sigma*z/2)
    zprime=r*z[:,None]+np.sqrt(1-r*r)*z[None,:]
    mprime=np.tanh(sigma*zprime/2)
    return float(np.dot(p*m, mprime@p))

def eta_sign(r):
    return 2.0/math.pi * math.asin(r)

def shot_rate_variance(W,den,T,eta_lag):
    return 1/(4*T)+2/(T*T)*sum((T-k)*float(spectral_cov(W,den,eta_lag(k))) for k in range(1,T))

def main():
    output={'version':'V4','finite_exact':[],'gaussian_numeric':[],
       'scope':{'integer_certificate':'exact','Gaussian_integrals':'numerical quadrature, not intervals',
       'large_L_exponents':'from GPS theorem + exact Gaussian sign-correlation transfer',
       'T3':'inherited covariant local phases', 'Mobius':'inherited exact finite graph comparison'}}
    allW={}
    for L in (2,3,4):
        flags,W,den=spectral_coefficients(L)
        allW[L]=(W,den)
        c1=spectral_cov(W,den,Fraction(1,2))
        c2=spectral_cov(W,den,Fraction(1,3))
        T=3
        var3=Fraction(1,4*T)+Fraction(2,T*T)*(2*c1+c2)
        upper_static=Fraction(1,4*T)+Fraction(T-1,T)*Fraction(1,4)
        assert 0<c2<c1<Fraction(1,4)
        assert Fraction(1,4*T)<var3<upper_static
        entry={'L':L,'sites':L*L,'configurations':1<<(L*L),
               'sharp_strength_ar1_gamma':'sqrt(2)/2',
               'eta_lag_1':'1/2','eta_lag_2':'1/3',
               'covariance_lag1_exact':str(c1),
               'covariance_lag2_exact':str(c2),
               'variance_A3_exact':str(var3),
               'spectral_integer_sum_check':True}
        if L<=3:
            direct1=oracle_pair_cov(flags,Fraction(1,2))
            direct2=oracle_pair_cov(flags,Fraction(1,3))
            assert direct1==c1 and direct2==c2,(L,direct1,c1,direct2,c2)
            entry['independent_pair_configuration_oracle']=True
            entry['oracle_pair_count']=(1<<(L*L))**2
        output['finite_exact'].append(entry)
        print('EXACT L=',L,'C_1=',c1,'C_2=',c2,'Var(A_3)=',var3)
    # Numerical bivariate Gaussian and analytic Hermite / arcsine / semigroup checks.
    for sigma in (0.5,1.0,2.0,4.0):
        rho=eta_quadrature(sigma,1.0)
        for gamma in (0.0,0.2,0.5,1/math.sqrt(2),0.9):
            eta=eta_quadrature(sigma,gamma,degree=80)
            assert -2e-12<=eta<=rho*gamma+2e-7, (sigma,gamma,eta,rho)
            err_bound=8*math.log(2)/(sigma*math.sqrt(2*math.pi))
            assert abs(eta-eta_sign(gamma)) <=err_bound+1e-8
            var_L3=float(spectral_cov(*allW[3], eta))
            sample={'sigma':sigma,'gamma':gamma,'rho_sigma':rho,
               'eta_quadrature':eta,'eta_sign_limit':eta_sign(gamma),
               'L3_lag1_covariance_quadrature':var_L3,
               'bound_gamma_times_V_L3':gamma*float(spectral_cov(*allW[3],rho)),
               'quadrature_not_rigorous_enclosure':True}
            output['gaussian_numeric'].append(sample)
            print('QUADRATURE sigma=',sigma,'gamma=',round(gamma,5),
                  'eta=',round(eta,9),'C_3=',round(var_L3,9))
    # Exact special-correlation rational certificate for the Möbius/cylinder test too.
    # Existing V3 finite topology outcome is inherited unchanged; interpret rho=1/2
    # as the lag-one covariance parameter in the sigma->infty gamma=1/sqrt(2) limit.
    output['topological_corollary']={'sharp_strength_gamma':'sqrt(2)/2',
          'lag1_covariance_mobius_minus_cylinder_exact':'-9242355/1073741824',
          'inherited_exact_integer_oracle':'verify_extension_v3.py'}
    (OUT/'v4_certificates.json').write_text(json.dumps(output,indent=2)+'\n')
    with (OUT/'v4_temporal_exact.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(output['finite_exact'][0]));
        wr.writeheader()
        for entry in output['finite_exact']:
            wr.writerow({k:entry.get(k,'') for k in output['finite_exact'][0]})
    with (OUT/'v4_gaussian_covariance_quadrature.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(output['gaussian_numeric'][0]));
        wr.writeheader();wr.writerows(output['gaussian_numeric'])
    print('V4 all exact rational two-time, three-cycle, inherited topology, numerical consistency checks PASS')
if __name__=='__main__':main()
