#!/usr/bin/env python3
"""V13 finite integer audit, Gaussian shared-field exact binomial mixtures.

IMPORTANT: quadrature numbers are numerical consistency checks, not
verified interval arithmetic. Thermodynamic limit proof uses published
near-critical triangular site percolation theorem, not these numbers.
"""
import csv, json, math, sys
from fractions import Fraction
from pathlib import Path
from math import comb
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.special import expit
sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_extension_v12 import exact_counts
ROOT=Path(__file__).resolve().parent.parent
OUT=ROOT/'data'; OUT.mkdir(exist_ok=True)


def nodes(n):
    x,w=hermgauss(n)
    return x*np.sqrt(2), w/np.sqrt(np.pi)

X, WX = nodes(80)
H, WH = nodes(120)


def curve(counts,sigma,rho,mu=0.0):
    a=sigma*math.sqrt(rho); b=sigma*math.sqrt(1-rho)
    y=expit(-(mu+a*H[:,None]+b*X[None,:]))
    q=y@WX
    n=len(counts)-1
    g=np.zeros_like(q)
    for k,c in enumerate(counts):
        if c:
            g += c*q**k*(1-q)**(n-k)
    return g


def pivotal(counts):
    n=len(counts)-1
    return Fraction(sum(c*(2*k-n) for k,c in enumerate(counts)), 2**(n-1))


def run():
    sigma=1.0
    c_sigma=float(np.dot(WX, expit(-sigma*X)*expit(sigma*X)))
    expected={2:Fraction(3,2),3:Fraction(249,128),4:Fraction(2405,1024)}
    ledger=[]; curves=[]
    for L in (2,3,4):
        counts=exact_counts(L)
        assert pivotal(counts)==expected[L]
        # Exact integer reflection/duality and exact pivotal slope
        for k in range(len(counts)):
            assert counts[k]+counts[-1-k]==comb(L*L,k)
        assert sum(counts)==2**(L*L-1)
        rho_list=[0.0,1e-6,1e-5,1e-4,1e-3,0.0025,0.01,0.04,0.1,0.25,0.5,0.75,1.0]
        for rho in rho_list:
            g=curve(counts,sigma,rho)
            mean=float(np.dot(WH,g))
            var=float(np.dot(WH,(g-mean)**2))
            assert abs(mean-0.5)<2e-11, (L,rho,mean)
            assert -1e-13<=var<=0.25+1e-13
            assert np.max(np.abs(g+g[::-1]-1))<2e-11
            pr2=float(np.dot(WH,g*g))
            assert abs(pr2-(0.25+var))<2e-11
            for T in (2,3,5):
                probs=[comb(T,j)*float(np.dot(WH,g**j*(1-g)**(T-j))) for j in range(T+1)]
                assert abs(sum(probs)-1)<2e-10
                assert all(abs(probs[j]-probs[T-j])<2e-10 for j in range(T+1))
                meanT=sum(j*p for j,p in enumerate(probs))/T
                vart=sum(((j/T-0.5)**2)*p for j,p in enumerate(probs))
                exact_formula=0.25/T + (1-1/T)*var
                assert abs(meanT-0.5)<2e-10
                assert abs(vart-exact_formula)<2e-10
            if rho>0 and rho<=1e-4:
                local= (sigma*c_sigma*float(expected[L]))**2
                rel=abs(var/rho-local)/local
                assert rel<0.02, (L,rho,rel)
            row={'L':L,'rho':rho,'sigma':sigma,'mean_approx':mean,
                 'shared_cov_approx':var,'shot_disagreement_approx':0.5-2*var,
                 'russo_exact':str(expected[L]),
                 'response_coefficient_approx':(sigma*c_sigma*float(expected[L]))**2}
            curves.append(row)
        ledger.append({'L':L,'integer_states':2**(L*L),'exact_pivotal':str(expected[L]),
                       'success_count_coefficients':counts,
                       'duality':True,'two_shot_binomial_mixture':True,
                       'multishot_symmetry_and_variance':True})
    with (OUT/'v13_exact_certificates.json').open('w') as f:
        json.dump({'proven_by_finite_integer_enumeration':ledger,
                   'sigma':sigma,'c_sigma_numeric_quadrature':c_sigma,
                   'numerical_tests_not_interval_certified':len(curves)*3*2},f,indent=2)
    with (OUT/'v13_shared_field_covariance.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=curves[0].keys());w.writeheader();w.writerows(curves)
    print('V13 PASS: 66064 integer masks; exact Russo slopes; 39 quadrature configurations')
    print('V13 PASS: all T=2,3,5 binomial mixture symmetry/normalization/variance checks')
    print('c_sigma quadrature:',c_sigma)


if __name__=='__main__':run()
