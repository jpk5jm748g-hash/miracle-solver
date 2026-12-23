#!/usr/bin/env python3
"""V7 exact transfer-operator identities and labelled Galerkin numerics.

Mathematical completeness comes from the separate manuscript proof.
Only finite configuration tests use exact integers/Fractions. Hermite projections
are numerical approximations with convergence comparisons, not certifications.
"""
from pathlib import Path
import csv, json, math, sys
from fractions import Fraction
from functools import reduce
import numpy as np
from numpy.polynomial.hermite import hermgauss
from numpy.polynomial.hermite_e import hermeval
from scipy.linalg import eigvalsh
from scipy.optimize import minimize_scalar
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_extension_v3 import flags_rhombus, walsh_integer_transform
from verify_extension_v4 import eta_quadrature


def exact_bernoulli_endpoints():
    from math import comb
    for T in range(1,11):
        independent=[Fraction(comb(T,k),2**T) for k in range(T+1)]
        frozen=[Fraction(int(k in (0,T)), 2) for k in range(T+1)] if T>1 else [Fraction(1,2),Fraction(1,2)]
        assert independent==list(reversed(independent))
        assert sum(independent)==sum(frozen)==1
        assert sum(Fraction(k)*p for k,p in enumerate(independent))==Fraction(T,2)
        assert sum(Fraction(k)*p for k,p in enumerate(frozen))==Fraction(T,2)
    return 'PASS (T=1,...,10)'


def gauss_hermite_J(sigma, d=5, quad=100):
    x,w=hermgauss(quad)
    zz=np.sqrt(2)*x
    ww=w/np.sqrt(np.pi)
    H=np.empty((d,len(x)))
    for j in range(d):
        coeff=np.zeros(j+1);coeff[-1]=1
        H[j]=hermeval(zz,coeff)/math.sqrt(math.factorial(j))
    m=-np.tanh(.5*sigma*zz)
    J=(H*(ww*m))@H.T
    return .5*(J+J.T)


def tensor4(oplist):
    return reduce(np.kron, oplist)


def make_projected_Q(L,d,sigma):
    n=L*L
    assert L==2,'Only compact L=2 Galerkin used; larger finite checks in V1--V6'
    f=flags_rhombus(L)
    W=walsh_integer_transform(f)
    J=gauss_hermite_J(sigma,d)
    I=np.eye(d)
    dim=d**n
    Q=.5*np.eye(dim)
    for S,w in enumerate(W):
        if S==0 or w==0:continue
        Q+=(w/len(W))*tensor4([J if (S>>v)&1 else I for v in range(n)])
    Q=.5*(Q+Q.T)
    ev=np.linalg.eigvalsh(Q)
    if ev[0]<-1e-7 or ev[-1]>1+1e-7:
        raise AssertionError(('Q compression positivity',d,ev[0],ev[-1]))
    return Q


def projected_K(theta,Q,d,gamma):
    n=4
    lambdas=np.array([gamma**sum(inds) for inds in np.ndindex(*([d]*n))])
    # P^(1/2) M_theta P^(1/2) shares nonzero eigenvalues with
    # M_theta^(1/2) P M_theta^(1/2). For gamma=0 it is rank one.
    diag=np.sqrt(lambdas)
    e=math.exp(theta)
    A=np.diag(lambdas)+(e-1)*((diag[:,None]*Q)*diag[None,:])
    l=eigvalsh(A,subset_by_index=[A.shape[0]-1,A.shape[0]-1],check_finite=False)[0]
    assert l>0
    return math.log(l)


def spectral_study():
    sigma=1.0;gamma=.5; L=2
    rows=[]; variance_checks=[]
    flags=flags_rhombus(L)
    W=walsh_integer_transform(flags)
    weights={k:sum(w*w for s,w in enumerate(W) if s and s.bit_count()==k)/len(W)**2
             for k in range(1,5)}
    tau2=.25
    for lag in range(1,85):
        eta=eta_quadrature(sigma,gamma**lag,degree=48)
        tau2+=2*sum(weights[k]*(eta**k) for k in weights)
    for d in (2,3,4):
        Q=make_projected_Q(L,d,sigma)
        for theta in (-1.2,-.8,-.4,0,.4,.8,1.2):
            K=projected_K(theta,Q,d,gamma)
            Km=projected_K(-theta,Q,d,gamma)
            assert abs(K-(theta+Km))<2e-8,(d,theta,K,theta+Km)
            rows.append({'Hermite_modes_per_site':d,'sigma':sigma,'gamma':gamma,
                         'theta':theta,'K_projected':K,
                         'K_independent':math.log((1+math.exp(theta))/2),
                         'spinflip_residual':K-theta-Km,
                         'numerical_not_rigorous':True})
        eps=.004
        K0=projected_K(0,Q,d,gamma)
        Kplus=projected_K(eps,Q,d,gamma)
        Kminus=projected_K(-eps,Q,d,gamma)
        slope=(Kplus-Kminus)/(2*eps)
        curvature=(Kplus-2*K0+Kminus)/eps**2
        assert abs(slope-.5)<5e-5,(d,slope)
        variance_checks.append({'modes':d,'slope_fd_approx':slope,
                                'curvature_fd_approx':curvature,
                                'covariance_series_quadrature_approx':tau2,
                                'difference':curvature-tau2})
    assert abs(variance_checks[-1]['difference'])<2e-3,variance_checks
    return rows,variance_checks


def concentration_bound(n,sigma,gamma,T,epsilon):
    coin=2*math.exp(-T*epsilon**2/2)
    env=0 if sigma==0 else 2*math.exp(-2*T*epsilon**2*(1-gamma)/(n*sigma**2*(1+gamma)))
    return min(1,coin+env)


def main():
    (ROOT/'data').mkdir(exist_ok=True)
    row,variances=spectral_study()
    with (ROOT/'data'/'v7_spectral_galerkin.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=row[0].keys());wr.writeheader();wr.writerows(row)
    result={
      'exact_endpoints':exact_bernoulli_endpoints(),
      'exact_operator_identity':'Feynman--Kac transfer product; analytic proof in manuscript',
      'finite_configuration_flip':'V6 exhaustive all 66064 masks reused, not independently claimed here',
      'Galerkin_L2':{'modes_2_3_4_curvature':variances,
                     'warning':'Hermite Galerkin eigenvalues and Gaussian quadratures are approximations, not certified intervals'},
      'nonasymptotic_gaussian_concentration_bound_example':{
        'L':2,'n':4,'sigma':1.0,'gamma':.5,'T':10000,'epsilon':.1,
        'two_term_upper_bound':concentration_bound(4,1.,.5,10000,.1)},
      'status':'PASS'
    }
    (ROOT/'data'/'v7_certificates.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
