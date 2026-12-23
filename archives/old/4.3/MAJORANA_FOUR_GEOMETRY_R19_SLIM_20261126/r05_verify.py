#!/usr/bin/env python3
"""R05 exact Pfaffian--Lyapunov--finite-ring parity bridge.

All theorems are proved in manuscript.tex. Symbolic computations test finite
algebra; floating point spectral/statistical experiments do not prove theorems.
"""
import json
import math
from pathlib import Path
from functools import lru_cache

import numpy as np
import sympy as sp
from scipy.special import gamma
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent


def block_m(mu, t, s):
    """Real oriented a--b Majorana coupling, L >= 3."""
    L = len(mu)
    assert L >= 3 and len(t) == L
    B = np.diag(-np.asarray(mu, dtype=float))
    for k in range(L - 1):
        B[k + 1, k] = 2 * t[k]
    B[0, L - 1] = 2 * t[-1] * s
    return B


def majorana_A(mu, t, s):
    B = block_m(mu, t, s)
    Z = np.zeros_like(B)
    return np.block([[Z, B], [-B.T, Z]])


def pfaffian_recursive(M):
    M = sp.Matrix(M)
    n = M.rows
    assert n % 2 == 0
    @lru_cache(None)
    def rec(indices):
        if not indices:
            return sp.Integer(1)
        i = indices[0]
        result = 0
        for pos in range(1, len(indices)):
            j = indices[pos]
            result += (-1)**(pos+1)*M[i,j]*rec(indices[1:pos] + indices[pos+1:])
        return sp.expand(result)
    return rec(tuple(range(n)))


def exact_symbolic_tests():
    z = sp.Symbol('s')
    fixtures = [
        ([sp.Integer(1), sp.Rational(4,3), sp.Integer(-2)], [sp.Rational(3,4),sp.Rational(5,4),sp.Rational(6,5)]),
        ([sp.Rational(2,3), -sp.Integer(3), sp.Integer(1), sp.Rational(1,2)], [sp.Rational(3,4),sp.Rational(5,4),sp.Rational(6,5),sp.Rational(4,5)]),
        ([sp.Integer(0), sp.Integer(1), sp.Integer(-2),sp.Integer(3),sp.Rational(1,4)],[sp.Rational(3,4),sp.Rational(5,4),sp.Rational(6,5),sp.Rational(4,5),sp.Rational(7,8)]),
    ]
    tests = []
    for mu, t in fixtures:
        L = len(mu)
        B = sp.diag(*[-v for v in mu])
        for k in range(L-1):
            B[k+1,k] = 2*t[k]
        B[0,L-1] = z*2*t[-1]
        P = sp.prod(mu)
        T = sp.prod(2*v for v in t)
        exact_d = (-1)**L*(P-z*T)
        assert sp.simplify(B.det() - exact_d) == 0
        A = sp.zeros(2*L)
        for i in range(L):
            for j in range(L):
                A[i,L+j] = B[i,j]
                A[L+j,i] = -B[i,j]
        pf = pfaffian_recursive(A)
        expect = (-1)**(L*(L-1)//2+L)*(P-z*T)
        assert sp.simplify(pf - expect) == 0
        tests.append({'L':L, 'pfaffian':str(sp.factor(pf)), 'status':'PASS'})
    # Multiple additional exact determinant checks through L=8
    for L in range(3,9):
        mu = [sp.Rational(((-1)**k)*(2*k+1),k+2) for k in range(L)]
        t = [sp.Rational(2*k+3,k+4) for k in range(L)]
        B=sp.diag(*[-v for v in mu])
        for k in range(L-1): B[k+1,k]=2*t[k]
        B[0,L-1]=z*2*t[-1]
        assert sp.simplify(B.det()-(-1)**L*(sp.prod(mu)-z*sp.prod(2*v for v in t))) == 0
    return tests


def spectral_checks():
    mu = np.array([1.6,1.9,1.5,1.8,1.4,1.7,1.9,1.6])
    t = np.ones(mu.size)
    P = float(np.prod(mu))
    T = float(np.prod(2*t))
    sstar = P/T
    assert 0 < sstar < 1
    A = majorana_A(mu, t, sstar)
    eig = np.linalg.eigvalsh(1j*A)
    zero_count = np.count_nonzero(np.abs(eig)<1e-10)
    assert zero_count == 2
    assert np.max(np.abs(eig+eig[::-1])) < 1e-11
    assert np.linalg.matrix_rank(block_m(mu,t,sstar), tol=1e-9) == len(mu)-1
    for s in [-1.0, 0.0, +1.0]:
        exact_det = (-1)**len(mu)*(P-s*T)
        assert np.allclose(np.linalg.det(block_m(mu,t,s)), exact_det, rtol=2e-12, atol=1e-12)
    return mu, t, sstar, {'L':len(mu), 'P':P,'T':T,'s_zero_exact_product':sstar,'zero_eigenvalues':int(zero_count),'second_singular_value_at_zero':float(np.sort(np.abs(eig))[2])}


def gaussian_certificate():
    # sigma=2t, so moment M_{1/2}= E|Z|^{1/2}=2^(1/4)*Gamma(3/4)/sqrt(pi).
    q = 2**.25 * float(gamma(.75))/math.sqrt(math.pi)
    assert 0<q<1
    entries=[]
    for L in [16,32,64,128]:
        fail_upper = q**L
        entries.append({'L':L,'failure_probability_upper':fail_upper,'parity_switch_probability_lower':1-fail_upper})
    # Critical sigma where E log |sigma Z/(2t)| =0.
    euler_gamma = float(np.euler_gamma)
    sigma_c_over_t = 2*math.sqrt(2)*math.exp(euler_gamma/2)
    # Monte Carlo only a sanity check of the limiting 1/2 parity-switch frequency.
    rng = np.random.default_rng(20261116)
    N=30000
    L=64
    # vectorize; extremely unlikely exact zero, regularize none (Gaussian a.s. nonzero)
    z = rng.standard_normal((N,L))
    mean_logs=np.mean(np.log(np.abs(z)),axis=1)
    frac_critical=float(np.mean(mean_logs + math.log(sigma_c_over_t/2) <0))
    frac_sigma2=float(np.mean(mean_logs<0))
    assert abs(frac_critical-0.5)<0.075
    assert frac_sigma2>0.995
    return q, sigma_c_over_t, entries, {'draws':N,'L':L,'critical_switch_fraction':frac_critical,'sigma_2t_switch_fraction':frac_sigma2}


def plot_figures(mu,t,sstar,q):
    s_vals=np.linspace(-1,1,401)
    energies=[]
    for s in s_vals:
        H=1j*majorana_A(mu,t,s)
        energies.append(float(np.min(np.abs(np.linalg.eigvalsh(H)))))
    plt.figure(figsize=(7.6,3.45))
    plt.plot(s_vals, energies,label='Smallest |BdG eigenenergy|')
    plt.axvline(sstar,linestyle='--',label='Exact Pfaffian crossing')
    plt.xlabel('Signed seam coupling s')
    plt.ylabel('Energy (units of t)')
    plt.legend(frameon=False,fontsize=9)
    plt.grid(alpha=0.2)
    plt.tight_layout()
    plt.savefig(ROOT/'figures'/'r05_exact_seam_crossing.pdf',bbox_inches='tight')
    plt.close()
    lengths=np.arange(1,129)
    plt.figure(figsize=(7.3,3.35))
    plt.semilogy(lengths,q**lengths,label='Exact Chernoff failure bound, sigma=2t')
    plt.xlabel('Ring length L')
    plt.ylabel('Upper bound on absence of parity switch')
    plt.grid(alpha=0.25)
    plt.legend(frameon=False,fontsize=9)
    plt.tight_layout()
    plt.savefig(ROOT/'figures'/'r05_gaussian_parity_bound.pdf',bbox_inches='tight')
    plt.close()


def main():
    tests=exact_symbolic_tests()
    mu,t,sstar,spinfo=spectral_checks()
    q,sigma_c,entries,mc=gaussian_certificate()
    plot_figures(mu,t,sstar,q)
    result={
      'theorem':'Exact Pfaffian of inhomogeneous t_j=Delta_j Majorana ring',
      'symbolic_tests':tests,
      'independent_determinant_lengths':[3,4,5,6,7,8],
      'finite_seam_example':spinfo,
      'Gaussian_sigma_2t_Mhalf':q,
      'Gaussian_sigma_c_over_t':sigma_c,
      'Gaussian_Chernoff_certificates':entries,
      'Monte_Carlo_sanity_only':mc,
      'status':'PASS',
    }
    (ROOT/'r05_verification_results.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps(result,indent=2,ensure_ascii=False))

if __name__=='__main__':
    main()
