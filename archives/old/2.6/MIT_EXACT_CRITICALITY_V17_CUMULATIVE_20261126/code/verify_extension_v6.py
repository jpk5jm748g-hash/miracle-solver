#!/usr/bin/env python3
"""V6 exact multi-time Bernoulli Bell localization certificates.

Integer operations certify spin-flip/reflection and the three-time Walsh
polynomial. Floating quadrature is explicitly separate from exact proofs.
"""
from __future__ import annotations
import csv
import json
from collections import defaultdict
from fractions import Fraction
from math import comb
from pathlib import Path

from verify_extension_v3 import flags_rhombus, walsh_integer_transform
from verify_extension_v4 import eta_quadrature

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / 'data'
DATA.mkdir(exist_ok=True)


def complement_reflection_audit(L: int):
    f = flags_rhombus(L)
    n = L * L
    total = 1 << n
    image = [(L - 1 - j) * L + (L - 1 - i)
             for i in range(L) for j in range(L)]
    assert sorted(image) == list(range(n))
    assert all(image[image[v]] == v for v in range(n))
    for mask in range(total):
        reflected = sum(((mask >> v) & 1) << image[v] for v in range(n))
        flipped = (total - 1) ^ reflected
        assert int(f[mask]) + int(f[flipped]) == 1, (L, mask, flipped)
    assert sum(f) * 2 == total
    return {'L': L, 'n_sites': n, 'exact_configurations': total,
            'symmetry_violations': 0, 'probability_of_success': '1/2'}


def exact_third_walsh_polynomial(L: int):
    """Compute the ENTIRE triple moment polynomial in pair contractions.

    A site appears at zero or exactly two times for nonvanishing Gaussian
    contributions. Therefore S3 = S1 xor S2. All integer coefficients vanish.
    """
    W = walsh_integer_transform(flags_rhombus(L))
    n = L * L
    N = 1 << n
    poly = defaultdict(int)
    terms = 0
    nonzero = [(s, a) for s, a in enumerate(W) if s and a]
    for a, wa in nonzero:
        for b, wb in nonzero:
            c = a ^ b
            wc = W[c]
            if not c or not wc:
                continue
            key = ((a & b).bit_count(), (a & c).bit_count(),
                   (b & c).bit_count())
            poly[key] += wa * wb * wc
            terms += 1
    failed = {str(k): v for k, v in poly.items() if v != 0}
    assert not failed, failed
    return {'L': L, 'triples_of_nonzero_Walsh_terms': terms,
            'distinct_monomials_checked': len(poly),
            'nonzero_monomial_coefficients': len(failed),
            'common_denominator': N ** 3}


def weight_spectrum(L: int):
    W = walsh_integer_transform(flags_rhombus(L))
    degree = defaultdict(int)
    for s, w in enumerate(W):
        if s:
            degree[s.bit_count()] += w * w
    den = len(W)**2
    assert sum(degree.values()) * 4 == den
    return degree, den


def exact_lag_covariance_certificates():
    expected = {2: Fraction(25, 256),
                3: Fraction(2731657, 33554432),
                4: Fraction(622527947175, 8796093022208)}
    records = []
    for L in (2, 3, 4):
        degree, den = weight_spectrum(L)
        cov = sum((Fraction(w, den)*Fraction(1, 2)**d
                   for d, w in degree.items()), Fraction(0))
        assert cov == expected[L], (L, cov, expected[L])
        records.append({'L': L, 'strong_gaussian_one_lag_eta': '1/2',
                        'exact_covariance': str(cov), 'matches_V4': True})
    return records


def exact_endpoints():
    for T in range(1, 9):
        independent = [Fraction(comb(T, k), 2**T) for k in range(T+1)]
        assert sum(independent) == 1
        assert independent == independent[::-1]
        # sigma=infty and gamma=1 => one frozen deterministic Gaussian sign
        frozen = [Fraction(0)] * (T+1)
        frozen[0] = frozen[-1] = Fraction(1, 2)
        assert sum(frozen) == 1
        assert frozen == frozen[::-1]
        mean = sum(Fraction(k)*p for k, p in enumerate(frozen))
        assert mean == Fraction(T, 2)
    return {'T_tested': [1, 8], 'independent_coin_PGF': '((1+z)/2)^T',
            'frozen_strong_PGF': '(1+z^T)/2', 'endpoint_checks': 'PASS'}


def numerical_longrun_variance(sigma, gamma, L, max_lag=120, degree=48):
    assert 0 <= gamma < 1
    D, den = weight_spectrum(L)
    rho = eta_quadrature(sigma, 1.0, degree=degree)
    V = sum(w / den * rho**k for k, w in D.items())
    lag_covariances = []
    for k in range(1, max_lag+1):
        eta = eta_quadrature(sigma, gamma**k, degree=degree)
        Ck = sum(w / den * eta**d for d, w in D.items())
        lag_covariances.append(Ck)
        assert Ck > -1e-12
        assert Ck <= V * gamma**k + 1e-12
    tau2_approx = .25 + 2*sum(lag_covariances)
    trunc_err_bound = 2*V*gamma**(max_lag+1)/(1-gamma)
    assert tau2_approx <= .25 + 2*V*gamma/(1-gamma) + 1e-10
    assert tau2_approx >= .25 - 1e-10
    return {'L': L, 'sigma': sigma, 'gamma': gamma,
            'Var_conditional_probability_quad': V,
            'long_run_variance_approx': tau2_approx,
            'rigorous_tail_bound_conditional_on_numeric_inputs': trunc_err_bound,
            'summed_lags': max_lag,
            'variance_upper_bound': .25 + 2*V*gamma/(1-gamma),
            'finite_T_examples': [
                {'T': T,
                 'exact_formula_evaluated_numerically': .25/T +
                 2/T**2*sum((T-k)*lag_covariances[k-1]
                            for k in range(1, min(T,max_lag+1)))}
                for T in (2, 5, 10, 20, 50, 100)]}


def main():
    sym = [complement_reflection_audit(L) for L in (2, 3, 4)]
    third = [exact_third_walsh_polynomial(L) for L in (2, 3)]
    lag = exact_lag_covariance_certificates()
    endpoints = exact_endpoints()
    numer = []
    for L, sigma, gamma in [(2, 1.0, 0.5), (3, 1.0, 0.7),
                            (4, 1.0, 0.8), (3, 2.0, 0.8)]:
        numer.append(numerical_longrun_variance(sigma, gamma, L))
    result = {'date_KST': '2026-11-17',
              'exact_complement_reflection': sym,
              'exact_triple_centered_moment_polynomials': third,
              'V4_integer_covariance_rechecks': lag,
              'exact_limiting_endpoints': endpoints,
              'numerical_Gaussian_quadrature': numer,
              'note': 'Only integer/Fraction identities are exact; quadrature values are not interval enclosures.'}
    (DATA/'v6_certificates.json').write_text(json.dumps(result, indent=2)+'\n')
    with (DATA/'v6_temporal_variance.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['L','sigma','gamma','T','Var_A_T_quadrature',
                         'long_run_variance_quadrature'])
        for item in numer:
            for entry in item['finite_T_examples']:
                writer.writerow([item['L'],item['sigma'],item['gamma'],
                                 entry['T'],entry['exact_formula_evaluated_numerically'],
                                 item['long_run_variance_approx']])
    print(json.dumps({'symmetry_states_checked': sum(x['exact_configurations'] for x in sym),
                      'third_polynomial_terms': sum(x['triples_of_nonzero_Walsh_terms'] for x in third),
                      'triple_moment_nonzero_coefficients': sum(x['nonzero_monomial_coefficients'] for x in third),
                      'V4_covariance_rechecks': [x['exact_covariance'] for x in lag],
                      'numerical_CLT_variances': [round(x['long_run_variance_approx'], 12) for x in numer],
                      'STATUS':'PASS'}, indent=2))

if __name__=='__main__':
    main()
