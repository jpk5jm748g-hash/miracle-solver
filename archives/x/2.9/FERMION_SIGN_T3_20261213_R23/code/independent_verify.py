#!/usr/bin/env python3
"""Independent matrix-Fock trace / Gauss-Hermite / HS DQMC cross checks.

Independence: the exact-diagonalization implementation does not reuse the
single-particle determinant/Grassmann trace identity. Finite Trotter M values
are tested against Fock traces on the full 4**N Hilbert space.
"""
from __future__ import annotations
from itertools import product
from pathlib import Path
import json
import numpy as np
from scipy.linalg import expm
from numpy.polynomial.hermite import hermgauss
from signfree_qmc import (ring_hopping, t3_hopping, field_matrix,
    field_logrelative_weight, one_slice_potential)

BASE = Path(__file__).resolve().parent.parent
OUT = BASE / 'results'
OUT.mkdir(parents=True, exist_ok=True)


def hop_matrix(p: int, q: int, modes: int) -> np.ndarray:
    """c_p^dagger c_q in canonical occupation-number basis."""
    d = 1 << modes
    a = np.zeros((d, d), dtype=complex)
    for s in range(d):
        if (s >> q) & 1 == 0:
            continue
        s1 = s & ~(1 << q)
        if (s1 >> p) & 1:
            continue
        sign_1 = (-1) ** ((s & ((1 << q) - 1)).bit_count())
        sign_2 = (-1) ** ((s1 & ((1 << p) - 1)).bit_count())
        a[s1 | (1 << p), s] = sign_1 * sign_2
    return a


def full_fock_hamiltonians(k_up: np.ndarray, U: np.ndarray):
    """Direct CAR construction, independent of the fermion determinant."""
    n = len(U)
    modes = 2 * n
    dim = 1 << modes
    K = np.zeros((dim, dim), dtype=complex)
    for sigma, kmat in enumerate((k_up, k_up.conj())):
        for i in range(n):
            for j in range(n):
                if abs(kmat[i, j]) > 1e-14:
                    K += kmat[i, j] * hop_matrix(i + sigma * n, j + sigma * n, modes)
    v = np.zeros(dim, dtype=float)
    for s in range(dim):
        for i, u in enumerate(U):
            niu = (s >> i) & 1
            nid = (s >> (i + n)) & 1
            v[s] -= u * (niu - 0.5) * (nid - 0.5)
    assert np.max(np.abs(K - K.conj().T)) < 1e-12
    return K, v


def exact_fock_Z(K: np.ndarray, v: np.ndarray, beta: float):
    values = np.linalg.eigvalsh(K + np.diag(v))
    return float(np.sum(np.exp(-beta * values)))


def trotter_fock_Z(K: np.ndarray, v: np.ndarray, beta: float, M: int):
    delta = beta / M
    T = expm(-delta * K) * np.exp(-delta * v)[None, :]
    return float(np.trace(np.linalg.matrix_power(T, M)).real)


def fixed_field_fock_trace(K: np.ndarray, U: np.ndarray, phi: np.ndarray, beta: float):
    """Fixed Gaussian fields, Fock-sector trace WITHOUT determinant reduction."""
    M, n = phi.shape
    d = len(K)
    n_states = np.array([[((s >> i) & 1) + ((s >> (i+n)) & 1)
                         for i in range(n)] for s in range(d)], dtype=float)
    lam = np.sqrt(beta / M * U)
    EK = expm(-beta / M * K)
    B = np.eye(d, dtype=complex)
    for l in range(M):
        z = (n_states - 1) @ (lam * phi[l])
        B = (EK * np.exp(z)[None, :]) @ B
    return float(np.exp(-beta * U.sum()/4) * np.trace(B).real)


def quadrature_Z(k_up: np.ndarray, U: np.ndarray,
                 beta: float, M: int, q: int):
    """Independent standard-normal tensor Gauss--Hermite quadrature.

    Appropriate for tiny systems; cost q**(N*M). Formula uses explicit
    det(I+Bup)det(I+Bdown), not the |det|**2 shorthand.
    """
    n = len(U)
    dim = n * M
    nodes, ww = hermgauss(q)
    nodes *= np.sqrt(2.0)
    ww /= np.sqrt(np.pi)
    grid = np.array(list(product(range(q), repeat=dim)), dtype=np.int16)
    points = nodes[grid].reshape(-1, M, n)
    w = np.prod(ww[grid], axis=1)
    eKp = expm(-beta / M * k_up)
    eKm = expm(-beta / M * k_up.conj())
    lam = np.sqrt(beta / M * U)
    Bs = []
    for eK in (eKp, eKm):
        B = np.broadcast_to(np.eye(n, dtype=complex), (len(points), n, n)).copy()
        for l in range(M):
            diag = np.exp(lam[None, :] * points[:, l, :])
            B = np.matmul(eK[None, :, :], diag[:, :, None] * B)
        Bs.append(B)
    dp = np.linalg.det(np.eye(n) + Bs[0])
    dm = np.linalg.det(np.eye(n) + Bs[1])
    integrand = np.exp(-beta * U.sum()/4 - (points * lam[None,None,:]).sum(axis=(1,2))) * dp * dm
    return float(np.sum(w * integrand).real), float(np.max(abs(integrand.imag))), int(len(points))


def one_slice_exact_subset_mixture(k_up: np.ndarray, U: np.ndarray, beta: float):
    """Exact 4**N-term positive subset expansion for M=1, no quadrature."""
    n = len(U)
    E = expm(-beta * k_up)
    terms = []
    for mask in range(1 << n):
        subset = [i for i in range(n) if ((mask >> i) & 1)]
        minor = float(np.linalg.det(E[np.ix_(subset, subset)]).real)
        assert minor > 0
        terms.append(minor)
    total = 0.0
    for a in range(1 << n):
        pa = np.array([(a >> i) & 1 for i in range(n)], dtype=int)
        for b in range(1 << n):
            pb = np.array([(b >> i) & 1 for i in range(n)], dtype=int)
            total += terms[a] * terms[b] * np.exp(
                beta * np.sum(U * (pa + pb - 1)**2)/2)
    return float(np.exp(-beta*sum(U)/4)*total)


def main():
    h = ring_hopping(n=3, t=0.8, theta=0.37, mobius_twist=True, mu=0.15)
    U = np.array([1.6, 1.2, 1.8])
    beta = 0.65
    KF, v = full_fock_hamiltonians(h, U)
    exact = exact_fock_Z(KF, v, beta)
    z_mixture = one_slice_exact_subset_mixture(h, U, beta)
    samples = {}
    for M in (1, 2, 4, 8, 16):
        z = trotter_fock_Z(KF, v, beta, M)
        samples[f'M{M}'] = {'Z_M_Fock': z, 'rel_Trotter_error': (z-exact)/exact}
    fixed_checks = []
    rng = np.random.default_rng(20261109)
    for M in (1, 2, 3):
        phi = rng.normal(size=(M, len(U)))
        Bp = field_matrix(h, beta, U, phi)
        Bm = field_matrix(h.conj(), beta, U, phi)
        dp = np.linalg.det(np.eye(len(U)) + Bp)
        dm = np.linalg.det(np.eye(len(U)) + Bm)
        rhs = np.exp(-beta*U.sum()/4 - np.sum(phi*np.sqrt(beta/M*U))) * dp * dm
        fock = fixed_field_fock_trace(KF, U, phi, beta)
        fixed_checks.append({'M': M, 'fock_trace': fock,
                             'determinant_integrand': float(rhs.real),
                             'abs_diff': float(abs(rhs.real-fock)),
                             'imag_part': float(abs(rhs.imag)),
                             'partner_conj_error': float(abs(dm - dp.conj()))})
    quad = {}
    for M, q in ((1, 8), (2, 6)):
        Zq, imag, nodes = quadrature_Z(h, U, beta, M, q)
        zref = samples[f'M{M}']['Z_M_Fock']
        quad[f'M{M}_q{q}'] = {'Z_quadrature': Zq, 'Z_Fock': zref,
             'relative_error': (Zq-zref)/zref, 'max_integrand_imag': imag,
             'quadrature_points': nodes}
    dims = (3, 3, 3)
    ht = t3_hopping(dims=dims)
    ut = np.full(ht.shape[0], 1.2)
    phase_tests = []
    for M in (1, 3, 5):
        phi = rng.normal(size=(M, len(ut)))
        bplus = field_matrix(ht, 0.65, ut, phi)
        bminus = field_matrix(ht.conj(), 0.65, ut, phi)
        dp = np.linalg.det(np.eye(len(ut)) + bplus)
        dm = np.linalg.det(np.eye(len(ut)) + bminus)
        phase_tests.append({'M': M, 'absolute_pair_error': float(abs(dm-dp.conj()) / abs(dp)),
                            'absolute_imag_pair_weight': float(abs((dp*dm).imag)),
                            'positive_pair_weight': float((dp*dm).real)})
    # Gauge transformation: diagonal phases commute with the onsite HS vertices.
    phi = rng.normal(size=(3, len(U)))
    gamma = rng.uniform(-np.pi, np.pi, size=len(U))
    gauge = np.diag(np.exp(1j * gamma))
    h_g = gauge @ h @ gauge.conj().T
    bg = field_matrix(h_g, beta, U, phi)
    b0 = field_matrix(h, beta, U, phi)
    gauge_rel = float(abs(np.linalg.det(np.eye(len(U)) + bg)-
                          np.linalg.det(np.eye(len(U)) + b0)) /
                      abs(np.linalg.det(np.eye(len(U)) + b0)))
    # 1-slice globally strongly log-concave, with dimensional-independent curvature.
    bbeta = 0.65
    Ustrong = np.full(ht.shape[0], 0.8)
    curv_min = []
    curv_max = []
    cov_max = []
    for i in range(4):
        _, grad, H, C = one_slice_potential(ht, bbeta, Ustrong, rng.normal(size=len(ut)))
        curv_min.append(float(np.linalg.eigvalsh(H)[0]))
        curv_max.append(float(np.linalg.eigvalsh(H)[-1]))
        cov_max.append(float(np.linalg.eigvalsh(C)[-1]))
    # Expected gauge Wilson loop around the core: q_x exp(i theta_x).
    link_wilson = np.prod([-h[j,(j+1)%3]/0.8 for j in range(3)])
    expect_wilson = -np.exp(1j*0.37)
    result = {'parameters': {'N_ring': 3, 'beta': beta, 'U': U.tolist(), 'theta': 0.37,
                'mu': 0.15, 't': 0.8, 'mobius_Z2': -1},
       'Z_exact': exact, 'one_slice_exact_subset_mixture': {
         'Z_M1_subset': z_mixture, 'difference_from_Fock': z_mixture-samples['M1']['Z_M_Fock']},
       'fock_Trotter': samples, 'fixed_fields': fixed_checks,
       'gauss_hermite': quad, 'T3_27_site_tests': phase_tests,
       'gauge_relative_error': gauge_rel,
       'wilson_ring': {'real': float(link_wilson.real), 'imag': float(link_wilson.imag),
          'target_real': float(expect_wilson.real), 'target_imag': float(expect_wilson.imag),
          'absolute_error': float(abs(link_wilson-expect_wilson))},
       'one_slice_convexity_T3': {'beta_U_max': bbeta*Ustrong.max(),
          'theoretical_min_eigenvalue': 1-bbeta*Ustrong.max(),
          'computed_min_eigenvalue': min(curv_min),
          'computed_max_eigenvalue': max(curv_max),
          'computed_max_covariance_eigenvalue': max(cov_max)}}
    (OUT / 'independent_verification.json').write_text(json.dumps(result, indent=2), encoding='utf-8')
    print(json.dumps(result, indent=2))
    # Assertions: genuine independent traces and strong-geometry tests.
    assert abs(z_mixture - samples['M1']['Z_M_Fock']) < 1e-9
    assert all(x['abs_diff'] < 2e-9 and x['partner_conj_error'] < 1e-9 for x in fixed_checks)
    assert all(abs(x['relative_error']) < 3e-7 for x in quad.values())
    assert all(x['absolute_pair_error'] < 1e-9 and x['positive_pair_weight'] >=0 for x in phase_tests)
    assert gauge_rel < 1e-10
    assert abs(link_wilson-expect_wilson) < 1e-12
    assert min(curv_min) >= 1-bbeta*Ustrong.max() - 1e-10
    assert max(curv_max) <= 1+1e-10
    assert max(cov_max) <= 0.5+1e-10
    print('\nALL INDEPENDENT VERIFICATION ASSERTIONS PASSED')


if __name__ == '__main__':
    main()
