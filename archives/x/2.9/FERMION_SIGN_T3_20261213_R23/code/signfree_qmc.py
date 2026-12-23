#!/usr/bin/env python3
"""Positive-weight Gaussian auxiliary-field determinantal QMC.

This is a finite-M Lie-Trotter representation of a spin-conjugate attractive
Hubbard Hamiltonian, not a universal sign-problem solver. All site-dependent
on-site attractions U_i are nonnegative. Requires NumPy and SciPy.
"""
from __future__ import annotations
import argparse
import json
from typing import Iterable
import numpy as np
from scipy.linalg import expm


def ring_hopping(n: int = 3, t: float = 0.8, theta: float = 0.4,
                 mobius_twist: bool = True, mu: float = 0.15) -> np.ndarray:
    """A ring with Wilson holonomy (-1)^mobius_twist * exp(1j*theta)."""
    if n < 3:
        raise ValueError('Ring length must be at least three.')
    h = -float(mu) * np.eye(n, dtype=np.complex128)
    for i in range(n):
        j = (i + 1) % n
        phase = 1.0 if j else np.exp(1j * theta) * (-1 if mobius_twist else 1)
        h[i, j] += -float(t) * phase
        h[j, i] += -float(t) * np.conj(phase)
    assert np.max(np.abs(h - h.conj().T)) < 1e-12
    return h


def t3_hopping(dims: tuple[int, int, int] = (3, 3, 3),
               hopping: tuple[float, float, float] = (0.8, 0.7, 0.6),
               theta: tuple[float, float, float] = (0.3, -0.2, 0.42),
               twist: tuple[bool, bool, bool] = (True, False, True),
               mu: float = 0.11) -> np.ndarray:
    """Cubic T^3, flat U(1) phases, and Z2 flat link cocycle seams."""
    if len(dims) != 3 or any(x < 3 for x in dims):
        raise ValueError('T3 side lengths must be >= 3.')
    n = int(np.prod(dims))
    h = -mu * np.eye(n, dtype=complex)
    for x in np.ndindex(dims):
        i = np.ravel_multi_index(x, dims)
        for a in range(3):
            y = list(x)
            y[a] = (y[a] + 1) % dims[a]
            j = np.ravel_multi_index(tuple(y), dims)
            seam = (x[a] == dims[a] - 1)
            phase = np.exp(1j * theta[a]) * (-1 if twist[a] else 1) if seam else 1.0
            z = -float(hopping[a]) * phase
            h[i, j] += z
            h[j, i] += np.conj(z)
    assert np.max(np.abs(h - h.conj().T)) < 1e-12
    return h


def field_matrix(h: np.ndarray, beta: float, U: np.ndarray,
                 phi: np.ndarray) -> np.ndarray:
    """B_M ... B_1, with B_l=exp(-dt h) exp(diag(lambda_i phi_li))."""
    U = np.asarray(U, dtype=float)
    phi = np.asarray(phi, dtype=float)
    M, n = phi.shape
    if h.shape != (n, n) or U.shape != (n,):
        raise ValueError('dimension mismatch')
    if np.any(U < 0) or beta < 0:
        raise ValueError('Require beta and U_i >= 0')
    dt = beta / M
    lam = np.sqrt(dt * U)
    eK = expm(-dt * h)
    B = np.eye(n, dtype=complex)
    for l in range(M):
        B = eK @ (np.exp(lam * phi[l])[:, None] * B)
    return B


def field_logrelative_weight(h: np.ndarray, beta: float, U: np.ndarray,
                             phi: np.ndarray) -> float:
    """log W - log standard-normal probability density.

    Multiplying by product N(0,1) gives the positive HS measure density.
    """
    U = np.asarray(U, dtype=float)
    phi = np.asarray(phi, dtype=float)
    M, n = phi.shape
    lam = np.sqrt(beta / M * U)
    B = field_matrix(h, beta, U, phi)
    phase, logabsdet = np.linalg.slogdet(np.eye(n) + B)
    if abs(phase) == 0:
        return float('-inf')
    return float(-beta * U.sum() / 4 - (phi * lam[None, :]).sum()
                 + 2 * logabsdet)


def log_target(h: np.ndarray, beta: float, U: np.ndarray,
               phi: np.ndarray) -> float:
    """Log of unnormalized nonnegative HS density w.r.t. Lebesgue."""
    return float(field_logrelative_weight(h, beta, U, phi) - 0.5 * np.sum(phi ** 2))


def density_at_time_boundary(h: np.ndarray, beta: float, U: np.ndarray,
                             phi: np.ndarray) -> float:
    """Configuration's real total-fermion-density estimator per site."""
    B = field_matrix(h, beta, U, phi)
    n = len(h)
    green = np.linalg.solve(np.eye(n) + B, np.eye(n))
    return float(2 * (n - np.trace(green).real) / n)


def metropolis(h: np.ndarray, beta: float, U: np.ndarray,
               M: int, seed: int = 20261109, warmup: int = 1000,
               draws: int = 2000, thin: int = 3, step: float = 0.65) -> dict:
    """A reproducible local Metropolis DQMC chain; no mixing-time claim."""
    rng = np.random.default_rng(seed)
    n = h.shape[0]
    phi = np.zeros((M, n), dtype=float)
    logw = log_target(h, beta, U, phi)
    accepts = 0
    attempts = 0
    densities = []
    for sweep in range(warmup + draws * thin):
        for _ in range(M * n):
            l = int(rng.integers(M))
            j = int(rng.integers(n))
            old = phi[l, j]
            phi[l, j] = old + step * rng.normal()
            candidate = log_target(h, beta, U, phi)
            attempts += 1
            if np.log(rng.uniform()) < candidate - logw:
                logw = candidate
                accepts += 1
            else:
                phi[l, j] = old
        if sweep >= warmup and (sweep - warmup) % thin == 0:
            densities.append(density_at_time_boundary(h, beta, U, phi))
    arr = np.array(densities, dtype=float)
    # Naive SE is diagnostic only: MCMC autocorrelation invalidates iid SE.
    return {'seed': seed, 'N': n, 'M': M, 'beta': beta, 'U': np.asarray(U).tolist(),
            'warmup_sweeps': warmup, 'draws': draws, 'thin': thin,
            'acceptance': accepts / attempts,
            'density_mean': float(np.mean(arr)),
            'density_naive_se_not_autocorrelation_adjusted': float(np.std(arr, ddof=1) / np.sqrt(len(arr))),
            'density_series': arr.tolist()}


def one_slice_potential(h: np.ndarray, beta: float, U: np.ndarray,
                        phi: np.ndarray):
    """Potential V(phi), gradient, Hessian for M=1; Hessian formula via DPP."""
    U = np.asarray(U, dtype=float)
    lam = np.sqrt(beta * U)
    E = expm(-beta * h)
    Dhalf = np.exp(0.5 * lam * phi)
    L = Dhalf[:, None] * E * Dhalf[None, :]
    # Hermitize only round-off; L is exactly Hermitian positive definite.
    L = (L + L.conj().T) / 2
    G = np.linalg.solve(np.eye(len(U)) + L, L)
    G = (G + G.conj().T) / 2
    C = -np.abs(G) ** 2
    idx = np.diag_indices(len(U))
    C[idx] = G.diagonal().real * (1 - G.diagonal().real)
    C = np.asarray(C, dtype=float)
    grad = phi + lam - 2 * lam * G.diagonal().real
    Hess = np.eye(len(U)) - 2 * (lam[:, None] * C * lam[None, :])
    _, logdet = np.linalg.slogdet(np.eye(len(U)) + L)
    V = (0.5 * phi @ phi + lam @ phi - 2 * logdet + beta * np.sum(U) / 4)
    return float(V), np.asarray(grad, dtype=float), Hess, C


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--draws', type=int, default=500)
    parser.add_argument('--warmup', type=int, default=300)
    parser.add_argument('--thin', type=int, default=2)
    parser.add_argument('--M', type=int, default=3)
    parser.add_argument('--seed', type=int, default=20261109)
    parser.add_argument('--output', default=None)
    args = parser.parse_args()
    h = ring_hopping()
    res = metropolis(h, beta=0.65, U=np.full(3, 1.6), M=args.M,
                     draws=args.draws, warmup=args.warmup, thin=args.thin, seed=args.seed)
    series = res.pop('density_series')
    print(json.dumps(res, indent=2))
    if args.output:
        with open(args.output, 'w', encoding='utf-8') as f:
            json.dump({'summary': res, 'density_series': series}, f, indent=2)


if __name__ == '__main__':
    main()
