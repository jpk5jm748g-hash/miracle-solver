#!/usr/bin/env python3
"""R29 / Sec. 13.4.25-13.4.33 (p. 13321-13326, 13337-13338): second-order type of the nuclear
norm N(z) = ||T(z)||_*, T(z) = L(z z^T) (13.4.173), at the cubic-phase state
z_j = p^{-1/2} omega^{j^3} (Theorem 13.4.29.1), on complex projective space, for odd primes p.

By (13.4.176), D(T)^2 = 2 - 2 c N(z), so a strict local MAXIMUM of N at z_c is a strict local
minimum of the monotone quantity D^2 of the coupled polar--Takagi iteration (Theorem 13.4.25.2),
which by the Lyapunov-trap lemma gives a positive-probability set of Gaussian starts that never
reach zero distance.

Method (all certified quantities in Arb ball arithmetic, python-flint, 256 bits):
 * A0 = T0 T0^dagger is EXACTLY diag(1/p, 2/p, ..., 2/p): rows of W are p^{-1} omega^{2t^3+6j^2t};
   distinct rows are orthogonal because 6(j^2-k^2) != 0 mod p for 0<=j<k<=(p-1)/2 (checked in
   integers below).  So f(A) = tr A^{1/2} is real-analytic near A0 and the eigenvalues are exact.
 * Chart: z(x) = (z_c + h)/||z_c + h||, h = sum_a x_a b_a, b_a = z_c o (e_j - e_0) or i z_c o (e_j - e_0),
   j = 1..p-1 (a real basis of the horizontal space sum_j conj(z_c,j) h_j = 0).
   Along t -> z(t x): A(t) = A0 + t A' + t^2 A''/2 + O(t^3) with A' = T0T1^+ + T1T0^+,
   A'' = 2 (T1T1^+ + T0T2^+ + T2T0^+) - 4 ||h||^2 A0, T1 = L(z h^T + h z^T), T2 = L(h h^T).
 * Daleckii-Krein: d^2/dt^2 tr f(A(t))|_0 = tr(f'(A0) A'') + sum_{k,l} f'^{[1]}(a_k,a_l) |A'_{kl}|^2,
   f = sqrt, f' = 1/(2 sqrt a), f'^{[1]}(a,b) = (f'(a)-f'(b))/(a-b), f'^{[1]}(a,a) = f''(a) = -a^{-3/2}/4.
   This gives the Hessian matrix H_{ab} of N o chart at x = 0 (a real symmetric 2(p-1) x 2(p-1) matrix).
 * Inertia of H by symmetric LDL^T in ball arithmetic (Sylvester's law); a pivot ball containing 0
   makes the run inconclusive (reported as FAILED, never rounded away).
z_c is a critical point of N on CP^{p-1}: it is a fixed point of the iteration (Theorem 13.4.29.1),
i.e. z_c is a top eigenvector of K(L^* Y_c) with Y_c the unique nearest point (T_c has full row rank),
and N(z) = c^{-1} max_{Y in B} Re<L(zz^T),Y> with a unique smooth maximiser near z_c (Danskin).
The script also prints the gradient balls as a consistency check.

Usage: python sic_nuclear_hessian.py p1 p2 ...        (Arb backend, certified)
       python sic_nuclear_hessian.py --float p ...    (numpy float self-test vs finite differences; NOT a certificate)
"""
import sys, time
from fractions import Fraction

FLOAT = '--float' in sys.argv
args = [int(a) for a in sys.argv[1:] if not a.startswith('--')]

if FLOAT:
    import cmath, math
    def R(q): return float(q)
    def sqrtR(x): return math.sqrt(x)
    def omega(k, p): return cmath.exp(2j * math.pi * (k % p) / p)
    def C(x): return complex(x)
    I = 1j
    def re(x): return x.real
    def conj(x): return x.conjugate()
    def certainly_pos(x): return x > 1e-9
    def certainly_neg(x): return x < -1e-9
    def show(x): return f'{x:.12g}'
    def absmid(x): return abs(x)
else:
    import flint
    from flint import arb, acb
    flint.ctx.prec = 256
    def R(q):
        q = Fraction(q); return arb(q.numerator) / q.denominator
    def sqrtR(x): return x.sqrt()
    PI = arb.pi()
    def omega(k, p):
        th = PI * 2 * (k % p) / p
        return acb(th.cos(), th.sin())
    def C(x): return acb(x)
    I = acb(0, 1)
    def re(x): return x.real
    def conj(x): return x.conjugate()
    def _cmp(f):
        try: return bool(f())
        except Exception: return False
    def certainly_pos(x): return _cmp(lambda: x > 0)
    def certainly_neg(x): return _cmp(lambda: x < 0)
    def show(x): return x.str(15, radius=True)
    def absmid(x): return abs(float(x.mid()))

def run(p):
    t0 = time.time()
    assert p >= 5 and all(p % q for q in range(2, int(p ** .5) + 1))
    h_ = (p - 1) // 2; n0 = h_ + 1
    # exact orthogonality (integers): 6 (j^2 - k^2) != 0 mod p for distinct representatives
    for j in range(n0):
        for k in range(j + 1, n0):
            assert (6 * (j * j - k * k)) % p != 0
    a = [Fraction(1, p)] + [Fraction(2, p)] * h_        # exact eigenvalues of A0 (diagonal)
    sq = [sqrtR(R(x)) for x in a]
    fp = [1 / (2 * s) for s in sq]                       # f'(a_k)
    D = [[None] * n0 for _ in range(n0)]
    for k in range(n0):
        for l in range(n0):
            if a[k] == a[l]: D[k][l] = -1 / (4 * sq[k] * sq[k] * sq[k])
            else: D[k][l] = -1 / (2 * sq[k] * sq[l] * (sq[k] + sq[l]))
    rp = 1 / sqrtR(R(p)); s2 = sqrtR(R(2))
    z = [C(rp) * omega(j ** 3, p) for j in range(p)]
    def Lsym(Mf):
        """L(M) for symmetric M given entrywise by Mf(x, y); returns n0 x p list."""
        out = []
        out.append([Mf(t, t) for t in range(p)])
        for j in range(1, n0):
            out.append([C(s2) * Mf((t + j) % p, (t - j) % p) for t in range(p)])
        return out
    T0 = Lsym(lambda x, y: z[x] * z[y])
    # basis directions b_a (sparse: dict index -> value)
    B = []
    for unit in (C(1), I):
        for j in range(1, p):
            B.append({j: unit * z[j], 0: -unit * z[0]})
    nb = len(B)
    def T1(b):
        return Lsym(lambda x, y: z[x] * b.get(y, 0) + b.get(x, 0) * z[y])
    def S(b1, b2):
        return Lsym(lambda x, y: (b1.get(x, 0) * b2.get(y, 0) + b2.get(x, 0) * b1.get(y, 0)) / 2)
    def herm_prod(X, Y):  # X Y^dagger, n0 x n0
        return [[sum((X[k][t] * conj(Y[l][t]) for t in range(p)), C(0)) for l in range(n0)] for k in range(n0)]
    T1s = [T1(b) for b in B]
    Ap = []
    for X in T1s:
        P1 = herm_prod(T0, X); P2 = herm_prod(X, T0)
        Ap.append([[P1[k][l] + P2[k][l] for l in range(n0)] for k in range(n0)])
    # gradient of N o chart: sum_k f'(a_k) A'_kk
    grad = [re(sum((C(fp[k]) * Ap[i][k][k] for k in range(n0)), C(0))) for i in range(nb)]
    gmax = max(absmid(g) for g in grad)
    def G(b1, b2):  # Re <b1, b2>
        return re(sum((conj(b1[x]) * b2[x] for x in b1 if x in b2), C(0)))
    H = [[None] * nb for _ in range(nb)]
    for i in range(nb):
        for j in range(i, nb):
            Sij = S(B[i], B[j]); g = G(B[i], B[j])
            val = 0
            for k in range(n0):
                d11 = sum((T1s[i][k][t] * conj(T1s[j][k][t]) for t in range(p)), C(0))
                d0s = sum((T0[k][t] * conj(Sij[k][t]) for t in range(p)), C(0))
                # [ (T1a T1b^+ + T1b T1a^+)/2 + T0 S^+ + S T0^+ ]_kk = Re d11 + 2 Re d0s
                X2kk = re(d11) + 2 * re(d0s)
                val = val + fp[k] * 2 * (X2kk - 2 * g * R(a[k]))
            for k in range(n0):
                for l in range(n0):
                    val = val + D[k][l] * re(Ap[i][k][l] * conj(Ap[j][k][l]))
            H[i][j] = H[j][i] = val
    print(f'p={p}: dim horizontal space {nb}, assembled Hessian in {time.time()-t0:.1f}s; max |grad mid| = {gmax:.3e}', flush=True)
    if FLOAT:
        import numpy as np
        zc = np.array([complex(v) for v in z]); rng = np.random.default_rng(p)
        x = rng.standard_normal(nb)
        hvec = sum(x[i] * np.array([complex(B[i].get(q, 0)) for q in range(p)]) for i in range(nb))
        def Nof(zz):
            M = np.outer(zz, zz)
            T = np.array([[M[t, t] for t in range(p)]] + [[math.sqrt(2) * M[(t + j) % p, (t - j) % p] for t in range(p)] for j in range(1, n0)])
            return np.linalg.svd(T, compute_uv=False).sum()
        def zt(t):
            w = zc + t * hvec; return w / np.linalg.norm(w)
        e = 1e-3
        fd = (Nof(zt(e)) - 2 * Nof(zt(0)) + Nof(zt(-e))) / e ** 2
        fd1 = (Nof(zt(e)) - Nof(zt(-e))) / (2 * e)
        Hm = np.array(H, dtype=float)
        print(f'  float self-test: x^T H x = {x @ Hm @ x:.8f}, finite difference = {fd:.8f}, first derivative fd = {fd1:.2e}')
        print(f'  float eigenvalues of H: min {np.linalg.eigvalsh(Hm).min():.6f} max {np.linalg.eigvalsh(Hm).max():.6f}')
    # symmetric LDL^T with diagonal pivoting (permutation congruence preserves inertia)
    M = [row[:] for row in H]; idx = list(range(nb)); npos = nneg = 0; minabs = None
    for step in range(nb):
        rest = idx[step:]
        q = max(rest, key=lambda r: absmid(M[r][r]))
        pos = idx.index(q, step); idx[step], idx[pos] = idx[pos], idx[step]
        d = M[q][q]
        if certainly_pos(d): npos += 1
        elif certainly_neg(d): nneg += 1
        else:
            print(f'FAILED: p={p}: pivot {step} ball contains 0 ({show(d)}); inertia undecided'); return False
        minabs = absmid(d) if minabs is None else min(minabs, absmid(d))
        for r in idx[step + 1:]:
            f = M[r][q] / d
            for c in idx[step + 1:]:
                M[r][c] = M[r][c] - f * M[q][c]
    print(f'p={p}: inertia of Hessian of N on CP^{p-1} at z_c: (+{npos}, -{nneg}, 0:0); min |pivot| ~ {minabs:.4g}; t={time.time()-t0:.1f}s')
    tag = '(float self-test only, NOT certified)' if FLOAT else ''
    if nneg == nb:
        print(f'CERTIFIED{tag}: p={p}: Hessian of N=||T(z)||_* at the cubic-phase state is negative definite on the {nb}-dim horizontal space '
              f'=> z_c is a strict local maximum of N, a strict local minimum of D^2 = 2-2cN: positive-probability trap for the unmodified iteration')
    elif npos == nb:
        print(f'CERTIFIED{tag}: p={p}: Hessian of N at z_c is positive definite => z_c is a strict local minimum of N (no trap at z_c)')
    else:
        print(f'CERTIFIED{tag}: p={p}: Hessian of N at z_c is indefinite, inertia (+{npos},-{nneg}) => z_c is a nondegenerate saddle of N (no trap at z_c)')
    return True

ok = all([run(p) for p in args])
sys.exit(0 if ok else 1)
