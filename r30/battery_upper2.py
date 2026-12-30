#!/usr/bin/env python3
"""Sec. 14.9.35, upper side of (G2): certified feasible allocations for a serial word.
By Theorem 14.9.35.1 an allocation l is feasible as soon as rational probability vectors p^(0..m) with the
prescribed endpoints and the block-mass equalities (14.9.75), and rational z >= 0 with z^2 <= p q (14.9.76)
and sum_B z >= m_B cos l_i (14.9.77) exist.  A float optimiser (SLSQP over amplitudes, many restarts)
proposes p; the script then rationalises p, projects it exactly onto the mass equalities (Fractions),
takes rational z <= sqrt(p q), and rational l_i with cos l_i <= sum_B z / m_B checked by a rigorous Taylor
upper bound for cos.  The printed U is an exact rational with min sum l_i <= U for the word.
usage: battery_upper.py m word_index restarts seed"""
import sys, math, random
from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize
from battery_bb import words, OUT, STR, cos_lower, cos_upper

m, wi, R, seed = (int(a) for a in sys.argv[1:5])
w = words(m)[wi]; name = ''.join('ABC'[s] for s in w)
E0 = [1.0 if STR[x] == (0, 0, 0) else 0.0 for x in range(8)]
E1 = [1.0 if STR[x] == (1, 1, 1) else 0.0 for x in range(8)]
def blocks(i): o = OUT[w[i - 1]]; return [[x for x in range(8) if STR[x][o] == b] for b in (0, 1)]
nU = 8 * (m - 1)
def amps(v):
    u = [np.sqrt(E0)] + [v[8 * k:8 * k + 8] for k in range(m - 1)] + [np.sqrt(E1)]; return u
def cons(v):
    u = amps(v[:nU]); t = v[nU:]; eq = []; ineq = []
    for k in range(1, m): eq.append(np.sum(u[k] ** 2) - 1)
    for i in range(1, m + 1):
        for B in blocks(i):
            ma = sum(u[i - 1][x] ** 2 for x in B); mb = sum(u[i][x] ** 2 for x in B)
            if i < m or True: eq.append(ma - mb)
            ineq.append(sum(u[i - 1][x] * u[i][x] for x in B) - ma * np.cos(t[i - 1]))
    return np.array(eq), np.array(ineq)
import cvxpy as cp
def socp(l):
    """margin s(l): max s with sum_B z >= m_B cos l_i + s * m_B; feasibility <=> s >= 0 (Thm 14.9.35.1)"""
    P = [None] + [cp.Variable(8, nonneg=True) for _ in range(m - 1)] + [None]
    def pv(k, x): return E0[x] if k == 0 else (E1[x] if k == m else P[k][x])
    s = cp.Variable(); C = [cp.sum(P[k]) == 1 for k in range(1, m)]
    Z = {}
    for i in range(1, m + 1):
        for B in blocks(i):
            mB = sum(pv(i - 1, x) for x in B)
            C.append(mB == sum(pv(i, x) for x in B))
            zs = []
            for x in B:
                z = cp.Variable(nonneg=True); Z[(i, x)] = z; zs.append(z)
                a, b = pv(i - 1, x), pv(i, x)
                if isinstance(a, float) and isinstance(b, float): C.append(z <= np.sqrt(a * b))
                elif isinstance(a, float): C.append(z <= np.sqrt(a) * cp.sqrt(b)) if a > 0 else C.append(z == 0)
                elif isinstance(b, float): C.append(z <= np.sqrt(b) * cp.sqrt(a)) if b > 0 else C.append(z == 0)
                else: C.append(z <= cp.geo_mean(cp.hstack([a, b])))
            C.append(sum(zs) >= mB * np.cos(l[i - 1]) + s)
    pr = cp.Problem(cp.Maximize(s), C + [s <= 1])
    try: pr.solve(solver=cp.CLARABEL)
    except Exception as e:
        print('solver exception', repr(e)[:200], flush=True); return -1, None
    if pr.status not in ('optimal', 'optimal_inaccurate'): return -1, None
    return s.value, [None] + [np.maximum(P[k].value, 0) for k in range(1, m)] + [None]
def lam_star(d):
    lo, hi = 0.0, 1.5707 / max(d)
    if socp(hi * d)[0] < 0: return None
    for _ in range(30):
        mid = (lo + hi) / 2
        if socp(mid * d)[0] >= 0: hi = mid
        else: lo = mid
    return hi
rng = np.random.default_rng(seed); best = None
for r in range(R):
    d = rng.dirichlet(np.ones(m))
    if best is not None and r % 2 == 1: d = np.abs(best[1] + rng.normal(scale=0.03, size=m))
    d = d / d.sum(); lam = lam_star(d)
    if lam is None: continue
    if best is None or lam < best[0]: best = (lam, d)
if best is None:
    print('NO-UPPER: 14.9 word %s m=%d: no feasible direction' % (name, m)); sys.exit()
lt = best[0] * best[1] * (1 + 1e-6) + 1e-7
sv, PP = socp(lt)
P = [[F(int(STR[x] == (0, 0, 0))) for x in range(8)]] + \
    [[F(float(PP[k][x])).limit_denominator(10 ** 9) for x in range(8)] for k in range(1, m)] + \
    [[F(int(STR[x] == (1, 1, 1))) for x in range(8)]]
best = (float(best[0]), None)
def exact_project(p, A, b):
    """exact Euclidean projection of rational p onto {A p = b} (Fractions, Gauss-Jordan on A A^T)"""
    r = [sum(a * x for a, x in zip(row, p)) - bb for row, bb in zip(A, b)]
    n = len(A); M = [[sum(A[i][k] * A[j][k] for k in range(len(p))) for j in range(n)] + [r[i]] for i in range(n)]
    piv = []; row = 0
    for c in range(n):
        s = next((k for k in range(row, n) if M[k][c] != 0), None)
        if s is None: continue
        M[row], M[s] = M[s], M[row]; pv = M[row][c]; M[row] = [x / pv for x in M[row]]
        for k in range(n):
            if k != row and M[k][c] != 0:
                f = M[k][c]; M[k] = [x - f * y for x, y in zip(M[k], M[row])]
        piv.append(c); row += 1
    for k in range(row, n): assert M[k][n] == 0
    lam = [F(0)] * n
    for k, c in enumerate(piv): lam[c] = M[k][n]
    return [x - sum(A[i][k] * lam[i] for i in range(n)) for k, x in enumerate(p)]

# exact constraints on the interior variables (entries below 1e-9 are fixed to zero)
free = [(k, x) for k in range(1, m) for x in range(8) if P[k][x] > F(1, 10 ** 9)]
for k in range(1, m):
    for x in range(8):
        if (k, x) not in free: P[k][x] = F(0)
idx = {kx: j for j, kx in enumerate(free)}; A = []; bvec = []
for k in range(1, m):
    A.append([F(1) if kx[0] == k else F(0) for kx in free]); bvec.append(F(1))
for i in range(1, m + 1):
    for B in blocks(i):
        row = [F(0)] * len(free); rhs = F(0)
        for x in B:
            for kk, sg in ((i - 1, 1), (i, -1)):
                if (kk, x) in idx: row[idx[(kk, x)]] += sg
                else: rhs -= sg * P[kk][x]
        if any(row): A.append(row); bvec.append(rhs)
        else: assert rhs == 0
pv = exact_project([P[k][x] for k, x in free], A, bvec)
for (k, x), val in zip(free, pv): P[k][x] = val
assert all(P[k][x] >= 0 for k in range(m + 1) for x in range(8)), 'negative entry after projection'
for i in range(1, m + 1):
    for B in blocks(i): assert sum(P[i - 1][x] for x in B) == sum(P[i][x] for x in B)
for k in range(m + 1): assert sum(P[k]) == 1
def sqrt_lower(q):
    if q == 0: return F(0)
    s = F(math.sqrt(float(q))).limit_denominator(10 ** 12)
    while s * s > q: s = s * (1 - F(1, 10 ** 12)) - F(1, 10 ** 15)
    return max(s, F(0))
def acos_upper(c):
    """rational A with cos A <= c (rigorous) and cos A > 0, i.e. A >= arccos c and A < pi/2"""
    a = math.acos(max(-1.0, min(1.0, float(c)))); d = 1e-12
    while True:
        A = F(a + d).limit_denominator(10 ** 12)
        if cos_upper(A) <= c: break
        d *= 4
    assert cos_lower(A) > 0; return A
U = F(0); ls = []
for i in range(1, m + 1):
    li = F(0)
    for B in blocks(i):
        mB = sum(P[i - 1][x] for x in B)
        if mB == 0: continue
        z = [sqrt_lower(P[i - 1][x] * P[i][x]) for x in B]
        assert all(zz * zz <= P[i - 1][x] * P[i][x] for zz, x in zip(z, B))
        li = max(li, acos_upper(sum(z) / mB))
    ls.append(li); U += li
print('CERTIFIED-UPPER: 14.9 word %s m=%d: feasible allocation with sum l_i <= %s = %.7f (float bisection value %.7f; l = %s)'
      % (name, m, U, float(U), best[0], ', '.join('%.6f' % float(x) for x in ls)), flush=True)
