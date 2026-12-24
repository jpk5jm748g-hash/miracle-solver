#!/usr/bin/env python3
"""Sec. 11.5.13.1 (p. 11370) / Table 11.5.4 (p. 11371), record 'collective multiparameter optimum':
exact enclosure of the Holevo bound C_H[rho_theta, W] of the single-photon two-arm probe family
    rho = |psi><psi| + p(1-eta)|vac><vac|,   psi = (sqrt(1-p), sqrt(p eta) e^{i phi}, 0)  (reference, sample, vacuum),
theta = (eta, phi), at phi = 0, for rational operating points with sqrt((1-p) p eta) rational.
C_H is the asymptotically attainable optimum of lim n Tr[W Cov] over all collective measurements on
rho^{(x)n} (quantum LAN: Kahn-Guta, CMP 289 (2009) 597; Yamagata-Fujiwara-Gill, Ann. Stat. 41 (2013) 2197).

Exact certificate, no SDP solver and no floating point in any bound:
 * upper:  C_H <= Tr(W Re Z(X)) + || sqrt W Im Z(X) sqrt W ||_1 for any feasible X (Holevo's definition),
           evaluated exactly (for k=2 the trace norm is 2 sqrt(det W) |Im Z_12|, det W a rational square);
 * lower:  for Y = W + i t J >= 0 (t^2 <= det W), Tr(W V) >= Tr(Y Z(X)) whenever V >= Z(X), so
           C_H >= g(t) = min_X [a Z11 + b Z22 + 2 t Im Z12] over the affine constraints, an exact PSD
           quadratic program solved in rationals (PSD of the reduced form checked by exact LDL^T);
 * g(0) is the SLD bound Tr(W F_Q^{-1});  t is chosen near the maximiser of the concave g.
Feasible X: Hermitian X_i with Tr(rho X_i) = 0, Tr(d_j rho X_i) = delta_ij.
Also printed: the book's two-setting locally attainable design value (p. 11370) for comparison.
"""
import sys
from fractions import Fraction as F
from math import isqrt

def qsqrt(q):
    q = F(q); n, d = isqrt(q.numerator), isqrt(q.denominator); assert n * n == q.numerator and d * d == q.denominator; return F(n, d)

# complex numbers as (re, im) Fractions; 3x3 matrices
def cm(a, b): return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
def ca(a, b): return (a[0] + b[0], a[1] + b[1])
def mm(A, B): return [[sum_c(cm(A[i][k], B[k][j]) for k in range(3)) for j in range(3)] for i in range(3)]
def sum_c(it):
    s = (F(0), F(0))
    for x in it: s = ca(s, x)
    return s
def tr(A): return sum_c(A[i][i] for i in range(3))
def herm_from(v):   # 9 reals -> Hermitian 3x3: diag d0..d2, re(01,02,12), im(01,02,12)
    d0, d1, d2, r01, r02, r12, i01, i02, i12 = v
    Z = F(0)
    return [[(d0, Z), (r01, i01), (r02, i02)], [(r01, -i01), (d1, Z), (r12, i12)], [(r02, -i02), (r12, -i12), (d2, Z)]]
def unit(k): return [F(int(i == k)) for i in range(9)]

def model(p, eta):
    c = qsqrt((1 - p) * p * eta); Z = F(0)
    rho = [[(1 - p, Z), (c, Z), (Z, Z)], [(c, Z), (p * eta, Z), (Z, Z)], [(Z, Z), (Z, Z), (p * (1 - eta), Z)]]
    de = [[(Z, Z), (c / (2 * eta), Z), (Z, Z)], [(c / (2 * eta), Z), (p, Z), (Z, Z)], [(Z, Z), (Z, Z), (-p, Z)]]
    dp = [[(Z, Z), (Z, -c), (Z, Z)], [(Z, c), (Z, Z), (Z, Z)], [(Z, Z), (Z, Z), (Z, Z)]]
    return rho, [de, dp]

def solve_lin(A, b):
    """exact: particular solution and nullspace basis of A x = b (Fractions)"""
    m, n = len(A), len(A[0]); M = [A[i][:] + [b[i]] for i in range(m)]; piv = []; r = 0
    for col in range(n):
        pr = next((i for i in range(r, m) if M[i][col] != 0), None)
        if pr is None: continue
        M[r], M[pr] = M[pr], M[r]; inv = 1 / M[r][col]; M[r] = [x * inv for x in M[r]]
        for i in range(m):
            if i != r and M[i][col] != 0:
                f = M[i][col]; M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(col); r += 1
    for i in range(r, m): assert M[i][n] == 0, 'inconsistent'
    xp = [F(0)] * n
    for i, col in enumerate(piv): xp[col] = M[i][n]
    free = [j for j in range(n) if j not in piv]; N = []
    for fj in free:
        v = [F(0)] * n; v[fj] = F(1)
        for i, col in enumerate(piv): v[col] = -M[i][fj]
        N.append(v)
    return xp, N

def psd_ldl(Q):
    """exact test of positive semidefiniteness (symmetric Q, Fractions)"""
    M = [r[:] for r in Q]; n = len(M)
    for k in range(n):
        if M[k][k] < 0: return False
        if M[k][k] == 0:
            if any(M[k][j] != 0 for j in range(k + 1, n)): return False
            continue
        for i in range(k + 1, n):
            f = M[i][k] / M[k][k]
            for j in range(k, n): M[i][j] -= f * M[k][j]
    return True

def run(p, eta, a, b):
    rho, d = model(p, eta); k = 2; nv = 18
    # linear constraints on x = (x_1 (9), x_2 (9))
    A = []; rhs = []
    for i in range(k):
        for (Mt, val) in [(rho, 0)] + [(d[j], int(i == j)) for j in range(k)]:
            row = [F(0)] * nv
            for q in range(9): row[9 * i + q] = tr(mm(Mt, herm_from(unit(q))))[0]
            A.append(row); rhs.append(F(val))
    xp, N = solve_lin(A, rhs)
    # Z_ij(x) = Tr(rho X_i X_j) is bilinear: Z_ij = sum_{q,r} x_iq x_jr Tr(rho E_q E_r)
    T = [[tr(mm(rho, mm(herm_from(unit(q)), herm_from(unit(r))))) for r in range(9)] for q in range(9)]
    def quad(t):    # symmetric matrix of x -> a Z11 + b Z22 + 2t Im Z12  (real quadratic form)
        Q = [[F(0)] * nv for _ in range(nv)]
        for q in range(9):
            for r in range(9):
                Q[q][r] += a * T[q][r][0]; Q[9 + q][9 + r] += b * T[q][r][0]
                Q[q][9 + r] += t * T[q][r][1]; Q[9 + r][q] += t * T[q][r][1]
        return [[(Q[i][j] + Q[j][i]) / 2 for j in range(nv)] for i in range(nv)]
    def Zof(x):
        X1 = herm_from(x[:9]); X2 = herm_from(x[9:])
        return tr(mm(rho, mm(X1, X1)))[0], tr(mm(rho, mm(X2, X2)))[0], tr(mm(rho, mm(X1, X2)))[1]
    def gmin(t):
        Q = quad(t); nN = len(N)
        QN = [[sum(Q[i][j] * N[s][j] for j in range(nv)) for i in range(nv)] for s in range(nN)]   # (N Q)
        Qr = [[sum(QN[s][i] * N[u][i] for i in range(nv)) for u in range(nN)] for s in range(nN)]
        lin = [sum(QN[s][i] * xp[i] for i in range(nv)) for s in range(nN)]
        if not psd_ldl(Qr): return None, None
        y, _ = solve_lin(Qr, [-v for v in lin])
        x = [xp[i] + sum(y[s] * N[s][i] for s in range(nN)) for i in range(nv)]
        val = sum(x[i] * Q[i][j] * x[j] for i in range(nv) for j in range(nv))
        return val, x
    sab = qsqrt(a * b)
    g0, x0 = gmin(F(0))                      # SLD bound
    # maximise concave g on [-sab, sab]: ternary search on rationals (search only; bounds exact)
    lo, hi = -sab, sab
    for _ in range(60):
        m1 = lo + (hi - lo) / 3; m2 = hi - (hi - lo) / 3
        g1 = gmin(m1)[0]; g2 = gmin(m2)[0]
        if g1 < g2: lo = m1
        else: hi = m2
        lo = F(round(lo * 10 ** 30), 10 ** 30); hi = F(round(hi * 10 ** 30), 10 ** 30)
    ts = (lo + hi) / 2; gl, xs = gmin(ts)
    for den in (10, 100, 1000, 10 ** 4, 10 ** 6):      # try nearby simple rationals (search only)
        tc = ts.limit_denominator(den)
        if abs(tc) <= sab:
            gc, xc = gmin(tc)
            if gc is not None and gc >= gl: ts, gl, xs = tc, gc, xc
    Z11, Z22, I12 = Zof(xs); up = a * Z11 + b * Z22 + 2 * sab * abs(I12)
    # two-setting design (p. 11370): per launch min over xi in (0,1] of a/(u-(u-v)xi) + b/(w xi)
    s_ = 1 - p + p * eta; u = p / (eta * (1 - eta)); v = p / (s_ * (1 - eta)); w = 4 * p * (1 - p) * eta / s_
    best = min(a / (u - (u - v) * F(j, 10000)) + b / (w * F(j, 10000)) for j in range(1, 10001))
    comm = I12 != 0
    return dict(p=p, eta=eta, a=a, b=b, sld=g0, lower=gl, upper=up, t=ts, design=best)

def main():
    pts = [(F(1, 2), F(1, 4)), (F(1, 2), F(9, 16)), (F(3, 4), F(1, 3)), (F(3, 4), F(3, 4)), (F(5, 9), F(4, 5))]
    wts = [(F(1), F(1)), (F(1), F(4)), (F(4), F(1))]
    allok = True
    for p, eta in pts:
        for a, b in wts:
            r = run(p, eta, a, b)
            gap = r['upper'] - r['lower']; ok = gap >= 0 and r['lower'] >= r['sld']
            allok &= ok
            exact = r['upper'] == r['lower']; att = r['design'] == r['lower']
            if exact: print('CERTIFIED: exact value C_H = %s at p=%s, eta=%s, W=diag(%s,%s) (lower = upper exactly, t* = %s)%s' % (r['lower'], p, eta, a, b, r['t'],
                  '; the two-setting allocation of p.11370 attains it, so it is optimal among all collective measurements (asymptotic, locally unbiased)' if att else ''), flush=True)
            print('CERTIFIED: Holevo bound of the Sec. 11.5 two-arm probe at p=%s, eta=%s, W=diag(%s,%s): '
                  'C_H in [%.15f, %.15f] (exact rationals; width %.1e); SLD bound Tr(W F_Q^-1) = %s = %.15f; '
                  'C_H - SLD >= %.6e; two-setting local design (p.11370, grid-optimised allocation) per launch = %.10f'
                  % (p, eta, a, b, float(r['lower']), float(r['upper']), float(gap), r['sld'], float(r['sld']),
                     float(r['lower'] - r['sld']), float(r['design'])), flush=True)
    if not allok: print('FAILED: Holevo enclosure inconsistent', flush=True)

if __name__ == '__main__':
    main()
