#!/usr/bin/env python3
"""Sec. 11.3.61-11.3.65 (p. 11252-11254): exact-arithmetic re-execution of the R23 certificate
    18.8010982964605129129328579430995315083 < min_{x>0} F(x) < 18.8010982964605129129328580311   (11.3.19)
for the correlated-calibration passive Gaussian information-minimax problem (11.3.1)-(11.3.6).

No floating point and no interval library: every quantity is an interval [lo, hi] / 2^P of Python
integers with outward integer floor/ceil rounding; exp by the Taylor series with explicit remainder
(argument halving and squaring), sqrt by math.isqrt.  This removes the hypothesis
"correctness of the outward interval backend" (p. 11252).

Upper bound: F(x0) <= max_i U_i over a finite cover of [-W, W] by cells I = [m-d, m+d], with
  U_i = H(m) + d |H'(m)| + d^2 M / 2,  M = the rational curvature majorant of Lemma 11.3.62.2
(recomputed exactly here), i.e. Theorem 11.3.64.1 with the global majorant in place of M_I.
Lower bound: (11.3.18) with the book's t_j, w_j and rational calibration vectors u_j, |u_j| <= 1.
"""
import sys, time
from fractions import Fraction as F
from math import isqrt

P = 240; ONE = 1 << P
def fl(q): q = F(q); return (q.numerator << P) // q.denominator
def cl(q): q = F(q); return -((-q.numerator << P) // q.denominator)
def iv(q): return (fl(q), cl(q))
def add(a, b): return (a[0] + b[0], a[1] + b[1])
def sub(a, b): return (a[0] - b[1], a[1] - b[0])
def mul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]); return (min(p) >> P, -((-max(p)) >> P))
def sq(a):
    l, h = a
    if l >= 0: return (l * l >> P, -((-h * h) >> P))
    if h <= 0: return (h * h >> P, -((-l * l) >> P))
    return (0, -((-max(l * l, h * h)) >> P))
def inv(b):
    assert b[0] > 0; return ((ONE * ONE) // b[1], -((-ONE * ONE) // b[0]))
def div(a, b): return mul(a, inv(b))
def sqrt_(a):
    assert a[0] >= 0; lo = isqrt(a[0] << P); hi = isqrt(a[1] << P)
    if hi * hi < (a[1] << P): hi += 1
    return (lo, hi)
def absup(a): return max(abs(a[0]), abs(a[1]))
def frac(a): return F(a[0], ONE), F(a[1], ONE)
NT = 60
REM = F(1)
for k in range(1, NT + 2): REM /= k
REM = cl(REM * F(NT + 2, NT + 1))
def exp_iv(q):
    q = F(q); y = abs(q); m = 0
    while y > (1 << m): m += 1
    t = y / (1 << m); tl, th = fl(t), cl(t); lo = hi = ONE
    for k in range(NT, 0, -1):
        lo = ONE + (tl * lo >> P) // k
        pr = -((-th * hi) >> P); hi = ONE + -((-pr) // k)
    hi += REM
    for _ in range(m): lo = lo * lo >> P; hi = -((-hi * hi) >> P)
    return inv((lo, hi)) if q < 0 else (lo, hi)
def dec(q, d, up):
    s = 10 ** d; n = q.numerator * s; k = -((-n) // q.denominator) if up else n // q.denominator
    t = str(abs(k)).rjust(d + 1, '0'); return ('-' if k < 0 else '') + t[:-d] + '.' + t[-d:]

g1, g2, k1, k2 = F(1), F(3, 2), F(1, 20), F(7, 20); G1, G2 = g1 + k1, g2 + k2; W = F(7, 10)
MU = [(F(103, 100), F(-7, 25), F(3, 50)), (F(1), F(9, 25), F(3, 40))]
x0 = F('7.158132534014158779210950649073')
t1 = F('-0.280591530522648444612716627668'); t2 = F('0.361144012883588402854306861860')
w1 = F('0.164697053186938476490699762941'); w2 = F('0.835302946813061523509300237059'); assert w1 + w2 == 1
LOWER = F('18.8010982964605129129328579430995315083'); UPPER = F('18.8010982964605129129328580311')

def model(D, x, deriv=True):
    """intervals for H_x(D), H_x'(D) at an exact rational D; also b0, c0, qb, qc"""
    h = (0, 0); h1 = (0, 0)
    for c, mu, s in MU:
        e = exp_iv(-((D - mu) / s) ** 2); h = add(h, mul(iv(c), e)); h1 = add(h1, mul(iv(-2 * c * (D - mu) / s ** 2), e))
    A = G1 ** 2 + D ** 2
    b0 = add(iv(2 * (G1 * G2 + 4 * g2 * k1 * F(3, 10) - D ** 2)), mul(iv(2 * 4 * g2 * k1 * 5), h))
    Vv = add(iv(G2 ** 2 + 8 * g2 * k2 * F(3, 20) + D ** 2), mul(iv(8 * g2 * k2 * 5), h))
    c0 = mul(iv(A), Vv)
    qb = (iv(8 * g2 * k1 / 10), mul(iv(8 * g2 * k1 * 4), h)); qc = (iv(8 * g2 * k2 * A / 20), mul(iv(-8 * g2 * k2 * A * 4), h))
    r = (add(qb[0], mul(qc[0], iv(1 / x))), add(qb[1], mul(qc[1], iv(1 / x))))
    nr = sqrt_(add(sq(r[0]), sq(r[1])))
    H = add(add(add(iv(x), b0), mul(c0, iv(1 / x))), nr)
    out = dict(H=H, b0=b0, c0=c0, qb=qb, qc=qc, r=r, nr=nr)
    if deriv:
        b0d = sub(mul(iv(2 * 20 * g2 * k1), h1), iv(4 * D))
        Vd = add(mul(iv(40 * g2 * k2), h1), iv(2 * D)); c0d = add(mul(iv(2 * D), Vv), mul(iv(A), Vd))
        qbd = ((0, 0), mul(iv(32 * g2 * k1), h1))
        Ad = 2 * D
        qcd = (iv(8 * g2 * k2 * Ad / 20), add(mul(iv(-32 * g2 * k2 * Ad), h), mul(iv(-32 * g2 * k2 * A), h1)))
        rd = (add(qbd[0], mul(qcd[0], iv(1 / x))), add(qbd[1], mul(qcd[1], iv(1 / x))))
        Hd = add(add(b0d, mul(c0d, iv(1 / x))), div(add(mul(r[0], rd[0]), mul(r[1], rd[1])), nr))
        out['Hd'] = Hd
    return out

def majorant(x):
    H, H1, H2 = F(203, 100), F(26163, 1000), F(928)
    Amax = G1 ** 2 + W ** 2; Vmax = G2 ** 2 + 8 * g2 * k2 * (F(15, 100) + 5 * H) + W ** 2
    B2 = 40 * g2 * k1 * H2 + 4; C2 = 2 * Vmax + 4 * W * (40 * g2 * k2 * H1 + 2 * W) + Amax * (40 * g2 * k2 * H2 + 2)
    Qb1 = 32 * g2 * k1 * H1; Qb2 = 32 * g2 * k1 * H2
    Qc1 = 8 * g2 * k2 * (2 * W * (F(5, 100) + 4 * H) + 4 * Amax * H1); Qc2 = 8 * g2 * k2 * (2 * (F(5, 100) + 4 * H) + 16 * W * H1 + 4 * Amax * H2)
    m = 8 * g2 * k1 * F(1, 10) + 8 * g2 * k2 * G1 ** 2 * F(5, 100) / x
    return B2 + C2 / x + Qb2 + Qc2 / x + (Qb1 + Qc1 / x) ** 2 / m

def main():
    t0 = time.time()
    # Lemma 11.3.62.1 rational facts
    e9 = sum(F(1, __import__('math').factorial(j)) for j in range(10))
    lem = e9 > F('2.71828') and F('2.71828') * F('0.85777') ** 2 > 2 and F('0.85777') * (F('1.03') / F('0.06') + 1 / F('0.075')) < F('26.163') \
        and 2 * (F('1.03') / F('0.06') ** 2 + 1 / F('0.075') ** 2) < 928
    M = majorant(x0); lem = lem and M < 316285
    print('Lemma 11.3.62.1/2 rational checks:', lem, ' M(x0) =', float(M), flush=True)
    Mi = cl(M)
    # ---- upper bound: adaptive cover of [-W, W] (search order irrelevant for correctness)
    U = fl(UPPER); stack = [(-W, W)]; cells = []; worst = None; nevals = 0
    while stack:
        a, b = stack.pop(); m = (a + b) / 2; d = (b - a) / 2
        o = model(m, x0); nevals += 1
        di = cl(d)
        bound = o['H'][1] + (-((-di * absup(o['Hd'])) >> P)) + (-((-((-((-di * di) >> P)) * Mi)) >> P) + 1) // 2
        if bound <= U:
            cells.append((a, b)); worst = bound if worst is None or bound > worst else worst
        else:
            if d < F(1, 10 ** 40): print('FAILED: 11.3 cover cannot close near', float(m), flush=True); return
            stack += [(m, b), (a, m)]
    cells.sort(); cover_ok = cells[0][0] == -W and cells[-1][1] == W and all(cells[i][1] == cells[i + 1][0] for i in range(len(cells) - 1))
    Fup = F(worst, ONE)
    print('cover: %d cells, %d evaluations, max cell bound %s, cover_ok %s, %.1fs' % (len(cells), nevals, dec(Fup, 34, True), cover_ok, time.time() - t0), flush=True)
    # ---- lower bound (11.3.18): rational calibration vectors |u_j| <= 1 (sufficient: H >= x + b0 + c0/x + u.r)
    bb = (0, 0); cc = (0, 0)
    for tj, wj in [(t1, w1), (t2, w2)]:
        o = model(tj, x0, deriv=False)
        r0 = F(o['r'][0][0], ONE); r1 = F(o['r'][1][0], ONE); n2 = r0 * r0 + r1 * r1
        s = 10 ** 70; nn = F(isqrt((n2.numerator * s * s) // n2.denominator) + 1, s)
        u = (F((r0 / nn).numerator * s // (r0 / nn).denominator, s), F((r1 / nn).numerator * s // (r1 / nn).denominator, s))
        while u[0] ** 2 + u[1] ** 2 > 1: u = (u[0] * (1 - F(1, 10 ** 60)), u[1] * (1 - F(1, 10 ** 60)))
        bj = add(o['b0'], add(mul(iv(u[0]), o['qb'][0]), mul(iv(u[1]), o['qb'][1])))
        cj = add(o['c0'], add(mul(iv(u[0]), o['qc'][0]), mul(iv(u[1]), o['qc'][1])))
        bb = add(bb, mul(iv(wj), bj)); cc = add(cc, mul(iv(wj), cj))
    assert cc[0] > 0
    L = add(bb, (2 * sqrt_(cc)[0], 2 * sqrt_(cc)[1]))
    Llo = F(L[0], ONE)
    print('dual lower bound >= %s' % dec(Llo, 40, False), flush=True)
    ok = lem and cover_ok and Fup < UPPER and Llo > LOWER
    if ok:
        print('CERTIFIED: Sec. 11.3 (11.3.19) in exact integer arithmetic (no interval backend): %s < min_{x>0} F(x) <= F(x0) <= %s; '
              'upper from a %d-cell exact cover of [-7/10,7/10] with the rational curvature majorant M(x0)<316285, lower from the two-scenario dual (11.3.18); '
              'hence the printed bounds 18.8010982964605129129328579430995315083 < min F < 18.8010982964605129129328580311 hold'
              % (dec(Llo, 40, False), dec(Fup, 34, True), len(cells)), flush=True)
    else:
        print('FAILED: 11.3 lem=%s cover=%s Fup=%s Llo=%s' % (lem, cover_ok, dec(Fup, 34, True), dec(Llo, 40, False)), flush=True)

if __name__ == '__main__':
    main()
