#!/usr/bin/env python3
"""Independent re-certification of the ideal band-limited TPV interval bounds
(book p. 6737, section 7.8; original script certify_ideal.py) WITHOUT mpmath.

All arithmetic is exact integer fixed-point arithmetic with directed (outward)
rounding: a real number is enclosed by [lo, hi] * 2**-PREC with integers lo<=hi.
exp is enclosed by a Taylor polynomial with an explicit remainder bound after
argument halving, followed by directed-rounding repeated squaring.  pi is
enclosed by its published 36-digit decimal expansion.  Only the Python
standard library is used, so the certificate no longer depends on the
correctness of any third-party interval package.

Model (identical to certify_ideal.py):  E in [0.30,0.35] eV split into N=4096
cells, kT_h = k_B*1000/q, kT_c = k_B*300/q, n(x)=1/(e^x-1),
j(E,mu) = n(E/kT_h) - n((E-mu)/kT_c),
P(mu) = mu*q*M*sum j,  Q(mu) = q*M*sum E j,  M = K^2/(2 pi) * q/h * (E1-E0)/N,
dP/dmu = q*M*sum [ j - mu n_c (1+n_c)/kT_c ].
Each cell is enclosed as a whole interval (Riemann enclosure, as in the book).

Certified claim (asserted at the end):
  dP/dmu(0.1717 eV) in [2964, 3422] W m^-2 eV^-1 (in particular > 0),
  dP/dmu(0.1719 eV) in [-3531, -3071] W m^-2 eV^-1 (in particular < 0),
  for mu in [0.1717,0.1719]: P in [110019, 110302] W m^-2, P/Q in [0.5303, 0.5325],
where all left-hand quantities are the cell-Riemann interval enclosures defined above.
Usage:  python3 batch12_2791.py [N]   (default N=4096; run the full case on GitHub Actions)
"""
import sys
from fractions import Fraction as F

PREC = 320
ONE = 1 << PREC

def fl(x):  # floor(x / 2^PREC)
    return x >> PREC
def ce(x):
    return -((-x) >> PREC)

class Iv:
    __slots__ = ("lo", "hi")
    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi
    @staticmethod
    def q(r):  # enclose a rational
        r = F(r)
        n, d = r.numerator << PREC, r.denominator
        return Iv(n // d, -((-n) // d))
    @staticmethod
    def hull(a, b):
        return Iv(min(a.lo, b.lo), max(a.hi, b.hi))
    def __add__(s, o):
        o = o if isinstance(o, Iv) else Iv.q(o)
        return Iv(s.lo + o.lo, s.hi + o.hi)
    __radd__ = __add__
    def __neg__(s):
        return Iv(-s.hi, -s.lo)
    def __sub__(s, o):
        o = o if isinstance(o, Iv) else Iv.q(o)
        return s + (-o)
    def __rsub__(s, o):
        return Iv.q(o) - s
    def __mul__(s, o):
        o = o if isinstance(o, Iv) else Iv.q(o)
        p = (s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi)
        return Iv(fl(min(p)), ce(max(p)))
    __rmul__ = __mul__
    def recip(s):
        if s.lo > 0:
            return Iv((ONE * ONE) // s.hi, -((-(ONE * ONE)) // s.lo))
        if s.hi < 0:
            return -((-s).recip())
        raise ZeroDivisionError("interval contains 0")
    def __truediv__(s, o):
        o = o if isinstance(o, Iv) else Iv.q(o)
        return s * o.recip()
    def __rtruediv__(s, o):
        return Iv.q(o) * s.recip()
    def f(s, x):
        return float(F(x, ONE))
    def __repr__(s):
        return "[%.12g, %.12g]" % (s.f(s.lo), s.f(s.hi))

HALVE = 14   # arguments here satisfy |x| < 16, so |x|/2^14 < 2^-10
DEG = 24

def _exp_point(m, upper):
    """Directed bound of exp(m/2^PREC) for m >= 0 (lower if not upper)."""
    assert m >= 0
    s = m >> HALVE if not upper else -((-m) >> HALVE)    # s/2^PREC, directed
    term, total = ONE, ONE
    for j in range(1, DEG + 1):
        prod = term * s
        term = (fl(prod) // j) if not upper else -((-ce(prod)) // j)
        total += term
    if upper:
        # remainder: sum_{j>DEG} s^j/j! <= 2 * s^(DEG+1)/(DEG+1)!  since s < 1/2
        rem = 2 * term * s
        total += -((-ce(rem)) // (DEG + 1)) + 1
    y = total
    for _ in range(HALVE):
        y = fl(y * y) if not upper else ce(y * y)
    return y

def iexp(x):
    def pt(m, upper):
        if m >= 0:
            return _exp_point(m, upper)
        # exp(-a) = 1/exp(a): lower bound uses upper bound of exp(a)
        e = _exp_point(-m, not upper)
        return (ONE * ONE) // e if not upper else -((-(ONE * ONE)) // e)
    return Iv(pt(x.lo, False), pt(x.hi, True))

def n(x):
    return (iexp(x) - 1).recip()

# exact constants (SI 2019 defining values)
qe = F(1602176634, 10**28); kb = F(1380649, 10**29); h = F(662607015, 10**42); K = F(10**7)
PI = Iv.hull(Iv.q(F("3.14159265358979323846264338327950288")),
             Iv.q(F("3.14159265358979323846264338327950289")))
E0, E1 = F(30, 100), F(35, 100)

def main(N):
    kt_h = Iv.q(kb * 1000 / qe); kt_c = Iv.q(kb * 300 / qe)
    measure = Iv.q(K * K * qe / h * (E1 - E0) / N) / (2 * PI)
    cells = []
    for i in range(N):
        a = E0 + (E1 - E0) * F(i, N); b = E0 + (E1 - E0) * F(i + 1, N)
        x = Iv.hull(Iv.q(a), Iv.q(b))
        cells.append((x, n(x / kt_h)))
    def calc(mu):
        Fs = Iv(0, 0); Qs = Iv(0, 0); d = Iv(0, 0)
        for E, nh in cells:
            nc = n((E - mu) / kt_c); j = nh - nc
            Fs = Fs + j; Qs = Qs + E * j
            d = d + j - mu * nc * (nc + 1) / kt_c
        return mu * Iv.q(qe) * measure * Fs, Iv.q(qe) * measure * Qs, d * measure * Iv.q(qe)
    lo = Iv.q(F("0.1717")); hi = Iv.q(F("0.1719"))
    _, _, dl = calc(lo); _, _, dh = calc(hi)
    P, Q, _ = calc(Iv.hull(lo, hi))
    eta = P / Q
    print("N =", N)
    print("dP/dmu at 0.1717:", dl)
    print("dP/dmu at 0.1719:", dh)
    print("P on bracket    :", P)
    print("Q on bracket    :", Q)
    print("eta on bracket  :", eta)
    def inside(iv, a, b):
        return Iv.q(F(a)).lo <= iv.lo and iv.hi <= Iv.q(F(b)).hi
    ok = (dl.lo > 0 and dh.hi < 0 and Q.lo > 0)
    if N == 4096:
        ok = ok and inside(dl, "2964", "3422") and inside(dh, "-3531", "-3071") \
             and inside(P, "110019", "110302") and inside(eta, "0.5303", "0.5325")
    print("CERTIFIED" if ok else "NOT CERTIFIED")
    return ok

if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 4096
    sys.exit(0 if main(N) else 1)
