#!/usr/bin/env python3
"""R29 / Sec. 2.2 (T1c), p. 166 (2.2.167), App. G.19 p. 15380: finer rerun of the book's own
signed-Dyson upper certificate for the R07 full slew-limited exchange-waveform optimum F*.

The per-cell inequalities are exactly those of the archived NMQ_R10 sources (nmq_r10/r08_exchange.py
for the area-cell outer bound, nmq_r10/r10_dyson.py for the signed Dyson envelope; SHA-256 equal to
the archive's SHA256SUMS).  Only the resolution parameters change: N_A area cells (book: 256),
N_X phase cells per area cell (book: 128), N Dyson time cells (book: 64).  Every area cell gives an
independent rational upper bound for all admissible waveforms whose pulse area lies in that cell;
F* <= max over cells.  Exact integer / Fraction arithmetic (numpy int64 only for exact integer sums,
overflow-checked).  Book bracket: 0.93922897 <= F* <= 0.960814795.

Usage: python dyson_shard.py N_A N_X N shard nshards     (cells i with i % nshards == shard)
"""
import sys, time
from fractions import Fraction as F
from math import factorial, isqrt
import numpy as np
sys.path.insert(0, 'nmq_r10')
import r08_exchange as R8           # cos_bounds, cost_lower, sqrt_floor (Q = 10^10 inside)

N_A, N_X, N, SH, NSH = map(int, sys.argv[1:6]); T0 = time.time()
assert N ** 3 * 10 ** 9 < 2 ** 62, 'int64 overflow risk'
Amax = F(16571, 5000); Emax = F(43, 10)

def area_row(i):
    """exact copy of the loop body of r08_exchange.upper() with N_A, N_X as parameters"""
    Q = R8.Q
    c = F(73, 50); assert c * 3 - c * c / 2 == Amax and c * c * 3 - F(2, 3) * c ** 3 > Emax
    lambdas = [F(0), F(1, 8), F(1, 4), F(1, 3), F(3, 8), F(1, 2)]
    a = Amax * i / N_A; b = Amax * (i + 1) / N_A
    baselo = R8.cos_bounds(b / 2)[0]; basehi = R8.cos_bounds(a / 2)[1]
    sums = [0] * len(lambdas)
    for j in range(N_X):
        x0 = F(j, 2 * N_X); x1 = F(j + 1, 2 * N_X)
        g = max(0, R8.cos_bounds(b * (F(1, 2) - x0))[0] - basehi)
        cap = min(2 * Q, R8.sqrt_floor(4 * Q * Q * b * x1) + 1)
        for k, lam in enumerate(lambdas): sums[k] += R8.cost_lower(g, cap, lam)
    values = [F(3 * baselo, Q) + a * F(total, Q * N_X) - lam * Emax for total, lam in zip(sums, lambdas)]
    k = max(range(len(values)), key=values.__getitem__); I = values[k]
    b0 = F(9, 10); tail = sum(b0 ** j / factorial(j) for j in (3, 5, 7, 9)) + (b0 ** 11 / factorial(11)) / (1 - b0 * b0 / F(156))
    z = max(F(0), F(3, 10) * I - tail); assert z < 1
    sqrt_hi = F(R8.sqrt_floor((1 - z * z) * Q * Q) + 1, Q)
    fhi = min(F(1), (1 + sqrt_hi) ** 2 / 4)
    return a, b, I, fhi

# ---- r10_dyson.py module-level tables and per-row bound, with N as a parameter ----
Q = 100000; P = 10 ** 9
floor = lambda x: x.numerator // x.denominator
ceil = lambda x: -floor(-x)
G = 10000; M = 16668
cl = []; ch = []; sl = []; sh = []
for t_ in range(M + 1):
    t = F(t_, G); c = sum((-1) ** j * t ** (2 * j) / factorial(2 * j) for j in range(6)); s = sum((-1) ** j * t ** (2 * j + 1) / factorial(2 * j + 1) for j in range(6))
    cl.append(floor(P * c)); ch.append(ceil(P * (c + t ** 12 / factorial(12)))); sl.append(floor(P * s)); sh.append(ceil(P * (s + t ** 13 / factorial(13))))
cl, ch, sl, sh = map(lambda a: np.array(a, dtype=np.int64), (cl, ch, sl, sh))
def c_lo(a): return cl[(a * G + Q - 1) // Q]
def c_hi(a): return ch[(a * G) // Q]
def sin_lo(a):
    return np.where(a >= 0, np.minimum(sl[(np.abs(a) * G) // Q], sl[(np.abs(a) * G + Q - 1) // Q]), -np.where(np.abs(a) * 100000 >= 157079 * Q, P, np.maximum(sh[(np.abs(a) * G) // Q], sh[(np.abs(a) * G + Q - 1) // Q])))
ij = np.array([(i, j) for i in range(N) for j in range(i + 1)], dtype=int); ii, jj = ij.T; w2 = np.where(ii == jj, 1, 2)
_I, _J, _K = [], [], []
for i in range(N):
    jx, kx = np.tril_indices(i + 1)
    _I.append(np.full(len(jx), i)); _J.append(jx); _K.append(kx)
I3, J3, K3 = np.concatenate(_I), np.concatenate(_J), np.concatenate(_K); w3 = np.where(I3 == K3, 1, np.where((I3 == J3) | (J3 == K3), 3, 6))
assert w2.sum() == N ** 2 and w3.sum() == N ** 3
def pref(t):
    if t <= 1: return t * t
    if t <= 2: return 2 * t - 1
    return 4 - (3 - t) ** 2
def phase_at(t, a, b):
    rad = F(43, 10) - a * a / 3; assert rad >= 0
    r = F(isqrt(floor(Q * Q * t * (3 - t) / 3 * rad)) + 1, Q)
    lo = max(F(0), a - pref(3 - t), a * t / 3 - r)
    hi = min(b, pref(t), b * t / 3 + r)
    return floor(Q * lo), ceil(Q * hi)
def isum(x):
    v = int(np.sum(x, dtype=np.int64)); assert abs(v) < 2 ** 62; return v
def dyson_row(a, b, I_lower, fidelity_upper):
    al = floor(Q * a / 2); bh = ceil(Q * b / 2)
    nodes = [phase_at(F(3 * k, N), a, b) for k in range(N + 1)]; L = np.array([x[0] for x in nodes[:-1]]); H = np.array([x[1] for x in nodes[1:]])
    dl = np.maximum(0, L[ii] - H[jj]); dh = np.minimum(ceil(Q * b), H[ii] - L[jj]); arlo = np.maximum(-bh, al - dh); arhi = np.minimum(bh, bh - dl)
    absmax = np.maximum(np.abs(arlo), np.abs(arhi)); J2lo = F(isum(w2 * c_lo(absmax)) * 9, 2 * N * N * P)
    sinmin = np.minimum(sin_lo(arlo), sin_lo(arhi)); sinmin = np.where((arlo * 100000 <= -157079 * Q) & (arhi * 100000 >= -157080 * Q), -P, sinmin)
    Jslo = F(isum(w2 * sinmin) * 9, 2 * N * N * P)
    dl = np.maximum(L[K3], L[I3] - H[J3] + L[K3]); dh = np.minimum(H[I3], H[I3] - L[J3] + H[K3]); arlo = np.maximum(-bh, al - dh); arhi = np.minimum(bh, bh - dl)
    minabs = np.maximum(0, np.maximum(arlo, -arhi)); J3hi = F(isum(w3 * c_hi(minabs)) * 27, 6 * N ** 3 * P)
    d = F(3, 10); q = F(9, 10)
    even_tail = sum(q ** r / factorial(r) for r in (4, 6, 8, 10)) + q ** 12 / factorial(12) / (1 - q * q / F(182))
    odd_tail = q ** 7 / factorial(7) / (1 - q * q / F(72))
    zlo = max(F(0), d * I_lower - d ** 3 * J3hi + q ** 5 / factorial(5) * F(int(c_lo(bh)), P) - odd_tail)
    wupper = F(int(c_hi(al)), P) - d * d * J2lo + even_tail
    wlo = max(F(0), -wupper)
    sinupper = F(1) if bh * 100000 >= 157079 * Q else F(int(max(sh[(bh * G) // Q], sh[(bh * G + Q - 1) // Q])), P)
    xupper = sinupper - d * d * Jslo + even_tail
    Rr = zlo * zlo + wlo * wlo; assert Rr <= 1
    sq = F(isqrt(floor(P * P * (1 - Rr))) + 1, P)
    hi = (2 + 2 * min(sq, xupper) - Rr) / 4
    hi = min(hi, (1 + sinupper) ** 2 / 4, fidelity_upper)
    return hi

print(f'N_A={N_A} N_X={N_X} N={N} shard {SH}/{NSH}; tables ready t={time.time()-T0:.1f}s', flush=True)
worst = None; cnt = 0
for i in range(SH, N_A, NSH):
    a, b, I, fhi = area_row(i)
    hi = dyson_row(a, b, I, fhi); cnt += 1
    if worst is None or hi > worst[0]: worst = (hi, i, a, b)
    if cnt % 32 == 0: print(f'  {cnt} cells, current max {float(worst[0]):.10f} t={time.time()-T0:.0f}s', flush=True)
hi, i, a, b = worst
num = hi.numerator; den = hi.denominator
print(f'CERTIFIED: for every R07-admissible waveform with pulse area in the {cnt} cells i = {SH} mod {NSH} of [0, 16571/5000] split into {N_A}, '
      f'F <= {float(hi):.12f} (exact rational upper, worst cell i={i}, area in [{a}, {b}]); N_X={N_X}, N={N}')
print(f'  exact worst-cell bound = {num}/{den}')
print(f'SHARDMAX N_A={N_A} N_X={N_X} N={N} shard={SH}/{NSH} max={float(hi):.15f} ceil1e12={-(-num * 10**12 // den)}')
