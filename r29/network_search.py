#!/usr/bin/env python3
"""R29 / Sec. 6.1 p. 5443 (App. G.46): certified lower bounds eta*_n >= w for the lossless network
minimax eta*(G=1, B=1/4) = sup over passive lossless no-direct-path two-ports of
inf_{|delta|<=B} |S21(i delta)|^2, using parity cascades S21 = (A1 - A2)/2 with all-pass factors
a_d(s) = (s-d)/(s+d), a_{d,b}(s) = ((s-d)^2+b^2)/((s+d)^2+b^2) and the exact rate budget
2 (sum_pairs 2d + sum_singles d) = G = 1 (book p. 5462, G.46).

Floating point is used ONLY to search for parameters.  The parameters are then rounded to
rationals, the budget is restored exactly, and the claim inf_{0<=delta<=1/4} |A1-A2|^2/4 >= w is
proved by the exact Sturm certificate of batch09_network.py (rational arithmetic; zero real roots
of Pi_w(y) on (0, 1/16] and positive endpoint values).  Book bracket: tanh^2(pi) = 0.99255805
<= eta* < 0.996935241.  Any certified w > 0.9925580500 would show the lower end is not sharp.

Usage: python network_search.py n seconds
"""
import sys, time, math
from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize
from batch09_network import certify

TANH2PI_UP = F(99255805, 10**8)   # tanh(pi)^2 = 0.992558049..., rounded up
n = int(sys.argv[1]); BUDGET_S = float(sys.argv[2]) if len(sys.argv) > 2 else 720.0
T0 = time.time(); B = 0.25
grid = np.linspace(0.0, B, 2049); s = 1j * grid

def patterns(n):
    q = (n - 1) // 2; out = []
    k1, k2 = q + 1, q
    for s1 in (k1 % 2, k1 % 2 + 2):
        for s2 in (k2 % 2, k2 % 2 + 2):
            if s1 <= k1 and s2 <= k2:
                out.append(((k1 - s1) // 2, s1, (k2 - s2) // 2, s2))
    return out

def unpack(x, pat):
    p1, s1, p2, s2 = pat; nf = p1 + s1 + p2 + s2
    y = x[:nf]; w = np.exp(y - y.max()); w = w / w.sum()
    shares = list(w); bs = np.exp(x[nf:])
    pairs1 = []; singles1 = []; pairs2 = []; singles2 = []; k = 0; kb = 0
    for _ in range(p1): pairs1.append((shares[k] / 4, bs[kb])); k += 1; kb += 1
    for _ in range(s1): singles1.append(shares[k] / 2); k += 1
    for _ in range(p2): pairs2.append((shares[k] / 4, bs[kb])); k += 1; kb += 1
    for _ in range(s2): singles2.append(shares[k] / 2); k += 1
    return pairs1, singles1, pairs2, singles2

def allpass(pairs, singles, s):
    A = np.ones_like(s)
    for d, b in pairs: A = A * ((s - d) ** 2 + b * b) / ((s + d) ** 2 + b * b)
    for d in singles: A = A * (s - d) / (s + d)
    return A

def bandmin(pairs1, singles1, pairs2, singles2):
    v = np.abs(allpass(pairs1, singles1, s) - allpass(pairs2, singles2, s)) ** 2 / 4
    return v.min()

def search(pat, seconds, rng):
    p1, s1, p2, s2 = pat; nf = p1 + s1 + p2 + s2; nb = p1 + p2
    best = (-1, None); t1 = time.time()
    while time.time() - t1 < seconds:
        x0 = np.r_[rng.normal(0, 1, nf), np.log(rng.uniform(0.02, 0.32, nb))]
        f = lambda x: -bandmin(*unpack(x, pat))
        r = minimize(f, x0, method='Nelder-Mead', options={'maxiter': 3000 * (nf + nb), 'xatol': 1e-10, 'fatol': 1e-12})
        r = minimize(f, r.x, method='Nelder-Mead', options={'maxiter': 3000 * (nf + nb), 'xatol': 1e-12, 'fatol': 1e-14})
        if -r.fun > best[0]: best = (-r.fun, r.x)
    return best

def rationalize(params, den=10**7):
    pairs1, singles1, pairs2, singles2 = params
    R = lambda v: F(int(round(float(v) * den)), den)
    P1 = [(R(d), R(b)) for d, b in pairs1]; S1 = [R(d) for d in singles1]
    P2 = [(R(d), R(b)) for d, b in pairs2]; S2 = [R(d) for d in singles2]
    # restore the budget exactly on the largest single (or largest pair width)
    used = 2 * (sum(2 * d for d, _ in P1 + P2) + sum(S1 + S2))
    excess = used - 1
    if S2: k = max(range(len(S2)), key=lambda i: S2[i]); S2[k] -= excess / 2
    elif S1: k = max(range(len(S1)), key=lambda i: S1[i]); S1[k] -= excess / 2
    else:
        k = max(range(len(P1)), key=lambda i: P1[i][0]); P1[k] = (P1[k][0] - excess / 4, P1[k][1])
    assert 2 * (sum(2 * d for d, _ in P1 + P2) + sum(S1 + S2)) == 1
    if any(d <= 0 for d, _ in P1 + P2) or any(d <= 0 for d in S1 + S2): return None
    return P1, S1, P2, S2

# certifier regression on the book's 7-state design (book value 0.9921)
e1, c1 = F(2098, 10**6), F(253094, 10**6); e2, c2 = F(113972, 10**6), F(228457, 10**6); e3, c3 = F(20425, 10**6), F(257161, 10**6)
e4 = F(1, 2) - 2 * (e1 + e2 + e3)
chk = certify([(e1, c1), (e2, c2)], [], [(e3, c3)], [e4], F(9921, 10000))
assert chk[0] == 1 and chk[3], chk
print('certifier regression: book 7-state design certified at w = 0.9921', flush=True)

rng = np.random.default_rng(6100 + n)
pats = patterns(n); per = BUDGET_S / len(pats); overall = None
for pat in pats:
    val, x = search(pat, per, rng)
    if x is None: continue
    params = unpack(x, pat)
    print(f'n={n} pattern (pairs1,singles1,pairs2,singles2)={pat}: float band minimum {val:.10f} t={time.time()-T0:.0f}s', flush=True)
    Rp = rationalize(params)
    if Rp is None: print('  rationalization left the feasible set'); continue
    P1, S1, P2, S2 = Rp
    fl = bandmin([(float(d), float(b)) for d, b in P1], [float(d) for d in S1], [(float(d), float(b)) for d, b in P2], [float(d) for d in S2])
    w = F(int(math.floor((fl - 2e-6) * 10**8)), 10**8); ok = False
    for _ in range(6):
        if w <= 0: break
        bud, deg, nroots, ok = certify(P1, S1, P2, S2, w)
        if ok: break
        w -= F(1, 10**5)
    if ok:
        print(f'CERTIFIED: eta*_{n}(G=1,B=1/4) >= {w} = {float(w):.8f}  [pattern {pat}; exact Sturm: 0 roots on (0,1/16]]')
        print(f'  parameters: pairs1={[(str(d), str(b)) for d, b in P1]} singles1={[str(d) for d in S1]} pairs2={[(str(d), str(b)) for d, b in P2]} singles2={[str(d) for d in S2]}')
        if overall is None or w > overall: overall = w
    else:
        print(f'  pattern {pat}: certification failed near w={float(w):.8f}')
if overall is None:
    print(f'FAILED: n={n}: no certified design'); sys.exit(1)
print(f'CERTIFIED: best for n={n}: eta* >= eta*_{n} >= {overall} ({float(overall):.8f}); '
      + ('EXCEEDS tanh^2(pi): the book lower bound is not sharp' if overall > TANH2PI_UP else 'below tanh^2(pi) = 0.99255805 (no improvement of the book bracket)'))
