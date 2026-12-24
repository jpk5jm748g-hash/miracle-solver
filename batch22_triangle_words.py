"""Three-cell, two-local serial-word search (Theorem 14.9.35.1, p. 14483) for words of
length m = 6..9, with an exact rational certificate for any improvement of the R4 upper
bound C T_inf / hbar <= 3 arccos(1/sqrt 3) = 3 atan(sqrt 2).

Model (as in search_r8_three.py of the archive): strings z in {0..7}, start 0 (000), end 7 (111).
Word letter j means a stage on the pair support omitting site j; bit j is preserved, so the
blocks of the stage are {z : bit j of z = b}, b = 0, 1. The stage action needed for a step
p -> q is max over blocks B with mass m_B > 0 of arccos( sum_{x in B} sqrt(p_x q_x) / m_B ).
Singleton terms are dominated by pair stages, so pair words suffice for upper bounds.

Usage:  python batch22_triangle_words.py M SHARD NSHARDS [STARTS]
Floating point is used only to find candidates. A candidate counts only if the exact
certificate below proves  sum of stage actions < 3 atan(sqrt 2)  with rational arithmetic.
Runtime: one shard with m = 7, 8 and 20 starts takes a few minutes.
"""
import sys, math, itertools, json
from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize, LinearConstraint, Bounds

# ---------------- exact interval tools ----------------
def isqrt_frac_lo(x, bits=200):
    """rational lower bound of sqrt(x), x >= 0 rational"""
    if x <= 0: return F(0)
    s = 1 << bits
    n = x.numerator * s * s // x.denominator
    return F(math.isqrt(n), s)

def isqrt_frac_hi(x, bits=200):
    if x <= 0: return F(0)
    s = 1 << bits
    n = -((-x.numerator * s * s) // x.denominator)
    r = math.isqrt(n)
    if r * r < n: r += 1
    return F(r, s)

def atan_bounds(t, terms=400):
    """Euler series atan t = sum_k c_k u_k, c_k = 4^k (k!)^2/(2k+1)!, u_k = t^{2k+1}/(1+t^2)^{k+1}.
    All terms >= 0 for t >= 0 and ratio of consecutive terms <= t^2/(1+t^2) =: r < 1,
    so tail after N terms <= last term * r/(1-r)."""
    assert t >= 0
    r = t * t / (1 + t * t)
    term = t / (1 + t * t)
    s = F(0)
    for k in range(terms):
        s += term
        term = term * F(2 * k + 2, 2 * k + 3) * r
    lo = s
    hi = s + term / (1 - r) if r < 1 else None
    return lo, hi

def arccos_hi(f):
    """upper bound of arccos(f) for rational lower bound f in [0,1]: arccos f = 2 atan sqrt((1-f)/(1+f))"""
    f = min(max(f, F(0)), F(1))
    t = isqrt_frac_hi((1 - f) / (1 + f))
    return 2 * atan_bounds(t)[1]

def target_lo():
    """lower bound of 3 arccos(1/sqrt3) = 3 atan(sqrt 2)"""
    return 3 * atan_bounds(isqrt_frac_lo(F(2)))[0]

# ---------------- word enumeration ----------------
def words(m):
    for w in itertools.product(range(3), repeat=m):
        if w[0] != 0 or set(w) != {0, 1, 2}: continue
        if any(w[j] == w[j + 1] for j in range(m - 1)): continue
        if w.index(1) > w.index(2): continue
        yield w

def stage_action_float(p, q, j):
    a = 0.0
    for b in (0, 1):
        B = [z for z in range(8) if (z >> j) & 1 == b]
        mp = sum(p[z] for z in B)
        mq = sum(q[z] for z in B)
        if mp <= 1e-15 or mq <= 1e-15: continue
        f = sum(math.sqrt(max(p[z] * q[z], 0)) for z in B) / math.sqrt(mp * mq)
        a = max(a, math.acos(min(1.0, max(-1.0, f))))
    return a

def optimize_word(w, rng, starts):
    m = len(w)
    # allowed support of p(i): bit w[0..i-1] processed; p(i) for 1<=i<=m-1 free with constraints
    n = 8 * (m - 1)
    def full(x):
        P = np.zeros((m + 1, 8)); P[0, 0] = 1; P[m, 7] = 1
        P[1:m] = x[:n].reshape(m - 1, 8); return P
    A = []; bvec = []
    for i, j in enumerate(w):
        for b in (0, 1):
            row = np.zeros(n + m); rhs = 0.0
            for z in range(8):
                if (z >> j) & 1 != b: continue
                if 1 <= i <= m - 1: row[8 * (i - 1) + z] += 1
                elif i == 0: rhs -= (1.0 if z == 0 else 0.0)
                if 1 <= i + 1 <= m - 1: row[8 * i + z] -= 1
                elif i + 1 == m: rhs += (1.0 if z == 7 else 0.0)
            A.append(row); bvec.append(rhs)
    A = np.array(A); bvec = np.array(bvec)
    def con(x):
        P = full(x); out = []
        for i, j in enumerate(w):
            for b in (0, 1):
                B = [z for z in range(8) if (z >> j) & 1 == b]
                out.append(sum(math.sqrt(max(P[i, z] * P[i + 1, z], 0)) for z in B)
                           - math.cos(x[n + i]) * sum(P[i, z] for z in B))
        return np.array(out)
    best = None
    for s in range(starts):
        x0 = np.r_[rng.random(n) / 8, rng.uniform(0.2, math.pi / 2, m)]
        try:
            r = minimize(lambda x: x[n:].sum(), x0, jac=lambda x: np.r_[np.zeros(n), np.ones(m)],
                         method='SLSQP', constraints=[LinearConstraint(A, bvec, bvec), {'type': 'ineq', 'fun': con}],
                         bounds=Bounds(np.zeros(n + m), np.r_[np.ones(n), np.full(m, math.pi / 2)]),
                         options={'maxiter': 300, 'ftol': 1e-12})
        except Exception:
            continue
        P = full(r.x)
        if np.max(abs(A @ r.x - bvec)) > 1e-7 or P.min() < -1e-9: continue
        act = sum(stage_action_float(P[i], P[i + 1], w[i]) for i in range(m))
        if best is None or act < best[0]: best = (act, P)
    return best

# ---------------- exact certificate ----------------
def certify(w, P, den=10**12):
    """Round to rationals, repair block masses exactly, bound the action from above."""
    m = len(w)
    Q = [[F(0)] * 8 for _ in range(m + 1)]; Q[0][0] = F(1); Q[m][7] = F(1)
    for i in range(1, m):
        for z in range(8):
            v = F(round(max(P[i][z], 0.0) * den), den)
            # p(i) must vanish where bit w[i] differs from target if i == m-1 (stage m maps to 111)
            Q[i][z] = v
        if i == m - 1:
            for z in range(8):
                if (z >> w[m - 1]) & 1 == 0: Q[i][z] = F(0)
        # repair: in each block of stage i-1 (bit w[i-1]) match mass of Q[i-1]
        j = w[i - 1]
        for b in (0, 1):
            B = [z for z in range(8) if (z >> j) & 1 == b]
            target = sum(Q[i - 1][z] for z in B); cur = sum(Q[i][z] for z in B)
            if target == 0:
                for z in B: Q[i][z] = F(0)
            elif cur == 0:
                return None
            else:
                for z in B: Q[i][z] = Q[i][z] * target / cur
    # check final stage masses
    j = w[m - 1]
    for b in (0, 1):
        B = [z for z in range(8) if (z >> j) & 1 == b]
        if sum(Q[m - 1][z] for z in B) != sum(Q[m][z] for z in B): return None
    total = F(0)
    for i in range(m):
        j = w[i]; worst = F(0)
        for b in (0, 1):
            B = [z for z in range(8) if (z >> j) & 1 == b]
            mB = sum(Q[i][z] for z in B)
            if mB == 0: continue
            f = sum(isqrt_frac_lo(Q[i][z] * Q[i + 1][z]) for z in B) / mB
            worst = max(worst, arccos_hi(f))
        total += worst
    return total, Q

def main():
    m = int(sys.argv[1]); shard = int(sys.argv[2]); ns = int(sys.argv[3])
    starts = int(sys.argv[4]) if len(sys.argv) > 4 else 20
    rng = np.random.default_rng(22000 + 97 * m + shard)
    T = target_lo(); res = []
    for k, w in enumerate(words(m)):
        if k % ns != shard: continue
        b = optimize_word(w, rng, starts)
        row = {'word': list(w), 'float_action': None if b is None else b[0]}
        if b is not None and b[0] < float(T) - 1e-9:
            c = certify(w, b[1])
            if c is not None and c[0] < T:
                row['certified_upper'] = str(c[0]); row['certified'] = True
                row['p'] = [[str(v) for v in r] for r in c[1]]
                print('CERTIFIED IMPROVEMENT', w, float(c[0]), flush=True)
        res.append(row); print(row['word'], row['float_action'], flush=True)
    json.dump({'m': m, 'shard': shard, 'target_lower_bound_float': float(T), 'rows': res},
              open(f'batch22_triangle_m{m}_s{shard}.json', 'w'), indent=1)

if __name__ == '__main__':
    main()
