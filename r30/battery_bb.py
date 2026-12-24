#!/usr/bin/env python3
"""Sec. 14.9.35 (p. 14483-14484), gap (G2): certified lower bound on the total action sum_i l_i of every
serial two-local support word of length m for full charging |000> -> |111> in the ideal serial action
model, using the exact finite-word criterion of Theorem 14.9.35.1:
   feasible(l)  <=>  exist probability vectors p^(0)=d_000, ..., p^(m)=d_111 and z >= 0 with, for every
   stage i and outside-string block B of S_i:  sum_B p^(i-1) = sum_B p^(i) = m_iB,
   z_ix^2 <= p^(i-1)_x p^(i)_x,  sum_B z_ix >= m_iB cos l_i.
Branch and bound over boxes of allocations l in [0, 1.5708]^m with rational ends.  On a box, with
c_i = cos l_i in [C1_i, C2_i] (exact rational outer enclosure), the LP relaxation
   * z^2 <= pq  ->  tangent cuts z <= (lam p + q/lam)/2 (valid for every lam > 0),
   * m c        ->  McCormick under-estimators (m in [0,1]),
   * l_i = arccos c_i >= chord of the concave arccos through rational points below its graph,
gives a lower bound for sum l_i over the box.  The bound is certified exactly from a rationalised dual
vector (weak duality over the variable box, Fractions); an infeasible relaxation is certified by an exact
Farkas vector.  Boxes with certified bound >= T are discarded, others bisected.  Completion proves
min sum l_i >= T for the word.  T < 3 arccos(1/sqrt 3) is checked exactly.  The floating LP solver
(HiGHS) only proposes dual vectors.
usage: battery_bb.py m word_index seconds
"""
import sys, time, itertools, math
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog

OUT = [2, 1, 0]                     # supports A={0,1}, B={0,2}, C={1,2}
STR = list(itertools.product((0, 1), repeat=3))
LMAX = F(15708, 10000)              # >= pi/2

def words(m):
    ws = []
    for tail in itertools.product((0, 1), repeat=m - 2):
        w = [0, 1]
        for t in tail: w.append([s for s in range(3) if s != w[-1]][t])
        ws.append(w)
    return ws
def cos_lower(x):
    x = F(x); s = F(0); term = F(1); k = 0
    while True:
        s += term if k % 2 == 0 else -term
        if k % 2 == 1 and k >= 9: return s
        term = term * x * x / ((2 * k + 1) * (2 * k + 2)); k += 1
def cos_upper(x):
    x = F(x); s = F(0); term = F(1); k = 0
    while True:
        s += term if k % 2 == 0 else -term
        if k % 2 == 0 and k >= 10: return s
        term = term * x * x / ((2 * k + 1) * (2 * k + 2)); k += 1
def acos_lower(C):
    """rational A <= arccos(C) for rational C in [-1,1]:  arccos C >= A  <=>  C <= cos A (A in [0,pi])"""
    C = F(C); a = math.acos(max(-1.0, min(1.0, float(C)))); d = 1e-12
    while True:
        A = F(max(0.0, a - d)).limit_denominator(10 ** 12)
        if A <= 0 or C <= cos_lower(A): return max(A, F(0))
        d *= 4

class Word:
    def __init__(self, w):
        self.w = w; m = self.m = len(w)
        self.np_ = 8 * (m - 1); self.nz = 8 * m; self.nv = self.np_ + self.nz + m
        self.static = []; self.cuts = set()
        for i in range(1, m): self.static.append(({self.pi(i, x): F(1) for x in range(8)}, F(1), 'eq'))
        for i in range(1, m + 1):
            for B in self.blocks(i):
                row = {}; rhs = F(0)
                for x in B:
                    for ii, sg in ((i - 1, 1), (i, -1)):
                        j = self.pi(ii, x)
                        if j is None: rhs -= sg * self.pc(ii, x)
                        else: row[j] = row.get(j, F(0)) + sg
                if row: self.static.append((row, rhs, 'eq'))
                else: assert rhs == 0
            for x in range(8): self.add_cut(i, x, F(1))
    def blocks(self, i):
        o = OUT[self.w[i - 1]]; return [[x for x in range(8) if STR[x][o] == b] for b in (0, 1)]
    def pi(self, i, x): return None if i in (0, self.m) else 8 * (i - 1) + x
    def pc(self, i, x): return F(int(STR[x] == ((0, 0, 0) if i == 0 else (1, 1, 1))))
    def zi(self, i, x): return self.np_ + 8 * (i - 1) + x
    def ci(self, i): return self.np_ + self.nz + i - 1
    def add_cut(self, i, x, lam):
        if (i, x, lam) in self.cuts: return False
        self.cuts.add((i, x, lam)); row = {self.zi(i, x): F(1)}; rhs = F(0)
        for ii, cf in ((i - 1, lam / 2), (i, 1 / (2 * lam))):
            j = self.pi(ii, x)
            if j is None: rhs += cf * self.pc(ii, x)
            else: row[j] = row.get(j, F(0)) - cf
        self.static.append((row, rhs, 'le')); return True
    def mass(self, i, B):
        row = {}; const = F(0)
        for x in B:
            j = self.pi(i - 1, x)
            if j is None: const += self.pc(i - 1, x)
            else: row[j] = row.get(j, F(0)) + 1
        return row, const
    def box_rows(self, C1, C2):
        R = []
        for i in range(1, self.m + 1):
            for B in self.blocks(i):
                mrow, mc = self.mass(i, B)
                if not mrow:   # constant mass: exact product mc * c
                    row = {self.zi(i, x): F(-1) for x in B}
                    if mc: row[self.ci(i)] = mc
                    R.append((row, F(0), 'le')); continue
                for (a, b, cc) in ((C1[i - 1], F(0), F(0)), (C2[i - 1], F(1), C2[i - 1])):
                    # McCormick: m c >= a m + b c - cc ; constraint  -sum z + a m + b c <= cc
                    row = {self.zi(i, x): F(-1) for x in B}
                    for j, v in mrow.items(): row[j] = row.get(j, F(0)) + a * v
                    if b: row[self.ci(i)] = row.get(self.ci(i), F(0)) + b
                    R.append((row, cc, 'le'))
        return R
    def lower_bound(self, box, T, rounds=8):
        m = self.m
        C1 = [cos_lower(b) for a, b in box]; C2 = [min(F(1), cos_upper(a)) for a, b in box]
        A1 = [acos_lower(c) for c in C1]; A2 = [acos_lower(c) for c in C2]
        slope = [(A2[i] - A1[i]) / (C2[i] - C1[i]) if C2[i] > C1[i] else F(0) for i in range(m)]
        f = {self.ci(i + 1): slope[i] for i in range(m)}; f0 = sum(A1[i] - slope[i] * C1[i] for i in range(m))
        lo = [F(0)] * self.nv; hi = [F(1)] * self.nv
        for i in range(m): lo[self.ci(i + 1)] = C1[i]; hi[self.ci(i + 1)] = C2[i]
        best = None
        for _ in range(rounds):
            R = self.static + self.box_rows(C1, C2)
            ub = [r for r in R if r[2] == 'le']; eq = [r for r in R if r[2] == 'eq']
            def mat(rs):
                A = np.zeros((len(rs), self.nv)); b = np.zeros(len(rs))
                for k, (row, rhs, _) in enumerate(rs):
                    for j, v in row.items(): A[k, j] = float(v)
                    b[k] = float(rhs)
                return A, b
            Aub, bub = mat(ub); Aeq, beq = mat(eq); cobj = np.zeros(self.nv)
            for j, v in f.items(): cobj[j] = float(v)
            bnds = [(float(lo[j]), float(hi[j])) for j in range(self.nv)]
            res = linprog(cobj, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=bnds, method='highs')
            if res.status == 2:
                return self.farkas(ub, eq, lo, hi, Aub, bub, Aeq, beq)
            if res.status != 0: return best
            yu = [max(F(0), F(-v).limit_denominator(10 ** 10)) for v in res.ineqlin.marginals]
            ye = [F(-v).limit_denominator(10 ** 10) for v in res.eqlin.marginals]
            lb = self.certify(f, f0, ub, eq, yu, ye, lo, hi)
            best = lb if best is None or lb > best else best
            if best >= T: return best
            x = res.x; added = False
            for i in range(1, m + 1):
                for xx in range(8):
                    pj = self.pi(i - 1, xx); qj = self.pi(i, xx)
                    p = float(self.pc(i - 1, xx)) if pj is None else x[pj]
                    q = float(self.pc(i, xx)) if qj is None else x[qj]
                    z = x[self.zi(i, xx)]
                    if z > 1e-7 and z * z > p * q * (1 + 1e-7):
                        lam = F(math.sqrt(max(q, 1e-9) / max(p, 1e-9))).limit_denominator(10 ** 4)
                        if lam > 0 and self.add_cut(i, xx, lam): added = True
            if not added: break
        return best
    def certify(self, f, f0, ub, eq, yu, ye, lo, hi):
        g = dict(f); yb = F(0)
        for y, (row, rhs, _) in list(zip(yu, ub)) + list(zip(ye, eq)):
            if y == 0: continue
            yb += y * rhs
            for j, v in row.items(): g[j] = g.get(j, F(0)) + y * v
        return f0 - yb + sum(v * (lo[j] if v >= 0 else hi[j]) for j, v in g.items())
    def farkas(self, ub, eq, lo, hi, Aub, bub, Aeq, beq):
        nv = self.nv; A = np.hstack([Aub, -np.ones((len(ub), 1))]); c = np.zeros(nv + 1); c[nv] = 1
        res = linprog(c, A_ub=A, b_ub=bub, A_eq=np.hstack([Aeq, np.zeros((len(eq), 1))]), b_eq=beq,
                      bounds=[(float(lo[j]), float(hi[j])) for j in range(nv)] + [(None, None)], method='highs')
        if res.status != 0: return None
        yu = [max(F(0), F(-v).limit_denominator(10 ** 10)) for v in res.ineqlin.marginals]
        for sg in (1, -1):
            ye = [sg * F(-v).limit_denominator(10 ** 10) for v in res.eqlin.marginals]
            if self.certify({}, F(0), ub, eq, yu, ye, lo, hi) > 0: return F(10 ** 6)   # certified infeasible box
        return None

def bb(word, T, deadline):
    W = Word(word); m = len(word); stack = [tuple((F(0), LMAX) for _ in range(m))]; nbox = 0
    while stack:
        if time.time() > deadline: return None, nbox
        box = stack.pop(); nbox += 1
        if sum(a for a, b in box) >= T: continue
        lb = W.lower_bound(box, T)
        if lb is not None and lb >= T: continue
        k = max(range(m), key=lambda j: box[j][1] - box[j][0]); a, b = box[k]
        if b - a < F(1, 10 ** 5): return False, nbox
        mid = (a + b) / 2
        for half in ((a, mid), (mid, b)):
            nb = list(box); nb[k] = half; stack.append(tuple(nb))
    return True, nbox

def main():
    m = int(sys.argv[1]); wi = int(sys.argv[2]); secs = float(sys.argv[3]); t0 = time.time()
    word = words(m)[wi]; name = ''.join('ABC'[s] for s in word); best = None
    for T in [F(272, 100), F(275, 100), F(278, 100), F(280, 100), F(282, 100), F(284, 100), F(285, 100), F(286, 100)]:
        assert cos_lower(T / 3) > 0 and cos_lower(T / 3) ** 2 > F(1, 3)      # T < 3 arccos(1/sqrt 3)
        ok, nbox = bb(word, T, t0 + secs)
        print('word %s (m=%d) T=%s: %s, boxes %d, %.0fs' % (name, m, T, ok, nbox, time.time() - t0), flush=True)
        if ok: best = T
        else: break
    if best is not None:
        print('CERTIFIED: 14.9 serial word %s (length %d; A={0,1}, B={0,2}, C={1,2}, up to relabelling): every feasible action allocation has '
              'sum l_i >= %s = %.2f (exact dual/Farkas-certified branch and bound on Theorem 14.9.35.1; sqrt(3)pi/2 = 2.7207, 3 arccos(1/sqrt3) = 2.8659)'
              % (name, m, best, float(best)), flush=True)
        print('SHARD battery m=%d word=%s T=%s' % (m, name, best), flush=True)
    else:
        print('FAILED: 14.9 word %s (m=%d): no threshold certified within %.0fs' % (name, m, secs), flush=True)

if __name__ == '__main__':
    main()
