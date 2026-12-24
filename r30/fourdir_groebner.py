#!/usr/bin/env python3
"""Sec. 3.x record T12a (p. 1397, App. G.30 p. 15387): bounded-degree exact search for a four-direction
common-tracking solution at asymmetric readouts t_c/P = 7/17.

G.30: m = 4 is achieved iff there are a real-on-circle Laurent unit vector n (degree N), Laurent scalars
f (degree d_f), s (degree d_s), a real 3x3 matrix M and b in R^3 with
   n(0)=n(P)=e_z, n(t_c)=-e_z, f(0)=1, f(t_c)=-1, s(0)=s(t_c)=0,  n' = 2[M(e_z - f n) + s b] x n.
With z = e^{2 pi i t/P} the factor P/pi is absorbed into M and b, so coefficientwise  i k n_k = [g x n]_k,
g = M(e_z - f n) + s b.  Real unknowns: n_0, f_0, s_0 real, n_k = a_k + i beta_k etc. (n_{-k} = conj n_k).
The readout z_c = e^{i theta}, theta = 14 pi/17, enters through cos(k theta) = T_k(c), sin(k theta) = sn U_{k-1}(c),
with c a root of the minimal polynomial of cos(14 pi/17) and sn^2 = 1 - c^2 (both signs of sn, i.e. both
t_c and P - t_c, are covered).  Gauge: rotations about e_z preserve the data, so b_2 = 0; the scaling
(s, b) -> (lam s, b/lam) fixes b_1 = 1 (case 1) or b_1 = 0, b_3 = 1 (case 2).  (b = 0 is excluded by
Thm 3.1.81.2, so the two cases are exhaustive.)
Singular computes a Groebner basis over Q.  A reduced basis {1} proves that no complex, hence no real,
solution of that degree type exists.  Otherwise (or on timeout) the triple is undecided.
usage: fourdir_groebner.py N d_f d_s seconds [sanity]
"""
import sys, subprocess, time, re, os
import sympy as sp

N, DF, DS = map(int, sys.argv[1:4]); SECS = float(sys.argv[4]); SANITY = len(sys.argv) > 5
c, sn = sp.symbols('c sn', real=True)
def T(k): return sp.chebyshevt(k, c)
def U(k): return sp.chebyshevu(k, c) if k >= 0 else sp.Integer(0)

def laurent(name, deg, vec=False):
    """coefficient dict k -> complex expression (sympy), for k in -deg..deg, real on circle"""
    comps = []
    for j in range(3 if vec else 1):
        co = {}; vs = []
        a0 = sp.Symbol('%s%d_0' % (name, j), real=True); vs.append(a0); co[0] = a0
        for k in range(1, deg + 1):
            a = sp.Symbol('%s%d_a%d' % (name, j, k), real=True); b = sp.Symbol('%s%d_b%d' % (name, j, k), real=True); vs += [a, b]
            co[k] = a + sp.I * b; co[-k] = a - sp.I * b
        comps.append((co, vs))
    return comps
def mulc(A, B):
    out = {}
    for i, x in A.items():
        for j, y in B.items(): out[i + j] = sp.expand(out.get(i + j, 0) + x * y)
    return out
def addc(*As):
    out = {}
    for A in As:
        for k, v in A.items(): out[k] = sp.expand(out.get(k, 0) + v)
    return out
def scal(a, A): return {k: sp.expand(a * v) for k, v in A.items()}
def cross(u, v):
    return [addc(mulc(u[1], v[2]), scal(-1, mulc(u[2], v[1]))), addc(mulc(u[2], v[0]), scal(-1, mulc(u[0], v[2]))),
            addc(mulc(u[0], v[1]), scal(-1, mulc(u[1], v[0])))]
def at1(co): return sp.expand(sum(co.values()))
def atzc(co):   # real value at z_c: sum_k co_k e^{ik theta}, using co_{-k} = conj(co_k)
    s = co[0]
    for k in [k for k in co if k > 0]:
        re, im = sp.expand(co[k]).as_real_imag()
        s += 2 * (re * T(k) - im * sn * U(k - 1))
    return sp.expand(s)

def system(case):
    nn = laurent('n', N, True); ff = laurent('f', DF)[0]; ss = laurent('s', DS)[0]
    n = [x[0] for x in nn]; f = ff[0]; s = ss[0]
    Mv = [[sp.Symbol('M%d%d' % (i, j), real=True) for j in range(3)] for i in range(3)]
    b = [sp.Integer(1), sp.Integer(0), sp.Symbol('b3', real=True)] if case == 1 else [sp.Integer(0), sp.Integer(0), sp.Integer(1)]
    unknowns = [v for x in nn for v in x[1]] + ff[1] + ss[1] + [v for r in Mv for v in r] + ([b[2]] if case == 1 else [])
    ez = [{0: sp.Integer(0)}, {0: sp.Integer(0)}, {0: sp.Integer(1)}]
    e_fn = [addc(ez[i], scal(-1, mulc(f, n[i]))) for i in range(3)]
    g = [addc(*[scal(Mv[i][j], e_fn[j]) for j in range(3)], scal(b[i], s)) for i in range(3)]
    rhs = cross(g, n)
    eqs = []
    for i in range(3):
        keys = set(rhs[i]) | set(n[i])
        for k in sorted(keys):
            if k < 0: continue
            e = sp.expand(sp.I * k * n[i].get(k, 0) - rhs[i].get(k, 0))
            re, im = e.as_real_imag()
            for q in (re, im):
                q = sp.expand(q)
                if q != 0: eqs.append(q)
    nd = addc(*[mulc(n[i], n[i]) for i in range(3)]); nd[0] = nd.get(0, 0) - 1
    for k in sorted(nd):
        if k < 0: continue
        re, im = sp.expand(nd[k]).as_real_imag()
        for q in (re, im):
            q = sp.expand(q)
            if q != 0: eqs.append(q)
    for i in range(3): eqs.append(at1(n[i]) - (1 if i == 2 else 0))
    eqs += [at1(f) - 1, at1(s)]
    if not SANITY:
        for i in range(3): eqs.append(atzc(n[i]) + (1 if i == 2 else 0))
        eqs += [atzc(f) + 1, atzc(s)]
    th = sp.Rational(14, 17) * sp.pi
    mp = sp.minimal_polynomial(sp.cos(th), c)
    eqs += [sp.expand(mp), sn ** 2 + c ** 2 - 1]
    return [sp.expand(e) for e in eqs], unknowns + [c, sn]

def run_singular(eqs, vars_, budget):
    names = [str(v).replace('_', 'x') for v in vars_]
    sub = {v: sp.Symbol(nm) for v, nm in zip(vars_, names)}
    polys = [str(sp.expand(e.subs(sub))).replace('**', '^') for e in eqs]
    scr = 'ring r = 0, (%s), dp;\noption(redSB);\nideal I = %s;\nideal G = std(I);\nprint(size(G)); print(G[1]);\nquit;\n' % (','.join(names), ',\n'.join(polys))
    fn = '/tmp/fd_%d.sing' % os.getpid(); open(fn, 'w').write(scr)
    try:
        out = subprocess.run(['timeout', str(int(budget)), 'Singular', '-q', fn], capture_output=True, text=True).stdout
    except Exception as e:
        return 'error %s' % e
    return out.strip()

t0 = time.time(); results = []
for case in (1, 2):
    eqs, vars_ = system(case)
    budget = max(30, (SECS - (time.time() - t0)) / (3 - case))
    out = run_singular(eqs, vars_, budget)
    unit = bool(re.match(r'^1\s+1$', out.replace('\n', ' ').strip()))
    results.append((case, len(eqs), len(vars_), unit, out[:80].replace('\n', ' | '), round(time.time() - t0)))
    print('N=%d d_f=%d d_s=%d case %d: %d equations, %d variables, GB=={1}: %s  [%s] %ds' % (N, DF, DS, *results[-1]), flush=True)
tag = 'SANITY (no t_c readout)' if SANITY else 't_c/P=7/17'
if all(r[3] for r in results):
    print('CERTIFIED: 3.x T12a (%s): no four-direction G.30 solution with deg n = %d, deg f = %d, deg s = %d '
          '(reduced Groebner basis {1} over Q in both gauge cases; no complex hence no real solution)' % (tag, N, DF, DS), flush=True)
else:
    print('UNDECIDED: 3.x T12a (%s) N=%d d_f=%d d_s=%d: %s' % (tag, N, DF, DS, '; '.join('case %d %s' % (r[0], 'unit' if r[3] else ('nonunit/timeout: ' + r[4])) for r in results)), flush=True)
