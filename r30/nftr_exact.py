#!/usr/bin/env python3
"""Sec. 7.8.22-7.8.27 (pp. 6762, 6797, 6804): exact-arithmetic re-execution of the V8 (Table 7.8.29)
and V9 (Table 7.8.34, global efficiency enclosure) interval certificates of the NFTR archive.

No floating-point arithmetic and no mpmath are used in any bound.  Every quantity is an interval
[lo/2^P, hi/2^P] with Python integers lo, hi, and every operation rounds outward by exact integer
floor/ceiling (book Lemma 3).  exp and log are enclosed by the Taylor / artanh series with the
explicit remainders of Lemmas 1-2; pi by the Machin formula with alternating-series bounds.
Grid points are the same binary64 numbers as in the archived programs, used as exact dyadic
rationals (they only choose the cells; cover of each domain is checked exactly).

The cell structure, the tau<=1 rule, the analytic k tail (Theorem 36), the concavity tangent bound
(V8) and the signed fractional-objective test P - eta Q <= 0 (Theorem 40) are those of the book;
only the arithmetic layer is replaced.

usage:  nftr_exact.py v8 <cand 0..8> [ne nu]          (Table 7.8.29 row)
        nftr_exact.py v9 <cand 0..8> [ne nu nv ng]    (Table 7.8.34 row)
"""
import sys, time, json
from fractions import Fraction as F
from math import isqrt
from multiprocessing import Pool
import numpy as np   # only np.linspace, to reproduce the archived binary64 grid points

P = 112
ONE_ = 1 << P

# ---------------------------------------------------------------- exact dyadic interval layer
def fl(q):
    q = F(q); return (q.numerator << P) // q.denominator
def cl(q):
    q = F(q); return -((-q.numerator << P) // q.denominator)
def ivq(q): return (fl(q), cl(q))
def ivq2(a, b): return (fl(a), cl(b))
def add(a, b): return (a[0] + b[0], a[1] + b[1])
def sub(a, b): return (a[0] - b[1], a[1] - b[0])
def neg(a): return (-a[1], -a[0])
def _fl(x): return x >> P
def _cl(x): return -((-x) >> P)
def mul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(p) >> P, -((-max(p)) >> P))
def mulpos(a, b):            # b[0] >= 0
    lo = a[0] * (b[0] if a[0] >= 0 else b[1]); hi = a[1] * (b[1] if a[1] >= 0 else b[0])
    return (lo >> P, -((-hi) >> P))
def sq(a):
    l, h = a
    if l >= 0: return (l * l >> P, -((-h * h) >> P))
    if h <= 0: return (h * h >> P, -((-l * l) >> P))
    return (0, -((-max(l * l, h * h)) >> P))
def inv(b):
    assert b[0] > 0
    return ((ONE_ * ONE_) // b[1], -((-ONE_ * ONE_) // b[0]))
def div(a, b): return mul(a, inv(b))
def posdiv(a, b):            # a, b >= 0 in value
    assert b[0] > 0
    return (max(0, (max(a[0], 0) << P) // b[1]), -((-(a[1] << P)) // b[0]))
def scal(k, a):              # exact integer times interval
    return (k * a[0], k * a[1]) if k >= 0 else (k * a[1], k * a[0])
def tofrac(a): return F(a[0], ONE_), F(a[1], ONE_)
def dec(q, d, up):           # outward decimal string of a Fraction
    s = 10 ** d; n = q.numerator * s
    k = -((-n) // q.denominator) if up else n // q.denominator
    neg_ = k < 0; k = abs(k); t = str(k).rjust(d + 1, '0')
    return ('-' if neg_ else '') + t[:-d] + '.' + t[-d:]
def ivdec(a, d=6):
    lo, hi = tofrac(a); return '[%s, %s]' % (dec(lo, d, False), dec(hi, d, True))

# ---------------------------------------------------------------- Lemma 1 (exp), Lemma 2 (log), pi
NT = 40
REM_EXP = F(1, 1);
for k in range(1, NT + 2): REM_EXP /= k
REM_EXP = cl(REM_EXP * F(NT + 2, NT + 1))          # t^(n+1)/(n+1)! (n+2)/(n+1) <= this, t <= 1
def exp_iv(q):
    """enclosure of e^q for an exact rational q"""
    q = F(q); y = abs(q); m = 0
    while y > (1 << m): m += 1
    t = y / (1 << m); tl, th = fl(t), cl(t)
    lo = ONE_; hi = ONE_
    for k in range(NT, 0, -1):
        lo = ONE_ + (tl * lo >> P) // k
        prod = -((-th * hi) >> P); hi = ONE_ + -((-prod) // k)
    hi += REM_EXP
    for _ in range(m):
        lo = lo * lo >> P; hi = -((-hi * hi) >> P)
    if q < 0: return inv((lo, hi))
    return (lo, hi)
NL = 60
def _atanh2(t):              # 2 artanh t enclosure for rational 0 <= t <= 1/3
    tl, th = fl(t), cl(t); t2l = tl * tl >> P; t2h = -((-th * th) >> P)
    lo = 0; hi = 0
    for j in range(NL, -1, -1):
        lo = ONE_ // (2 * j + 1) + (t2l * lo >> P)
        hi = -((-ONE_) // (2 * j + 1)) + -((-t2h * hi) >> P)
    lo = 2 * (tl * lo >> P); hi = 2 * -((-th * hi) >> P)
    rem = cl(2 * F(1, 3) ** (2 * NL + 3) / ((2 * NL + 3) * (1 - F(1, 9))))
    return (lo, hi + rem)
LN2 = _atanh2(F(1, 3))
def log_iv(x):
    x = F(x); assert x > 0
    k = x.numerator.bit_length() - x.denominator.bit_length()
    x0 = x / F(2) ** k
    while x0 >= 2: x0 /= 2; k += 1
    while x0 < 1: x0 *= 2; k -= 1
    return add(scal(k, LN2), _atanh2((x0 - 1) / (x0 + 1)))
def _atan_bounds(x, n=60):   # alternating series, x = 1/5 or 1/239
    s = F(0); terms = []
    for j in range(n):
        s += F((-1) ** j) * x ** (2 * j + 1) / (2 * j + 1); terms.append(s)
    return min(terms[-1], terms[-2]), max(terms[-1], terms[-2])
a5 = _atan_bounds(F(1, 5)); a239 = _atan_bounds(F(1, 239))
PI = ivq2(16 * a5[0] - 4 * a239[1], 16 * a5[1] - 4 * a239[0])
assert tofrac(PI)[1] - tofrac(PI)[0] < F(1, 10 ** 30)

# ---------------------------------------------------------------- model constants (V8 = archive certify_tpv_v8.py)
Eg = F('.35'); Eb = F('.75'); S = F('.5'); epsb = F('12.3201'); epsh = F(4); d = F('2e-8')
Eunit = F('1.602176634e-19'); kbe = F('1.380649e-23') / Eunit; h = F('6.62607015e-34')
TH = 1000; TC = 300; J0 = F(10); nide = F(2); aux = F(500); bypass = F(10000)
C = mulpos(ivq(Eunit ** 2 / (8 * h * d * d)), inv(PI))
CANDS = [(p, g) for p in ['.40', '.45', '.50'] for g in ['.03', '.06', '.10']]

G = {}
def setup(ne, nu):
    xf = [F(float(t)) for t in np.linspace(.35000001, .74999999, ne + 1)]
    xs = [Eg] + xf + [Eb]; assert all(a < b for a, b in zip(xs, xs[1:]))
    E = [ivq2(a, b) for a, b in zip(xs, xs[1:])]; de = [ivq(b - a) for a, b in zip(xs, xs[1:])]
    def er(z): return add(ivq(epsb), mulpos(log_iv((Eb ** 2 - z * z) / (z * z - Eg ** 2)), ivq(S)))
    erv = [er(z) for z in xf]
    re = [(erv[i + 1][0], erv[i][1]) for i in range(ne)]        # er is decreasing on (Eg,Eb)
    b = mulpos(PI, ivq(S)); r2 = []
    for a in re:
        a = add(a, ivq(1)); den = add(sq(a), sq(b))
        r2.append((sub(ivq(1), div(scal(2, a), den)), posdiv(scal(2, b), den)))
    uf = [F(float(t)) for t in np.linspace(0, 24, nu + 1)]; assert uf[0] == 0 and uf[-1] == 24
    ex = [exp_iv(-t) for t in uf]
    v = [(ex[j + 1][0], ex[j][1]) for j in range(nu)]
    w = [ivq((uf[j + 1] ** 2 - uf[j] ** 2) / 2) for j in range(nu)]
    G.update(xs=xs, xf=xf, E=E, de=de, r2=r2, v=v, w=w, ne=ne, nu=nu)

def _spec_rows(args):
    i0, i1, a, s, ri, g, tU = args
    xf, r2, v, w = G['xf'], G['r2'], G['v'], G['w']; vw = list(zip(v, w)); one = ONE_
    out = []
    for i in range(i0, i1):
        x = ivq2(xf[i], xf[i + 1]); bb = sub(ivq(s), sq(x)); im = mulpos(x, ivq(g))
        den = add(sq(bb), sq(im))
        r1 = (add(ivq(ri), div(mul(ivq(a), bb), den)), posdiv(mulpos(im, ivq(a)), den))
        r2re, r2im = r2[i]
        rsre = sub(mul(r1[0], r2re), mul(r1[1], r2im)); rsim = add(mul(r1[0], r2im), mul(r1[1], r2re))
        num = scal(4, mulpos(r1[1], r2im)); num = (max(num[0], 0), num[1])
        n0, n1 = num; c0, c1 = rsre; s0, s1 = rsim
        zl = 0; zh = 0
        for (v0, v1), (w0, w1) in vw:
            nl = n0 * v0 >> P; nh = -((-n1 * v1) >> P)
            # 1 - rsre*v
            pa = c0 * (v0 if c0 >= 0 else v1); pb = c1 * (v1 if c1 >= 0 else v0)
            al = one - (-((-pb) >> P)); ah = one - (pa >> P)
            if al >= 0: d0 = al * al >> P; d1 = -((-ah * ah) >> P)
            elif ah <= 0: d0 = ah * ah >> P; d1 = -((-al * al) >> P)
            else: d0 = 0; d1 = -((-max(al * al, ah * ah)) >> P)
            ql = s0 * (v0 if s0 >= 0 else v1) >> P; qh = -((-(s1 * (v1 if s1 >= 0 else v0))) >> P)
            if ql >= 0: e0 = ql * ql >> P; e1 = -((-qh * qh) >> P)
            elif qh <= 0: e0 = qh * qh >> P; e1 = -((-ql * ql) >> P)
            else: e0 = 0; e1 = -((-max(ql * ql, qh * qh)) >> P)
            d0 += e0; d1 += e1
            if nl > d0: d0 = nl                       # exact tau <= 1 (book)
            tl = (nl << P) // d1 if nl > 0 else 0
            if d0 > 0:
                th = -((-(nh << P)) // d0)
                if th > one: th = one
            else: th = one
            zl += tl * w0 >> P; zh += -((-th * w1) >> P)
        out.append((zl, zh + tU))
    return out

def spectrum(p, g, procs=4):
    p = F(p); g = F(g); a = 2 * epsh * p * p / (epsh + 1) ** 2; s = epsh * p * p / (epsh + 1); ri = (epsh - 1) / (epsh + 1)
    R1 = ri + a / (g * Eg); R2 = add(ivq(1), scal(2, inv(mulpos(PI, ivq(S))))); R = mulpos(R2, ivq(R1))
    e24 = exp_iv(-24); Re = mulpos(R, e24); assert Re[1] < ONE_ // 2
    tU = 16 * 25 * Re[1]; edge = cl(288) + tU
    ne = G['ne']; ch = [(i, min(i + 64, ne), a, s, ri, g, tU) for i in range(0, ne, 64)]
    with Pool(procs) as pool: rows = [r for part in pool.map(_spec_rows, ch) for r in part]
    return [(0, edge)] + rows + [(0, edge)]

def bose_pts(V, T, xs):      # enclosures of 1/(exp((t-V)/(kT))-1) at the points
    out = []
    for t in xs:
        e = exp_iv((t - V) / (kbe * T)); dd = sub(e, ivq(1)); out.append(inv(dd))
    return out
def cells_dec(pts): return [(pts[k + 1][0], pts[k][1]) for k in range(len(pts) - 1)]   # decreasing function

# ---------------------------------------------------------------- V8 (Table 7.8.29)
TABLE29 = {('.40', '.03'): ('43.955', '46.186'), ('.40', '.06'): ('43.847', '45.376'), ('.40', '.10'): ('41.249', '42.443'),
           ('.45', '.03'): ('103.140', '110.925'), ('.45', '.06'): ('88.457', '92.719'), ('.45', '.10'): ('72.965', '75.619'),
           ('.50', '.03'): ('113.298', '123.291'), ('.50', '.06'): ('103.154', '109.026'), ('.50', '.10'): ('88.844', '92.705')}
# nominated voltages (bracket l, evaluated vm, bracket u) from the archived tpv_v8_certificate.json; only nominations
V8NOM = {('.40', '.03'): ('0.198256', '0.200256', '0.202256'), ('.40', '.06'): ('0.202873', '0.203873', '0.204873'),
         ('.40', '.10'): ('0.205855', '0.206855', '0.207855'), ('.45', '.03'): ('0.206995', '0.208995', '0.210995'),
         ('.45', '.06'): ('0.207672', '0.209672', '0.211672'), ('.45', '.10'): ('0.209759', '0.210759', '0.211759'),
         ('.50', '.03'): ('0.215581', '0.219581', '0.223581'), ('.50', '.06'): ('0.216158', '0.218158', '0.220158'),
         ('.50', '.10'): ('0.215178', '0.217178', '0.219178')}
def v8_at(V, W, hot):
    xs, E, de = G['xs'], G['E'], G['de']
    cold = cells_dec(bose_pts(V, TC, xs)); kT = ivq(kbe * TC)
    j = (0, 0); dj = (0, 0); q = (0, 0)
    for k in range(len(E)):
        base = mulpos(W[k], de[k]); diff = sub(hot[k], cold[k])
        der = div(mulpos(cold[k], add(ivq(1), cold[k])), kT)
        j = add(j, mul(base, diff)); dj = add(dj, mulpos(der, base)); q = add(q, mul(mulpos(base, E[k]), diff))
    j = mulpos(j, C); dj = neg(mulpos(dj, C)); q = mulpos(q, C)
    ex = exp_iv(V / (nide * kbe * TC)); jnr = mulpos(sub(ex, ivq(1)), ivq(J0)); djnr = div(mulpos(ex, ivq(J0)), ivq(nide * kbe * TC))
    Vi = ivq(V); Pw = sub(mulpos(sub(j, jnr), Vi), ivq(aux)); dP = add(sub(j, jnr), mulpos(sub(dj, djnr), Vi))
    return Pw, dP, q, j, jnr

def run_v8(ci, ne, nu):
    t0 = time.time(); setup(ne, nu); p, g = CANDS[ci]; W = spectrum(p, g)
    print('spectrum done', time.time() - t0, flush=True)
    hot = cells_dec(bose_pts(F(0), TH, G['xs']))
    l, vm, u = map(F, V8NOM[(p, g)])
    lo = v8_at(l, W, hot); hi = v8_at(u, W, hot); c = v8_at(vm, W, hot)
    ok_bracket = lo[1][0] > 0 and hi[1][1] < 0
    pd = mul(c[1], ivq2(l - vm, u - vm)); up = c[0][1] + max(0, pd[1])
    Pint = (c[0][0], up); tl, tu = TABLE29[(p, g)]
    ok_table = ok_bracket and tofrac(Pint)[0] >= F(tl) * 1000 and tofrac(Pint)[1] <= F(tu) * 1000
    eff = div(c[0], add(c[2], ivq(bypass))); exe = div(eff, ivq(1 - F(TC, TH)))
    rec = dict(table='7.8.29', cand=[p, g], ne=ne, nu=nu, bracket=[str(l), str(u)], dP_at_l=ivdec(lo[1], 3), dP_at_u=ivdec(hi[1], 3),
               net_power_W_m2=ivdec(Pint, 3), heat_at_vm=ivdec(c[2], 3), eff_bypass=ivdec(eff, 6), exergy_bypass=ivdec(exe, 6),
               power_at_vm=ivdec(c[0], 3), table_kW_m2=[tl, tu], elapsed=round(time.time() - t0, 1))
    print('RESULT', json.dumps(rec), flush=True)
    tag = 'p=%s eV, gamma=%s eV' % (p, g)
    if ok_table:
        print('CERTIFIED: Table 7.8.29 %s: global-voltage max net output in %s W/m2 (exact dyadic arithmetic, %d energy x %d transverse cells; '
              'dP/dV>0 at %s V, <0 at %s V, concave tangent bound) inside the printed [%s,%s] kW/m2' % (tag, ivdec(Pint, 3), ne + 2, nu, l, u, tl, tu), flush=True)
        if (p, g) == ('.50', '.03'):
            print('CERTIFIED: Table 7.8.29 winner witness V=%s V: heat %s W/m2, net efficiency with 10 kW/m2 bypass %s, exergy efficiency %s (exact arithmetic)' %
                  (vm, ivdec(c[2], 3), ivdec(eff, 6), ivdec(exe, 6)), flush=True)
        print('SHARD v8 %s lo=%s hi=%s' % (ci, dec(tofrac(Pint)[0], 3, False), dec(tofrac(Pint)[1], 3, True)), flush=True)
    else:
        print('FAILED: Table 7.8.29 %s: bracket_ok=%s, exact interval %s vs printed [%s,%s] kW/m2' % (tag, ok_bracket, ivdec(Pint, 3), tl, tu), flush=True)

# ---------------------------------------------------------------- V9 (Table 7.8.34, Theorem 40)
TABLE34 = {('.40', '.03'): ('6.5028', '6.7035'), ('.40', '.06'): ('6.4620', '6.6117'), ('.40', '.10'): ('6.0986', '6.2208'),
           ('.45', '.03'): ('13.2763', '13.8300'), ('.45', '.06'): ('11.7371', '12.0719'), ('.45', '.10'): ('10.0142', '10.2454'),
           ('.50', '.03'): ('14.1815', '14.8490'), ('.50', '.06'): ('13.1755', '13.6036'), ('.50', '.10'): ('11.7075', '12.0142')}
# archived witness voltages (binary64 values of np.linspace(.12,.30,181)) and witness geometry x = 19.975 nm
V9WIT = {('.40', '.03'): 82, ('.40', '.06'): 86, ('.40', '.10'): 89, ('.45', '.03'): 94, ('.45', '.06'): 94, ('.45', '.10'): 94,
         ('.50', '.03'): 105, ('.50', '.06'): 103, ('.50', '.10'): 102}

# geometry: verbatim Fraction definitions of the archive integrate_tpv_support_v8.py / advance_v7.py
PI_L = F('3.14159265358979323846264338327950288'); PI_U = PI_L + F(1, 10 ** 35)
assert ivq(PI_L)[0] <= PI[0] and PI[1] <= ivq(PI_U)[1]
CP_L = PI_L * F('6.62607015e-34') * 299792458 / 480; CP_U = PI_U * F('6.62607015e-34') * 299792458 / 480
EP_L = F('8.8541878127e-12'); EP_U = F('8.8541878230e-12')
def sqrt_bounds(v):
    assert v >= 0
    m = 10 ** 24; n = isqrt((v.numerator * m * m) // v.denominator); return F(n, m), F(n + 1, m)
Eg_ = F('2e11'); kap = F(3); dt = F(700); w_ = F('1e-7'); alpha = F('3e-6'); dc = F('1e-9'); db = F('1e-9'); dT = F('4e-9')
lmin = F('2e-7'); sigma = F('5e8'); cap = F('.05'); Dp = F('4e11') * F('1e-6') ** 3 / (12 * (1 - F('.2') ** 2)); p0 = F(10000); patch = F('.3'); aspect = 800
th_ = dT / (alpha * dt)
def box(a, b):
    X = a / F(10 ** 9); Y = b / F(10 ** 9); La = aspect * X; Lb = aspect * Y; Pa = La + 2 * w_; Pb = Lb + 2 * w_
    pl = CP_L / Y ** 4 + EP_L * patch ** 2 / (2 * Y ** 2) + p0; pu = CP_U / X ** 4 + EP_U * patch ** 2 / (2 * X ** 2) + p0
    fl_ = pl * La ** 2; fu = pu * Lb ** 2; b0, _ = sqrt_bounds(PI_L ** 2 * Eg_ * w_ ** 4 / (6 * fu)); _, b1 = sqrt_bounds(PI_U ** 2 * Eg_ * w_ ** 4 / (6 * fl_))
    ll = min(4 * Eg_ * w_ * w_ * dc / fu, b0, th_); lu = min(4 * Eg_ * w_ * w_ * dc / fl_, b1, th_)
    bl = pl * La ** 4 / (36 * Dp); bu = pu * Lb ** 4 / (36 * Dp); fa = (La / Pa) ** 2; fb = (Lb / Pb) ** 2; deru = 4 * CP_U / X ** 5 + EP_U * patch ** 2 / X ** 3
    return dict(La=La, Pa=Pa, Pb=Pb, fl=fl_, fu=fu, ll=ll, lu=lu, bl=bl, bu=bu, fa=fa, fb=fb, deru=deru)
def fscale(x):
    f = (aspect * x / (aspect * x + 200)) ** 2; return f, f * (20 / (x + 14)) ** 2
def candidate(x):
    b = box(x, x); l = F(int(b['ll'] * 10 ** 9), 10 ** 9)
    comp = b['fu'] * l / (4 * Eg_ * w_ * w_); buck = PI_L ** 2 * Eg_ * w_ ** 4 / (12 * l * l); contraction = b['deru'] * (b['La'] ** 4 / (36 * Dp) + l * b['La'] ** 2 / (4 * Eg_ * w_ * w_))
    if not (l >= lmin and b['bu'] <= db and b['fu'] / (4 * w_ * w_) <= sigma and 1 - b['fa'] <= cap and buck >= b['fu'] / 2 and comp <= dc and alpha * dt * l <= dT and contraction < 1): return None
    f, s = fscale(x); leak = 4 * w_ * w_ * kap * dt / (l * b['Pa'] ** 2)
    return dict(x=x, scale=s, active_fraction=f, leak=leak, length=l)
def geom(N):
    vals = []; step = F(30, N)
    for i in range(N):
        a = F(10) + i * step; b = a + step; g = box(a, b)
        if g['bl'] > db or g['lu'] < lmin or g['fl'] / (4 * w_ ** 2) > sigma or 1 - g['fb'] > cap: continue
        fa, sa = fscale(a); fb, sb = fscale(b)
        leaklo = 4 * w_ ** 2 * kap * dt / (g['lu'] * g['Pb'] ** 2)
        vals.append((fl(fa), cl(sa), fl(sb), fl(leaklo)))   # f lower, s upper, s lower, leak lower
    return vals

def _resid_rows(args):
    c0, c1, etas = args
    vs, ep, nr, ee, hot, base, E, Gm = G['vs'], G['ep'], G['nr'], G['ee'], G['hot'], G['base'], G['Ecell'], G['Gm']
    out = []
    for c in range(c0, c1):
        Vlo, Vhi = fl(vs[c]), cl(vs[c + 1]); q = (ep[c + 1][0], ep[c][1]); nlo = nr[c][0]
        zs = []
        for k in range(len(E)):
            dd = mulpos(ee[k], q); dd = (dd[0] - ONE_, dd[1] - ONE_); assert dd[0] > 0
            cold = inv(dd); diff = sub(hot[k], cold); zs.append(mulpos(diff, base[k]))
        nrlo = max(0, Vlo * max(0, nlo) >> P)
        res = []
        for eta in etas:
            el, eh = fl(eta), cl(eta); acc = 0
            for k, z in enumerate(zs):
                e0, e1 = E[k]
                cf = (Vlo - (-((-eh * e1) >> P)), Vhi - (el * e0 >> P))
                acc += -((-max(cf[0] * z[0], cf[0] * z[1], cf[1] * z[0], cf[1] * z[1])) >> P)
            best = None
            for f_lo, s_hi, s_lo, lk in Gm:
                ma = acc * s_hi if acc >= 0 else acc * s_lo
                t = -((-ma) >> P) - (nrlo * f_lo >> P) - (500 << P) - (el * lk >> P)
                if best is None or t > best: best = t
            res.append(best)
        out.append(res)
    return out

def jq_point(V):
    E = G['Ecell']; base = G['base']; hot = G['hot']; ee = G['ee']
    q = exp_iv(-V / (kbe * TC)); J = (0, 0); Q = (0, 0)
    for k in range(len(E)):
        dd = mulpos(ee[k], q); dd = (dd[0] - ONE_, dd[1] - ONE_); assert dd[0] > 0
        z = mulpos(sub(hot[k], inv(dd)), base[k]); J = add(J, z); Q = add(Q, mulpos(z, E[k]))
    nr = mulpos(sub(exp_iv(V / (nide * kbe * TC)), ivq(1)), ivq(J0))
    return J, Q, nr

def run_v9(ci, ne, nu, nv, ng):
    t0 = time.time(); setup(ne, nu); p, g = CANDS[ci]; W = spectrum(p, g)
    print('spectrum done', round(time.time() - t0, 1), flush=True)
    xs = G['xs']; E = G['E']; de = G['de']
    eep = [exp_iv(t / (kbe * TC)) for t in xs]; ee = [(eep[k][0], eep[k + 1][1]) for k in range(len(E))]
    hot = cells_dec(bose_pts(F(0), TH, xs)); base = [mulpos(mulpos(W[k], de[k]), C) for k in range(len(E))]
    vcut = F(float(.349)); vs = [F(float(t)) for t in np.linspace(0, .349, nv + 1)]; assert vs[0] == 0 and vs[-1] == vcut
    ep = [exp_iv(-t / (kbe * TC)) for t in vs]; nr = [mulpos(sub(exp_iv(t / (nide * kbe * TC)), ivq(1)), ivq(J0)) for t in vs]
    Gm = geom(ng)
    G.update(vs=vs, ep=ep, nr=nr, ee=ee, hot=hot, base=base, Ecell=E, Gm=Gm)
    tl, tu = TABLE34[(p, g)]; etas = [F(tu) / 100] + ([F('0.14848938')] if (p, g) == ('.50', '.03') else [])
    ch = [(c, min(c + 8, nv), etas) for c in range(0, nv, 8)]
    with Pool(4) as pool: rows = [r for part in pool.map(_resid_rows, ch) for r in part]
    resmax = [max(r[i] for r in rows) for i in range(len(etas))]
    print('residuals done', round(time.time() - t0, 1), flush=True)
    # cutoff: J - Jnr < 0 at V = vcut (then no positive power for V >= vcut; Theorem 40 proof)
    Jc, Qc, nrc = jq_point(vcut); cut_ok = Jc[1] < nrc[0]
    # witness (lower bound): archived witness voltage and geometry x = 19.975 nm, exact
    Vw = F(float(np.linspace(.12, .30, 181)[V9WIT[(p, g)]])); xw = F(3995, 200)
    wg = candidate(xw); assert wg is not None
    J, Q, nrw = jq_point(Vw); Vi = ivq(Vw)
    PP = sub(sub(mulpos(mulpos(J, Vi), ivq(wg['scale'])), mulpos(mulpos(nrw, Vi), ivq(wg['active_fraction']))), ivq(500))
    QQ = add(mulpos(Q, ivq(wg['scale'])), ivq(wg['leak'])); assert PP[0] > 0 and QQ[0] > 0
    eta_lo = F(PP[0], 1) / F(QQ[1], 1)
    ok_low = eta_lo >= F(tl) / 100; ok_up = all(r < 0 for r in resmax)
    rec = dict(table='7.8.34', cand=[p, g], ne=ne + 2, nu=nu, nv=nv, ng=ng, geometry_cells_after_pruning=len(Gm), etas=[str(e) for e in etas],
               max_residual_upper_W_m2=[dec(F(r, ONE_), 6, True) for r in resmax], cutoff_J_minus_Jnr_upper=dec(F(Jc[1] - nrc[0], ONE_), 3, True),
               witness_V=str(Vw), witness_x_nm=str(xw), witness_power=ivdec(PP, 3), witness_heat=ivdec(QQ, 3), eta_lower=dec(eta_lo, 10, False),
               table_percent=[tl, tu], elapsed=round(time.time() - t0, 1))
    print('RESULT', json.dumps(rec), flush=True)
    tag = 'p=%s eV, gamma=%s eV' % (p, g)
    if ok_low and ok_up and cut_ok:
        print('CERTIFIED: Table 7.8.34 %s: max efficiency over continuous bias in [0,0.349] (J-Jnr<0 beyond) and %d reduced-geometry cells lies in '
              '[%s, %s] (exact arithmetic: witness eta >= %s at V=%s, x=19.975 nm; max of P-eta*Q over all %dx%d cells <= %s W/m2 < 0 at eta=%s)'
              % (tag, len(Gm), F(tl) / 100, F(tu) / 100, dec(eta_lo, 8, False), dec(Vw, 17, False), nv, len(Gm), dec(F(resmax[0], ONE_), 4, True), F(tu) / 100), flush=True)
        if len(etas) > 1:
            print('CERTIFIED: global efficiency enclosure endpoint: winner p=.50 eV, gamma=.03 eV satisfies sup P/Q <= 0.14848938 (max residual <= %s W/m2 < 0) '
                  'and witness eta >= %s >= 0.14181516; witness power %s W/m2, heat %s W/m2' %
                  (dec(F(resmax[1], ONE_), 4, True), dec(eta_lo, 10, False), ivdec(PP, 3), ivdec(QQ, 3)), flush=True)
        print('SHARD v9 %d lo=%s hi=%s' % (ci, dec(eta_lo, 10, False), str(F(tu) / 100)), flush=True)
    else:
        print('FAILED: Table 7.8.34 %s: lower_ok=%s upper_ok=%s cutoff_ok=%s (%s)' % (tag, ok_low, ok_up, cut_ok, json.dumps(rec)), flush=True)

if __name__ == '__main__':
    mode = sys.argv[1]; ci = int(sys.argv[2]); a = list(map(int, sys.argv[3:]))
    if mode == 'v8': run_v8(ci, *(a or [2048, 2048]))
    else: run_v9(ci, *(a or [4096, 4096, 698, 3000]))
