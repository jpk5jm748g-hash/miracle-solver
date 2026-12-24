#!/usr/bin/env python3
"""UQST Sec. 3.11 (ii): certified exclusion of a 99% bare return on finite
(gamma,u) cells of the complementary region (R31).

Model (book p.2916, V32): b h_gamma = b(V + A/gamma), A = sum_i X_i, V = sum_{i<j} w_ij n_i n_j,
w_ij = (ell/r_ij)^6 from the integer coordinates of Table S3 (p.2838), psi = Xi_7 (Table III,
p.2734), u = b t, b = 5420503/4.1^6 rad/us.  Open system: any Lindblad rates in the V31/V32 box at
tau_m = 147 us, lambda <= 1.25; the book's coherent comparison (p.2918) gives
F_open(u) <= F_coh(u) + 14 r_max u / b.

Method (all theorem-bearing quantities exact integers / Fractions):
 * centre epsilon_c = 1/gamma_c = off/(Delta*D) exactly; quantized diagonal Vt;
   Ht = Vt + epsilon_c A is exactly symmetric; its step matrix Bt = Delta*Ht has integer entries / D.
 * fixed-point Taylor steps exp(-i Bt) of order M with floor rounding; explicit rounding propagation
   bound C*sqrt(2N) per step, Taylor tail, norm induction, overflow checks.
 * for gamma in the cell |1/gamma - epsilon_c| <= eta, Duhamel:
   |a_gamma(u) - a_c(u)| <= u*dV + eta * int_0^u ||A phi_c(s)|| ds, the integral bounded from the
   computed ||A phi|| at the grid (exact integer norms) and the Lipschitz constant 14 sigma_t.
 * between grid points |d a/du| <= sigma_gamma = sqrt(Var V + 6/gamma^2) (parity identity).
Output: CERTIFIED line per cell: F_open < 99/100 for every gamma in the cell and every u in [2,U_cert].
"""
import sys, json, time, os
from fractions import Fraction as Q
from math import factorial, isqrt
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import model as Mo

N = 1 << 14; S = 10**9; D = 2 * 10**7; WD = 10**12; DEN = 5          # Delta = 1/5
DELTA = Q(1, DEN); MORD = 18
IX = np.arange(N, dtype=np.int64)
VW = np.zeros(N, dtype=np.int64)
for (i, j), w in Mo.W.items():
    VW += (w.numerator * WD // w.denominator) * ((IX >> i) & 1) * ((IX >> j) & 1)
assert int(VW.max()) < 27 * WD
assert (DEN * WD) % D == 0
DIAG = (VW - 13 * WD) // ((DEN * WD) // D)          # floor of (VW/WD-13)*Delta*D, exact int64 (no overflow)
assert int(np.abs(DIAG).max()) < 14 * D // DEN
# |V_i - 13 - DIAG_i/(Delta D)| <= 91/WD + 1/(Delta D)
DV = Q(91, WD) + Q(DEN, D)
ids = np.array(list(Mo.VEC), dtype=np.int64); cf = np.array(list(Mo.VEC.values()), dtype=np.int64)

def exact_constants():
    p = {m: Q(c * c, 140) for m, c in Mo.VEC.items()}
    E = {m: Mo.energy(m) for m in Mo.VEC}
    mu = sum(p[m] * E[m] for m in p); varV = sum(p[m] * (E[m] - mu) ** 2 for m in p)
    # ||A psi||^2 exactly and parity <psi|A|psi> = 0
    img = {}
    for m, c in Mo.VEC.items():
        for i in range(14):
            img[m ^ (1 << i)] = img.get(m ^ (1 << i), 0) + c
    assert not any(k in Mo.VEC for k in img)          # A psi orthogonal to psi (N=3,5 sectors)
    a2 = Q(sum(v * v for v in img.values()), 140)
    # quantized-diagonal variance (exact)
    dq = {m: Q(int(DIAG[m]), DEN * 0 + 1) / (DELTA * D) for m in Mo.VEC}
    muq = sum(p[m] * dq[m] for m in p); varq = sum(p[m] * (dq[m] - muq) ** 2 for m in p)
    return varV, a2, varq, mu

VARV, A2, VARQ, MU = exact_constants()
assert A2 == 6 and VARV < Q(1, 25)

def sqrt_up(x, sc=10**12):
    x = Q(x); return Q(isqrt(x.numerator * sc * sc // x.denominator) + 1, sc)
def sqrt_lo(x, sc=10**12):
    x = Q(x); return Q(isqrt(x.numerator * sc * sc // x.denominator), sc)
def up(x, sc=10**15):
    x = Q(x); return Q(-((-x.numerator * sc) // x.denominator), sc)

def rounding_constant(beta):
    C = Q(0)
    for k in range(1, MORD + 1):
        for j in range(1, k + 1):
            C += beta ** (k - j) * Q(factorial(j), factorial(k))
    return C

def tail(beta):
    t = beta ** (MORD + 1) / factorial(MORD + 1)
    return t / (1 - beta / (MORD + 2))

PERM = [IX ^ (1 << b) for b in range(14)]
def step_np(R, I, diag, off, M, lim):
    rr = R.copy(); ii = I.copy(); tr = R.copy(); ti = I.copy(); ok = True
    for k in range(1, M + 1):
        sr = tr[PERM[0]].copy(); si = ti[PERM[0]].copy()
        for p in PERM[1:]: sr += tr[p]; si += ti[p]
        vr = off * sr + diag * tr; vi = off * si + diag * ti
        tr, ti = vi // (D * k), (-vr) // (D * k)
        rr += tr; ii += ti
        if max(int(np.abs(tr).max()), int(np.abs(ti).max())) > lim: ok = False
    return rr, ii, ok
def anorm_np(R, I):
    sr = R[PERM[0]].copy(); si = I[PERM[0]].copy()
    for p in PERM[1:]: sr += R[p]; si += I[p]
    sr >>= 20; si >>= 20
    return int((sr * sr).sum() + (si * si).sum())

try:
    import numba
    @numba.njit(cache=True)
    def step(R, I, diag, off, M, lim):
        n = R.shape[0]
        tr = R.copy(); ti = I.copy(); rr = R.copy(); ii = I.copy()
        nr = np.empty(n, np.int64); ni = np.empty(n, np.int64)
        Dd = 20000000
        ok = True
        for k in range(1, M + 1):
            mx = 0
            for x in range(n):
                sr = 0; si = 0
                for b in range(14):
                    y = x ^ (1 << b)
                    sr += tr[y]; si += ti[y]
                vr = off * sr + diag[x] * tr[x]
                vi = off * si + diag[x] * ti[x]
                # (-i)(vr + i vi) = vi - i vr
                nr[x] = vi // (Dd * k); ni[x] = (-vr) // (Dd * k)
            for x in range(n):
                tr[x] = nr[x]; ti[x] = ni[x]; rr[x] += nr[x]; ii[x] += ni[x]
                a = nr[x] if nr[x] >= 0 else -nr[x]
                c = ni[x] if ni[x] >= 0 else -ni[x]
                if a > mx: mx = a
                if c > mx: mx = c
            if mx > lim: ok = False
        return rr, ii, ok
    @numba.njit(cache=True)
    def anorm(R, I):
        n = R.shape[0]; s = 0
        for x in range(n):
            sr = 0; si = 0
            for b in range(14):
                y = x ^ (1 << b); sr += R[y]; si += I[y]
            sr = sr >> 20; si = si >> 20
            s += sr * sr + si * si
        return s
    JIT = True
except ImportError:
    JIT = False
    step, anorm = step_np, anorm_np
assert D == 20000000

def cell(off, h, U, verbose=False):
    """cell epsilon in [(off-h),(off+h)]/(Delta D), centre epsilon_c=off/(Delta D)."""
    t0 = time.time()
    eps_c = Q(off * DEN, D); eta = Q(h * DEN, D)
    elo, ehi = eps_c - eta, eps_c + eta
    assert elo > 0
    gmin = 1 / ehi
    rowinf = int(np.abs(DIAG).max()) + 14 * off
    beta = Q(rowinf, D); assert beta < Q(14, 5)
    C = rounding_constant(beta); tl = tail(beta)
    LIM = (2**63 - 1) // (rowinf + 1) - 1
    assert LIM > 60 * S
    sigt = sqrt_up(VARQ + eps_c ** 2 * A2)                 # trajectory speed (quantized model)
    sigg = sqrt_up(VARV + 6 / gmin ** 2)                   # true model, any gamma in cell
    errstep = up(C * sqrt_up(2 * N) + tl * 13 * S)        # absolute units, ||Phi_num|| <= 13 S
    R = np.zeros(N, np.int64); I = np.zeros(N, np.int64); R[ids] = cf * S
    nsteps = int(U * DEN)
    assert nsteps * errstep < S                            # keeps ||Phi_num|| <= sqrt(140)S + S < 13 S
    sq140 = sqrt_lo(140)                                   # lower bound: divisions round up
    def anorm_up(R, I, err):
        s = anorm(R, I)
        return up((2**20 * (sqrt_up(s) + sqrt_up(2 * N)) + 14 * err) / (sq140 * S))
    Iint = Q(0); err = Q(0); prevA = anorm_up(R, I, err)
    worst = Q(0); worst_u = None; ucert = None; status = 'COMPLETE'
    trace = []; winmax = {}
    first = int(2 * DEN)                                   # grid index of u=2
    rbound = 14 * Mo.RMAX / Mo.B
    for j in range(1, nsteps + 1):
        R, I, ok = step(R, I, DIAG, off, MORD, LIM)
        if not ok: status = 'OVERFLOW_GUARD'; break
        err += errstep
        A_now = anorm_up(R, I, err)
        Iint = up(Iint + DELTA * (max(prevA, A_now) + 14 * sigt * DELTA / 2))
        prevA = A_now
        if j < first: continue
        re = int(cf @ R[ids]); im = int(cf @ I[ids])
        amp = up(Q(isqrt(re * re + im * im) + 1, 140 * S) + err / (sq140 * S))
        u = j * DELTA
        bnd = up(amp + u * DV + eta * Iint + sigg * DELTA / 2)
        F = up(min(Q(1), bnd) ** 2 + rbound * (u + DELTA / 2))
        if F > worst: worst, worst_u = F, u
        wk = int(u // 250); winmax[wk] = max(winmax.get(wk, 0.0), float(amp))
        if verbose and j % DEN == 0: trace.append((float(u), float(amp), float(bnd), float(F)))
        if F >= Q(99, 100):
            status = 'STOP_AT'; break
        ucert = u + DELTA / 2
    out = dict(eps=[str(elo), str(ehi)], gamma=[str(1 / ehi), str(1 / elo)],
               gamma_float=[float(1 / ehi), float(1 / elo)], u_cert=str(ucert) if ucert else None,
               u_cert_float=float(ucert) if ucert else None, U_target=str(U), status=status,
               max_F_upper=float(worst), at_u=float(worst_u) if worst_u else None,
               final_state_err=float(err / (sq140 * S)), eta_integral=float(eta * Iint),
               I_int=float(Iint), beta=float(beta), secs=round(time.time() - t0, 1), jit=JIT)
    if verbose: out['trace'] = trace
    out['window_max_amp_250'] = [round(winmax[k], 6) for k in sorted(winmax)]
    if ucert is not None:
        print(f"CERTIFIED: 3.11ii bare-C6 cell gamma in [{float(1/ehi):.9f},{float(1/elo):.9f}] "
              f"(exact 1/gamma in [{elo},{ehi}]): F_open < 99/100 for every rate in the tau_m=147us, lambda<=1.25 box "
              f"and every u in [2,{ucert}] (t <= {float(ucert/Mo.B):.6f} us); max upper bound {float(worst):.6f} at u={float(worst_u)}; "
              f"status {status}", flush=True)
    else:
        print(f"FAILED: 3.11ii cell gamma in [{float(1/ehi)},{float(1/elo)}] status {status}", flush=True)
    return out

def plan(h, lo_unit, hi_unit):
    """centres off_k = lo_unit + h + 2hk covering [lo_unit, hi_unit] in units 1/(Delta D)."""
    offs = []; o = lo_unit + h
    while o - h < hi_unit:
        offs.append(o); o += 2 * h
    return offs

if __name__ == '__main__':
    # args: h U shard nshard [nproc]
    h = int(sys.argv[1]); U = Q(sys.argv[2]); shard = int(sys.argv[3]); nsh = int(sys.argv[4])
    nproc = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    unit = Q(DEN, D)
    lo_unit = int(Q(1, 470) / unit)                       # floor: covers gamma <= 470
    hi_unit = -(-Q(1, 20).numerator * D // (Q(1, 20).denominator * DEN))   # ceil of (1/20)/unit
    offs = plan(h, lo_unit, hi_unit)
    assert offs[0] - h <= lo_unit and offs[-1] + h >= hi_unit
    if len(sys.argv) > 6: offs = [int(x) for x in sys.argv[6].split(',')]
    mine = offs[shard::nsh]
    print(f"plan: {len(offs)} cells, half-width {h} units = {float(h*unit):.3e} in 1/gamma; shard {shard}/{nsh}: {len(mine)} cells; U={U}; JIT={JIT}; "
          f"VarV~{float(VARV):.9f}, ||A psi||^2={A2}, mu={float(MU):.9f}", flush=True)
    if JIT:   # bitwise cross-check of the JIT kernel against the plain numpy kernel
        R0 = np.zeros(N, np.int64); I0 = np.zeros(N, np.int64); R0[ids] = cf * S
        for o in (mine[0], 199856, 8654):
            a1 = step(R0, I0, DIAG, o, MORD, 10**18); a2 = step_np(R0, I0, DIAG, o, MORD, 10**18)
            assert (a1[0] == a2[0]).all() and (a1[1] == a2[1]).all()
            assert anorm(a1[0], a1[1]) == anorm_np(a1[0], a1[1])
        print('JIT kernel bitwise identical to numpy kernel on test steps', flush=True)
    res = []
    if nproc > 1:
        from multiprocessing import Pool
        with Pool(nproc) as pool:
            res = pool.starmap(cell, [(o, h, U) for o in mine])
    else:
        res = [cell(o, h, U) for o in mine]
    print('JSON ' + json.dumps(res), flush=True)
