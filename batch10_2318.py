#!/usr/bin/env python3
"""batch10 / item 2318 (book p. 5145, Sec. 5.9.29.4, Table "R26 transverse secant").

Removes the condition "conditional on correctly ordered floating-point eigenvalues"
by a rigorous enclosure of EVERY eigenvalue of the finite Galerkin matrix H_M(a)
(R23/R26 2x2x2 two-channel Moebius cluster, N_up=N_down=1, total boson number <= M,
transverse Peierls field A_y(x)=a(-1)^x on the y seam), followed by rigorous
enclosures of the finite-matrix 300 K free energy, the omitted-eigenvalue thermal
weight beyond the lowest K=48 levels, and the finite secant
    S(a) = [F(a)+F(-a)-2F(0)]/a^2 = 2[F(a)-F(0)]/a^2
(F(-a)=F(a) exactly, because H_M(-a) is the complex conjugate of H_M(a)).

Certified claim (for each (M,a) run; the secant when run with --secant):
  (i)   lam_i(H_exact) in [lo_i, hi_i] for all i (ascending order, multiplicities counted);
  (ii)  sum_{i>48} e^{-(lam_i-lam_1)/kT} / sum_{i<=48} e^{-(lam_i-lam_1)/kT} <= printed upper bound,
        which is asserted to be <= 1.05 x the table value (3.3e-24 for M=1, 5.7e-13 for M=2);
  (iii) F_M(a) in [F_lo, F_hi] (finite matrix, all eigenvalues, no truncation of the spectrum);
  (iv)  the table secant value lies in the certified secant interval (with 1e-6 print rounding).

Method (all bounds a posteriori, valid for any floating-point eigensolver output):
  * H_exact is the matrix with the decimal model constants g=0.32, Omega=0.30, sigma=0.15,
    t=(0.504,0.324,0.288), U0=0.07, U1=0.016 and exact transcendental entries.  Every stored
    float entry is compared with a 50-digit Decimal evaluation of its exact value; with
    eta >= max row sum |H_float-H_exact| one has ||H_exact-H_float||_2 <= eta (Hermitian).
    All exact nonzero positions are inside the float pattern (checked on the 256x256
    electronic block and the coupling table directly).
  * Q,Lam from scipy eigh.  alpha >= ||Q^*Q-I||_2 bounded by ||fl(Q^*Q)-I||_F plus the
    complex-dot rounding bound 2*gamma_{n+2}*||Q||_F^2 (Higham, Accuracy and Stability of
    Numerical Algorithms, 2nd ed., Sec. 3.1, 3.6).  R = HQ-Q Lam: ||R||_2 <= ||fl(R)||_F +
    2*gamma_{m+4}(||H||_inf+max|Lam|)||Q||_F, m = max nonzeros per row.
  * With shift c: Q^*(H-c)Q = (Lam-c) + Q^*R + G(Lam-c), G=Q^*Q-I, so by Weyl the i-th
    eigenvalue mu_i of Q^*(H-c)Q lies within xi = sqrt(1+alpha)||R|| + alpha*max|Lam-c|
    of Lam_i-c; by Ostrowski's theorem (Horn-Johnson, Matrix Analysis, 2nd ed., Thm 4.5.9)
    mu_i = theta_i (lam_i(H)-c) with theta_i in [1-alpha,1+alpha].
  * F is increasing in each eigenvalue; exp/ln are evaluated with Python's decimal module
    (correctly rounded) at 40 digits, plus an explicit 1e-25 eV margin.
Run time: M=1 a few seconds; M=2 one dense 11,520-dimensional Hermitian eigensolve per
field value (minutes, ~5 GB RAM) -> run on GitHub Actions, one job per (M,a).
Usage:  python batch10_2318.py --M 1 --secant 0.035
        python batch10_2318.py --M 2 --secant 0.035      (and 0.0175, 0.00875)
"""
import argparse, itertools, math, sys, json
from decimal import Decimal as D, getcontext
import numpy as np
from scipy.sparse import kron, csr_matrix, diags, eye, coo_matrix
from scipy.linalg import eigh

getcontext().prec = 50
U = 2.0 ** -53
OMEGA, G, SIGMA, T, U0, U1 = .3, .32, .15, (.504, .324, .288), .07, .016
DOMEGA, DG, DSIGMA, DT, DU0, DU1 = D('0.3'), D('0.32'), D('0.15'), (D('0.504'), D('0.324'), D('0.288')), D('0.07'), D('0.016')
CELLS = [(x, y, z) for x in range(2) for y in range(2) for z in range(2)]
IXCELL = {r: i for i, r in enumerate(CELLS)}
ORBS = [(r, a) for r in CELLS for a in (0, 1)]
IXORB = {o: i for i, o in enumerate(ORBS)}
NC, NO = len(CELLS), len(ORBS); NE = NO * NO
K_LOW = 48
TABLE = {1: {'missing': 3.3e-24, 'secant': {0.035: 20.246511}},
         2: {'missing': 5.7e-13, 'secant': {0.035: 20.127014, 0.0175: 20.160934, 0.00875: 20.169407}}}

# ---------- Decimal helpers ----------
def dpi():
    getcontext().prec += 10
    def atan_inv(n):
        x = D(1) / n; x2 = x * x; s = x; t = x; k = 1
        while True:
            t = -t * x2; k += 2; term = t / k
            if abs(term) < D(10) ** -(getcontext().prec + 2): break
            s += term
        return s
    p = 16 * atan_inv(5) - 4 * atan_inv(239)
    getcontext().prec -= 10
    return +p
PI = dpi()
def dcos(x):
    s = D(0); t = D(1); k = 0
    while abs(t) > D(10) ** -60:
        s += t; t = -t * x * x / ((k + 1) * (k + 2)); k += 2
    return s
def dsin(x):
    s = D(0); t = x; k = 1
    while abs(t) > D(10) ** -60:
        s += t; t = -t * x * x / ((k + 1) * (k + 2)); k += 2
    return s
def dabsc(re, im):
    return (re * re + im * im).sqrt()

# ---------- model (float, identical to R23/R26 source) ----------
def tdist2(r, s):
    return sum(min(abs(r[k] - s[k]), 2 - abs(r[k] - s[k])) ** 2 for k in range(3))
def gaussian_float():
    W = np.zeros((NC, NC))
    for i, r in enumerate(CELLS):
        for j, s in enumerate(CELLS):
            W[i, j] = math.exp(-tdist2(r, s) / (2 * SIGMA ** 2))
    W /= W.sum(axis=1, keepdims=True)
    return W
def gaussian_dec():
    W = [[(-D(tdist2(r, s)) / (2 * DSIGMA ** 2)).exp() for s in CELLS] for r in CELLS]
    return [[w / sum(row) for w in row] for row in W]

def bonds():
    """yield (idx, jj, ax, xcross, ycross, r) for each directed visit, as in the source."""
    for idx, (r, ch) in enumerate(ORBS):
        for ax in range(3):
            s = list(r); s[ax] = (s[ax] + 1) % 2; s = tuple(s)
            xcross = (ax == 0 and r[0] == 1); ycross = (ax == 1 and r[1] == 1)
            nxt = 1 - ch if xcross else ch
            yield idx, IXORB[(s, nxt)], ax, xcross, ycross, r

def one_body_float(a, transverse):
    h = np.zeros((NO, NO), dtype=complex)
    for idx, jj, ax, xc, yc, r in bonds():
        phase = 2 * math.pi * a * ((-1) ** r[0]) if (transverse and yc) else 0.0
        v = -T[ax] * np.exp(1j * phase)
        h[idx, jj] += v; h[jj, idx] += v.conjugate()
    return h

def one_body_dec(a):
    re = [[D(0)] * NO for _ in range(NO)]; im = [[D(0)] * NO for _ in range(NO)]
    da = D(repr(a))
    for idx, jj, ax, xc, yc, r in bonds():
        ph = 2 * PI * da * ((-1) ** r[0]) if yc else D(0)
        vr, vi = -DT[ax] * dcos(ph), -DT[ax] * dsin(ph)
        re[idx][jj] += vr; im[idx][jj] += vi
        re[jj][idx] += vr; im[jj][idx] -= vi
    return re, im

def coul_float():
    cc = []; rho = np.empty((NE, NC)); W = gaussian_float()
    for i, (r, a) in enumerate(ORBS):
        for j, (s, b) in enumerate(ORBS):
            d = math.sqrt(tdist2(r, s))
            cc.append(U1 * math.exp(-d) + U0 * (i == j))
            rho[NO * i + j, :] = W[IXCELL[r], :] + W[IXCELL[s], :]
    return np.array(cc), rho

def coul_dec():
    cc = []; rho = []; W = gaussian_dec()
    for i, (r, a) in enumerate(ORBS):
        for j, (s, b) in enumerate(ORBS):
            d = D(tdist2(r, s)).sqrt()
            cc.append(DU1 * (-d).exp() + (DU0 if i == j else D(0)))
            rho.append([W[IXCELL[r]][k] + W[IXCELL[s]][k] for k in range(NC)])
    return cc, rho

def phonons(M):
    states = sorted([z for z in itertools.product(range(M + 1), repeat=NC) if sum(z) <= M], key=lambda x: (sum(x), x))
    ib = {v: i for i, v in enumerate(states)}; B = len(states)
    Ns = np.array([sum(v) for v in states], dtype=float); ops = []; tab = []
    for i in range(NC):
        row = []; col = []; dat = []
        for j, v in enumerate(states):
            if sum(v) >= M: continue
            vv = list(v); vv[i] += 1; pos = ib[tuple(vv)]
            row += [pos, j]; col += [j, pos]; dat += [math.sqrt(vv[i])] * 2
            tab.append((i, pos, j, vv[i])); tab.append((i, j, pos, vv[i]))
        ops.append(coo_matrix((dat, (row, col)), shape=(B, B)).tocsr())
    return B, Ns, ops, tab

def hamiltonian(a, M):
    """float matrix exactly as r26_transverse_3d.system_transverse."""
    h0 = one_body_float(0., False)
    cc, rho = coul_float()
    he0 = kron(csr_matrix(h0), eye(NO, format='csr'), format='csr') + kron(eye(NO, format='csr'), csr_matrix(h0), format='csr')
    he0 = he0 + diags(cc, format='csr')
    dh = one_body_float(a, True) - one_body_float(0., False)
    he = he0 + kron(dh, eye(NO, format='csr'), format='csr') + kron(eye(NO, format='csr'), dh, format='csr')
    nb, Ns, ops, tab = phonons(M)
    H = kron(he, eye(nb, format='csr'), format='csr') + kron(eye(NE, format='csr'), diags(OMEGA * Ns, format='csr'), format='csr')
    for i in range(NC):
        H = H + G * kron(diags(rho[:, i], format='csr'), ops[i], format='csr')
    return H.tocsr(), nb, Ns, tab

def exact_entry_error(a, M, H, nb, Ns):
    """eta >= max_i sum_j |H_float[i,j]-H_exact[i,j]|, H_exact the decimal-constant model."""
    hr, hi = one_body_dec(a); cc, rho = coul_dec()
    # exact electronic block he_ex[(o1,o2),(o1',o2')] = h[o1,o1']d(o2,o2') + d(o1,o1')h[o2,o2'] + cc d
    def he_ex(e, f):
        o1, o2 = divmod(e, NO); p1, p2 = divmod(f, NO)
        re = D(0); im = D(0)
        if o2 == p2: re += hr[o1][p1]; im += hi[o1][p1]
        if o1 == p1: re += hr[o2][p2]; im += hi[o2][p2]
        if e == f: re += cc[e]
        return re, im
    Hc = H.tocoo(); rows = Hc.row; cols = Hc.col; vals = Hc.data
    rowerr = np.zeros(H.shape[0])
    cache = {}
    sq = {1: D(1), 2: D(2).sqrt(), 3: D(3).sqrt()}
    # coupling table: exact G*rho[e,i]*sqrt(n) for (b,b') pairs
    nbmap = {}
    _, _, _, tab = phonons(M)
    for (i, b, bp, n) in tab: nbmap[(b, bp)] = (i, n)
    for r_, c_, v in zip(rows, cols, vals):
        e, b = divmod(int(r_), nb); f, bp = divmod(int(c_), nb)
        if b == bp:
            key = ('el', e, f, int(Ns[b]), complex(v))
            if key not in cache:
                re, im = he_ex(e, f)
                if e == f: re += DOMEGA * int(Ns[b])
                cache[key] = dabsc(D(v.real) - re, D(v.imag) - im)
        else:
            assert e == f, 'phonon entry off electronic diagonal'
            i, n = nbmap[(b, bp)]
            key = ('ph', e, i, n, complex(v))
            if key not in cache:
                ex = DG * rho[e][i] * sq[n]
                cache[key] = dabsc(D(v.real) - ex, D(v.imag))
        rowerr[r_] += float(cache[key]) * (1 + 1e-12)
    # completeness of the pattern: electronic block and coupling table checked densely
    for e in range(NE):
        for f in range(NE):
            re, im = he_ex(e, f)
            if re != 0 or im != 0:
                assert H[e * nb, f * nb] != 0 or abs(re) + abs(im) < D(10) ** -40, 'exact electronic nonzero outside pattern'
    return float(rowerr.max()) * (1 + 1e-9) + 1e-300, len(rowerr)

def enclose(a, M, block=1024):
    H, nb, Ns, _ = hamiltonian(a, M)
    n = H.shape[0]
    assert (H - H.conj().T).count_nonzero() == 0 or abs(H - H.conj().T).max() == 0, 'not exactly Hermitian'
    eta, _ = exact_entry_error(a, M, H, nb, Ns)
    Hd = H.toarray()
    Lam, Q = eigh(Hd, overwrite_a=True, check_finite=False, driver='evr')
    del Hd
    assert np.all(np.diff(Lam) >= 0)
    m = int(np.diff(H.indptr).max())
    Hinf = float(abs(H).sum(axis=1).max()) * (1 + 1e-12)
    Lmax = float(np.max(np.abs(Lam)))
    QF2 = float(np.sum(np.abs(Q) ** 2)) * (1 + 1e-10)
    gam = lambda k: k * U / (1 - k * U)
    Rf2 = 0.0; Gf2 = 0.0
    for s in range(0, n, block):
        sl = slice(s, min(n, s + block))
        Rb = H @ Q[:, sl] - Q[:, sl] * Lam[sl]
        Rf2 += float(np.sum(np.abs(Rb) ** 2))
        Gb = Q[:, sl].conj().T @ Q
        Gb[np.arange(Gb.shape[0]), np.arange(s, sl.stop)] -= 1.0
        Gf2 += float(np.sum(np.abs(Gb) ** 2))
    Rn = math.sqrt(Rf2) * (1 + 1e-10) + 2 * gam(m + 4) * (Hinf + Lmax) * QF2 ** .5 * (1 + 1e-10)
    alpha = math.sqrt(Gf2) * (1 + 1e-10) + 2 * gam(n + 2) * QF2 * (1 + 1e-10)
    assert alpha < 1e-3
    c = float(0.5 * (Lam[0] + Lam[-1]))
    xi = (math.sqrt(1 + alpha) * Rn + alpha * float(np.max(np.abs(Lam - c)))) * (1 + 1e-10)
    lo = []; hi = []
    for L in Lam:
        mlo, mhi = (L - c) - xi, (L - c) + xi
        cands = [x / th for x in (mlo, mhi) for th in (1 - alpha, 1 + alpha)]
        if mlo <= 0 <= mhi: cands.append(0.0)
        lo.append(D(c) + D(min(cands)) - D(eta) - D(1e-15) * D(abs(c) + 1))
        hi.append(D(c) + D(max(cands)) + D(eta) + D(1e-15) * D(abs(c) + 1))
    info = dict(M=M, a=a, dim=n, eta=eta, residual_norm=Rn, alpha=alpha, xi=xi, max_nnz_row=m)
    return lo, hi, info

KT = D('1.380649e-23') * 300 / D('1.602176634e-19')   # exact SI constants, eV

def free_energy(lo, hi):
    getcontext().prec = 40
    def F(vals):
        v0 = min(vals)
        s = sum(((-(v - v0)) / KT).exp() for v in vals)
        return v0 - KT * s.ln()
    Flo = F(lo) - D('1e-25'); Fhi = F(hi) + D('1e-25')
    # omitted weight beyond K_LOW, relative to the K_LOW lowest, all certified
    num = sum(((-(lo[i] - hi[0])) / KT).exp() for i in range(K_LOW, len(lo)))
    den = sum(((-(hi[i] - lo[0])) / KT).exp() for i in range(K_LOW))
    miss = num / den * (1 + D('1e-20'))
    getcontext().prec = 50
    return Flo, Fhi, miss

def main():
    p = argparse.ArgumentParser(); p.add_argument('--M', type=int, default=1)
    p.add_argument('--secant', type=float, default=0.035); args = p.parse_args()
    out = {}
    res = {}
    for a in (0.0, args.secant):
        lo, hi, info = enclose(a, args.M)
        Flo, Fhi, miss = free_energy(lo, hi)
        res[a] = (Flo, Fhi)
        info.update(F_interval_eV=[str(Flo), str(Fhi)], missing_weight_beyond_48_upper=float(miss),
                    lowest_eigen_enclosure=[str(lo[0]), str(hi[0])], eig48_lo=str(lo[K_LOW - 1]), eig49_lo=str(lo[K_LOW]))
        out[str(a)] = info
        print(json.dumps(info), flush=True)
        if args.secant == 0.035 and a == 0.035:
            assert float(miss) <= 1.05 * TABLE[args.M]['missing'], ('missing weight', float(miss))
    a = D(repr(args.secant))
    slo = 2 * (res[args.secant][0] - res[0.0][1]) / (a * a)
    shi = 2 * (res[args.secant][1] - res[0.0][0]) / (a * a)
    out['secant_interval_eV'] = [str(slo), str(shi)]
    print('CERTIFIED secant', args.M, args.secant, [float(slo), float(shi)], flush=True)
    tv = TABLE.get(args.M, {}).get('secant', {}).get(args.secant)
    if tv is not None:
        assert float(slo) - 1e-6 <= tv <= float(shi) + 1e-6, ('table secant outside certified interval', tv)
        print('table value', tv, 'inside certified interval', flush=True)
    print('CERTIFIED', json.dumps(out), flush=True)

if __name__ == '__main__':
    main()
