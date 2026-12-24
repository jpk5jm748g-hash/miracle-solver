#!/usr/bin/env python3
"""R29 / Sec. 3.11 (p. 2777-2778, 2849, 2869): exact screw-pi kernel dimension of the
native uniform PXP Hamiltonian on the odd Mobius ladder, extending Table IV beyond L = 11.

Graph: vertices Z_{2L}, edges (s,s+1), (s,s+L).  Constrained basis: independent sets.
T: s -> s+1, R: s -> -s (vertex-axis reflection R0), C = (-1)^N.
Screw-pi orbit vectors v_c = sum_t (-1)^t T^t c (zero iff the T-orbit of c has odd length).
For r = +-1, B_r : V_r^+ -> V_r^- is the C-off-diagonal block of H_PXP restricted to R = r.
Proposition K (push_latex of record 3.11):  dim K_L = sum_r (d_r^+ + d_r^- - 2 rank B_r) >= a_m,
with equality iff rank B_r = min(d_r^+, d_r^-) for both r.
Rank over F_p <= rank over Q <= min(d_r^+, d_r^-), so a modular rank equal to the minimum
proves equality over Q.  Integer arithmetic only.

Usage: python pxp_kernel.py L [r] [p1,p2,...]
   r in {+1,-1,both} (default both); primes default 1000003,2147483647.
Prints, per (L,r): d_r^+, d_r^-, check of Theorem 48 index, modular rank, and a
CERTIFIED line  dim(K_L cap {R=r}) = ...  ; final CERTIFIED line dim K_L = a_m when both r done.
"""
import sys, time, hashlib
import numpy as np

def a_m(m):
    # a_m = ((1+sqrt2)^m + (1-sqrt2)^m)/2 via the integer recursion a_{m+1} = 2 a_m + a_{m-1}, a_0 = 1, a_1 = 1
    a, b = 1, 1
    for _ in range(m - 1):
        a, b = b, 2 * b + a
    return b if m >= 1 else 1

def independent_sets(L):
    n = 2 * L
    # rung i = vertices (i, i+L); state 0 empty, 1 top (i), 2 bottom (i+L)
    masks = np.array([0, 1 << 0, 1 << L], dtype=np.uint64)
    last = np.array([0, 1, 2], dtype=np.int8)
    first = last.copy()
    for i in range(1, L):
        newm, newl, newf = [], [], []
        for st in (0, 1, 2):
            ok = (last != st) | (st == 0)
            add = np.uint64(0) if st == 0 else (np.uint64(1 << i) if st == 1 else np.uint64(1 << (i + L)))
            newm.append(masks[ok] | add); newl.append(np.full(ok.sum(), st, dtype=np.int8)); newf.append(first[ok])
        masks = np.concatenate(newm); last = np.concatenate(newl); first = np.concatenate(newf)
    # twist: vertex L-1 ~ L (top of last rung ~ bottom of rung 0), vertex 2L-1 ~ 0
    bad = ((last == 1) & (first == 2)) | ((last == 2) & (first == 1))
    masks = masks[~bad]
    # brute independent check (vectorized)
    full = np.uint64((1 << n) - 1)
    rot1 = ((masks << np.uint64(1)) | (masks >> np.uint64(n - 1))) & full
    rotL = ((masks << np.uint64(L)) | (masks >> np.uint64(n - L))) & full
    assert not np.any(masks & rot1) and not np.any(masks & rotL)
    return np.sort(masks)

def rot(x, k, n):
    k %= n
    if k == 0: return x
    full = np.uint64((1 << n) - 1)
    return ((x << np.uint64(k)) | (x >> np.uint64(n - k))) & full

def canon(x, n):
    """rep = min_k T^k x, shift k* (rep = T^{k*} x), period of x"""
    best = x.copy(); kb = np.zeros(len(x), dtype=np.int64); per = np.zeros(len(x), dtype=np.int64)
    for k in range(1, n):
        y = rot(x, k, n)
        m = y < best; best = np.where(m, y, best); kb = np.where(m, k, kb)
        per = np.where((per == 0) & (y == x), k, per)
    per = np.where(per == 0, n, per)
    return best, kb, per

def reflect(x, n):
    y = np.zeros_like(x)
    for s in range(n):
        bit = (x >> np.uint64(s)) & np.uint64(1)
        y |= bit << np.uint64((-s) % n)
    return y

def popparity(x):
    p = np.zeros(len(x), dtype=np.int64); y = x.copy()
    while np.any(y):
        p ^= (y & np.uint64(1)).astype(np.int64); y >>= np.uint64(1)
    return p

def rank_mod_p(entries, nrows, ncols, p):
    if nrows == 0 or ncols == 0 or not entries: return 0, 'trivial'
    try:
        import flint, os
        try: flint.ctx.threads = os.cpu_count() or 1
        except Exception: pass
        M = flint.nmod_mat(nrows, ncols, p)
        for (i, j), v in entries.items():
            M[i, j] = v % p
        return M.rank(), 'flint.nmod_mat'
    except ImportError:
        A = np.zeros((nrows, ncols), dtype=np.int64)
        for (i, j), v in entries.items(): A[i, j] = v % p
        r = 0
        for c in range(ncols):
            piv = None
            for i in range(r, nrows):
                if A[i, c] % p: piv = i; break
            if piv is None: continue
            A[[r, piv]] = A[[piv, r]]
            inv = pow(int(A[r, c]), p - 2, p)
            A[r] = (A[r] * inv) % p
            col = A[:, c].copy(); col[r] = 0
            nz = np.nonzero(col)[0]
            if len(nz):
                A[nz] = (A[nz] - (col[nz, None] * A[r][None, :]) % p) % p
            r += 1
            if r == nrows: break
        return r, 'numpy-fallback'

def main():
    L = int(sys.argv[1]); assert L % 2 == 1 and L >= 3
    which = sys.argv[2] if len(sys.argv) > 2 else 'both'
    primes = [int(q) for q in (sys.argv[3] if len(sys.argv) > 3 else '1000003,2147483647').split(',')]
    m = (L - 1) // 2; n = 2 * L; am = a_m(m); t0 = time.time()
    X = independent_sets(L)
    print(f'L={L} m={m} a_m={am} dim H_M={len(X)}', flush=True)
    rep, kb, per = canon(X, n)
    reps = np.unique(rep)
    rep_set = reps
    # data for reps
    _, _, per_r = canon(reps, n)
    alive = (per_r % 2 == 0)
    par = popparity(reps)
    Rr = reflect(reps, n); Rrep, Rk, _ = canon(Rr, n)
    sigma = np.where(Rk % 2 == 0, 1, -1)
    idx = {int(v): i for i, v in enumerate(reps)}
    partner = np.array([idx[int(v)] for v in Rrep])
    print(f'orbits={len(reps)} nonvanishing screw-pi orbit vectors={int(alive.sum())}', flush=True)
    # Theorem 48 trace check independent of the block construction: Tr(C P_pi P_R+-)
    # basis of the screw-pi sector: alive reps (v_rep linearly independent, distinct orbits)
    # H on orbit vectors: H v_a = sum_b (-1)^{k_b} v_{rep(b)}, b = a with one site flipped (constrained)
    pos_rep = np.searchsorted(reps, rep)          # X position -> rep index
    S_src, S_tgt, S_sgn = [], [], []
    ar = np.arange(len(reps))
    for s in range(n):
        bit = np.uint64(1 << s)
        b = reps ^ bit
        occ = (reps & bit) != 0
        nb = np.uint64((1 << ((s + 1) % n)) | (1 << ((s - 1) % n)) | (1 << ((s + L) % n)))
        ok = occ | ((reps & nb) == 0)
        bpos = np.searchsorted(X, b[ok]); assert np.all(X[bpos] == b[ok])
        t = pos_rep[bpos]; sg = np.where(kb[bpos] % 2 == 0, 1, -1)
        keep = alive[t]
        S_src.append(ar[ok][keep]); S_tgt.append(t[keep]); S_sgn.append(sg[keep])
    S_src = np.concatenate(S_src); S_tgt = np.concatenate(S_tgt); S_sgn = np.concatenate(S_sgn)
    print(f'H orbit-matrix nnz={len(S_src)} t={time.time()-t0:.1f}s', flush=True)
    results = {}
    rs = [1, -1] if which == 'both' else [int(which)]
    for r in rs:
        leader = alive & ((ar < partner) | ((ar == partner) & (sigma == r)))
        nonlead = alive & (ar > partner)
        b0 = np.nonzero(leader & (par == 0))[0]; b1 = np.nonzero(leader & (par == 1))[0]
        dplus, dminus = len(b0), len(b1)
        expected = -(am + 1) // 2 if r == 1 else (am - 1) // 2
        print(f'[L={L} r={r:+d}] d^+={dplus} d^-={dminus} d^+-d^-={dplus-dminus} Theorem48 value={expected}', flush=True)
        if dplus - dminus != expected:
            print(f'FAILED: L={L} r={r:+d} index mismatch with Theorem 48 (construction error)'); sys.exit(1)
        col = np.full(len(reps), -1); ccoef = np.zeros(len(reps), dtype=np.int64)
        col[b0] = np.arange(dplus); ccoef[b0] = 1
        nl0 = np.nonzero(nonlead & (par == 0))[0]
        col[nl0] = col[partner[nl0]]; ccoef[nl0] = r * sigma[partner[nl0]]
        row = np.full(len(reps), -1); row[b1] = np.arange(dminus)
        bad = alive & (ar == partner) & (sigma != r)
        m_ = col[S_src] >= 0
        cs, ts, vs = col[S_src][m_], S_tgt[m_], (ccoef[S_src] * S_sgn)[m_]
        # wrong-R self-paired targets must receive zero total coefficient in every column
        wb = bad[ts]
        if np.any(wb):
            key = cs[wb].astype(np.int64) * len(reps) + ts[wb]
            uk, inv = np.unique(key, return_inverse=True); acc = np.zeros(len(uk), dtype=np.int64); np.add.at(acc, inv, vs[wb])
            if np.any(acc != 0):
                print('FAILED: nonzero coefficient on wrong-R self-paired orbit'); sys.exit(1)
        mr = row[ts] >= 0
        key = row[ts][mr].astype(np.int64) * max(dplus, 1) + cs[mr]
        uk, inv = np.unique(key, return_inverse=True); acc = np.zeros(len(uk), dtype=np.int64); np.add.at(acc, inv, vs[mr])
        entries = {(int(k // max(dplus, 1)), int(k % max(dplus, 1))): int(v) for k, v in zip(uk, acc) if v != 0}
        h = hashlib.sha256()
        for k in sorted(entries): h.update(repr((k, entries[k])).encode())
        print(f'[L={L} r={r:+d}] B_r is {dminus}x{dplus}, nnz={len(entries)}, sha256={h.hexdigest()} t={time.time()-t0:.1f}s', flush=True)
        target = min(dplus, dminus); best = -1
        for p in primes:
            rk, how = rank_mod_p(entries, dminus, dplus, p)
            print(f'[L={L} r={r:+d}] rank_F{p} B_r = {rk} (min = {target}) via {how} t={time.time()-t0:.1f}s', flush=True)
            best = max(best, rk)
            if rk == target: break
        if best == target:
            kdim = dplus + dminus - 2 * target
            print(f'CERTIFIED: L={L} R={r:+d}: rank_Q B_r = {target} = min(d^+,d^-), so dim(K_L cap V_r) = {kdim} = |d^+ - d^-|')
            results[r] = kdim
        else:
            print(f'FAILED: L={L} R={r:+d}: modular rank {best} < {target}; equality dim K_L = a_m not certified by these primes')
            sys.exit(1)
    if len(results) == 2:
        tot = results[1] + results[-1]; assert tot == am
        print(f'CERTIFIED: L={L}: dim ker(H_PXP|_(T=-1)) = {tot} = a_{m}; Proposition K(c) parity localization holds at L={L}')

if __name__ == '__main__':
    main()
