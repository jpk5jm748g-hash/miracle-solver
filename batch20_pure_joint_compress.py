#!/usr/bin/env python3
"""Joint-rank compression of a pure-Pauli setting frame (book Section 13.3, pp. 13256-13272).

Model: exactly the fixed product initial-tangent access model of Theorem 13.3.47.1 (R9),
specialised to pure Pauli preparation (Bloch vector s*e_p) and Pauli readout q.
Unknowns: 1275 pair tensors b_ij (216 coordinates each, trace-trace block zero) and
51 singleton vectors s_i (12 nontrace coordinates).  Data for one setting row w:
  pair (i,j):  f_{a_i}^T B_ij f_{a_j}                      (pair isolation, p. 13252)
  site i:      f_{a_i}[3:] . s_i + sum_j f_{a_i}^T B_ij g_{a_j}   (spectator trace vector g)
where f_a is the 15-coordinate local feature of symbol a and g_a its trace part.

Certificate logic (all exact, modulo the prime P; integer data so a nonzero minor mod P
is a nonzero integer minor, hence full rank over Q and R):
 1. For each edge the pair rows only see the observed cells O_e; their kernel is
    {B : B_tt = 0, (F B F^T)[O_e] = 0}, parametrised by Y supported on the missing cells.
 2. Each T_i (singleton rows) must have rank 12.  Eliminating s_i with an annihilator D_i
    leaves the reduced matrix A (rows: sites x (M-12), columns: all pair-kernel vectors).
 3. The joint map is injective iff A has full column rank K.  We compute rank(S A) for a
    fixed sparse random S; rank(SA) = K implies rank(A) = K (rank(SA) <= rank(A) <= K).
    A failed sketch only rejects a candidate; it never produces a false certificate.

Usage: python3 batch20_pure_joint_compress.py r11_pure_frame.csv OUTDIR [seed] [Kcap] [maxtries]
The input is data/r11_pure_frame.csv of the AQS_R11 archive (453 rows, symbols 0..14).
If the run ends with M' < 453 rows and "certified": true, it proves M_pure(51,2) <= M'.
"""
import sys, json, hashlib, time
from itertools import combinations, product
import numpy as np

P = 1000003
N = 51
EDGES = list(combinations(range(N), 2))
# R8 pure basis (data/r8_pure_basis_15.csv): (prep axis p, readout axis q, prep sign s)
BASIS = [(1,1,-1),(1,1,1),(1,2,-1),(1,2,1),(1,3,-1),(1,3,1),(2,1,-1),(2,1,1),
         (2,2,-1),(2,2,1),(2,3,-1),(3,1,-1),(3,2,-1),(3,3,-1),(3,3,1)]
COORDS = list(product(range(4), repeat=2))[1:]   # (output a, input b); indices 0..2 are trace outputs

def feat(p, q, s):
    r = [1] + [s*(p == i) for i in range(1, 4)]
    w = [-s*(p == q)] + [int(q == i) for i in range(1, 4)]
    return [w[a]*r[b] for a, b in COORDS]

def gvec(p, q, s):
    r = [1] + [s*(p == i) for i in range(1, 4)]
    return [r[b] if a == 0 else 0 for a, b in COORDS]

FS = np.array([feat(*b) for b in BASIS], dtype=np.int64)      # 15 symbols x 15 coords
GS = np.array([gvec(*b) for b in BASIS], dtype=np.int64)

def inv_mod(x):
    return pow(int(x) % P, P - 2, P)

def rref_rank(X):
    """Rank of X mod P; returns (rank, pivot columns, reduced matrix)."""
    X = X.copy() % P
    n, m = X.shape
    r = 0; piv = []
    for c in range(m):
        if r == n: break
        nz = np.flatnonzero(X[r:, c])
        if len(nz) == 0: continue
        k = r + int(nz[0])
        if k != r: X[[r, k]] = X[[k, r]]
        X[r] = X[r] * inv_mod(X[r, c]) % P
        f = X[:, c].copy(); f[r] = 0
        nzr = np.flatnonzero(f)
        if len(nzr):
            X[nzr] = (X[nzr] - f[nzr, None] * X[r]) % P
        piv.append(c); r += 1
    return r, piv, X

def nullspace(C):
    """Basis (columns) of the right nullspace of C mod P."""
    r, piv, R = rref_rank(C)
    m = C.shape[1]
    free = [c for c in range(m) if c not in piv]
    basis = []
    for f in free:
        v = np.zeros(m, dtype=np.int64); v[f] = 1
        for i, pc in enumerate(piv):
            v[pc] = (-R[i, f]) % P
        assert not (C @ v % P).any()
        basis.append(v)
    return basis

# exact inverse of FS mod P
_r, _p, _R = rref_rank(np.hstack([FS % P, np.eye(15, dtype=np.int64)]))
assert _r == 15 and _p == list(range(15))
FINV = _R[:, 15:]
assert np.array_equal(FS @ FINV % P, np.eye(15, dtype=np.int64))
TT = [(t, u) for t in range(3) for u in range(3)]
TSYM = FS[:, 3:]                                   # singleton functional per symbol
assert rref_rank(TSYM)[0] == 12

KCACHE = {}
def edge_kernel(missing):
    """Kernel vectors of the pair rows of one edge, as tables (Ci, Cj) over symbol pairs."""
    key = tuple(missing)
    if key in KCACHE: return KCACHE[key]
    out = []
    if missing:
        C = np.array([[FINV[t, a//15] * FINV[u, a % 15] % P for a in missing] for t, u in TT], dtype=np.int64)
        for y in nullspace(C):
            Y = np.zeros(225, dtype=np.int64); Y[list(missing)] = y
            Y = Y.reshape(15, 15)
            B = FINV @ Y % P @ FINV.T % P                   # coordinates, B_tt = 0
            assert not B[:3, :3].any() and B.any()
            Ci = FS @ B % P @ GS.T % P                      # site i sees f_a^T B g_b
            Cj = GS @ B % P @ FS.T % P                      # site j sees g_a^T B f_b
            out.append((Ci, Cj))
    KCACHE[key] = out
    return out

def annihilator(T):
    """D with D T = 0 and ker D = im T (mod P), T of full column rank 12; None otherwise."""
    M = T.shape[0]
    A = T.copy() % P; B = np.eye(M, dtype=np.int64)
    for j in range(12):
        nz = np.flatnonzero(A[j:, j])
        if len(nz) == 0: return None
        a = j + int(nz[0])
        A[[a, j]] = A[[j, a]]; B[[a, j]] = B[[j, a]]
        c = inv_mod(A[j, j]); A[j] = A[j] * c % P; B[j] = B[j] * c % P
        f = A[:, j].copy(); f[j] = 0
        A = (A - f[:, None] * A[j]) % P; B = (B - f[:, None] * B[j]) % P
    assert not A[12:].any()
    return B[12:]

def certify(Z, sketch_seed, Kcap):
    """Return (ok, K). ok means certified injective joint map for frame Z (M x 51 symbols)."""
    M = len(Z)
    cols = []          # (i, j, Ci, Cj)
    for (i, j) in EDGES:
        obs = set((15 * Z[:, i] + Z[:, j]).tolist())
        missing = sorted(set(range(225)) - obs)
        for Ci, Cj in edge_kernel(missing):
            cols.append((i, j, Ci, Cj))
            if len(cols) > Kcap: return False, len(cols)
    K = len(cols)
    D = []
    for i in range(N):
        Di = annihilator(TSYM[Z[:, i]])
        if Di is None: return False, K
        D.append(Di)
    if K == 0: return True, 0
    rng = np.random.default_rng(sketch_seed)
    nb = K + 32
    SA = np.zeros((nb, K), dtype=np.int64)
    for c, (i, j, Ci, Cj) in enumerate(cols):
        for site, tab in ((i, Ci), (j, Cj)):
            v = tab[Z[:, i], Z[:, j]]                       # contribution on rows of this site
            red = D[site] @ v % P                           # eliminate s_site
            nzr = np.flatnonzero(red)
            if len(nzr) == 0: continue
            rows = site * 100000 + nzr                      # global row id
            h1 = (rows * 2654435761 + sketch_seed) % nb
            h2 = (rows * 40503 + 7 * sketch_seed + 1) % nb
            c1 = (rows * 69069 + sketch_seed * 1013904223 + 12345) % (P - 1) + 1
            c2 = (rows * 22695477 + sketch_seed * 3 + 99991) % (P - 1) + 1
            np.add.at(SA[:, c], h1, red[nzr] * c1 % P)
            np.add.at(SA[:, c], h2, red[nzr] * c2 % P)
    SA %= P
    r = rref_rank(SA)[0]
    return r == K, K

def main():
    src, outdir = sys.argv[1], sys.argv[2]
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    Kcap = int(sys.argv[4]) if len(sys.argv) > 4 else 2500
    maxtries = int(sys.argv[5]) if len(sys.argv) > 5 else 10**9
    Z = np.loadtxt(src, delimiter=',', skiprows=1, dtype=np.int64)
    assert Z.shape[1] == N and Z.min() >= 0 and Z.max() < 15
    Z = np.unique(Z, axis=0)
    t0 = time.time()
    ok, K = certify(Z, seed, Kcap)
    print('start rows', len(Z), 'certified', ok, 'K', K, flush=True)
    assert ok
    rng = np.random.default_rng(seed)
    tries = 0
    improved = True
    import os
    budget=float(os.environ.get('BUDGET','1e18'))
    while improved and tries < maxtries and time.time()-t0 < budget:
        improved = False
        # rank candidates by the number of pair cells whose last occurrence they hold
        cnt = {}
        cells = np.stack([15 * Z[:, i] + Z[:, j] for i, j in EDGES], axis=1)
        last = np.zeros(len(Z), dtype=np.int64)
        for e in range(len(EDGES)):
            u, inv, c = np.unique(cells[:, e], return_inverse=True, return_counts=True)
            last += (c[inv] == 1)
        order = np.lexsort((rng.random(len(Z)), last))
        for w in order:
            if tries >= maxtries or time.time()-t0 >= budget: break
            tries += 1
            Z2 = np.delete(Z, w, axis=0)
            ok, K = certify(Z2, seed + tries, Kcap)
            print(f'try {tries} row {w} lost-cells {last[w]} rows {len(Z2)} K {K} ok {ok} t {time.time()-t0:.1f}', flush=True)
            if ok:
                Z = Z2; improved = True
                break
    # final independent recomputation from scratch with a fresh sketch
    KCACHE.clear()
    ok, K = certify(Z, 10**6 + seed, 10**9)
    header = ','.join(f'site{i+1}' for i in range(N))
    np.savetxt(f'{outdir}/pure_joint_frame_seed{seed}.csv', Z, fmt='%d', delimiter=',', header=header, comments='')
    res = dict(rows=int(len(Z)), certified=bool(ok), kernel_columns=int(K), prime=P,
               sketch_seed=10**6 + seed, sha256=hashlib.sha256(Z.tobytes()).hexdigest(),
               all_symbols_each_site=bool(all(len(set(Z[:, i])) == 15 for i in range(N))))
    open(f'{outdir}/pure_joint_cert_seed{seed}.json', 'w').write(json.dumps(res, indent=2) + '\n')
    print(json.dumps(res, indent=2))

if __name__ == '__main__':
    main()
