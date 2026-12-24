#!/usr/bin/env python3
"""Sec. 8.2.18.3 (p. 7348-7349): certified upper bound for the free-stop optimum V* of the executed
finite-bath capture model (archive 8.2/verify_r7.py: G=1, Hb=diag(0,0.3), bath coupling 0.15 Pe x sigma_x,
de=0.08, dc=0.12, gamma_phi=0.10, T=1, g in [-1,1], Delta in [-1/2,1/2], stopping at any t<=1,
initial state Pe x diag(0.8,0.2)).

Verification function (degree-one HJB certificate).  Let Lambda(t) be a continuous, piecewise linear
Hermitian 4x4 matrix function on the grid t_k = k/N.  If, exactly,
   (i)  Lambda(t_k) - Pc >= 0                                       for all k,
   (ii) Lambda'(t) + L_v^dag(Lambda(t)) <= 0 at both ends of every segment, for the 4 control vertices v,
then for every measurable control and every stopping time tau <= 1:
   Tr(Pc rho(tau)) <= Tr(Lambda(tau) rho(tau)) <= Tr(Lambda(0) rho0),
because rho(t) >= 0, d/dt Tr(Lambda rho) = Tr[(Lambda' + L_u^dag Lambda) rho], the generator is affine
in u=(g,Delta) (so the vertex inequalities imply the whole box) and on each segment the matrix in (ii)
is affine in t (so endpoint inequalities imply the segment).  Hence V* <= Tr(Lambda(0) rho0).

The floating SDP (cvxpy + Clarabel/SCS) only proposes Lambda; the proposal is rounded to rationals and
(i), (ii) are checked by exact Cholesky (Fractions) of the real 8x8 embeddings.  Nothing from the solver
is trusted.

usage: capture_lmi.py N [eps]
"""
import sys, time
from fractions import Fraction as F
import numpy as np

N = int(sys.argv[1]); EPS = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-7
THM32 = F('0.64071425471'); WITNESS = F('0.62028925086')

# ---- exact model (Fractions; complex entries as pairs)
def kron(A, B):
    n, m = len(A), len(B)
    return [[A[i // m][j // m] * B[i % m][j % m] for j in range(n * m)] for i in range(n * m)]
I2 = [[F(1), F(0)], [F(0), F(1)]]; X = [[F(0), F(1)], [F(1), F(0)]]; Z = [[F(1), F(0)], [F(0), F(-1)]]
Pe = [[F(1), F(0)], [F(0), F(0)]]; Pc = [[F(0), F(0)], [F(0), F(1)]]; Hb = [[F(0), F(0)], [F(0), F('0.3')]]
def madd(*Ms):
    n = len(Ms[0]); return [[sum(M[i][j] for M in Ms) for j in range(n)] for i in range(n)]
def msc(c, M): return [[c * x for x in r] for r in M]
def H_of(g, D):
    return madd(kron(madd(msc(g, X), msc(D / 2, Z)), I2), kron(I2, Hb), msc(F('0.15'), kron(Pe, X)))
GAM = kron(madd(msc(F('0.08'), Pe), msc(F('0.12'), Pc)), I2); ZD = kron(Z, I2); PHI = F('0.10')
PC4 = kron(Pc, I2); RHO0 = kron(Pe, [[F(4, 5), F(0)], [F(0), F(1, 5)]])
VERT = [(F(g), F(D)) for g in (-1, 1) for D in (F(-1, 2), F(1, 2))]
Hs = [H_of(g, D) for g, D in VERT]

# complex matrices as (Re, Im) Fraction 4x4
def cmul(A, B):
    (Ar, Ai), (Br, Bi) = A, B; n = 4
    rr = [[sum(Ar[i][k] * Br[k][j] - Ai[i][k] * Bi[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    ii = [[sum(Ar[i][k] * Bi[k][j] + Ai[i][k] * Br[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    return rr, ii
def cadd(*As): return madd(*[a[0] for a in As]), madd(*[a[1] for a in As])
def csc(c, A): return msc(c, A[0]), msc(c, A[1])
def real(M): return (M, [[F(0)] * 4 for _ in range(4)])
def adj(H, Lam):     # L^dag(Lam) = i[H,Lam] - {Gam,Lam}/2 + phi/2 (Z Lam Z - Lam);  H, Gam, Z real
    Hc = real(H); comm = cadd(cmul(Hc, Lam), csc(-1, cmul(Lam, Hc)))
    icomm = (msc(-1, comm[1]), comm[0])
    anti = cadd(cmul(real(GAM), Lam), cmul(Lam, real(GAM)))
    deph = cadd(cmul(cmul(real(ZD), Lam), real(ZD)), csc(-1, Lam))
    return cadd(icomm, csc(F(-1, 2), anti), csc(PHI / 2, deph))
def embed(A):        # Hermitian A=(R,I) -> real symmetric [[R,-I],[I,R]]
    R, Im = A; n = 4
    return [[R[i][j] if i < n and j < n else (-Im[i][j - n] if i < n else (Im[i - n][j] if j < n else R[i - n][j - n])) for j in range(2 * n)] for i in range(2 * n)]
def is_pd(A):        # exact Cholesky test (LDL^T with positive pivots)
    M = [r[:] for r in A]; n = len(M)
    for k in range(n):
        if M[k][k] <= 0: return False, k
        for i in range(k + 1, n):
            f = M[i][k] / M[k][k]
            if f:
                for j in range(k + 1, n): M[i][j] -= f * M[k][j]
    return True, None
def herm_ok(A): return all(A[0][i][j] == A[0][j][i] and A[1][i][j] == -A[1][j][i] for i in range(4) for j in range(4))

# ---- floating proposal
def propose():
    import cvxpy as cp
    f = lambda M: np.array([[float(x) for x in r] for r in M])
    Hn = [f(H) for H in Hs]; Gn = f(GAM); Zn = f(ZD); Pcn = f(PC4); R0 = f(RHO0)
    L = [cp.Variable((4, 4), hermitian=True) for _ in range(N + 1)]
    def adjn(H, Lm): return 1j * (H @ Lm - Lm @ H) - 0.5 * (Gn @ Lm + Lm @ Gn) + PHI.__float__() / 2 * (Zn @ Lm @ Zn - Lm)
    E = EPS * np.eye(4); cons = []
    for k in range(N + 1): cons.append(L[k] - Pcn >> E)
    for k in range(N):
        Dk = (L[k + 1] - L[k]) * N
        for H in Hn:
            for Le in (L[k], L[k + 1]):
                Mx = -(Dk + adjn(H, Le)); cons.append((Mx + Mx.H) / 2 >> E)
    prob = cp.Problem(cp.Minimize(cp.real(cp.trace(L[0] @ R0))), cons)
    for solver in ('CLARABEL', 'SCS'):
        try:
            prob.solve(solver=solver);
            if prob.status in ('optimal', 'optimal_inaccurate'): break
        except Exception as e: print('solver', solver, 'error', e)
    print('solver status', prob.status, 'value', prob.value, flush=True)
    return [Lk.value for Lk in L]

def main():
    t0 = time.time(); Ls = propose(); print('proposal %.1fs' % (time.time() - t0), flush=True)
    S = 10 ** 12
    def rat(M):
        M = (M + M.conj().T) / 2
        R = [[F(int(round(M[i, j].real * S)), S) for j in range(4)] for i in range(4)]
        Im = [[F(int(round(M[i, j].imag * S)), S) for j in range(4)] for i in range(4)]
        for i in range(4):
            Im[i][i] = F(0)
            for j in range(i): R[i][j] = R[j][i]; Im[i][j] = -Im[j][i]
        return R, Im
    for shift in [F(0), F(1, 10 ** 9), F(1, 10 ** 8), F(1, 10 ** 7)]:
        # optional uniform shift Lambda_k + shift*(1-t_k)... (adds margin to (i) and (ii))
        Lr = []
        for k, M in enumerate(Ls):
            R, Im = rat(M); s = shift * (1 + F(N - k, N))
            Lr.append((madd(R, msc(s, [[F(int(i == j)) for j in range(4)] for i in range(4)])), Im))
        ok = True; why = ''
        for k in range(N + 1):
            A = cadd(Lr[k], csc(-1, real(PC4)))
            if not (herm_ok(A) and is_pd(embed(A))[0]): ok = False; why = 'stop k=%d' % k; break
        if ok:
            for k in range(N):
                Dk = csc(F(N), cadd(Lr[k + 1], csc(-1, Lr[k])))
                for H in Hs:
                    for Le in (Lr[k], Lr[k + 1]):
                        A = csc(-1, cadd(Dk, adj(H, Le)))
                        if not is_pd(embed(A))[0]: ok = False; why = 'flow k=%d' % k; break
                    if not ok: break
                if not ok: break
        val = sum(Lr[0][0][i][j] * RHO0[j][i] for i in range(4) for j in range(4))
        print('shift %s: exact check %s %s, bound %.12f' % (shift, ok, why, float(val)), flush=True)
        if ok:
            num = '%.11f' % (float(val) + 5e-12)
            assert F(num) >= val
            if val < THM32:
                print('CERTIFIED: Sec. 8.2.18.3 finite-bath capture model: V*_free-stop <= %s (exact rational degree-one HJB certificate, '
                      'N=%d piecewise-linear segments, 4 control vertices; strictly below the Theorem 32 bound 0.64071425471; '
                      'together with the certified witness, 0.62028925086 <= V* <= %s)' % (num, N, num), flush=True)
            else:
                print('FAILED: 8.2.18.3 exact certificate valid but bound %s is not below Theorem 32 (0.64071425471)' % num, flush=True)
            print('BOUND N=%d %s' % (N, num), flush=True)
            return
    print('FAILED: 8.2.18.3 rounded proposal not exactly feasible (N=%d)' % N, flush=True)

if __name__ == '__main__':
    main()
