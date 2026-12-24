"""UQST R31d, book Sec. 8.8 (Thm 8.8.36.2, App. G.40, record Prop. C).

Exact rational certificates for the V6 inverse-control trajectory of
Thm 8.8.36.2 (g=1, lambda=1e-6, Gamma=3/50, q0=1/60000, delta0=1393/50000,
radial speed v=1/2), written as a zero-detuning B-model control:

  [0,t1)   u1(t) = -i (v + (Gamma/4) sin(2 v t))                 (radial up)
  [t1,t2)  u2(t) = u_c exp(i kappa (t-t1)),  |u_c| = 1            (arc)
  [t2,T]   u3(t) = -i (-v + (Gamma/4) sin(2(theta0 - v(t-t2)))) e^{i phi}

with u_c = -sqrt(1-d^2) - i d, d = Gamma sin(theta0)cos(theta0)/2,
kappa = omega - Delta_arc = -sqrt(1-d^2) (cot theta0 - tan theta0).
(The arc of verify_v6.py runs a constant coupling u_c with constant detuning
Delta_arc = omega/tan^2 theta0 in a frame rotating at omega on the ground level;
undoing that frame and removing the detuning by the gauge change of
Thm 8.8.36.3 gives u2.)

Certified (exact Fractions, outward-rounded integer square roots,
Machin enclosure of pi):
  C1  reproduction of the archived V6 rational bracket fl < F* < fu;
  C2  jump count J=4, jump sizes, piecewise Lipschitz constants, duration T;
  C3  c_V6 = 2 J g^2 + L0 T g + 2 lambda g (record Prop. C);
  C4  explicit-ramp lower bound F_*(0,S) >= (1 - 2 lambda v/S) fl - 2 delta(S)
      for S > |kappa| (G.40 Duhamel bound + 2-Lipschitz m), and the
      resulting bracket F_*(0,S) in [lower, fu] at listed S.
Floating-point diagnostics (labelled DIAG) check the gauge mapping only.
"""
from fractions import Fraction as Q
from math import isqrt
import sys, json, hashlib, pathlib

P = pathlib.Path(__file__).resolve().parent
OUT = {}

def cert(tag, msg):
    print(f"CERTIFIED: [{tag}] {msg}", flush=True)
    OUT[tag] = msg

def fail(tag, msg):
    print(f"FAILED: [{tag}] {msg}", flush=True)
    sys.exit(1)

N = 10**40
def sqrt_lo(x):
    x = Q(x); assert x >= 0
    return Q(isqrt(x.numerator * N * N // x.denominator), N)
def sqrt_hi(x):
    s = sqrt_lo(x)
    while s * s < x:
        s += Q(1, N)
    return s

def atan_bounds(x, n):
    a = sum(((-1)**j * x**(2*j+1) / Q(2*j+1) for j in range(n)), Q(0))
    b = a + (-1)**n * x**(2*n+1) / Q(2*n+1)
    return min(a, b), max(a, b)
a5, b5 = atan_bounds(Q(1, 5), 30); a239, b239 = atan_bounds(Q(1, 239), 15)
PI_LO = 16*a5 - 4*b239; PI_HI = 16*b5 - 4*a239
assert Q(31415926, 10**7) < PI_LO < PI_HI < Q(355, 113)
assert PI_HI - PI_LO < Q(1, 10**38)

# ---------------- archive regression (C1) --------------------------------
src = (P / 'archive_photon_gate_v10' / 'verify_v6.py').read_bytes()
js = (P / 'archive_photon_gate_v10' / 'verification_v6.json').read_bytes()
h1 = hashlib.sha256(src).hexdigest(); h2 = hashlib.sha256(js).hexdigest()
if h1 != '111fe0c5fd702d8854403527a47e5aa9c0f36137741f4234a9053501d3e8c85b' or \
   h2 != '4638aee418eba06dcfe09a6a4c409e98edd87d404130343568e8baa78d529779':
    fail('C1', 'archive hash mismatch')
arch = json.loads(js)['unrestricted']

lam = Q(1, 10**6); G = Q(3, 50); q = lam / G; D = Q(1393, 50000)
pi_lo_b = Q(31415926, 10**7); pi_hi_b = Q(355, 113)
Bu = 2*lam*(pi_hi_b-D)*Q(244947, 1000)/(1-Q(1, 64000000)) + 8*lam/244
Bfloor = lambda b: 1-b+b*b/2-b**3/6
Bceil = lambda b: 1-b+b*b/2
r_up = 1/(1+lam*(pi_lo_b-D)*Q(2449, 10)/2)
cos_lo = 1-D**2/2
def ratio(r, c):
    return Q(1) if r <= c else (1-c*c)/(1+r*r-2*r*c)
fl = Bfloor(Bu)*ratio(r_up, cos_lo)
f0 = Q(99847566, 10**8); assert fl > f0
def root_lo12(x, M=10**12):
    return Q(isqrt(x.numerator*M*M//x.denominator), M)
Bmax = 1-f0+(1-f0)**2/2+(1-f0)**3/(3*f0)
s = Q(21, 20)
c0 = 2*root_lo12(lam*G)*(1-2*q); cs = 2*root_lo12(s*lam*G)*(1-2*s*q)
fu = Q(0)
for i in range(810):
    lo = Q(i, 10000); hi = lo+Q(1, 10000); ang = pi_lo_b-hi
    X = max(Q(0), (cs*ang-Bmax)/(s-1)); r = root_lo12(f0*(1+X)); z = 1-lo*lo/2+lo**4/24
    assert 0 < r <= 1 and 0 < z <= 1
    fu = max(fu, Bceil(c0*ang)*ratio(r, z))
if str(fl) != arch['lower_fraction'] or str(fu) != arch['upper_fraction']:
    fail('C1', 'V6 rational bracket not reproduced')
assert fl > Q(9984756686, 10**10) and fu < Q(9984759417, 10**10)
cert('C1', f'V6 bracket reproduced exactly (fractions identical to archive): '
     f'{float(fl):.12f} = fl <= F* <= fu = {float(fu):.12f}, fu-fl < {float(fu-fl):.6e}')

# ---------------- V6 control data (C2) -----------------------------------
g = Q(1); v = Q(1, 2)
sin2 = q                       # sin^2 theta0 = 1/60000
cot2 = (1-sin2)/sin2           # = 59999
assert cot2 == 59999
d2 = (G/2)**2 * sin2*(1-sin2)  # drift^2, exact rational
assert 0 < d2 < Q(1, 10**7)
# |u_c|^2 = (1-d^2) + d^2 = 1 exactly.
uc2 = (1-d2) + d2; assert uc2 == 1
# kappa^2 = (1-d^2) (cot - tan)^2 = (1-d^2) (cot^2-1)^2 / cot^2
kap2 = (1-d2)*(cot2-1)**2/cot2
kap_hi = sqrt_hi(kap2); kap_lo = sqrt_lo(kap2)
L_rad = G*v/2                  # |u1'|,|u3'| <= Gamma v/2
L0_hi = max(kap_hi, L_rad)
# jumps (sizes)
j0 = v                          # |u1(0)|
jT = v                          # |u3(T)| (theta = 0 at T)
j12_sq = 1 - d2 + v*v           # |u_c - u1(t1-)|^2 = |u2(t2-) - u3(t2+)|^2
j12_hi = sqrt_hi(j12_sq); j12_lo = sqrt_lo(j12_sq)
assert j12_hi <= 2*g and j0 <= 2*g
J = 4
# coupling cap: |u1|,|u3| <= v + Gamma/4 < 1, |u2| = 1
assert v + G/4 <= g
# durations: theta0 = arcsin(sqrt q) in [sqrt q, sqrt q / sqrt(1-q)]
sq_lo = sqrt_lo(q); sq_hi = sqrt_hi(q)
th_lo = sq_lo; th_hi = sq_hi / sqrt_lo(1-q)
tr_lo = th_lo/v; tr_hi = th_hi/v
# omega = tan(theta0) sqrt(1-d^2) ; ta = (pi - D)/omega = (pi-D) sqrt(59999)/sqrt(1-d^2)
ta_lo = (PI_LO-D)*sqrt_lo(cot2)/sqrt_hi(1-d2)
ta_hi = (PI_HI-D)*sqrt_hi(cot2)/sqrt_lo(1-d2)
T_lo = 2*tr_lo+ta_lo; T_hi = 2*tr_hi+ta_hi
assert abs(float(T_lo) - arch['gT']) < 1e-6
cert('C2', f'zero-detuning V6 control: J={J} jump points (t=0,t1,t2,T); jump sizes '
     f'|j0|=|jT|=1/2, |j1|=|j2|=sqrt(1-d^2+1/4) in [{float(j12_lo):.12f},{float(j12_hi):.12f}]; '
     f'Lipschitz: radial pieces <= Gamma v/2 = {float(L_rad)}, arc |kappa| in '
     f'[{float(kap_lo):.10f},{float(kap_hi):.10f}] (kappa^2=(1-d^2)*59998^2/59999 exact); '
     f'|u|<=1 everywhere (|u_c|=1 exactly); gT in [{float(T_lo):.10f},{float(T_hi):.10f}]')

# ---------------- c_V6 (C3) ----------------------------------------------
cV6_hi = 2*J*g*g + L0_hi*T_hi*g + 2*lam*g
cV6_lo = 2*J*g*g + kap_lo*T_lo*g + 2*lam*g
cert('C3', f'c_V6 = 2Jg^2 + L0 T g + 2 lambda g in [{float(cV6_lo):.6f},{float(cV6_hi):.6f}] '
     f'(L0=|kappa|); Prop. C gives F_*(0,S) >= fl - c_V6/S, nonvacuous only for S > {float(cV6_hi/fl):.1f} g^2')

# ---------------- explicit ramps (C4) ------------------------------------
def delta_ramp(S):
    """upper bound on ||u_S - ubar||_L1 for S > kappa_hi"""
    Lr = kap_hi
    w = j12_hi/(S-Lr)
    return v*v/(2*S) + jT*jT/(2*S) + 2*(j12_hi*w/2 + Lr*w*w), w
def lower_ramp(S):
    dl, w = delta_ramp(S)
    assert 2*w <= ta_lo
    return (1 - lam*(v/S + v/S))*fl - 2*dl
rows = []
for S in [250, 300, 500, 1000, 10**4, 10**5, 10**6, 10**7, 10**8, 10**9, 10**10]:
    S = Q(S)
    lc = fl - cV6_hi/S
    lr = lower_ramp(S) if S > kap_hi else None
    best = max(lc, lr) if lr is not None else lc
    best = max(best, Q(0))  # F >= 0 trivially
    rows.append((S, lc, lr, best))
    cert('C4', f'S={int(S)} g^2: F_*(0,S) >= {float(best):.12f} '
         f'(PropC: {float(lc):.6e}; ramps: {"n/a" if lr is None else f"{float(lr):.12f}"}), '
         f'F_*(0,S) <= fu = {float(fu):.12f}; bracket width <= {float(fu-best):.3e}')
# asymptotic constant of the ramp bound: 2*delta(S)*S -> v^2 + jT^2 + 2 j12^2
c_ramp = 2*(v*v/2 + jT*jT/2 + j12_hi**2) + 2*lam*v*2*fl
cert('C4a', f'ramp bound: F_*(0,S) >= fl - c_r/S - O(1/(S(S-|kappa|))) with c_r <= {float(c_ramp):.10f} '
     f'(vs c_V6 ~ {float(cV6_hi):.1f}); valid for every S > |kappa| = {float(kap_hi):.6f}')
# thresholds for prescribed bracket width
for wdt in [Q(1, 10**6), Q(3, 10**7)]:
    lo, hi = kap_hi+1, Q(10**14)
    if fu - lower_ramp(hi) > wdt:
        fail('C4b', 'threshold search')
    while hi - lo > 1:
        mid = (lo+hi)//2
        if fu - lower_ramp(Q(mid)) <= wdt: hi = Q(mid)
        else: lo = Q(mid)
    cert('C4b', f'bracket width <= {float(wdt):.1e} for every S >= {int(hi)} g^2 '
         f'(monotone in S since F_*(0,S) is nondecreasing; checked at S={int(hi)})')

# ---------------- DIAG: gauge mapping of the arc (floating) --------------
try:
    import numpy as np
    from scipy.linalg import expm
    from scipy.integrate import solve_ivp
    from math import asin, sqrt, tan
    Gf = float(G); th = asin(sqrt(float(q))); st, ct = np.sin(th), np.cos(th)
    drift = Gf*st*ct/2; om = tan(th)*sqrt(1-drift**2); det = om/tan(th)**2
    uc = complex(-om*ct/st, -drift); kap = om-det
    y0 = np.array([0.6+0.1j, 0.3-0.2j]); tau = 2.0
    H = np.array([[om, uc], [uc.conjugate(), det-1j*Gf/2]], complex)
    y_code = np.diag([np.exp(1j*om*tau), 1]) @ expm(-1j*H*tau) @ y0
    def rhs(t, y):
        u = uc*np.exp(1j*kap*t)
        return np.array([[0, -1j*u], [-1j*np.conj(u), -Gf/2]], complex) @ y
    sol = solve_ivp(rhs, (0, tau), y0, rtol=1e-12, atol=1e-14, max_step=1e-3)
    ya = sol.y[:, -1]
    print(f"DIAG: arc gauge check over tau=2: |a_code - a_zero_detuning| = {abs(y_code[0]-ya[0]):.3e}, "
          f"|b| moduli {abs(y_code[1]):.12f} vs {abs(ya[1]):.12f}", flush=True)
except Exception as e:
    print('DIAG: skipped', e)

(P / 'pg_v6_slew_out.json').write_text(json.dumps(OUT, indent=1))
print('DONE')
