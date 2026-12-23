#!/usr/bin/env python3
"""Independent R11 exact Floquet, T3, small-denominator, noise and first-law test.
Run: OPENBLAS_NUM_THREADS=1 python src/verify_r11.py
Theorem proofs are in main.tex; this is a finite-volume consistency check.
"""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp, simpson
from scipy.linalg import eigh, expm, expm_frechet

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results' / 'verification_r11.json'
OUT.parent.mkdir(exist_ok=True)
L = 3
NQ = 2 * L
D = 1 << NQ
I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1, -1]).astype(complex)
PA = {'I': I2, 'X': X, 'Y': Y, 'Z': Z}


def pterm(site_terms):
    arr = np.array([[1]], complex)
    for i in range(NQ):
        arr = np.kron(arr, site_terms.get(i, I2))
    return arr


Xop = [pterm({r: X}) for r in range(NQ)]
Yop = [pterm({r: Y}) for r in range(NQ)]
Zop = [pterm({r: Z}) for r in range(NQ)]
Id = np.eye(D, dtype=complex)
J, g, h, lam = 0.61, 0.43, 0.17, 0.26
j = 4*abs(J) + 2*abs(g) + 2*abs(h) + abs(lam)
H0 = np.zeros((D, D), complex)
for r in range(L - 1):
    for alpha in (0, 1):
        H0 += J * (Zop[2*r+alpha] @ Zop[2*(r+1)+alpha])
for alpha in (0, 1):
    H0 += J * (Zop[2*(L-1)+alpha] @ Zop[1-alpha])
for r in range(L):
    for a in (0, 1):
        H0 += g * Xop[2*r+a] + h * Zop[2*r+a]
    H0 += lam * (Zop[2*r] @ Zop[2*r+1])

Sswap = 0.5 * (np.kron(I2, I2) + np.kron(X, X) + np.kron(Y, Y) + np.kron(Z, Z))
SW = []
Ktotal = np.zeros_like(H0)
M = np.eye(D, dtype=complex)
for r in range(L):
    S = np.array([[1]], complex)
    for v in range(L):
        S = np.kron(S, Sswap if v == r else np.eye(4))
    SW.append(S)
    Kr = (Id-S)/2
    Ktotal += Kr
    M = M @ S

om = 18.0
T = 2*np.pi/om
Ek, Vk = eigh(Ktotal)
Eh, Vh = eigh(H0)


def U0(t):
    return (Vh * np.exp(-1j*t*Eh)) @ Vh.conj().T


def theta(t):
    return 0.5*om*t - 0.5*np.sin(om*t)


def dtheta(t):
    return 0.5*om*(1-np.cos(om*t))


def ddtheta(t):
    return 0.5*om*om*np.sin(om*t)


def G(t):
    return (Vk * np.exp(-1j*theta(t)*Ek)) @ Vk.conj().T


def H(t):
    gt=G(t)
    return gt @ H0 @ gt.conj().T + dtheta(t)*Ktotal


rng = np.random.default_rng(20261122)
psi0 = rng.normal(size=D) + 1j*rng.normal(size=D)
psi0 /= np.linalg.norm(psi0)


def exact(t):
    return G(t) @ (U0(t) @ psi0)


sol = solve_ivp(lambda t, psi: -1j*H(t)@psi, (0,2*T), psi0,
                method='DOP853', rtol=5e-11, atol=5e-12, dense_output=True)
assert sol.success
err_two = float(np.linalg.norm(sol.y[:,-1]-exact(2*T)))
assert err_two < 5e-8, err_two
symmetry_resid = float(np.linalg.norm(M@H0-H0@M))
exact_two = float(np.linalg.norm((M@U0(T)) @ (M@U0(T))-U0(2*T)))
period_resid = float(np.linalg.norm(H(.231*T)-H(1.231*T)))
assert max(symmetry_resid, exact_two, period_resid)<1e-10
E_start = float(np.vdot(psi0, H0@psi0).real)
E_after = float(np.vdot(exact(2*T), H0@exact(2*T)).real)
assert abs(E_start-E_after)<1e-10


def physical_power(t):
    gt = G(t)
    ht = gt@H0@gt.conj().T
    # (d/dt) (G H0 G†) = -i theta' [K, G H0 G†]
    hdot = -1j * dtheta(t) * (Ktotal@ht-ht@Ktotal) + ddtheta(t)*Ktotal
    ps=exact(t)
    return float(np.vdot(ps, hdot@ps).real)

power_times = np.linspace(0,2*T, 1001)
Wphysical = float(simpson([physical_power(t) for t in power_times], x=power_times))
assert abs(Wphysical)<2e-6, Wphysical
mid_refE = float(np.vdot(exact(.33*T), H0@exact(.33*T)).real)

# Exact T3 quasiperiodic drive (not assigned a fictitious common period).
Oms = om*np.array([1, np.sqrt(2), np.sqrt(3)])
cmat = np.array([[.10,.07,.09],[.08,.11,.05],[.06,.07,.13]])

def zeta(t):
    return (cmat*np.sin(Oms*t)[:,None]).sum(axis=0)

def dzeta(t):
    return (cmat*Oms[:,None]*np.cos(Oms*t)[:,None]).sum(axis=0)

def Gq(t):
    # all generators are diagonal and commute
    diagonal = np.sum([zeta(t)[r]*np.diag(Zop[2*r]) for r in range(L)],axis=0)
    return np.diag(np.exp(-1j*diagonal))

def Hq(t):
    gt=Gq(t)
    return gt@H0@gt.conj().T + sum(dzeta(t)[r]*Zop[2*r] for r in range(L))

def qexact(t):
    return Gq(t)@(U0(t)@psi0)

qt = 0.43
solq=solve_ivp(lambda t, psi: -1j*Hq(t)@psi, (0,qt), psi0,
               method='DOP853',rtol=5e-11,atol=5e-12)
assert solq.success
q_error=float(np.linalg.norm(solq.y[:,-1]-qexact(qt)))
qE = float(np.vdot(qexact(qt),H0@qexact(qt)).real)
q_bound = float(2*abs(g)*np.abs(np.sin(zeta(qt))).sum()/L)
assert abs(qE-E_start)/L <= q_bound+1e-10
assert q_error<5e-8

# Algebraic Diophantine certificate; the global inequality is proven in main.tex.
C_alg = float(1+np.sqrt(2)+np.sqrt(3))
ratio_floor = 1/C_alg**3
finite_scan_margin=1e100
for k1 in range(-6,7):
    for k2 in range(-6,7):
        for k3 in range(-6,7):
            m=abs(k1)+abs(k2)+abs(k3)
            if m == 0: continue
            val=abs(k1+k2*np.sqrt(2)+k3*np.sqrt(3))
            finite_scan_margin=min(finite_scan_margin, val*m**3)
assert finite_scan_margin >= ratio_floor-1e-12

# Genuine finite-Fourier additive T3 problem, not the exact gauge construction.
vc = np.array([.09,.06,.05])
Ps = [Xop[0], Yop[0], Zop[0]]

def onsite_w(t):
    return sum(vc[a]*np.cos(Oms[a]*t)*Ps[a] for a in range(3))

def onsite_s(t):
    return sum(vc[a]*np.sin(Oms[a]*t)/Oms[a]*Ps[a] for a in range(3))

def hm_tilde(t):
    Sr=sum(onsite_s_r(t,r) for r in range(L))
    Wr=sum(onsite_w_r(t,r) for r in range(L))
    R = expm(-1j*Sr)
    Rp = expm_frechet(-1j*Sr, -1j*Wr, compute_expm=False)
    return R.conj().T @ (H0+Wr) @ R -1j*R.conj().T @ Rp


def onsite_w_r(t,r):
    return sum(vc[a]*np.cos(Oms[a]*t)*[Xop[2*r],Yop[2*r],Zop[2*r]][a] for a in range(3))

def onsite_s_r(t,r):
    return sum(vc[a]*np.sin(Oms[a]*t)/Oms[a]*[Xop[2*r],Yop[2*r],Zop[2*r]][a] for a in range(3))

s_finite=float((abs(vc)/Oms).sum())
w_finite=float(abs(vc).sum())
normal_bound=(4*j+w_finite)*s_finite
normal_norms=[]
for t in [.05,.18,.39]:
    hb=hm_tilde(t)
    val=float(np.linalg.norm(hb-H0,ord=2)/L)
    normal_norms.append(val)
    assert val<=normal_bound+2e-9,(val,normal_bound)

# A stationary initial Gibbs state spectral tail of one rung operator.
B = Zop[0]
B_energy = Vh.conj().T @ B @ Vh
beta = 0.3
weights = np.exp(-beta*(Eh-Eh.min()))
weights /= weights.sum()
energy_diff = Eh[:,None]-Eh[None,:]
weights_nm=abs(B_energy)**2 * weights[None,:]
spectral = []
for nu in np.linspace(.2*j,5*j,11):
    tail=float(weights_nm[energy_diff>=nu-1e-14].sum())
    bound=float(4**(-np.floor(nu/(4*j))))
    assert tail<=bound+1e-10,(nu,tail,bound)
    spectral.append({'nu':float(nu),'tail':tail,'bound':bound})

# A stationary Gaussian-marginal OU sample on a discrete time grid, interpreted
# as a piecewise constant noise path. Check the *pathwise* inequality.
dt=0.015
steps=35
sigma=.15
gamma_noise=1.1
xi=rng.normal(0,sigma,size=L)
ps=psi0.copy()
path_integral=0.0
E0_noise=float(np.vdot(ps,H0@ps).real)
for s in range(steps):
    path_integral += dt*float(np.sum(np.abs(xi)))
    Hnoisy=H0+sum(xi[r]*Xop[2*r] for r in range(L))
    ps=expm(-1j*dt*Hnoisy)@ps
    xi=np.exp(-gamma_noise*dt)*xi + sigma*np.sqrt(1-np.exp(-2*gamma_noise*dt))*rng.normal(size=L)
E_noise=float(np.vdot(ps,H0@ps).real)
noise_actual=abs(E_noise-E0_noise)/L
noise_bound=2*j*path_integral/L
assert noise_actual<=noise_bound+1e-10
expected_ens=2*j*sigma*np.sqrt(2/np.pi)*(dt*steps)

# Check time-dependent GKSL first law directly for an arbitrary pure state.
t=.22*T
Ht=H(t)
gt=G(t)
control_H=gt@H0@gt.conj().T
Hdot=-1j*dtheta(t)*(Ktotal@control_H-control_H@Ktotal)+ddtheta(t)*Ktotal
lower=(Xop[0]+1j*Yop[0])/2
F=gt@lower@gt.conj().T
rate=.23
rho=np.outer(psi0,psi0.conj())
diss=F@rho@F.conj().T-.5*(F.conj().T@F@rho+rho@F.conj().T@F)
rhodot=-1j*(Ht@rho-rho@Ht)+rate*diss
firstlaw_lhs=np.trace(rhodot@Ht+rho@Hdot)
firstlaw_rhs=np.trace(rho@Hdot)+rate*np.trace(diss@Ht)
firstlaw_res=float(abs(firstlaw_lhs-firstlaw_rhs))
assert firstlaw_res<1e-10
adjoint_H=lower.conj().T@H0@lower-0.5*(lower.conj().T@lower@H0+H0@lower.conj().T@lower)
lindblad_operator_norm=float(np.linalg.norm(adjoint_H,ord=2))
assert lindblad_operator_norm<=2*j+1e-12

results = {'model':{'rungs':L,'qubits':NQ,'J':J,'g':g,'h':h,'lambda':lam,'j_local_upper':j,'omega':om,'period':T},
'periodic': {'numerical_schrodinger_error_2T':err_two,'swap_commutator_norm':symmetry_resid,'U_2T_exact_identity_norm':exact_two,'H_periodicity_norm':period_resid,'stroboscopic_reference_energy_delta':E_after-E_start,'integrated_physical_work_numerical':Wphysical,'midcycle_reference_energy_delta':mid_refE-E_start},
'quasiperiodic_exact': {'frequencies':Oms.tolist(),'time':qt,'schrodinger_error':q_error,'bare_energy_density_drift':abs(qE-E_start)/L,'bare_energy_bound':q_bound},
'small_divisors':{'C_alg':C_alg,'global_gamma_over_omega':ratio_floor,'finite_scan_6_margin':finite_scan_margin,'finite_Fourier_s_bound':s_finite,'finite_Fourier_w_bound':w_finite,'normal_form_bound':normal_bound,'normal_form_sample_actual':normal_norms},
'spectral':spectral,
'noise':{'time':dt*steps,'pathwise_energy_density_drift':noise_actual,'pathwise_bound':noise_bound,'theoretical_expected_bound':expected_ens,'sample_path_kind':'piecewise-constant Gaussian OU-sampled sequence'},
'first_law':{'identity_residual':firstlaw_res,'local_jump_adjoint_H_norm':lindblad_operator_norm,'local_Lindblad_upper':2*j}}
OUT.write_text(json.dumps(results,indent=2))
print(json.dumps(results,indent=2))
