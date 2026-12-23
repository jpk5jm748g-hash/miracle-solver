#!/usr/bin/env python3
"""R9 independent finite-dimensional GKSL and non-Markovian checks.
Every output is finite-precision verification, not a formal proof.
Run from the cumulative archive root: python src/verify_r9.py
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results'
OUT.mkdir(exist_ok=True)
I2 = np.eye(2, dtype=complex)
X = np.array([[0,1],[1,0]], dtype=complex)
Y = np.array([[0,-1j],[1j,0]], dtype=complex)
Z = np.diag([1,-1]).astype(complex)
zero = np.zeros((2,2), dtype=complex)
Fdown = np.array([[0,1],[0,0]], dtype=complex)
Fup = Fdown.conj().T


def dagger(a): return a.conj().T

def kron_all(parts):
    a = np.array([[1.0]], dtype=complex)
    for p in parts: a = np.kron(a, p)
    return a

def onsite(op, n, i):
    return kron_all([op if j == i else I2 for j in range(n)])

def dissipator(rho, F):
    A = dagger(F)@F
    return F@rho@dagger(F) - (A@rho+rho@A)/2

def dissipator_dual(A, F):
    FF = dagger(F)@F
    return dagger(F)@A@F-(FF@A+A@FF)/2

def lin(A, K, jumps):
    out = -1j*(K@A-A@K)
    for rate, F in jumps: out += rate*dissipator(A,F)
    return out

def lindual(A, K, jumps):
    out = 1j*(K@A-A@K)
    for rate, F in jumps: out += rate*dissipator_dual(A,F)
    return out

def hs(A): return float(np.linalg.norm(A,'fro'))

# Test 1: arbitrary nonunital qubit GKSL, approximate faithful stationary state.
K = .22*X+.11*Z
jumps = [(.31,Fdown),(.09,Fup)]
# Stationary qubit solved by linear constraints (not assumed analytically).
Lmat = np.column_stack([lin(np.eye(4,dtype=complex)[:,j].reshape(2,2,order='F'),K,jumps).reshape(-1,order='F') for j in range(4)])
trace_row = np.eye(2).reshape(-1,order='F')
aug = np.vstack([Lmat,trace_row]); target = np.r_[np.zeros(4,dtype=complex),1]
vec = np.linalg.lstsq(aug, target, rcond=None)[0]
sigma = vec.reshape(2,2,order='F'); sigma = (sigma+dagger(sigma))/2; sigma /= np.trace(sigma)
assert np.linalg.eigvalsh(sigma)[0] > 1.e-5
sigma_tilde = .963*sigma+.037*np.diag([1.,0.])
A = Z+.4*X
B = float(np.linalg.norm(A,2))
LA = lindual(A,K,jumps)
resid = lin(sigma_tilde,K,jumps)
Csum = sum(rate * float(np.trace(sigma_tilde@dagger(F@A-A@F)@(F@A-A@F)).real) for rate,F in jumps)
identity_rhs = float((np.trace(resid@A@A)-2*np.trace(sigma_tilde@A@LA).real).real)
delta = float(np.linalg.norm(LA,2)); eta = float(np.linalg.norm(resid,ord='nuc'))
m = float(np.min(np.linalg.eigvalsh(sigma_tilde)))
upper = 2*B*delta+B**2*eta
weighted_commutator_bound = upper/m
indiv = {f'jump_{j}':hs(F@A-A@F) for j,(rate,F) in enumerate(jumps)}
comm_coherent = hs(K@A-A@K)
coherent_upper = np.sqrt(2)*delta+sum(np.sqrt(rate)*np.linalg.norm(F,2)*np.sqrt(upper/m) for rate,F in jumps)
assert abs(Csum-identity_rhs)<1e-12
assert Csum>=-1e-12 and Csum<=upper+1e-12
assert sum(rate*c*c for (rate,_),c in zip(jumps,indiv.values())) <= weighted_commutator_bound+1e-12
assert comm_coherent<=coherent_upper+1e-12

# Test 2: non-Markovian quantum bath (not a GKSL effective bath),
# with a genuinely noncommuting interacting logical 2-spin Hamiltonian.
J,g,h = .67,.41,.23
Hlog = J*np.kron(Z,Z)+g*(np.kron(X,I2)+np.kron(I2,X))+h*(np.kron(Z,I2)+np.kron(I2,Z))
Ig = np.eye(4,dtype=complex)
Il = np.eye(4,dtype=complex)
Xg=np.kron(X,I2); Zg=np.kron(Z,I2); Yg=np.kron(Y,I2)
Xb=np.kron(I2,X); Zb=np.kron(I2,Z)

def Hgb(t):
    # Noncommuting time-dependence and nontrivial gauge-bath interaction.
    return (.43*Xg+.18*Zb+.37*(Zg@Zb)
            +.21*np.sin(2.7*t+.2)*(Xg@Zb)
            +.17*np.cos(np.sqrt(2)*t+.4)*(Yg@Xb)
            +.09*np.sin(np.sqrt(3)*t-.1)*Zg)

def ode_full(t, y):
    u=y.reshape(16,16)
    htot=np.kron(Hlog,Ig)+np.kron(Il,Hgb(t))
    return (-1j*htot@u).reshape(-1)

def ode_gauge(t,y): return (-1j*Hgb(t)@y.reshape(4,4)).reshape(-1)

tfinal=.73
full=solve_ivp(ode_full,(0,tfinal),np.eye(16,dtype=complex).reshape(-1),rtol=2e-12,atol=2e-13)
gau=solve_ivp(ode_gauge,(0,tfinal),np.eye(4,dtype=complex).reshape(-1),rtol=2e-12,atol=2e-13)
assert full.success and gau.success
Ufull=full.y[:,-1].reshape(16,16)
Ug=gau.y[:,-1].reshape(4,4)
Uref=np.kron(expm(-1j*tfinal*Hlog),Ug)
U_err=hs(Ufull-Uref)
seed=20261120
rng=np.random.default_rng(seed)
psi=rng.normal(size=16)+1j*rng.normal(size=16); psi/=np.linalg.norm(psi)
rho=np.outer(psi,psi.conj())
rho_out=Ufull@rho@dagger(Ufull)

def reduced_logical(r): return np.einsum('agbg->ab',r.reshape(4,4,4,4))
rho_l0=reduced_logical(rho)
rho_lend=reduced_logical(rho_out)
UL=expm(-1j*tfinal*Hlog)
red_err=hs(rho_lend-UL@rho_l0@dagger(UL))
energy_err=abs(np.trace(rho_lend@Hlog)-np.trace(rho_l0@Hlog))
assert U_err<3e-9 and red_err<3e-9 and energy_err<3e-9

# Test 3: sharp uniform X-jump leakage at L=3, consistent with R8 local ledger.
L=3; kappa=.13
ZZ=sum(onsite(Z,L,i)@onsite(Z,L,(i+1)%L) for i in range(L))
ZX=sum(onsite(X,L,i) for i in range(L))
Zsum=sum(onsite(Z,L,i) for i in range(L))
H3=J*ZZ+g*ZX+h*Zsum
Kj=[(kappa,onsite(X,L,i)) for i in range(L)]
actual_leak=lindual(H3,H3,Kj)
expected_leak=-kappa*(4*J*ZZ+2*h*Zsum)
leak_op_error=hs(actual_leak-expected_leak)
rate_density=kappa*(4*J+2*h)
plus=np.zeros(2**L,dtype=complex);plus[0]=1.
rho0=np.outer(plus,plus.conj())
initial_rate=float(np.trace(rho0@actual_leak).real/L)
assert leak_op_error<1e-11
assert abs(initial_rate+rate_density)<1e-12
Tend=.35

def ode_density(t,y): return lin(y.reshape(2**L,2**L),H3,Kj).reshape(-1)
sol=solve_ivp(ode_density,(0,Tend),rho0.reshape(-1),t_eval=np.linspace(0,Tend,71),rtol=2e-11,atol=2e-12)
assert sol.success
energies=[float(np.trace(sol.y[:,i].reshape(2**L,2**L)@H3).real/L) for i in range(len(sol.t))]
deltas=[abs(e-energies[0]) for e in energies]
assert all(x<=rate_density*t+3e-10 for x,t in zip(deltas,sol.t))

result={
 'test':'R9 finite-dimensional exact identities and independent numerical evolution',
 'date_kst':'2026-11-20', 'status':'PASS',
 'quantitative_rigidity':{
   'faithful_stationarity_residual':hs(lin(sigma,K,jumps)),
   'approx_stationarity_trace_residual_eta':eta,
   'reference_drift_operator_delta':delta,
   'reference_operator_norm_B':B,
   'approx_state_min_eig':m,
   'weighted_dirichlet_LHS':Csum,
   'exact_identity_RHS':identity_rhs,
   'exact_identity_error':abs(Csum-identity_rhs),
   'quantitative_certificate_RHS':upper,
   'sum_gamma_commutator_squared':sum(rate*c*c for (rate,_),c in zip(jumps,indiv.values())),
   'unweighted_commutator_square_bound':weighted_commutator_bound,
   'coherent_commutator_hs':comm_coherent,
   'coherent_commutator_upper':coherent_upper,
 },
 'nonmarkov_bath':{'logical_qubits':2,'gauge_qubits':1,'bath_qubits':1,'dimension':16,
                   'time':tfinal,'full_vs_tensor_propagator_HS':U_err,
                   'logical_reduced_state_error_HS':red_err,
                   'logical_energy_conservation_abs_error':float(energy_err),
                   'seed':seed},
 'sharp_leakage':{'logical_sites':L, 'kappa':kappa,'J':J,'g':g,'h':h,
                  'density_drift_bound_coefficient':rate_density,
                  'initial_density_drift':initial_rate,
                  'operator_ledger_residual_HS':leak_op_error,
                  'max_bound_overshoot':max(v-rate_density*t for v,t in zip(deltas,sol.t)),
                  'times':list(map(float,sol.t)),
                  'drift_abs_density':deltas}
}
(OUT/'verification_r9.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
print(json.dumps({k:{x:y for x,y in v.items() if x not in ('times','drift_abs_density')} for k,v in [*result.items()][3:] if isinstance(v,dict)},indent=2))
print('R9 VERIFICATION: PASS')
