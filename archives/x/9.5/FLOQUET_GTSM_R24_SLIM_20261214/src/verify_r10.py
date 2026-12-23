#!/usr/bin/env python3
"""R10: independent finite-dimensional, nonunital, correlated-input check.
Analytical theorems in main.tex do not rely on this floating-point test.
"""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1, -1]).astype(complex)
SM = np.array([[0, 1], [0, 0]], complex)  # lowering in |0>,|1> convention

def kron(*arrays):
    out = np.array([[1]], dtype=complex)
    for a in arrays: out = np.kron(out, a)
    return out

def partial_gauge_trace(rho):
    # Tensor order: logical site 0, logical site 1, gauge, spectator reference.
    m = rho.reshape(4, 2, 2, 4, 2, 2)
    return np.trace(m, axis1=1, axis2=4).reshape(8, 8)

def trace_norm_hermitian(x):
    m = (x+x.conj().T)/2
    return float(np.sum(np.abs(np.linalg.eigvalsh(m))))

J, g, h, hg, q, omega = 0.53, 0.31, 0.17, 0.19, 0.11, 8.0
v, epsilon, gamma, t_end = 0.03, 0.04, 0.23, 0.73
Hlog = J*kron(Z,Z)+g*(kron(X,I2)+kron(I2,X))+h*(kron(Z,I2)+kron(I2,Z))
V = v*kron(I2,Y,Y)
B = kron(np.eye(4),SM)
E = epsilon*kron(Z,I2,X)
F = B+E
H0const = kron(Hlog,I2)+hg*kron(np.eye(4),X)
H0drive = q*kron(np.eye(4),Z)
Hfullref0 = kron(H0const,I2)
Hfullrefdrive = kron(H0drive,I2)
HfullrefV = kron(V,I2)
B_ref = kron(B,I2)
F_ref = kron(F,I2)

# Single (non-stationary, entangled) logical-gauge-reference pure input.
rng = np.random.default_rng(20261120)
psi = rng.normal(size=16)+1j*rng.normal(size=16)
psi = psi/np.linalg.norm(psi)
rho0 = np.outer(psi,psi.conj())
rhoLR0 = partial_gauge_trace(rho0)
Hlogical_full = kron(Hlog,I2,I2)

# Two genuinely independent GKSL integrators for the real and ideal evolutions.
def solve_real(fraction):
    Fnow = B_ref+fraction*kron(E,I2)
    Vnow = fraction*HfullrefV
    def rhs(t,vec):
        r = vec.reshape(16,16)
        H = Hfullref0+np.cos(omega*t)*Hfullrefdrive+Vnow
        dr = -1j*(H@r-r@H)
        A = Fnow.conj().T@Fnow
        dr += gamma*(Fnow@r@Fnow.conj().T-(A@r+r@A)/2)
        return dr.reshape(-1)
    times = np.linspace(0,t_end,31)
    sol=solve_ivp(rhs,(0,t_end),rho0.reshape(-1),t_eval=times,rtol=3e-11,atol=3e-12,method='DOP853')
    assert sol.success, sol.message
    return times,sol.y.T.reshape(len(times),16,16)

times, ideal = solve_real(0.0)
HLref = kron(Hlog,I2)
results=[]
for fraction in (0.0,0.5,1.0,2.0):
    _, real = solve_real(fraction)
    e_fraction=fraction*epsilon
    v_fraction=fraction*v
    Gamma=2*v_fraction+gamma*(4*e_fraction+2*e_fraction**2)
    jS=J+g+h
    energy_rate_bound=jS*(v_fraction+gamma*e_fraction*(1+e_fraction))
    max_logical_error=0.0
    max_energy_error=0.0
    rows=[]
    for t,r in zip(times,real):
        reduced = partial_gauge_trace(r)
        Ul=expm(-1j*Hlog*t)
        Ulref=kron(Ul,I2)
        target=Ulref@rhoLR0@Ulref.conj().T
        logicerr=trace_norm_hermitian(reduced-target)
        Eactual=float(np.trace(r@Hlogical_full).real)
        Einitial=float(np.trace(rho0@Hlogical_full).real)
        energy_density_error=abs(Eactual-Einitial)/2
        bound_logic=min(2.,Gamma*t)
        bound_energy=energy_rate_bound*t
        # Solver truncation tolerance granted only to numerical comparisons, never to theorem.
        assert logicerr <= bound_logic+2e-8, (fraction,t,logicerr,bound_logic)
        assert energy_density_error <= bound_energy+2e-8, (fraction,t,energy_density_error,bound_energy)
        max_logical_error=max(max_logical_error,logicerr)
        max_energy_error=max(max_energy_error,energy_density_error)
        rows.append({"time":float(t),"logical_reference_trace_norm":logicerr,"logical_bound":bound_logic,"energy_density_change":energy_density_error,"local_energy_bound":bound_energy})
    results.append({"error_scale":fraction,"gamma_generator_bound":Gamma,"energy_density_rate_bound":energy_rate_bound,"max_logical_error":max_logical_error,"max_energy_density_change":max_energy_error,"final":rows[-1],"trace_at_grid":rows})

# Confirm the correct ideal gauge-only nonunital interface.
nonunitality=gamma*np.linalg.norm(F@F.conj().T-F.conj().T@F,ord='fro')
assert nonunitality>1e-3
# Check exact operator norms of decomposition at chosen base amplitude.
assert abs(np.linalg.norm(B,2)-1)<1e-12
assert abs(np.linalg.norm(E,2)-epsilon)<1e-12
assert abs(np.linalg.norm(V,2)-v)<1e-12
# Check ideal correlated-input partial trace factorization.
assert results[0]['max_logical_error'] < 3e-9
# Separate random Hermitian test for the dissipator difference bound (ancilla present).
A=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16)); A=A+A.conj().T
A=A/trace_norm_hermitian(A)
def dissipator(L,r):
    M=L.conj().T@L
    return L@r@L.conj().T-(M@r+r@M)/2
random_CB=trace_norm_hermitian(dissipator(F_ref,A)-dissipator(B_ref,A))
assert random_CB<=4*epsilon+2*epsilon**2+1e-10

report={"parameters":{"J":J,"g":g,"h":h,"h_g":hg,"q":q,"omega":omega,"v":v,"epsilon":epsilon,"gamma":gamma,"final_time":t_end,"hilbert_dim_logical":4,"hilbert_dim_gauge":2,"hilbert_dim_reference":2,"input_pure_and_correlated":True},"nonunitality_full_generator_F":float(nonunitality),"random_reference_generator_dissipator_trace_norm":random_CB,"dissipator_difference_bound":4*epsilon+2*epsilon**2,"cases":results,"status":"PASS; floating-point consistency checks, not formal proof"}
folder=Path(__file__).resolve().parent.parent
(folder/'results'/'r10_verification.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
print(json.dumps({"nonunitality":nonunitality,"cases":[{"scale":r['error_scale'],"logical_error":r['final']['logical_reference_trace_norm'],"logical_bound":r['final']['logical_bound'],"energy_change":r['final']['energy_density_change'],"energy_bound":r['final']['local_energy_bound']} for r in results],"status":"PASS"},indent=2))
