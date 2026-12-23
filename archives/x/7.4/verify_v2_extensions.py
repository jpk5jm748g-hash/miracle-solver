#!/usr/bin/env python3
"""Independent V2 identities and spectral-kernel checks.

The ED benchmark is a 3-site 1D slice, with spin-flip seam; the exact theorem
applies to all 3D tori. The 3D Gaussian graph trace is verified at L=3,4,5.
These are numerical regression checks, not replacement for analytic proofs.
"""
import io, json, runpy, contextlib
import numpy as np
from pathlib import Path

with contextlib.redirect_stdout(io.StringIO()):
    a = runpy.run_path(str(Path(__file__).parent / 'verify_transport.py'))
h, j = a['h'], a['j']
V = int(a['N_SITE'])
U, vv, t = float(a['U']), np.asarray(a['V_SITE']), float(a['T_HOP'])
DIM = a['DIM']
H_kin = h - np.diag(h.diagonal())
kin_comm = H_kin @ j - j @ H_kin
comm = h @ j - j @ h
m0 = float(np.trace(j@j).real / DIM / V)
m2 = float(np.trace(comm.conj().T@comm).real / DIM / V)
gamma2 = m2/m0
pred = U**2/2 + np.sum((vv-np.roll(vv, -1))**2) / V
assert np.max(np.abs(kin_comm)) < 1e-12
assert abs(m0-t*t)<1e-12
assert abs(gamma2-pred)<1e-12

# Reconstruct the finite-T optical response from ED data.
en, vec = np.linalg.eigh(h)
β = float(a['BETA'])
p = np.exp(-β*(en-en[0]));p /= p.sum()
je = vec.conj().T @ j @ vec
δ = en[None,:] - en[:,None]
reg = abs(δ)>1e-10
w = np.zeros_like(δ)
for n in range(DIM):
    for m in range(DIM):
        d = δ[n,m]
        w[n,m] = p[n] if abs(d) < 1e-10 else p[n]*(-np.expm1(-β*d))/(β*d)
q = np.pi*β*(w*np.abs(je)**2/V)
S0 = float(q[reg].sum());S2=float(np.sum(q[reg]*δ[reg]**2))
η = 2.
G = float(np.sum(q[reg]*np.exp(-δ[reg]**2/(2*η**2)))/(np.sqrt(2*np.pi)*η))
Gl = float(S0*np.exp(-S2/(2*η*η*S0))/(np.sqrt(2*np.pi)*η))
L = float(np.sum(q[reg]*(η/(η**2+δ[reg]**2)))/np.pi)
Ll = float(S0*η/(np.pi*(η**2+S2/S0)))
assert Gl <= G <= S0/(np.sqrt(2*np.pi)*η)
assert Ll <= L <= S0/(np.pi*η)

# Exact Gaussian quadratic-form traces for three independent 3D tori.
gcheck=[]
for Ldim in (3,4,5):
    I = np.eye(Ldim); S = np.roll(I,1,axis=0)
    A = 2*I-S-S.T
    A3 = np.kron(A,np.eye(Ldim*Ldim))
    vol = Ldim**3
    assert abs(np.trace(A3) - 2*vol)<1e-10
    assert abs(np.trace(A3@A3) - 6*vol)<1e-10
    gcheck.append({'L':Ldim,'V':vol,'trA':float(np.trace(A3)), 'trA2':float(np.trace(A3@A3)), 'variance_over_W4':12/vol})

result={
 'model':'three-site twisted Hubbard ED benchmark / tracial 3D Gaussian graph identities',
 'm0_trace':m0,'tracial_m2_direct':m2,'gamma2_exact_diagonalization':gamma2,
 'gamma2_local_formula':float(pred),'gamma2_residual':float(gamma2-pred),
 'commutator_kinetic_current_max':float(np.max(np.abs(kin_comm))),
 'gaussian_eta':η,'gaussian_signal':G,'jensen_gaussian_lower':Gl,
 'lorentzian_signal':L,'jensen_lorentzian_lower':Ll,
 'optical_S0':S0,'optical_S2':S2,
 'torus_graph_checks':gcheck,
 'theorem_status':'finite-size identities exact algebraically; 3D thermodynamic theorem proved in manuscript by LR + ergodic arguments; dc remains open'
}
with open('verified_v2_results.json','w') as f: json.dump(result,f,indent=2)
print(json.dumps(result,indent=2))
