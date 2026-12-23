#!/usr/bin/env python3
"""Independent real-time validation of R8 microscopic Kubo susceptibility.
Actual forward/backward electric Peierls pulses, entire 96-state 3D Gaussian
Fermi--Dirac density matrix, midpoint unitary evolution, two-sided derivative.
No relaxation time. Dimensionless t_hop=hbar=e=a=1.
"""
import json
import sys
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import simpson

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import r8_dynamic_kubo as core

rng=np.random.default_rng(20261118)
_=rng.normal(0,0,48)  # advance exactly as r8_dynamic_kubo.py's clean control
v=rng.normal(0,.14,48)  # independent 3D impurities with same deterministic sample as case 1
mx,ny,nz=1,3,4
phi0=.37; tau=.082
H0,K0,D0=core.lattice(mx,ny,nz,v,phase=phi0)
e,U=eigh(H0,check_finite=False)
occ=core.expit(-e/tau)
rho0=(U*occ)@U.conj().T
sp=core.spectral(H0,K0,D0,tau)
n=mx*4*ny*nz
T=1.8; omega=1.3

def g(t):return np.sin(omega*t)*(1-np.exp(-3*t))

def final_current(epsilon,dt):
    Ue=np.eye(len(e),dtype=complex)
    nn=round(T/dt); dt=T/nn
    for j in range(nn):
        smid=(j+.5)*dt
        h,_,_=core.lattice(mx,ny,nz,v,phase=phi0+epsilon*g(smid))
        energies,W=eigh(h,check_finite=False)
        Ue=(W*np.exp(-1j*energies*dt))@(W.conj().T@Ue)
    rho=Ue@rho0@Ue.conj().T
    _,kt,_=core.lattice(mx,ny,nz,v,phase=phi0+epsilon*g(T))
    return float(-np.trace(rho@kt).real/n),float(np.linalg.norm(Ue.conj().T@Ue-np.eye(len(e))))

ss=np.linspace(0,T,1401)
conv=simpson([core.finite_time_kernel(sp,T-s)*g(s) for s in ss],x=ss)
linear=-(sp['d']*g(T)+conv)/n
vals=[]
for dt in [.08,.04,.02]:
    eps=.001
    jplus,unitp=final_current(+eps,dt)
    jminus,unitm=final_current(-eps,dt)
    empirical=(jplus-jminus)/(2*eps)
    err=abs(empirical-linear)
    assert err < 1.2e-4,(dt,empirical,linear,err)
    vals.append(dict(dt=dt,epsilon=eps,finite_difference_current=empirical,
         microscopic_Kubo_prediction=linear,absolute_deviation=err,
         unitary_orthogonality_max=max(unitp,unitm)))
    print('R8 driven 3D Gaussian',dt,'Kubo',linear,'actual derivative',empirical,'err',err,flush=True)
assert vals[-1]['absolute_deviation']<vals[0]['absolute_deviation']
report={'model':'Peierls original 3D Weyl with full xyz iid onsite Gaussian magnetic beta=pi/2',
 'n_sites':n,'n_orbitals':2*n,'tau':tau,'sigma':.14,'T':T,'omega':omega,
 'pulse':'phi(t)=phi0+epsilon sin(omega*t)(1-exp(-3t))','derivative':'two-sided epsilon=1e-3',
 'linear_response_formula':'delta j = -(D g(t) + integral_0^t chi(t-s) g(s) ds)/N',
 'time_midpoint_runs':vals,'source_seed':20261118,
 'scope':'Finite-time finite-volume derivative, not an unconditional DC conductivity certification.'}
(core.DATA/'r8_real_time_electric_drive.json').write_text(json.dumps(report,indent=2))
print('R8 real-time exact unitary Peierls drive corroboration PASS')
