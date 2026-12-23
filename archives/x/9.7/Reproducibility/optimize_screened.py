#!/usr/bin/env python3
"""R49 constructive *ideal sign-switched Coulomb* design (not electrode certification).
Retains measured-in-model R47 m=1 screened Coulomb coefficient; physical amplitude
bound from R48. Optimizes retained 3-level then independently propagates full
11 angular modes with retained m=1,3,5,7,9,11 couplings.
"""
import os,json,time,sys
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
from scipy.constants import hbar,electron_mass,e,epsilon_0,pi
from pathlib import Path
import optimize_R43 as ref
P=Path(__file__).resolve().parent
num=json.loads((P/'quantum_projected.json').read_text())
coef={int(k):float(v) for k,v in num['coulomb_harmonics_dimless'].items()}
a=1e-6;R=20*a
omega=hbar/(electron_mass*R*R)
Ec=e*e/(4*pi*epsilon_0*a)
kappa=(Ec/hbar)*coef[1]/2/omega

def run(T=16*pi,N=64, seed=49,rest=3, maxiter=330):
  rng=np.random.default_rng(seed)
  t0=time.monotonic();best=None
  dt=T/N
  starts=[kappa*.45*np.cos(np.arange(N)*dt) ,kappa*.45*np.sin(np.arange(N)*dt)]
  for j in range(rest):
    start=starts[j] if j<len(starts) else rng.uniform(-kappa,kappa,N)
    sol=minimize(lambda u: ref.objective(u,T),start,jac=True,
          bounds=[(-kappa,kappa)]*N, method='L-BFGS-B',
          options={'maxiter':maxiter,'gtol':1e-10,'ftol':1e-14,'maxls':35})
    if best is None or sol.fun<best.fun:best=sol
    print('Tdim',T,'restart',j,'fun',sol.fun,'nit',sol.nit,'elapsed',round(time.monotonic()-t0,1),flush=True)
    if best.fun<2e-11:break
  U3,_=ref.gate_and_der(best.x,dt)
  phase=np.angle(np.trace(ref.TARGET.conj().T@U3))
  norm3=np.linalg.norm(np.exp(-1j*phase)*U3-ref.TARGET,ord=2)
  # 11 angular mode exact propagation, no RWA, no mode dressing.
  NC=5;ms=np.arange(-NC,NC+1)
  drift=np.diag(ms*(ms+1)/2.)
  branch=np.zeros((len(ms),len(ms)))
  for j,m in enumerate(ms):
    for k,n in enumerate(ms):
      q=abs(int(m-n))
      if q and q%2==1:branch[j,k]=(Ec/hbar)/omega*coef.get(q,0.)/2
  assert abs(branch[NC,NC+1]-kappa)<1e-13
  out=[]
  for sign in (+1,-1):
    U=np.eye(len(ms),dtype=complex)
    for uj in best.x:
      U=expm(-1j*dt*(drift+sign*(uj/kappa)*branch))@U
    ids=[NC-1,NC,NC+1]
    sub=U[np.ix_(ids,ids)]
    desired=ref.TARGET if sign==1 else ref.S@ref.TARGET@ref.S
    ov=np.trace(desired.conj().T@sub)
    phi=np.angle(ov)
    e3=np.linalg.norm(np.exp(-1j*phi)*sub-desired,ord=2)
    leakage=np.linalg.norm(U[np.ix_([i for i in range(len(ms)) if i not in ids],ids)],ord=2)
    out.append({'branch_sign':sign,'logical_operator_norm_diff':float(e3),'leakage_amplitude_to_8_other_modes':float(leakage),'leakage_probability_for_input_m0':float(sum(abs(U[i,NC])**2 for i in range(len(ms)) if i not in ids)),'phase':float(phi), 'desired_state_amplitudes_mminus_0_plus':list(map(float,abs(U[ids,NC])**2))})
  return {'model':'Physical R47 finite-cylinder static Coulomb Fourier harmonics, R38 separable free angular energies, ideal externally commanded ancilla sign reversal; not physical RF gate certification',
    'same_retained_actual_m1_coulomb_rate_rad_s':float(kappa*omega),'omega_ref_rad_s':float(omega),
    'max_f_relative_coulomb':1,'dimensionless_control_amplitude_bound':float(kappa),
    'Tdim':float(T),'T_s':float(T/omega),'N':N,'segment_duration_s':float(T/N/omega),
    'optimization_method':'L-BFGS analytic 3-level Frechet gradient; higher modes independent post-test',
    'reference_objective':float(best.fun),'reference_opnorm_error':float(norm3),
    'control_segment_f':list(map(float,best.x/kappa)),
    'control_integral':float(np.sum(best.x/kappa)*dt),
    'control_max_abs':float(np.max(abs(best.x/kappa))),'11_mode_validation':out,
    'fully_conditional_hardware_control_certified':False,
    'ancilla_RF_sign_actuator_proven':False,
    'full_radial_photon_convergence':False}

if __name__=='__main__':
  results=[]
  for cycles in (8,16):
    res=run(T=2*pi*cycles,N=64, rest=3,maxiter=320)
    results.append(res)
    (P/'screened_control.json').write_text(json.dumps({'results':results},indent=2))
    print('FINAL',cycles,res['T_s'],res['reference_opnorm_error'],res['11_mode_validation'],flush=True)
