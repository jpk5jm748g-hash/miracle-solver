#!/usr/bin/env python3
"""R49 model-class 11-angular-mode GRAPE, explicit all retained Coulomb Fourier harmonics.
No claim about radial/phonon/photon convergence nor physical availability of sign modulation.
Exact gradients of eigenvalue exponentials for fixed piecewise constant H.
"""
import numpy as np,json,time,os
from scipy.linalg import eigh, expm
from scipy.optimize import minimize
from scipy.constants import hbar,e,electron_mass,epsilon_0,pi
from pathlib import Path
P=Path(__file__).resolve().parent
D=json.loads((P/'quantum_projected.json').read_text())
E=e**2/(4*pi*epsilon_0*1e-6); gap=hbar/(electron_mass*(20e-6)**2)
coef={int(k):float(v) for k,v in D['coulomb_harmonics_dimless'].items()}
ms=np.arange(-5,6);nn=len(ms);sub=np.array([4,5,6]); nonsub=np.array([i for i in range(nn) if i not in sub])
H0=np.diag(ms*(ms+1)/2.).astype(float)
V=np.zeros((nn,nn))
for i,m in enumerate(ms):
  for j,n in enumerate(ms):
    diff=abs(int(m-n))
    if diff and diff%2: V[i,j]=E/(hbar*gap)*coef.get(diff,0.)/2
X=np.zeros((3,3));X[1,2]=X[2,1]=1
Target=expm(-1j*pi/4*X)
Starter=json.loads((P/'screened_control.json').read_text())['results']

def propagate(u,T, want_der=False):
  dt=T/len(u)
  mats=[];dM=[]
  for uk in u:
    ev,vec=eigh(H0+uk*V,check_finite=False,overwrite_a=False)
    p=np.exp(-1j*ev*dt)
    M=(vec*p)@vec.T
    mats.append(M)
    if want_der:
      q=vec.T@V@vec
      d=ev[:,None]-ev[None,:]
      diff=p[:,None]-p[None,:]
      K=np.zeros_like(diff)
      np.divide(diff,d,out=K,where=np.abs(d)>1e-11)
      np.fill_diagonal(K,-1j*dt*p)
      dM.append(vec@(q*K)@vec.T)
  prod=[np.eye(nn,dtype=complex)]
  for M in mats:prod.append(M@prod[-1])
  if not want_der:return prod[-1]
  suf=[None]*len(u);p=np.eye(nn,dtype=complex)
  for j in range(len(u)-1,-1,-1):suf[j]=p;p=p@mats[j]
  return prod[-1],[suf[j]@dM[j]@prod[j] for j in range(len(u))]

def objective(u,T,reg=0.):
  U,ders=propagate(u,T,True)
  z=np.trace(Target.conj().T@U[np.ix_(sub,sub)])
  raw=1-abs(z)**2/9.
  gz=-2*np.real(z.conjugate()*np.array([np.trace(Target.conj().T@du[np.ix_(sub,sub)]) for du in ders]))/9.
  if reg:
    # squared total variation at segment boundaries including zero end envelopes
    ext=np.concatenate(([0.],u,[0.])); d=np.diff(ext)
    smoothpen=reg*np.sum(d*d)
    grad=2*reg*(2*u-np.concatenate(([0.],u[:-1]))-np.concatenate((u[1:],[0.])))
    return raw+smoothpen,gz+grad
  return raw,gz

def run(T=32*pi,N=96,rest=5,seed=10,iter=700):
  rng=np.random.default_rng(seed)
  times=np.linspace(0,T,N,endpoint=False);starts=[]
  for fr in [.15,.45,.8]:
    starts.append(fr*np.cos(times+0.33))
  starts.append(np.clip(np.sin(times)*.5,-1,1))
  if N==64 and abs(T-100.53096491487338)<1e-7:starts.insert(0,np.array(Starter[-1]['control_segment_f']))
  best=None; start_time=time.monotonic()
  for k in range(rest):
    x=starts[k] if k<len(starts) else rng.uniform(-.7,.7,N)
    res=minimize(lambda x: objective(x,T),x,jac=True,method='L-BFGS-B',bounds=[(-1.,1.)]*N,
             options={'maxiter':iter,'gtol':1e-10,'ftol':1e-15,'maxls':45})
    if best is None or res.fun<best.fun:best=res
    print('RUN',T,N,k, 'obj',res.fun,'nit',res.nit,'seconds',round(time.monotonic()-start_time,1),flush=True)
    if best.fun<1e-9:break
  U=propagate(best.x,T)
  mat=U[np.ix_(sub,sub)];z=np.trace(Target.conj().T@mat);phase=np.angle(z)
  e3=np.linalg.norm(mat*np.exp(-1j*phase)-Target,2)
  leak=np.linalg.norm(U[np.ix_(nonsub,sub)],2)
  # for other ancilla sign, S(-1)^m exact parity
  S=np.diag(np.where((ms%2)==0,1.,-1.))
  Uminus=propagate(-best.x,T)
  assert np.linalg.norm(Uminus-S@U@S)<2e-10
  out={'Tdim':float(T),'T_s':float(T/gap),'N':N,'segment_duration_s':float(T/N/gap),
    'model':'Ideal sign-switched screened Coulomb Fourier 11-mode angular model; NO independent sign-actuator verification',
    'max_abs_voltage_control_fraction':float(np.max(np.abs(best.x))),
    'objective':float(best.fun),'opnorm_logical_error_full_11':float(e3),
    'amplitude_leak_full_11':float(leak),'phase':float(phase),
    'controls':best.x.tolist(),'niter':int(best.nit),
    'P_out_for_initial_m0':float(np.sum(np.abs(U[np.ix_(nonsub,[5])])**2)),
    'output_probabilities_mminus0plus_for_input_m0':list(map(float, np.abs(U[sub,5])**2)),
    'tensor_ancilla_minus_parity_exact':True,'mean_drive':float(np.mean(best.x)),
    'max_control_step':float(np.max(np.abs(np.diff(best.x)))),
    'not_full_radial_photonic_or_material_certification':True}
  return out

if __name__=='__main__':
  results=[]
  for cycles,N in [(8,64),(16,96),(24,96)]:
    v=run(T=2*pi*cycles,N=N,rest=5,iter=700)
    results.append(v)
    (P/'full_modal_opt.json').write_text(json.dumps({'results':results},indent=2))
    print('BEST',cycles, v['opnorm_logical_error_full_11'],v['amplitude_leak_full_11'],v['T_s'],flush=True)
