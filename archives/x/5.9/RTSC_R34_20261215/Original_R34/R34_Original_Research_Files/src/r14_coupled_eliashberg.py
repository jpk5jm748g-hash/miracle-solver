#!/usr/bin/env python3
"""R14 reduced coupled superconducting mass Z and anomalous self-energy Phi.
Uses same normal dynamically-screened phonon and Fermi weight as R13.
Normal-state Z is the all-Matsubara telescoping reference. Changes in Z are
recomputed from superconducting coherence factors. The phonon, electron
polarization and conserving EM vertex are NOT selfconsistent in this run.
This distinction is mandatory, despite both gap and Z being iterated.
"""
import json,time,sys
from pathlib import Path
import numpy as np
from scipy.fft import fftn,ifftn,fft,ifft
from r13_yukawa_eigen import prepare,KT
ROOT=Path(__file__).resolve().parent.parent

def run(N=16,M=6,mu_star=0.,kappa=1.,mode='yukawa',tol=3e-11,maxiter=1800,mix=.35,init_gap=.12):
 t0=time.perf_counter();d=prepare(N,M,128)
 Q=d['Q'];shape=d['shape'];KF2=d['KF2'];W=d['g']**2*((2*np.arange(M)[:,None,None,None]+1)*d['Z'])
 # g²=w/[(2n+1)Z] -> w independent of n
 w=np.broadcast_to(W,(M,*shape)).copy()
 Znormal=d['Z'].copy();z=Znormal.copy()
 f=np.broadcast_to(np.cos(2*np.pi*np.arange(4*N)/(4*N))[:,None,None],shape)
 # start from a positive, momentum-independent phonon-only gap
 phi=np.zeros((M,*shape)); phi[:2]=init_gap/(np.pi*KT)
 qx=2*np.pi*np.arange(4*N)/(4*N);qy=2*np.pi*np.arange(N)/N
 if mode=='yukawa' and mu_star:
  s=4*np.sin(qx/2)**2;sy=4*np.sin(qy/2)**2
  VK=1/(kappa*kappa+s[:,None,None]+sy[None,:,None]+sy[None,None,:])
  VK=mu_star*VK/VK.mean();VKhat=fftn(VK)
 else:VKhat=None
 ind=np.arange(4*N)
 def proj(x):return .5*(x+x[:,(-ind)%(4*N)])
 def convolve(arr,parity):
  v=fftn(arr,axes=(-3,-2,-1));ext=np.zeros((4*M,*shape),complex)
  ext[:M]=parity*v[::-1];ext[M:2*M]=v
  ans=ifft(fft(ext,axis=0,workers=2)*KF2,axis=0,workers=2)[M:2*M]
  return ifftn(ans,axes=(-3,-2,-1)).real/Q
 omega=(2*np.arange(M)+1)[:,None,None,None]
 rec=[]; done=False
 for it in range(maxiter):
  den=np.hypot(omega*z,phi)
  Y=phi/den; X=(omega*z)/den
  pp=convolve(w*Y,+1)
  if mu_star:
   charge=np.sum(d['active'][:,None,None,None]*w*Y,axis=0)
   if mode=='yukawa':charge=ifftn(VKhat*fftn(charge)).real/Q
   elif mode=='contact':charge=mu_star*charge.mean()
   pp-=2*d['active'][:,None,None,None]*charge
  Znew=Znormal+convolve(w*(X-1),-1)/omega
  Znew=np.maximum(Znew,.05)
  phi_new=proj(pp)
  z=(1-mix)*z+mix*Znew
  phi=(1-mix)*phi+mix*phi_new
  err=float(max(np.max(abs(phi_new-phi)),np.max(abs(Znew-z))))
  if it in [0,1,2,3,7,15,31,63,127,255,511,1023] or (err<tol and it>=20):
   rec.append({'iteration':it+1,'gap_meV':float(np.max(np.abs(phi/z))*np.pi*KT*1e3),'phi_max_meV':float(np.max(np.abs(phi))*np.pi*KT*1e3),'Z0_mean':float(z[0].mean()),'Z0_min':float(z[0].min()),'Z0_max':float(z[0].max()),'mixed_change':err})
  if it>30 and err<tol:done=True;break
 # independent fixed-point residual
 Y=phi/np.hypot(omega*z,phi);X=omega*z/np.hypot(omega*z,phi)
 pp=convolve(w*Y,+1)
 if mu_star:
  charge=np.sum(d['active'][:,None,None,None]*w*Y,axis=0)
  if mode=='yukawa':charge=ifftn(VKhat*fftn(charge)).real/Q
  else:charge=mu_star*charge.mean()
  pp-=2*d['active'][:,None,None,None]*charge
 zn=Znormal+convolve(w*(X-1),-1)/omega
 err_phi=float(np.linalg.norm(proj(pp)-phi)/(np.linalg.norm(phi)+1e-30));err_z=float(np.linalg.norm(zn-z)/np.linalg.norm(z))
 gap=phi*np.pi*KT/z
 ward_anomalous=float(np.max(abs((phi[:-1]+phi[1:])*np.pi*KT))/(2*np.pi*KT))
 row={'N':N,'M':M,'mu_star':mu_star,'coulomb_form':mode,'kappa':kappa,'iterations':it+1,'iter_converged':done,
      'max_gap_meV':float(np.max(np.abs(gap))*1e3),'max_Phi_meV':float(np.max(abs(phi))*np.pi*KT*1e3),
      'Z0_mean':float(z[0].mean()),'Z0_min':float(z[0].min()),'Z0_max':float(z[0].max()),
      'max_ZminusZnormal':float(np.max(abs(z-Znormal))), 'relative_Phi_residual':err_phi,'relative_Z_residual':err_z,
      'bare_vertex_required_anomalous_amplitude_at_first_boson_frequency':ward_anomalous,
      'normal_branch_decay':bool(np.max(abs(gap))*1e3<1e-4),
      'solution_residual_verified':bool(err_phi<1e-7 and err_z<1e-7 and np.max(abs(gap))*1e3>1e-4),
      'wall_s':time.perf_counter()-t0,'trace':rec,
      'scope':'R13 dynamically screened NORMAL phonon and Fermi weights fixed; superconducting Z and Phi updated together. D[G] and vertex Lambda not updated; not full conserving Nambu-Dyson fixed point'}
 return row
if __name__=='__main__':
 out=[]
 for mu,kind in [(0.,'contact'),(.12,'yukawa')]:
  r=run(16,6,mu_star=mu,mode=kind,tol=2e-9,maxiter=1300,mix=.65)
  print({k:v for k,v in r.items() if k!='trace'},flush=True)
  out.append(r)
  (ROOT/'results/r14_coupled_eliashberg.json').write_text(json.dumps(out,indent=2))
