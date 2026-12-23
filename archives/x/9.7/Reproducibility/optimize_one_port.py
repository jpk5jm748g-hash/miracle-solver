#!/usr/bin/env python3
"""R50: physically scaled annular Coulomb drift + one independent jet harmonic AC drive.
Exact 1-D angular Galerkin propagator, not a material/Maxwell hardware certificate.
Input R48 screened odd Coulomb and R49 Bessel-overlap even sine harmonics.
Ancilla minus branch is D conjugation, not fitted independently.
"""
import os,sys,json,time
from pathlib import Path
import numpy as np
from scipy.linalg import eigh,expm
from scipy.optimize import minimize
from scipy.constants import e,hbar,pi,epsilon_0,electron_mass
P=Path(__file__).resolve().parent
D=json.loads((P/'quantum_projected.json').read_text())
C=json.loads((P/'jet_control.json').read_text())
EV=json.loads((P/'coulomb_common.json').read_text())
E=e**2/(4*pi*epsilon_0*1e-6);omega=hbar/(electron_mass*(20e-6)**2)
coef={int(k):float(v) for k,v in D['coulomb_harmonics_dimless'].items()}
sine={2:C['sine_2_fourier_coefficient'],4:C['sine_4_fourier_coefficient'],6:C['sine_6_fourier_coefficient']}
c2=sine[2]; beta_ref=C['required_beta_V_for_sin2_transition_rate_omega']

def setup(N):
 ns=np.arange(-N//2,N//2,dtype=int); H0=np.diag(ns*(ns+1)/2).astype(complex);K=np.zeros((N,N),complex);Hh=np.zeros((N,N),complex)
 even={int(k):float(v) for k,v in EV['four_over_Z_angular_Fourier_coeff'].items() if int(k)>0 and int(k)%2==0}
 for i,m in enumerate(ns):
  for j,n in enumerate(ns):
   d=int(m-n)
   if d:
    K[i,j]=E/(hbar*omega)*coef.get(abs(d),0)/2
    H0[i,j] -= E/(hbar*omega)*even.get(abs(d),0)/2
   if abs(d) in sine: Hh[i,j]=1j*np.sign(d)*sine[abs(d)]/c2
 assert np.linalg.norm(K-K.conj().T)<1e-12
 assert np.linalg.norm(Hh-Hh.conj().T)<1e-12
 indices=[np.where(ns==n)[0][0] for n in (-1,0,1)]
 Dp=np.diag((-1.)**ns);assert np.linalg.norm(Dp@K@Dp+K)<1e-12
 assert np.linalg.norm(Dp@Hh@Dp-Hh)<1e-12
 return ns,H0,K,Hh,indices,Dp

def opt(N,T,segments,restarts=3,maxiter=240,seed=0):
 ns,H0,K,Hh,indices,Dp=setup(N)
 target=np.eye(3,dtype=complex)
 X=np.zeros((3,3),complex);X[1,2]=X[2,1]=1
 target=expm(-1j*pi/4*X)
 init=np.eye(N,dtype=complex)
 dt=T/segments
 def evolve(vals,grad=False):
  mats=[];dms=[]
  for u in vals:
   en,vec=eigh(H0+K+u*Hh,check_finite=False)
   phase=np.exp(-1j*en*dt)
   m=(vec*phase)@vec.conj().T
   mats.append(m)
   if grad:
    q=vec.conj().T@Hh@vec
    dd=en[:,None]-en[None,:]
    div=np.zeros((N,N),complex)
    np.divide(phase[:,None]-phase[None,:],dd,out=div,where=np.abs(dd)>1e-9)
    np.fill_diagonal(div,-1j*dt*phase)
    dms.append(vec@(q*div)@vec.conj().T)
  left=[init]
  for m in mats:left.append(m@left[-1])
  if not grad:return left[-1]
  right=[None]*segments;prod=init
  for j in range(segments-1,-1,-1): right[j]=prod;prod=prod@mats[j]
  return left[-1],[right[j]@dms[j]@left[j] for j in range(segments)]
 def fun(u):
  UU,grad=evolve(u,True)
  z=np.trace(target.conj().T@UU[np.ix_(indices,indices)])
  f=max(0.,1-abs(z)**2/9)
  g=-2*np.real(np.conj(z)*np.array([np.trace(target.conj().T@d[np.ix_(indices,indices)]) for d in grad]))/9
  return f,g
 start=time.monotonic();rg=np.random.default_rng(seed);best=None;history=[]
 t=np.arange(segments)/segments
 starts=[0.6*np.sin(2*np.pi*t),0.8*np.cos(4*np.pi*t),rg.uniform(-.5,.5,segments),rg.uniform(-.9,.9,segments)]
 warm=P/(f'R50_AC_ONLY_OPT_N{N}.json' if os.environ.get('R50_ZERO_AREA','0')=='1' and (P/f'R50_AC_ONLY_OPT_N{N}.json').exists() else f'R50_SINGLE_PORT_OPT_N{N}.json')
 if warm.exists():
  d=json.loads(warm.read_text())
  if d.get('segments')==segments and abs(d.get('T_dimless')-T)<1e-9:starts.insert(0,np.array(d['control_nu_fraction']))
 alt=os.environ.get('R50_WARM_FILE','')
 if alt:
  d=json.load(open(alt))
  if d.get('segments')==segments and abs(d.get('T_dimless')-T)<1e-9:starts.insert(0,np.array(d['control_nu_fraction']))
 for k in range(restarts):
  z=starts[k] if k<len(starts) else rg.uniform(-1,1,segments)
  if os.environ.get('R50_ZERO_AREA','0')=='1':
   constraints=[{'type':'eq','fun':lambda x: np.sum(x), 'jac':lambda x: np.ones(len(x))}]
   res=minimize(fun,z,method='SLSQP',jac=True,bounds=[(-1.,1.)]*segments,constraints=constraints,
     options={'maxiter':maxiter,'ftol':1e-12})
  else:
   res=minimize(fun,z,method='L-BFGS-B',jac=True,bounds=[(-1.,1.)]*segments,options={'maxiter':maxiter,'ftol':1e-13,'gtol':2e-8,'maxls':25})
  history.append({'run':k,'objective':float(res.fun),'nit':int(res.nit),'elapsed':round(time.monotonic()-start,2)})
  print('RUN',N,T,segments,k,'f',res.fun,'nit',res.nit,'s',round(time.monotonic()-start,1),flush=True)
  if best is None or res.fun<best.fun:best=res
 U=evolve(best.x,False);i=indices;phase=np.angle(np.trace(target.conj().T@U[np.ix_(i,i)]))
 Ualigned=U*np.exp(-1j*phase)
 blockerr=np.linalg.norm(Ualigned[np.ix_(i,i)]-target,ord=2)
 leak=np.linalg.norm(U[np.ix_([j for j in range(N) if j not in i],i)],ord=2)
 code_err=np.linalg.norm(Ualigned[:,i]-np.eye(N,dtype=complex)[:,i]@target,ord=2)
 Um=Dp@U@Dp
 tm=Dp[np.ix_(i,i)]@target@Dp[np.ix_(i,i)]
 branchnorm=np.linalg.norm((Um*np.exp(-1j*phase))[:,i]-np.eye(N,dtype=complex)[:,i]@tm,ord=2)
 out={'model':'electron circular transverse Bessel frozen; actual R47 screened Coulomb split into common even+conditional odd Fourier components, static ancilla +/- drift; R49 trap-jet harmonic single common AC port; no losses/photons/radial modes',
      'angular_mode_count':N,'n_indices':ns.tolist(),'R_over_a':20,'a_m':1e-6,'omega_ref_s_inv':omega,
      'T_dimless':float(T),'T_seconds':float(T/omega),'segments':segments,
      'beta_max_V':float(beta_ref),'control_nu_fraction':np.asarray(best.x).tolist(),
      'unitary_entanglement_cost':float(best.fun), 'code_isometry_error_operator_norm':float(code_err),
      'logical_block_error_operator_norm':float(blockerr),'code_exterior_leak_amplitude':float(leak),
      'plus_minus_branch_isometry_errors_equal':bool(abs(branchnorm-code_err)<1e-10),
      'plus_minus_branch_opnorm_delta':float(np.linalg.norm(Um-Dp@U@Dp)),
      'predicted_12_gate_instrument_trace_bound_with_zero_losses':float(min(2.,24*code_err)),
      'alpha_bound_for_target_gate_if_nonthin_radial_modes_ignored':'NONE',
      'history':history}
 out['control_mean']=float(np.mean(best.x));out['zero_area_constraint_enforced']=os.environ.get('R50_ZERO_AREA','0')=='1'
 f=P/(f'R50_AC_ONLY_OPT_N{N}.json' if os.environ.get('R50_ZERO_AREA','0')=='1' else f'R50_SINGLE_PORT_OPT_N{N}.json')
 f.write_text(json.dumps(out,indent=2))
 print('FINAL',N,'T_us',T/omega*1e6,'codeerr',code_err,'leak',leak,'file',f,flush=True)
 return out

if __name__=='__main__':
 a=sys.argv[1:];opt(int(a[0]) if a else 6,float(a[1]) if len(a)>1 else 120,int(a[2]) if len(a)>2 else 96,int(a[3]) if len(a)>3 else 3,int(a[4]) if len(a)>4 else 240)
