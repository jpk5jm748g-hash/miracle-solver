"""R22 exact disjoint local-channel digital twin. Ordinary NumPy/SciPy, no external solver."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'; os.environ['MKL_NUM_THREADS']='1'
import numpy as np, scipy, scipy.linalg as la, scipy.sparse.linalg as sla
import json, math, csv, sys, platform, time
from pathlib import Path
from functools import lru_cache
ROOT=Path(__file__).resolve().parents[1]; D=json.loads((ROOT/'device'/('design_r22_baseline.json' if '--baseline' in sys.argv else 'design_r22.json')).read_text()); J,g,h=[D[x] for x in ['J','g','h']]; N=D['N']; T=D['logical_period']; M=D['periods'];

def layers(N,delta,swap=True):
 E=tuple((i,(i+1)%N) for i in range(0,N,2)); O=tuple((i,(i+1)%N) for i in range(1,N,2)); S=tuple((i,) for i in range(N)); seq=[]
 for _ in range(round(T/delta)):
  seq += [('Z',S,-h*delta),('ZZ',E,-J*delta),('ZZ',O,-J*delta),('X',S,-2*g*delta),('ZZ',O,-J*delta),('ZZ',E,-J*delta),('Z',S,-h*delta)]
 if swap: seq += [('SWAP',E if k%2==0 else O,np.pi/2) for k in range(N//2)]
 return seq

def ops(d):
 a=np.diag(np.sqrt(np.arange(1,d)),1); n=np.diag(np.arange(d)); I=np.eye(d); X=np.zeros((d,d)); X[0,1]=X[1,0]=1; Z=np.zeros((d,d)); Z[0,0]=1; Z[1,1]=-1
 return a,n,I,X,Z

def local_h(d,gate,phi,tau,err=0,det=()):
 a,n,I,X,Z=ops(d); K=2*np.pi*D['anharmonicity_MHz']*(n@(n-I))/2
 if gate in ('Z','X'):
  return K + (-phi*n/tau if gate=='Z' else (1+err)*phi*(a+a.T)/(2*tau)) + (det[0] if det else 0)*n
 ni=np.kron(n,I); nj=np.kron(I,n); K=np.kron(K,I)+np.kron(I,K)
 if gate=='ZZ': K+=(1+err)*phi/tau*(2*ni@nj-ni-nj)
 else:
  e=(1+err)*np.pi/(2*tau); chi=(1+err)*(np.pi/tau if d==2 else D.get('swap_chi_rad_per_us',np.pi/tau)); K+=e*(np.kron(a.T,a)+np.kron(a,a.T)-ni-nj)+chi*ni@nj
 if det: K+=det[0]*ni+det[1]*nj
 return K

def lind(H,F):
 # Row-major vectorization, rho flattened in C order
 I=np.eye(H.shape[0]); L=-1j*(np.kron(H,I)-np.kron(I,H.T))
 for f in F:
  b=f.conj().T@f; L+=np.kron(f,f.conj())-.5*(np.kron(b,I)+np.kron(I,b.T))
 return L

@lru_cache(None)
def channel(d,gate,phi,tau,T1,Tp,err,det):
 H=local_h(d,gate,phi,tau,err,det); a,n,I,*_=ops(d); F=[]; k=1 if gate in ('X','Z') else 2
 for i in range(k):
  for o,rate in [(a,1/T1),(n,2/Tp)]:
   if rate:
    B=o if k==1 else np.kron(o,I) if i==0 else np.kron(I,o)
    F.append(np.sqrt(rate)*B)
 if not F:
  U=la.expm(-1j*tau*H); S=np.kron(U,U.conj())
 else: S=la.expm(tau*lind(H,F))
 return H,S

def perm(sites,N):
 return list(sites)+[N+i for i in sites]+[i for i in range(2*N) if i not in sites and i-N not in sites]

def apply(rho,S,sites,N,d):
 p=perm(sites,N); inv=np.argsort(p); m=d**(2*len(sites)); a=rho.reshape([d]*(2*N)).transpose(p).reshape(m,-1); b=S@a
 return b.reshape([d]*(2*N)).transpose(inv).reshape(d**N,d**N)

def red(rho,sites,N,d):
 rest=[i for i in range(N) if i not in sites]; p=list(sites)+rest+[N+i for i in sites]+[N+i for i in rest]; m=d**len(sites); r=d**len(rest)
 return np.trace(rho.reshape([d]*(2*N)).transpose(p).reshape(m,r,m,r),axis1=1,axis2=3)

def energy(rho,N,d):
 *_,X,Z=ops(d); e=sum(-g*np.trace(red(rho,(i,),N,d)@X).real-h*np.trace(red(rho,(i,),N,d)@Z).real-J*np.trace(red(rho,(i,(i+1)%N),N,d)@np.kron(Z,Z)).real for i in range(N))/N
 return float(e)

def embed_indices(N,d):
 return np.array([sum(int(b)*d**(N-i-1) for i,b in enumerate(f'{k:0{N}b}')) for k in range(2**N)])

def spin_h(N):
 *_,X,Z=ops(2); I=np.eye(2); H=np.zeros((2**N,2**N))
 def p(f):
  a=np.array([[1.]])
  for i in range(N): a=np.kron(a,f.get(i,I))
  return a
 for i in range(N): H-=J*p({i:Z,(i+1)%N:Z})+g*p({i:X})+h*p({i:Z})
 return H

def ideal_states(N,delta,periods):
 H=spin_h(N); E,V=la.eigh(H); psi=np.eye(2**N)[:,0]; rho=np.outer(psi,psi); exact=[]; digital=[]
 for p in range(periods):
  for gate,sites,phi in layers(N,delta):
   _,S=channel(2,gate,phi,D['durations_us'][gate],np.inf,np.inf,0.,())
   for s in sites: rho=apply(rho,S,s,N,2)
  digital.append(rho.copy()); v=V@(np.exp(-1j*E*T*(p+1))*(V.T@psi)); exact.append(np.outer(v,v.conj()))
 return exact,digital

def run(N,d,delta,case,periods,return_density=False):
 t0=time.perf_counter(); ideal,di=ideal_states(N,delta,periods); dd=d**N; rho=np.zeros((dd,dd),complex);rho[0,0]=1; idx=embed_indices(N,d); T1,Tp=(D['T1_us'],D['Tphi_us']) if case=='nominal' else (D['stress']['T1_us'],D['stress']['Tphi_us']) if case=='stress' else (np.inf,np.inf); a,n,I,*_=ops(d); K0=2*np.pi*D['anharmonicity_MHz']*n@(n-I)/2
 t=0.;work=0.; heat=0.; previous=0.; e0=energy(rho,N,d); out=[]; trerr=0.; herm=0.; min_eig=None; seq=layers(N,delta); maxleak=0.
 for p in range(periods):
  for gate,sites,phi in seq:
   tau=D['durations_us'][gate]; ee=D['stress']['relative_drive_error'] if case=='stress' and gate=='X' else D['stress']['relative_coupling_error'] if case=='stress' and gate in ('ZZ','SWAP') else 0.; current=0.; after=0.
   for s in sites:
    det=tuple(2*np.pi*D['stress']['static_detuning_MHz']*(-1)**i for i in s) if case=='stress' else (); H,S=channel(d,gate,phi,tau,T1,Tp,ee,det)
    current+=np.trace(H@red(rho,s,N,d)).real; rho=apply(rho,S,s,N,d); after+=np.trace(H@red(rho,s,N,d)).real
   # Disjoint local terms ensure pre/post local energies are unaffected by other maps.
   work+=current-previous; heat+=after-current;previous=after;t+=tau
   trerr=max(trerr,abs(np.trace(rho)-1));herm=max(herm,np.max(abs(rho-rho.conj().T)));leak=1-np.trace(rho[np.ix_(idx,idx)]).real;maxleak=max(maxleak,leak)
  pr=rho[np.ix_(idx,idx)]; e=energy(rho,N,d); end=sum(np.trace(K0@red(rho,(i,),N,d)).real for i in range(N)); endwork=work+end-previous
  out.append({'period':p+1,'logical_time':T*(p+1),'physical_us':t,'energy_density':e,'energy_drift':e-e0,'ideal_digital_energy_density':energy(di[p],N,2),'ideal_exact_energy_density':energy(ideal[p],N,2),'overlap_exact':np.trace(pr@ideal[p]).real,'overlap_digital':np.trace(pr@di[p]).real,'leakage':leak,'max_layer_leakage':maxleak,'effective_work_rad_per_us':endwork,'effective_heat_rad_per_us':heat,'effective_idle_energy_rad_per_us':end,'ledger_residual':abs(end-endwork-heat)})
 # complete density positivity diagnostic (not interval certificate)
 mine=float(la.eigh((rho+rho.conj().T)/2,subset_by_index=[0,0],eigvals_only=True)[0]);
 assert trerr<2e-9 and herm<2e-9 and mine>-2e-9 and max(x['ledger_residual'] for x in out)<1e-8
 rec={'N':N,'levels':d,'case':case,'delta':delta,'periods':out,'trace_error':trerr,'hermiticity_error':herm,'min_eigenvalue':mine,'runtime_s':time.perf_counter()-t0}; print('RUN',N,d,case,delta,out[-1],flush=True);return (rec,rho) if return_density else rec

def local_checks():
 out=[]
 for gate,phi in [('Z',-h*.1),('ZZ',-J*.1),('X',-2*g*.1),('SWAP',np.pi/2)]:
  tau=D['durations_us'][gate]; k=1 if gate in ('X','Z') else 2; di=2**k; H,S=channel(3,gate,phi,tau,D['T1_us'],D['Tphi_us'],0.,()); do=3**k; idx=embed_indices(k,3)
  # Normalized Choi matrix for the channel restricted to computational input.
  def choi(d,S):
   do=d**k; ids=embed_indices(k,d); columns=[]
   for a in ids:
    for b in ids:
     columns.append(S[:,a*do+b].reshape(do,do))
   return np.array(columns).reshape(di,di,do,do).transpose(0,2,1,3).reshape(di*do,di*do)/di
  C=choi(3,S); _,Si=channel(2,gate,phi,tau,np.inf,np.inf,0.,()); Ci=choi(2,Si); big=np.zeros_like(C); ids=np.array([i*do+j for i in range(di) for j in idx]);big[np.ix_(ids,ids)]=Ci
  err=min(2.,di*sum(abs(la.eigvalsh((C-big+(C-big).conj().T)/2)))); cp=float(la.eigvalsh((C+C.conj().T)/2)[0]); tp=np.max(abs(np.trace(C.reshape(di,do,di,do),axis1=1,axis2=3)-np.eye(di)/di))
  # independent ODE action for selected coherent superposition
  psi=np.ones(do)/np.sqrt(do); rho=np.outer(psi,psi); a,n,I,*_=ops(3); F=[]
  for i in range(k):
   for b,rate in [(a,1/D['T1_us']),(n,2/D['Tphi_us'])]: F.append(np.sqrt(rate)*(b if k==1 else np.kron(b,I) if i==0 else np.kron(I,b)))
  v=sla.expm_multiply(tau*lind(H,F),rho.ravel()); residual=np.max(abs(v-S@rho.ravel()))
  # 4-level local sensitivity: compare the projected 3- and 4-level channels, no full-device convergence claim
  _,S4=channel(4,gate,phi,tau,D['T1_us'],D['Tphi_us'],0.,()); C4=choi(4,S4); do4=4**k; id3=np.array([sum(int(b)*4**(k-i-1) for i,b in enumerate(np.base_repr(j,base=3).zfill(k))) for j in range(do)]); ids4=np.array([i*do4+j for i in range(di) for j in id3]); b4=np.zeros_like(C4);b4[np.ix_(ids4,ids4)]=C; sens=di*sum(abs(la.eigvalsh((C4-b4+(C4-b4).conj().T)/2)))
  assert cp>-1e-10 and tp<1e-10 and residual<1e-9
  out.append(dict(gate=gate,choi_diamond_upper=float(err),choi_min=cp,tp_error=float(tp),independent_exp_error=float(residual),four_level_local_sensitivity_upper=float(sens))); print('LOCAL',out[-1],flush=True)
 return out

def ou_qubit():
 # OU in MHz integrated into dimensionless angular phase, exact OU joint discretization.
 rng=np.random.default_rng(D['OU']['seed']); cfg=D['OU']; sigma=2*np.pi*cfg['sigma_MHz']; lam=1/cfg['correlation_us']; N=D['N']; delta=D['delta_nominal']; seq=layers(N,delta); exact,digital=ideal_states(N,delta,M); H=spin_h(N); samples=cfg['samples']; d=2; vals=[]; ou_data=[]
 for s in range(samples):
  xi=rng.normal(0,sigma,N); psi=np.eye(2**N)[:,0].astype(complex); rho=np.outer(psi,psi.conj());
  for p in range(M):
   for gate,sites,phi in seq:
    tau=D['durations_us'][gate]; a=np.exp(-lam*tau); b=(1-a)/lam; var_end=sigma**2*(1-a*a); cov=sigma**2*(1-a)**2/lam; var_int=2*sigma**2/lam*(tau-2*(1-a)/lam+(1-a*a)/(2*lam)); z=rng.normal(size=(2,N)); integ=b*xi+(cov/np.sqrt(var_end))*z[0]+np.sqrt(max(0,var_int-cov**2/var_end))*z[1]; xi=a*xi+np.sqrt(var_end)*z[0]
    _,S=channel(2,gate,phi,tau,D['T1_us'],D['Tphi_us'],0.,());
    for ss in sites: rho=apply(rho,S,ss,N,d)
    # Exact sampled integrated OU phase, applied after each local gate layer.
    bits=np.array([list(map(int,f'{k:0{N}b}')) for k in range(2**N)]); ph=np.exp(-1j*bits@integ);rho=ph[:,None]*rho*ph.conj()[None,:]
  vals.append([float(np.trace(rho@exact[-1]).real),float(np.trace(rho@H).real/N),float(abs(np.trace(rho)-1))]);
 a=np.array(vals); return {'samples':samples,'model':'discrete OU phase kicks plus Markov loss, not continuous OU during gate','overlap_mean':float(a[:,0].mean()),'overlap_sd':float(a[:,0].std(ddof=1)),'overlap_5pct':float(np.quantile(a[:,0],.05)),'energy_mean':float(a[:,1].mean()),'energy_sd':float(a[:,1].std(ddof=1)),'trace_error_max':float(a[:,2].max()),'raw':vals}

def main():
 out={'environment':{'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'platform':platform.platform()},'local_channel_checks':local_checks(),'runs':[]}
 # persist incrementally; no fabricated results on failure
 path=ROOT/'results'/('r22_baseline_replay.json' if '--baseline' in sys.argv else 'r22_device.json'); path.write_text(json.dumps(out,indent=2))
 for case,delta in [('coherent',.1),('nominal',.2),('nominal',.1),('nominal',.05),('stress',.1)]:
  out['runs'].append(run(N,3,delta,case,M));path.write_text(json.dumps(out,indent=2))
 out['ou_qubit']=ou_qubit();path.write_text(json.dumps(out,indent=2));print('OU', {k:v for k,v in out['ou_qubit'].items() if k!='raw'},flush=True)
 # route algebra: independently test permutation for 4,6,8,10
 for n in [4,6,8,10]:
  p=list(range(n))
  for k in range(n//2):
   for i in range(k%2,n,2):j=(i+1)%n;p[i],p[j]=p[j],p[i]
  assert p==[(i+n//2)%n for i in range(n)]
 out['route_check']='PASS N=4,6,8,10';path.write_text(json.dumps(out,indent=2)); print('R22 device simulation PASS (numerical model only)',flush=True)
if __name__=='__main__':main()
