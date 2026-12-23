import verify_r22_device as v
from verify_r22_device import np,la,ROOT,D,J,g,h,T,channel,apply,red,ops,spin_h,embed_indices,layers
import json,math,time
from pathlib import Path

def swap_exact():
 out=[]; alpha=2*np.pi*D['anharmonicity_MHz']
 for m in [2,6,10,20]:
  tau=np.pi*(1-m-np.sqrt(m*m-1))/alpha; e=np.pi/(2*tau); chi=np.pi*(1-m+np.sqrt(m*m-1))/tau
  for d in [3,4]:
   a,n,I,*_=ops(d); K=alpha*n@(n-I)/2; ni=np.kron(n,I); nj=np.kron(I,n); H=np.kron(K,I)+np.kron(I,K)+e*(np.kron(a.T,a)+np.kron(a,a.T)-ni-nj)+chi*ni@nj
   ids=embed_indices(2,d); P=np.eye(d*d)[:,ids]; target=P[:,[0,2,1,3]]; u=la.expm(-1j*tau*H)@P; err=np.linalg.norm(u-target,2); leak=np.linalg.norm(u-P@(P.T@u),2)
   assert err<1e-11;out.append(dict(m=m,levels=d,width_ns=tau*1000,exchange_MHz=e/(2*np.pi),cross_kerr_MHz=chi/(2*np.pi),coherent_isometry_error=err,leakage_amplitude=leak))
 return out

def custom(N,delta,initial='zero',case='nominal',mode='periodic',periods=4):
 d=3; n=2**N; H=spin_h(N); E,V=la.eigh(H); ids=embed_indices(N,d); rho=np.zeros((d**N,d**N),complex)
 if initial=='zero': r0=np.diag([1]+[0]*(n-1)).astype(complex)
 elif initial=='neel': k=int('01'*(N//2),2);r0=np.zeros((n,n),complex);r0[k,k]=1
 elif initial=='gibbs': p=np.exp(-.4*(E-E[0]));p/=p.sum();r0=(V*p)@V.conj().T
 rho[np.ix_(ids,ids)]=r0; ri=r0.copy(); U=la.expm(-1j*delta*H); nr=round(T/delta); ts=0.; lt=0.; trmax=0.; leakmax=0.; rows=[]; t0=time.perf_counter()
 T1,Tp=(D['stress']['T1_us'],D['stress']['Tphi_us']) if case=='stress' else (D['T1_us'],D['Tphi_us']);
 def f(t): return sum(a*np.sin(D['T3']['omega']*w*t) for a,w in zip(D['T3']['amplitudes'],D['T3']['frequencies']))
 sites=tuple((i,) for i in range(N));*_,Z=ops(2); bits=np.array([list(map(int,f'{k:0{N}b}')) for k in range(n)]); zsum=N-2*bits.sum(axis=1)
 def apply_layers(seq):
  nonlocal rho,ts,trmax,leakmax
  for gate,ss,phi in seq:
   tau=D['durations_us'][gate];err=D['stress']['relative_drive_error'] if case=='stress' and gate=='X' else D['stress']['relative_coupling_error'] if case=='stress' and gate in ('ZZ','SWAP') else 0.
   for s in ss:
    det=tuple(2*np.pi*D['stress']['static_detuning_MHz']*(-1)**i for i in s) if case=='stress' else (); _,S=channel(d,gate,phi,tau,T1,Tp,err,det);rho=apply(rho,S,s,N,d)
   ts+=tau;trmax=max(trmax,abs(np.trace(rho)-1));leakmax=max(leakmax,1-np.trace(rho[np.ix_(ids,ids)]).real)
 for p in range(periods):
  if mode=='periodic':
   apply_layers(layers(N,delta)); Uper=la.expm(-1j*T*H); ri=Uper@ri@Uper.conj().T; perm=np.array([int(f'{i:0{N}b}'[N//2:]+f'{i:0{N}b}'[:N//2],2) for i in range(n)]);ri=ri[np.ix_(perm,perm)];lt+=T; target=ri
  else:
   # The ideal product telescopes to G(t) exp(-itH); explicit finite pulses tested.
   sub=layers(N,delta,False)[:7]
   for r in range(nr):
    prev=f(lt);lt+=delta; nxt=f(lt);apply_layers([('Z',sites,-prev)]+sub+[('Z',sites,nxt)]);ri=U@ri@U.conj().T
   ph=np.exp(-.5j*f(lt)*zsum);target=ph[:,None]*ri*ph.conj()[None,:]
  pr=rho[np.ix_(ids,ids)]; leak=1-np.trace(pr).real
  # Embed ideal in 729-dimensional target; projected trace norm plus leakage is a lower bound by pinching, not full trace norm.
  pinched=float(np.sum(abs(la.eigvalsh(pr-target)))+leak)
  # actual full trace norm (including leakage coherence); eigensolve at period endpoint.
  diff=rho.copy();diff[np.ix_(ids,ids)]-=target; trace_dist=float(np.sum(abs(la.eigvalsh((diff+diff.conj().T)/2))))
  if mode=='T3':
   a=np.arange(d**N); ns=np.zeros_like(a)
   for _ in range(N):ns+=a%d;a//=d
   ph3=np.exp(-1j*f(lt)*ns); undressed=ph3[:,None]*rho*ph3.conj()[None,:];energy=v.energy(undressed,N,d)
  else:energy=v.energy(rho,N,d)
  rows.append(dict(period=p+1,logical_time=lt,physical_us=ts,trace_norm=trace_dist,projected_trace_lower=pinched,overlap_exact=float(np.trace(pr@target).real) if initial!='gibbs' else None,leakage=leak,max_layer_leakage=leakmax,energy_density=energy,energy_error=float(abs(energy-np.trace(H@r0).real/N))))
 assert trmax<2e-9;out=dict(N=N,delta=delta,initial=initial,case=case,mode=mode,trace_error=trmax,periods=rows,runtime_s=time.perf_counter()-t0);print('EXT',delta,initial,case,mode,rows[-1],flush=True);return out

def main():
 out={'swap_exact':swap_exact(),'runs':[]}; print('swap',out['swap_exact'],flush=True);path=ROOT/'results/r22_extended.json';path.write_text(json.dumps(out,indent=2))
 for delta,init,case,mode,P in [(.2,'zero','stress','periodic',4),(.4,'zero','nominal','periodic',4),(.4,'zero','stress','periodic',4),(.2,'neel','nominal','periodic',4),(.2,'gibbs','nominal','periodic',4),(.2,'zero','nominal','T3',4),(.2,'zero','nominal','periodic',20)]:
  out['runs'].append(custom(D['N'],delta,init,case,mode,P));path.write_text(json.dumps(out,indent=2))
 print('PASS',flush=True)
if __name__=='__main__':main()
