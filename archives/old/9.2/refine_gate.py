from corrected_gate import setup,prepare,metric
from simulate import *
from scipy.linalg import eigh
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
# Reduced correlated CI eigenbasis with convergence checks against larger projections.
# Waveform: 10 GS/s, 12 bits; exact RC response to each held voltage.
idle=.025; ramp=1.5; dt=.1; tau=.1; q=.2/4095;settle=.8; b_ref=.045

def waveform(peak,nh,offset=0):
 nr=round(ramp/dt); a=np.sin(np.linspace(0,np.pi/2,nr+1))**2;vdes=np.r_[idle+(peak-idle)*a,np.full(nh,peak),idle+(peak-idle)*a[-2::-1],np.full(round(settle/dt),idle)];dec=np.exp(-dt/tau);cmd=(vdes[1:]-dec*vdes[:-1])/(1-dec);cmd=np.round((cmd+offset)/q)*q
 v=idle;parts=[]
 for c in cmd:parts.append((v,float(c)));v=c+(v-c)*dec
 return parts,float(v)

def run(blocks,peak,nh,dim,tol=1e-8,offset=0):
 parts,final=waveform(peak,nh,offset);amps=[];normerr=0;evals=0;resmax=0
 for H,B in blocks:
  e,U=eigh(H,subset_by_index=[0,min(dim,len(H))-1]);A=np.diag(e);BB=U.T@B@U;ev,vec=eigh(A+(idle-b_ref)*BB,subset_by_index=[0,0]);v0=vec[:,0];v=v0.astype(complex);shift=ev[0];A=A-shift*np.eye(len(A));fullR=B@U-U@BB;Rnorm=np.linalg.norm(fullR,2)
  for vi,cmd in parts:
   def rhs(t,y):
    b=cmd+(vi-cmd)*np.exp(-t/tau);return -1j*(A@y+(b-b_ref)*(BB@y))/hbar
   sol=solve_ivp(rhs,(0,dt),v,method='DOP853',rtol=tol,atol=tol*.01);assert sol.success;v=sol.y[:,-1];evals+=sol.nfev
  normerr=max(normerr,abs(np.linalg.norm(v)**2-1));amps.append((v0@v)*np.exp(-1j*shift*len(parts)*dt/hbar));resmax=max(resmax,Rnorm)
 return dict(peak_V=float(peak),hold_steps=nh,dim=dim,tol=tol,offset_V=offset,total_ns=len(parts)*dt,final_voltage_V=final,evals=evals,norm_error=float(normerr),discarded_B_norm_meV_per_V=float(resmax),**metric(*amps))
if __name__=='__main__':
 blocks=setup(24); # calculate adiabatic exchange on actual digital waveform to tune nominal hold/peak
 vs=np.linspace(.023,.061,61); j=[]
 for b in vs:j.append(eigh(blocks[1][0]+(b-b_ref)*blocks[1][1],subset_by_index=[0,0],eigvals_only=True)[0]-eigh(blocks[0][0]+(b-b_ref)*blocks[0][1],subset_by_index=[0,0],eigvals_only=True)[0])
 J=CubicSpline(vs,j);from numpy.polynomial.legendre import leggauss
 x,w=leggauss(12);tt=(x+1)*dt/2
 def phase(peak,nh):
  p,_=waveform(peak,nh);return float(sum(np.dot(w,J(c+(v-c)*np.exp(-tt/tau)))*dt/2 for v,c in p)/hbar)
 peak=.055;nh=max(0,round((np.pi/2-phase(peak,0))*hbar/(float(J(peak))*dt))); print('initial',peak,nh,phase(peak,nh),flush=True)
 cands=[]
 # use physically sampled candidate grid; optimize phase, not false continuously exact control
 for p in np.linspace(peak-.0015,peak+.0015,301):cands.append((abs(phase(p,nh)-np.pi/2),float(p)))
 _,p=min(cands);print('phase calibrated',p,phase(p,nh),flush=True)
 # solve actual correlated dynamics at progressively larger subspace dimensions and two tolerances
 res=[]
 for n,tol in [(16,1e-8),(32,1e-8),(64,1e-8),(64,1e-10)]:
  r=run(blocks,p,nh,n,tol);res.append(r);print('run',r,flush=True)
 if __import__("sys").argv[1:] != ["--extended-unexecuted"]:
  Path("refine_partial_results.json").write_text(json.dumps(dict(results=res,termination="four exploratory ODE cases; remaining exploratory sweep not executed"),indent=2))
  raise SystemExit(0)
 # actual phase retune using finite candidate adjustment, lower-dimensional solve as design iteration
 p0=p; slope=(phase(p+.0003,nh)-phase(p-.0003,nh))/.0006; p=p-res[-1]['phase_error_rad']/slope
 for pp in [p-.00005,p,p+.00005]:
  r=run(blocks,pp,nh,32,1e-8);res.append(r);print('retune',r,flush=True)
 p=max(res[-3:],key=lambda x:x['avg_fidelity'])['peak_V'];
 for n,tol,off in [(64,1e-9,0),(96,1e-9,0),(64,1e-9,-1e-5),(64,1e-9,1e-5)]:
  r=run(blocks,p,nh,n,tol,off);res.append(r);print('final',r,flush=True)
 Path('refined_results.json').write_text(json.dumps(dict(results=res,nominal_peak_V=p,hold_steps=nh,sample_ns=dt,settle_ns=settle,ramp_ns=ramp,RC_ns=tau,awg_bits=12,model='fixed 24 spatial orbital CI; convergence across low-energy subspaces, not a certified discarded-subspace bound'),indent=2))
