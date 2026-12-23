"""R09 local reference calculations. Units: time ns, frequency GHz, angular frequency rad/ns.
No material measurements; three hard-core two-level modes are not a full transmon Hamiltonian.
"""
import numpy as np, scipy, scipy.linalg as la
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
import json, csv, math, platform
from pathlib import Path
P=Path(__file__).resolve().parent
h=6.62607015e-34;kB=1.380649e-23;phi0=2.067833848e-15;T=.05; f=5.; d=.0025;c=.05
Doff=c*c/d-d; Don=2*c*c/(2*d+.01)-(d+.01)
I=np.eye(2); sm=np.array([[0.,1.],[0.,0.]]); n=sm.T@sm
op=lambda x,i: np.kron(np.kron(x if i==0 else I,x if i==1 else I),x if i==2 else I)
A=[op(sm,i) for i in range(3)]; N=[x.T@x for x in A]; X=lambda i,j:A[i].T@A[j]+A[j].T@A[i]
H0=2*np.pi*(d*X(0,1)+c*(X(0,2)+X(1,2))); Hz=2*np.pi*N[2]
# indices S,B,C. Hamiltonian in rotating frame; local rate model, not global KMS for on-state.
pg=lambda f:1/(1+np.exp(h*f*1e9/(kB*T)))
p0=pg(f);pc0=pg(f+Doff);pi=.8
rho0=np.diag(np.kron(np.kron([1-pi,pi],[1-p0,p0]),[1-pc0,pc0])).astype(complex)
S=lambda p:-(p*np.log(max(p,1e-300))+(1-p)*np.log(max(1-p,1e-300)))
F=lambda p: p*h*f*1e9-kB*T*S(p)
A0=F(pi)-F(p0)
# Bare fixed-frequency two-qubit reference transfer exact at theta=pi/2.
# For sin^2 pulse of 100 ns, g_peak=5 MHz, integral=pi/2.
# Residual off coupling limits coherent loss at storage time t.
ret=[]
for t in [100,1000,10000,100000]:
 for err in [.001,.01]:
  ret.append(dict(hold_ns=t,loss_budget=err,g_off_max_Hz=np.arcsin(np.sqrt(err))/(2*np.pi*t*1e-9)))
# Off cancellation eigenvalues in one excitation sector. Direct and mediated amplitudes are opposite.
def h1(D,df=0):return np.array([[df/2,d,c],[d,-df/2,c],[c,c,D]])
def poles(D):return np.linalg.eigvalsh(h1(D))
for D,target in [(Doff,0),(Don,.01)]:
 e=poles(D);assert abs(e[1]-e[0]-target)<1e-12
# Dynamic calibration in closed 8-dim Hamiltonian, three bounded modes.
# Midpoint exact unitary per substep (local convergence, no interval certification).
def delta(t,ramp,hold):
 if t<ramp:return Doff+(Don-Doff)*.5*(1-np.cos(np.pi*t/ramp))
 if t<ramp+hold:return Don
 if t<2*ramp+hold:return Don+(Doff-Don)*.5*(1-np.cos(np.pi*(t-ramp-hold)/ramp))
 return Doff

def unitary(ramp,hold,dt=.25,df=0):
 U=np.eye(8,dtype=complex); base=H0+2*np.pi*df/2*(N[0]-N[1])
 for start,duration in [(0,ramp),(ramp,hold),(ramp+hold,ramp)]:
  if duration<=0: continue
  m=max(1,int(np.ceil(duration/dt))); step=duration/m
  for j in range(m):
   D=delta(start+(j+.5)*step,ramp,hold); en,v=la.eigh(base+D*Hz); U=(v*np.exp(-1j*en*step))@v.conj().T@U
 return U

def pops(r):return [float(np.trace(z@r).real) for z in N]
def obj(hold,ramp):
 U=unitary(ramp,hold,.6);return -pops(U@rho0@U.conj().T)[1]
opts=[]
for ramp in [5.,10.,20.,30.,40.]:
 r=minimize_scalar(obj,args=(ramp,),bounds=(0,65),method='bounded',options={'xatol':.004})
 opts.append(dict(ramp_ns=ramp,hold_ns=float(r.x),pB=-float(r.fun),duration_ns=2*ramp+r.x))
best=max(opts,key=lambda z:z['pB']); ramp=best['ramp_ns'];hold=best['hold_ns'];tf=2*ramp+hold
# Lindblad integration, energy and entropy ledger for declared local dissipators.
# Work ledger uses full rotating Hamiltonian plus carrier f*Ntot; all traces in h*GHz units.
# Local generator need not thermalize interacting H; explicitly not global detailed balance.
T1=[2e5,2e5,5e4]; Tphi=[1e5,1e5,5e4]
Nt=sum(N); Hcarrier=2*np.pi*f*Nt
Zs=[np.eye(8)-2*z for z in N]
def dissip(r,D,scale=1):
 out=np.zeros_like(r)
 for i,a in enumerate(A):
  pp=pg(f+(D if i==2 else 0)); nr=N[i];up=np.eye(8)-nr
  out+=scale/T1[i]*((1-pp)*(a@r@a.T-(nr@r+r@nr)/2)+pp*(a.T@r@a-(up@r+r@up)/2))
  z=Zs[i];out+=scale/(2*Tphi[i])*(z@r@z-r)
 return out

def ddelta(t,ramp,hold):
 if 0<=t<ramp:return (Don-Doff)*np.pi/(2*ramp)*np.sin(np.pi*t/ramp)
 if ramp+hold<=t<2*ramp+hold:return (Doff-Don)*np.pi/(2*ramp)*np.sin(np.pi*(t-ramp-hold)/ramp)
 return 0.

def simulate(ramp,hold,df=0,scale=1,rtol=2e-9,atol=2e-11,retain=1000):
 total=2*ramp+hold;base=H0+2*np.pi*df/2*(N[0]-N[1]);y=np.r_[rho0.ravel(),0j,0j];hist=[]
 def fun(t,y):
  r=y[:64].reshape(8,8);D=delta(t,ramp,hold);H=base+D*Hz
  L=dissip(r,D,scale);dr=-1j*(H@r-r@H)+L
  W=ddelta(t,ramp,hold)*np.trace(N[2]@r).real;Q=np.trace((H+Hcarrier)@L).real/(2*np.pi)
  return np.r_[dr.ravel(),W,Q]
 stages=[0,ramp,ramp+hold,total]
 for a,b in zip(stages,stages[1:]):
  if b<=a:continue
  t=np.linspace(a,b,max(2,int((b-a)/.5)+1)); sol=solve_ivp(fun,(a,b),y,t_eval=t,rtol=rtol,atol=atol,method='DOP853');assert sol.success;y=sol.y[:,-1]
  for tt,yy in zip(sol.t,sol.y.T):hist.append([tt,*pops(yy[:64].reshape(8,8)),yy[64].real,yy[65].real])
 r=y[:64].reshape(8,8);Hend=(base+Doff*Hz+Hcarrier)/(2*np.pi); E0=np.trace(Hend@rho0).real;E1=np.trace(Hend@r).real;res=E1-E0-y[64].real-y[65].real
 assert abs(res)<1e-7 and abs(np.trace(r)-1)<1e-8 and np.linalg.eigvalsh((r+r.conj().T)/2).min()>-1e-8
 p=pops(r);retp=None
 if retain:
  # stationary off-point Hamiltonian and dissipators; solve Liouville via exact matrix exponential.
  cols=[];H=base+Doff*Hz
  for i in range(64):
   v=np.zeros((8,8),complex);v.ravel()[i]=1
   cols.append((-1j*(H@v-v@H)+dissip(v,Doff,scale)).ravel())
  L=np.column_stack(cols);rr=(la.expm(L*retain)@r.ravel()).reshape(8,8);retp=pops(rr)
 return dict(pops=p,eta_B=(F(p[1])-F(p0))/A0,W_hGHz=y[64].real,Q_hGHz=y[65].real,energy_residual_hGHz=res,trace_residual=abs(np.trace(r)-1),min_eig=float(np.linalg.eigvalsh(r).min()),retention_ns=retain,retained_pops=retp),hist
base,hist=simulate(ramp,hold);fine,_=simulate(ramp,hold,rtol=2e-11,atol=2e-13)
sweep=[]
for df in [-.001,-.0001,0,.0001,.001]:
 for scale in [0,1,4]:
  r,_=simulate(ramp,hold,df,scale,rtol=2e-8,atol=2e-10,retain=1000);sweep.append(dict(detuning_MHz=df*1000,rate_scale=scale,**r))
# Single-photon resource loading with exact energy-preserving JC transfer; no free Fock resource.
# A resonant two-level donor (same gap) swaps exactly, while harmonic Fock |1> inversion from |0> exact.
# Starting mixed spin: |e,1> rotates at sqrt(2), so photon pulse is not universal reset.
photon=[dict(n=n,ground_to_excited=math.sin(math.pi/2*math.sqrt(n))**2) for n in range(6)]
# Flux bus control estimate: transmon harmonic frequency formula, not a physical coupler certificate.
Ec=.25;Ejmax=(f+Doff+Ec)**2/(8*Ec);Ejmin=(f+Don+Ec)**2/(8*Ec);flux_frac=math.acos(Ejmin/Ejmax)/math.pi;M=5e-12;current=flux_frac*phi0/M;L=10e-9
I2=current**2*(hold+2*ramp*3/8)*1e-9;react=.5*L*current**2
budget=dict(Ejmax_hGHz=Ejmax,Ejmin_hGHz=Ejmin,flux_fraction=flux_frac,M_H=M,current_A=current,L_H=L,int_I2_A2s=I2,reactive_J=react,R_for_1pct_ohm=.01*A0/I2,unrecovered_fraction_for_1pct=.01*A0/react,source_exergy_J=A0,eta_with_R50_only=base['eta_B']/(1+50*I2/A0),energy_output_J=base['eta_B']*A0)
# local package Maxwell lower bound for empty PEC box filled by arbitrary eps<=epsmax; excludes internal metal.
c0=299792458.;epsmax=11.7;aa=bb=.006;zz=.0012
fmin=c0/2/np.sqrt(epsmax)*np.sqrt(aa**-2+bb**-2)
result=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),params=dict(f_GHz=f,d_GHz=d,c_GHz=c,Doff_GHz=Doff,Don_GHz=Don,initial_source_p=pi,initial_battery_p=p0,initial_bus_p=pc0,T_K=T,T1_ns=T1,Tphi_ns=Tphi),retention_limits=ret,poles_off_GHz=poles(Doff).tolist(),poles_on_GHz=poles(Don).tolist(),optimizations=opts,best=best,base=base,fine=fine,convergence_eta=abs(base['eta_B']-fine['eta_B']),sweep=sweep,photon=photon,drive=budget,empty_box_fmin_GHz=fmin/1e9)
(P/'results_r09.json').write_text(json.dumps(result,indent=2,default=float)+'\n')
with open(P/'waveform_r09.csv','w') as ff:
 w=csv.writer(ff);w.writerow(['time_ns','pS','pB','pC','W_hGHz','Q_hGHz']);w.writerows(hist)
print(json.dumps({k:result[k] for k in ['params','best','base','convergence_eta','drive','empty_box_fmin_GHz']},indent=2,default=float))
print('sweep cases',len(sweep),'max ledger error',max(abs(r['energy_residual_hGHz']) for r in sweep+[base,fine]))
