"""Spectral Hausdorff recovery and finite-capacity energy-buffer model.
Independent local numerical diagnostics; no hardware or continuum interacting QED.
"""
from pathlib import Path
import json, math, platform, csv
import numpy as np
import scipy
from reproduce_v9 import mode_data
P=Path(__file__).resolve().parent

def spectral():
 # exact finite measure including IR and UV endpoint defects (artificial benchmark)
 from fractions import Fraction as F
 from math import comb
 u=[F(0),F(1,5),F(3,5),F(1)]; w=[F(1,10),F(3,10),F(2,5),F(1,5)]
 x0=1.; rows=[]
 for n in (4,8,16,32,64):
  m=[sum(a*t**k for t,a in zip(u,w)) for k in range(n+1)]
  weights=[comb(n,k)*sum((-1)**j*comb(n-k,j)*m[k+j] for j in range(n-k+1)) for k in range(n+1)]
  assert min(weights)>=0 and sum(weights)==sum(w)
  errs=[];bounds=[]
  for x in [.1,.5,1.,2.,10.]:
   r=lambda t:x/(1+(x-1)*float(t)); exact=sum(float(a)*r(t) for a,t in zip(w,u)); approx=sum(float(a)*r(F(k,n)) for k,a in enumerate(weights))
   bound=x*abs(x-1)/min(1.,x)**2/(2*math.sqrt(n))*float(sum(w));errs.append(abs(approx-exact));bounds.append(bound); assert abs(approx-exact)<=bound+1e-14
  rows.append(dict(degree=n,exact_rational_weights=True,mass=float(sum(weights)),max_response_error=max(errs),max_bound=max(bounds),estimated_IR_endpoint=float(weights[-1]),estimated_UV_endpoint=float(weights[0])))
 return rows

def trace(b,phase,steps=8000,N=3,T=20.):
 perp,M,z=mode_data(N); V=N**3;dt=T/steps
 def d(u):return np.stack([np.sin(z+u),perp,M+1-np.cos(z+u)],axis=-1)
 def f(t):
  h=np.sin(np.pi*t/T)**2; hp=np.pi/T*np.sin(2*np.pi*t/T); w=2*t+phase
  return b*h*np.cos(w),b*(hp*np.cos(w)-2*h*np.sin(w))
 d0=d(0);omega=np.linalg.norm(d0,axis=1);n0=d0/omega[:,None];s=np.stack([-n0,-n0]);F=[0.]
 for i in range(steps):
  u,_=f((i+.5)*dt);D=d(u);om=np.linalg.norm(D,axis=1);nh=D/om[:,None];C=np.cos(2*om*dt)[None,:,None];S=np.sin(2*om*dt)[None,:,None]*np.array([1,-1])[:,None,None];s=C*s+S*np.cross(nh,s)+(1-C)*nh*np.sum(nh*s,axis=-1,keepdims=True)
  u,du=f((i+1)*dt);F.append(float(np.sum(s*d(u)[None,:,:])+2*omega.sum()+V*du*du/2))
 probs=(1+np.sum(n0*s,axis=-1))/2;Npairs=float(probs.sum()); U=float(np.sum(2*omega*probs));return np.array(F),Npairs,U

def buffer(F,C,eta=.9,rho=.95,aux=0.,discharge_limit=None,charge_limit=None):
 # wall-equivalent energy; no credit for terminal storage; demands/returns are ordered samples
 state=grid=spill=used=0.; peak=0.; st=[]
 for df in np.diff(F):
  if df>=0:
   d=df/eta; take=min(state,d,math.inf if discharge_limit is None else discharge_limit);state-=take;grid+=d-take;used+=take
  else:
   r=-df*rho; take=min(C-state,r,math.inf if charge_limit is None else charge_limit);state+=take;spill+=r-take
  peak=max(peak,state);st.append(state)
 return dict(grid_energy=grid+aux,discharged=used,spill=spill,terminal_storage=state,peak_storage=peak,storage_trace=st)

def main():
 v10=json.load(open(P/'control_v10.json'))['sampled_best']['wall_net']; b=v10['b'];p=v10['phase']; F,N,U=trace(b,p);F2,N2,U2=trace(b,p,16000)
 eta=.9;rho=.95;capture=.95;aux=.02*U;Wp=float(np.maximum(np.diff(F),0).sum());Wm=float(np.maximum(-np.diff(F),0).sum());rows=[];traces=[]
 for cap in [0.,.1,.25,.5,1.,2.,4.,8.,16.]:
  r=buffer(F,cap,eta,rho,aux); rr=buffer(F2,cap,eta,rho,.02*U2);traces.append(r.pop('storage_trace'));rr.pop('storage_trace'); val=2*capture*N/r['grid_energy'];ref=2*capture*N2/rr['grid_energy'];rows.append(dict(capacity=cap,**r,wall_efficiency=val,refined_wall_efficiency=ref,refinement_difference=abs(val-ref)));assert r['grid_energy']>=Wp/eta-rho*Wm+aux-1e-10
 assert all(a['wall_efficiency']<=b['wall_efficiency']+1e-12 for a,b in zip(rows,rows[1:]))
 with open(P/'buffer_trace_v11.csv','w',newline='') as f:
  w=csv.writer(f);w.writerow(['time','energy']+[f'storage_{r["capacity"]}' for r in rows]);w.writerow([0,0]+[0]*len(rows));w.writerows([[20*(i+1)/(len(F)-1),F[i+1]]+[z[i] for z in traces] for i in range(len(F)-1)])
 out=dict(spectral=spectral(),buffer=dict(b=b,phase=p,pairs=N,matter_energy=U,positive_work=Wp,returned_work=Wm,ledger_residual=abs(Wp-Wm-U),eta_source=eta,eta_return=rho,collection=capture,aux_energy=aux,ideal_direct_credit_efficiency=2*capture*N/(Wp/eta-rho*Wm+aux),rows=rows),python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__)
 (P/'results_v11.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2));print('PASS')
if __name__=='__main__':main()
