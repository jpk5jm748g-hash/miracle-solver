"""Generate ideal inverse-designed sources, numerical energy checks and SPICE decks.
PWL files approximate discontinuities; exact proofs refer to analytic waveforms.
"""
import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.constants import h,e
ROOT=Path(__file__).resolve().parents[1]; alpha=h/(4*np.pi*e); beta=.5; K=.4
D=np.array([[1,-1,0],[-1,2,-1],[0,-1,1.]])
def stagger(s):
 t=(s-np.array([0,.05,.1]))/.4; x=np.clip(t,0,1); active=(t>=0)&(t<1)
 p=2*np.pi*(3*x*x-2*x*x*x);v=2*np.pi*(6*x-6*x*x)/.4;acc=2*np.pi*(6-12*x)/.4**2*active
 return p,v,beta*acc+v+np.sin(p)+K*D@p
A=2.;S=5.;c=(A*S-np.sqrt((A*S)**2-8*A*np.pi))/2; t1=c/A; t2=S-t1
def slew(s):
 if s<t1:p=A*s*s/2;v=A*s;acc=A
 elif s<t2:p=c*s-c*t1/2;v=c;acc=0
 elif s<S:p=2*np.pi-A*(S-s)**2/2;v=A*(S-s);acc=-A
 else:p=2*np.pi;v=0.;acc=0.
 return np.array([p]),np.array([v]),np.array([beta*acc+v+np.sin(p)])
def generate(name,model,edges,Ic,Rsh,k):
 N=len(model(0)[0]);L=alpha/(Ic*K);tau=alpha/(Ic*Rsh);C=beta*alpha/(Ic*Rsh**2); H=edges[-1]; mat=D if N==3 else np.zeros((1,1))
 def f(s,z):
  p,v=z[:N],z[N:2*N];i=model(s)[2];return np.r_[v,(i-v-np.sin(p)-k*mat@p)/beta,np.sum(v*v),i@v]
 sol=solve_ivp(f,(0,H),np.zeros(2*N+2),rtol=1e-10,atol=1e-12,max_step=H/1000);assert sol.success
 p,v=sol.y[:N,-1],sol.y[N:2*N,-1];heat=sol.y[-2,-1];work=sol.y[-1,-1];energy=beta/2*(v@v)+np.sum(1-np.cos(p))+k/2*p@mat@p
 assert max(abs(p-2*np.pi))<1e-5 and max(abs(v))<1e-5 and abs(work-heat-energy)<1e-5
 # Source samples from both sides of each discontinuity, finite PWL transitions.
 ts=np.unique(np.r_[np.linspace(0,H,2001),edges,[x-1e-7 for x in edges[1:]],[x+1e-7 for x in edges[:-1]],H+1e-7,H+max(H,10)])
 ss=np.array([model(s)[2] for s in ts]);nodes=[f'n{i+1}' for i in range(N)]
 lines=[f'* {name}: sampled ideal-current waveform, no noise or fabrication claim',f'.param ALPHA={alpha:.17g} IC={Ic:.17g} RSH={Rsh:.17g} CJ={C:.17g}', '.subckt JJ p n','Bphase 0 ph I=V(p,n)/{ALPHA}','Cphase ph 0 1 IC=0','Bsuper p n I={IC}*sin(V(ph))','Rsh p n {RSH}','Cj p n {CJ} IC=0','.ends JJ']
 for j,node in enumerate(nodes):
  lines +=[f'Xj{j+1} {node} 0 JJ',f'I{j+1} 0 {node} PWL(']+[f'+ {s*tau:.17g} {Ic*i:.17g}' for s,i in zip(ts,ss[:,j])]+['+ )']
 if N==3:lines +=[f'L12 n1 n2 {L:.17g} IC=0',f'L23 n2 n3 {L:.17g} IC=0']
 lines +=[f'.tran {tau*H/2000:.17g} {ts[-1]*tau:.17g} 0 {tau*H/2000:.17g} UIC','.control','set wr_singlescale','run','wrdata '+name+'.dat '+' '.join('v('+n+')' for n in nodes),'quit','.endc','.end'];(ROOT/'code'/f'{name}.cir').write_text('\n'.join(lines)+'\n')
 return dict(endpoint_phase_error=float(max(abs(p-2*np.pi))),endpoint_velocity_error=float(max(abs(v))),ledger_error=float(abs(work-heat-energy)),shunt_heat_J=float(heat*alpha*Ic),scope='Numerical independent ODE check; sampled deck unexecuted locally.')
if __name__=='__main__':
 out={'staggered':generate('staggered_3jj',stagger,[0,.05,.1,.4,.45,.5],.002,.025,.4),'slew':generate('slew_jj',slew,[0,t1,t2,S],.0001,5,0)}
 old=(ROOT/'code/jtl_rcsj.cir').read_text(); new=old.replace('120u','230u').replace('3.291059784754533p','1.3164239139018132p').replace('3.292059784754533p','1.3174239139018132p').replace('jtl_ngspice.dat','jtl_optimized.dat'); (ROOT/'code/jtl_optimized.cir').write_text(new)
 (ROOT/'data/r03_ode_checks.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
 x=np.linspace(0,5,501); y=np.array([slew(s)[1][0] for s in x]); cub=2*np.pi*(6*x/25-6*x*x/125);fig,ax=plt.subplots(figsize=(6.4,3.4));ax.plot(x,y,label='Exact slew-constrained optimum');ax.plot(x,cub,'--',label='Cubic phase path');ax.set(xlabel='Normalized time s',ylabel='Normalized junction voltage v');ax.legend();fig.tight_layout();fig.savefig(ROOT/'figures/slew_optimal.pdf');plt.close(fig)
