"""Public one-excitation cavity scattering benchmark, dimensionless rates.
Six states: source, cavity, emitter, output sink, internal sink, spontaneous sink.
No calibrated material or proprietary CPU data."""
import json, platform, numpy as np, qutip as qt, scipy
from scipy.integrate import quad
b=[qt.basis(6,i) for i in range(6)]
def op(i,j): return b[i]*b[j].dag()
rows=[]
for eta,gamma,g,ks in [(0.9,0.1,0.,0.02),(0.9,0.1,0.5,0.02),(0.9,0.1,2.,0.02),(0.9,0.1,0.5,0.2),(0.9,0.1,0.5,1.),(0.99,0.1,2.,0.2)]:
 k=1.;ke=eta;ki=k-ke
 H=g*(op(1,2)+op(2,1)) + np.sqrt(ks*ke)/(2j)*(op(1,0)-op(0,1))
 L=[np.sqrt(ks)*op(3,0)+np.sqrt(ke)*op(3,1),np.sqrt(ki)*op(4,1),np.sqrt(gamma)*op(5,2)]
 stop=100/min(ks,k,gamma)
 out=qt.mesolve(H,b[0]*b[0].dag(),[0,stop],L,e_ops=[op(i,i) for i in range(6)],options={'atol':1e-12,'rtol':1e-10,'method':'bdf','nsteps':1000000})
 pop=[float(x[-1].real) for x in out.expect]
 def transfer(w):
  d=(k/2-1j*w)*(gamma/2-1j*w)+g*g
  a=-np.sqrt(ke)*(gamma/2-1j*w)/d
  e=-1j*g*a/(gamma/2-1j*w)
  return [abs(1+np.sqrt(ke)*a)**2,ki*abs(a)**2,gamma*abs(e)**2]
 # Lorentzian density becomes uniform under w=(ks/2)*tan(theta).
 expected=[2/np.pi*quad(lambda th:transfer(ks/2*np.tan(th))[j],0,np.pi/2,epsabs=1e-11,epsrel=1e-11)[0] for j in range(3)]
 err=max(abs(x-y) for x,y in zip(pop[3:],expected));assert err<2e-7 and abs(sum(pop)-1)<1e-8 and sum(abs(x) for x in pop[:3])<1e-8
 row={'eta':eta,'gamma':gamma,'g':g,'source_decay':ks,'qutip_sinks':pop[3:],'frequency_integral':expected,'max_abs_difference':err,'residual_population':sum(pop[:3])}
 rows.append(row);print(row,flush=True)
open('cavity_results.json','w').write(json.dumps({'python':platform.python_version(),'qutip':qt.__version__,'numpy':np.__version__,'scipy':scipy.__version__,'rows':rows},indent=2)+'\n')
