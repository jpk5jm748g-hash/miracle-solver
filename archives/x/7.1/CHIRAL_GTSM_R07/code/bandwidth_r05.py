"""Strict Lipschitz-refined thermal spin-current relaxation, and a causal WBL
witness. Floats are illustrations; the integral comparison is proved in text."""
from pathlib import Path
import json
import numpy as np
from scipy.special import expit
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from verify_r02 import scattering,obs
ROOT=Path(__file__).resolve().parents[1]
m,n=1,2; gamma=1.; A=2*gamma;B=4*gamma;C=2*np.pi*A*B/(A+B);a=2.;r=2;L=8*r/gamma;theta=.5;mu=.8
w=lambda e:expit((mu-e)/theta)-expit((-mu-e)/theta)
p=min(a,np.sqrt(C*L));b=max(0.,(C/p-p/L)/2);end=b+p/L
f=lambda e:min(p,max(0.,p-L*(abs(e)-b)))
box=lambda e:a*(abs(e)<C/(2*a))
rect=2*a*quad(w,0,C/(2*a),epsabs=1e-12)[0]
lip=2*(p*quad(w,0,b,epsabs=1e-12)[0]+quad(lambda e:(p-L*(e-b))*w(e),b,end,epsabs=1e-12)[0]);area=2*p*b+p*p/L
assert abs(area-C)<1e-12 and lip<rect
Sstar,J=scattering(1,2,2.);I=np.eye(6)
def eval_phase(phi,ret=False):
 S=Sstar*np.exp(1j*phi);H=-.5j*np.linalg.solve(I-S,I+S)
 def s(E):return obs(I-1j*np.linalg.solve(E*I-H+.5j*I,I),1,2)[1]
 integ=quad(lambda e:w(e)*s(e),-20,20,epsabs=1e-9,limit=100)[0]
 return (integ,H,s) if ret else integ
# Sample a finite phase family, then optimize a bracket near best point. This is not a global certificate.
ph=np.linspace(.08,.94,41);vs=np.array([eval_phase(x) for x in ph]);i=np.argmax(vs)
res=minimize_scalar(lambda x:-eval_phase(x),bounds=(ph[max(0,i-1)],ph[min(len(ph)-1,i+1)]),method='bounded',options={'xatol':1e-8})
value,H,s=eval_phase(res.x,True)
# Direct WBL finite matrix g integral via quadrature; finite window omitted tails nonnegative.
def g(E):return obs(I-1j*np.linalg.solve(E*I-H+.5j*I,I),1,2)[0]
area_g=quad(g,-np.inf,np.inf,epsabs=1e-9,limit=200)[0]
assert area_g<=C+1e-9 and value<=lip+1e-9
x=np.linspace(-4,4,1601);ys=np.array([s(v) for v in x]);gs=np.array([g(v) for v in x]);fs=np.array([f(v) for v in x]);bs=np.array([box(v) for v in x]);assert max(abs(np.diff(ys)/np.diff(x)))<=L+1e-8
fig,ax=plt.subplots(figsize=(7,4),layout='constrained');ax.plot(x,bs,label='R04 discontinuous relaxed optimum',ls='--');ax.plot(x,fs,label='R05 Lipschitz envelope');ax.plot(x,ys,label='Causal six-channel Cayley witness');ax.plot(x,gs,label='Witness conductance',alpha=.7);ax.set(xlabel='Energy (model units)',ylabel='Spin spectral numerator / conductance',title='Fixed contact budget; finite-temperature weighting');ax.legend(fontsize=8);ax.grid(alpha=.25);fig.savefig(ROOT/'figures'/'bandwidth_r05.pdf');plt.close(fig)
out=dict(gamma=gamma,contact_A=A,contact_B=B,C=C,a=a,L=L,T=theta,muL=mu,muR=-mu,peak=p,plateau_half_width=b,ramp_end=end,rectangular_support=rect,lipschitz_support=lip,strict_gap=rect-lip,relative_gap=(rect-lip)/rect,causal_phase_sample_max=float(vs[i]),causal_phase_refined=float(res.x),causal_spin_integral=float(value),causal_charge_budget_used=float(area_g),causal_phase_global_certified=False)
(ROOT/'verification'/'r05_bandwidth.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
