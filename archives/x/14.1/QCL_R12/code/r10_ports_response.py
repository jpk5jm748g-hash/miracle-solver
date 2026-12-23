"""Independent generalized work matrix and passive electrical termination test.
Projected R9 system, not a physical Maxwell field or a real RF load extraction.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import json,sys,numpy as np
from scipy.optimize import brentq
from scipy.constants import c,epsilon_0,hbar
from r6_response import Model,e
from r7_neutral import set_mu,L
from r9_response import response
from r3 import CFG,D

def run(div):
 m=Model(nq=24,div=div,span=.54,T=150.);a=np.full(m.m,.0005);b=a.copy();a[[2,6]]=.002;b[[1,5]]=.002;m.gl=np.diag(a);m.gr=np.diag(b);seed=None
 def ev(mu):
  nonlocal seed
  set_mu(m,mu);st=m.stat(seed=seed);seed=st['seed'];return np.trace(st['rho']).real-2
 mu=brentq(ev,-.1,.30,xtol=2e-11);err=ev(mu);st=m.stat(seed=seed);s=round(.016875/m.dE)
 # choose B optical source and independent differential lead drive. response returns trace(B*rho), so optical cross response from superposition only gives symmetric sum.
 # recover nonsymmetric cross entries by lead flow from B drive, and complex superposition via linearity.
 v=np.array([.5,-.5]);r0=response(m,st,s,m.B,(0.,0.));r1=response(m,st,s,0*m.B,v);r2=response(m,st,s,m.B,v)
 flow=lambda r:np.array([complex(*x) for x in r['lead_charge']]);K00=complex(*r0['chi']);K10=-v@flow(r0);K11=-v@flow(r1);K01=complex(*r2['chi'])-K00
 K=np.array([[K00,K01],[K10,K11]]);fac=(s*m.dE*e/hbar)/(CFG['THz']['nr']*c)*e*m.ns*(L*1e-9)/(2*epsilon_0)/100
 work=lambda u:float(fac*np.imag(np.vdot(u,K@u)))
 pos=np.array([np.trace(g@m.B)/np.trace(g) for g in [m.gl,m.gr]]); # common gauge removal leaves differential drive
 x=pos[0]-pos[1];pred=work(np.array([1,x]));mixres=float(np.max(abs(flow(r2)-flow(r0)-flow(r1))))
 out=dict(div=div,grid=len(m.en),mu=mu,neutrality=err,fac=fac,K=[[[z.real,z.imag] for z in row] for row in K],responses=[r0,r1,r2],linearity_flow=mixres,driven_work_gain_cm=pred,short_gain_cm=fac*K00.imag,port_imag=K11.imag,work_eigenvalues_cm=(np.linalg.eigvalsh((K-K.conj().T)/(2j))*fac).tolist())
 # passive termination q1=Z*x1, Im Z>=0. If Im K11<0, 1/(K11-Z) maps lower half-plane to disk above real axis.
 if K11.imag<0:
  d=-K11.imag;center=K00-K01*K10*1j/(2*d);radius=abs(K01*K10)/(2*d)
  out.update(passive_gain_min_cm=fac*(center.imag-radius),passive_gain_sup_cm=fac*(center.imag+radius),disk_center=[center.real,center.imag],disk_radius=radius,open_gain_cm=fac*(K00-K01*K10/K11).imag)
  vals=[]
  for re in np.linspace(-5,5,101):
   for im in [0,.01,.05,.1,.5,1,5]:
    z=re+1j*im;u=-K10/(K11-z);g=fac*(K00+K01*u).imag
    assert g<=out['passive_gain_sup_cm']+1e-8 and g>=out['passive_gain_min_cm']-1e-8
    vals.append(g)
  out['sample_gain_max_cm']=max(vals);out['samples']=len(vals)
 else:out['termination_warning']='No bounded disk: projected differential port has nonnegative imaginary self-response; a passive load may meet an electrical pole. No optical certificate.'
 (D/f'r10_port_{div}.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items() if k!='responses'},flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
