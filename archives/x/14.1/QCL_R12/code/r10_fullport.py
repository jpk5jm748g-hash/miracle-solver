"""Three-drive optical/common/differential response; passive termination energy test.
Common lead drive relative to device is independent; do not discard it as gauge.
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
 V=np.array([[1.,1.],[.5,-.5]]);zero=np.zeros_like(m.B);r0=response(m,st,s,m.B,(0.,0.));K=np.zeros((3,3),complex);flow=lambda r:np.array([complex(*x) for x in r['lead_charge']]);K[0,0]=complex(*r0['chi']);K[1:,0]=-V@flow(r0);responses=[r0];errors=[]
 for j,v in enumerate(V):
  r1=response(m,st,s,zero,v);r2=response(m,st,s,m.B,v);K[1:,j+1]=-V@flow(r1);K[0,j+1]=complex(*r2['chi'])-K[0,0];responses.extend([r1,r2]);errors.append(float(np.max(abs(flow(r2)-flow(r0)-flow(r1)))))
 fac=(s*m.dE*e/hbar)/(CFG['THz']['nr']*c)*e*m.ns*(L*1e-9)/(2*epsilon_0)/100;W=(K-K.conj().T)/(2j);pos=np.array([np.trace(g@m.B)/np.trace(g) for g in [m.gl,m.gr]]);a=np.array([1.,pos.mean(),pos[0]-pos[1]]);pred=fac*np.vdot(a,W@a).real
 # For arbitrary passive multiport, q_e=Z_e a_e, Im(a_e^*q_e)>=0; optical work <= total work.
 out=dict(div=div,grid=len(m.en),mu=mu,neutrality=err,fac=fac,K=[[[z.real,z.imag] for z in row] for row in K],responses=responses,linearity=max(errors),weighted_reconstruction_cm=pred,weighted_drive=a.tolist(),work_eigs_cm=(fac*np.linalg.eigvalsh(W)).tolist(),electrical_work_eigs_cm=(fac*np.linalg.eigvalsh(W[1:,1:])).tolist())
 # Independent of termination phase; if electrical block negative, bound total work over all electrical drives exactly.
 if np.linalg.eigvalsh(W[1:,1:])[-1]<0:
  v=W[1:,0];u=-np.linalg.solve(W[1:,1:],v);out['all_passive_optical_work_upper_cm']=float(fac*(W[0,0]-np.vdot(v,np.linalg.solve(W[1:,1:],v))).real);out['maximizing_terminal_drive']=[[z.real,z.imag] for z in u]
 else:out['all_passive_optical_work_upper_cm']=None;out['warning']='Electrical work block not negative definite; arbitrary prescribed terminal work has no finite bound by this square-completion argument. Need actual passive multiport/Maxwell closure.'
 # floating both terminals q_e=0; differential-only and common-only floating, other grounded
 for name,ix in [('common',[1]),('differential',[2]),('both',[1,2])]:
  v=-np.linalg.solve(K[np.ix_(ix,ix)],K[ix,0]);out[name+'_floating_gain_cm']=float(fac*(K[0,0]+K[0,ix]@v).imag)
 (D/f'r10_fullport_{div}.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items() if k!='responses'},flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
