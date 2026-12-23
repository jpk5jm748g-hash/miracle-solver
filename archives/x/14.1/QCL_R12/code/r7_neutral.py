"""Neutral two-cell projected SCBA; artificial contact selectivity is a sensitivity study.
No in-plane continuum or calibrated contact self-energy. E in eV."""
import json,numpy as np
from scipy.optimize import brentq
from r6_response import Model,expit,e,kB
from r3 import D,CFG
from scipy.constants import c,epsilon_0,hbar
L=sum(CFG['THz']['th']);vp=CFG['THz']['field']*L

def set_contacts(m,kind,strength):
 n=m.m//2; a=np.ones(m.m)*.0005;b=a.copy()
 if kind=='legacy':a[:n]=strength;b[n:]=strength
 elif kind=='selective':a[[2,6]]=strength;b[[1,5]]=strength
 elif kind=='staged':a[2]=strength;b[5]=strength
 elif kind=='reverse':a[[1,5]]=strength;b[[2,6]]=strength
 else:raise ValueError(kind)
 m.gl=np.diag(a);m.gr=np.diag(b)

def set_mu(m,center):
 m.muL=center+vp/2;m.muR=center-vp/2
 fl=expit((m.muL-m.en)*e/(kB*m.T));fr=expit((m.muR-m.en)*e/(kB*m.T))
 m.lin=fl[:,None,None]*m.gl;m.rin=fr[:,None,None]*m.gr
 m.lout=(1-fl)[:,None,None]*m.gl;m.rout=(1-fr)[:,None,None]*m.gr

def run(kind,T,strength,div=16,nq=12):
 m=Model(nq=nq,div=div,T=T);set_contacts(m,kind,strength);seed=None;calls=0
 def ev(mu):
  nonlocal seed,calls
  set_mu(m,mu);s=m.stat(seed=seed);seed=s['seed'];calls+=1;return np.trace(s['rho']).real-2
 center=brentq(ev,-.1,.30,xtol=2e-11);err=ev(center);s=m.stat(seed=seed)
 # H'=+b B exp(-iwt); optical work into electrons = -w b^2 Im(chi)/2.
 # If one effective orbital weight per sheet density is used, summed charge of two cells divided by two:
 # chi_dimless = - e ns L/(2 eps0) * chi_eV; weak gain = -omega/(nc) Im(chi_dimless).
 fac=e*m.ns*(L*1e-9)/(2*epsilon_0)
 res=[]
 for sh in sorted(set([round(.012/m.dE),round(.0167/m.dE),round(.020/m.dE),round(.023/m.dE)])):
  r=m.response(s,sh);r['gain_weak_cm']=r['photon_eV']*e/hbar/(CFG['THz']['nr']*c)*fac*r['chi_per_eV'][1]/100;res.append(r)
 return dict(kind=kind,T_K=T,strength_eV=strength,div=div,grid=len(m.en),mu_center_eV=center,mu_drop_eV=vp,neutrality_error=err,calls=calls,populations=s['rho'].diagonal().real.tolist(),inversions=[float((s['rho'][i,i]-s['rho'][i-1,i-1]).real) for i in [2,6]],I_L_A=s['I_L_A'],I_balance_A=s['I_balance_A'],energy_defect_W=s['energy_defect_W'],SCBA_defect=s['defect'],response=res)
if __name__=='__main__':
 rows=[]
 for T in [77.,150.,261.]:
  for kind in ['legacy','selective','staged','reverse']:
   r=run(kind,T,.008);rows.append(r);print(T,kind,r['inversions'],[round(x['gain_weak_cm'],2) for x in r['response']],flush=True);(D/'r7_neutral.json').write_text(json.dumps(rows,indent=2))
 for strength in [.002,.02,.04]:
  r=run('selective',150.,strength);rows.append(r);print(150,'selective',strength,r['inversions'],[round(x['gain_weak_cm'],2) for x in r['response']],flush=True);(D/'r7_neutral.json').write_text(json.dumps(rows,indent=2))
 best=max(rows,key=lambda r:max(x['gain_weak_cm'] for x in r['response']));r=run(best['kind'],best['T_K'],best['strength_eV'],32,24);rows.append(r);print('refined',r['kind'],r['T_K'],r['inversions'],[round(x['gain_weak_cm'],2) for x in r['response']],flush=True);(D/'r7_neutral.json').write_text(json.dumps(rows,indent=2))
