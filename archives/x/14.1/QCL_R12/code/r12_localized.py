"""R12 contact localization test in R6 two-period projected SCBA.
Chosen window broadenings, not semi-infinite calibrated contact self-energies.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,json,sys
from scipy.optimize import brentq
from r6_response import Model
from r7_neutral import set_mu,L
from r9_response import response
from r3 import CFG,D,eigen

def run(div,nq=24):
 m=Model(nq=nq,div=div,span=.54,T=150.);n=m.n
 z,V,E,v,ids,ds,qual,err,_=eigen(CFG['THz'],n,9,np.zeros(n));w=v[:,np.r_[ids,ds]];xx=z/L
 assert np.max(abs(w.T@(xx[:,None]*w)-m.B))<1e-10
 PL=w.T@(((xx>=-.5)&(xx<.0))[:,None]*w);PR=w.T@(((xx>=1.)&(xx<=1.5))[:,None]*w)
 a=np.full(m.m,.0005);b=a.copy();a[[2,6]]=.002;b[[1,5]]=.002;old=[np.diag(a),np.diag(b)]
 m.gl=.002*PL/np.linalg.eigvalsh(PL)[-1];m.gr=.002*PR/np.linalg.eigvalsh(PR)[-1]
 def diag(G):
  den=np.einsum('zi,ij,zj->z',w,G,w).real;den/=den.sum();pos=float(den@xx)
  return dict(mean_period=pos,std_period=float(np.sqrt(den@(xx-pos)**2)),left_cell=float(den[(xx>=-.5)&(xx<.5)].sum()),right_cell=float(den[(xx>=.5)&(xx<=1.5)].sum()),left_window=float(den[(xx>=-.5)&(xx<0)].sum()),right_window=float(den[(xx>=1)&(xx<=1.5)].sum()),outside_two_cells=float(den[(xx<-.5)|(xx>1.5)].sum()))
 print('contacts',div,[diag(m.gl),diag(m.gr)],flush=True)
 seed=None
 def ev(mu):
  nonlocal seed
  set_mu(m,mu);st=m.stat(seed=seed);seed=st['seed'];return np.trace(st['rho']).real-2
 mu=brentq(ev,-.15,.35,xtol=2e-11);neutral=ev(mu);st=m.stat(seed=seed);s=round(.016875/m.dE);rows={}
 for name,lead in [('fixed',(0.,0.)),('affine_planes',(-.5,1.5)),('affine_planes_reversed',(1.5,-.5))]:
  rr=response(m,st,s,m.B,lead);rows[name]=rr;print(div,name,rr['work_gain_cm'],rr['continuity_abs'],flush=True)
 d=dict(div=div,nq=nq,grid=len(m.en),temperature_K=m.T,nominal_contact_windows_period=[[-.5,0],[1,1.5]],max_broadening_eV=.002,old_contact=[diag(G) for G in old],contact=[diag(m.gl),diag(m.gr)],mu=mu,neutrality=neutral,stationary_defect=st['defect'],terminal_current_A=st['I_L_A'],terminal_balance_A=st['I_balance_A'],energy_defect_W=st['energy_defect_W'],rows=rows,scope='two-period projected SCBA, chosen window broadenings, prescribed field/lead drive, not full physical gain')
 (D/f'r12_localized_{div}.json').write_text(json.dumps(d,indent=2));return d
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 24)
