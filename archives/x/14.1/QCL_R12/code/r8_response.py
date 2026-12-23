"""R8: common-grid optical diagnostics and finite contact gauge test.
Finite projected model only. A uniform scalar drive on sample AND leads is a
pure gauge in the infinite-energy wide-band model, not a new physical field.
Off-diagonal drive is a diagnostic, not the physical full length-gauge field.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'
import json, numpy as np
from scipy.optimize import brentq
from scipy.constants import c, epsilon_0, hbar
from r6_response import Model,e
from r7_neutral import set_contacts,set_mu,L
from r3 import CFG,D
from r3_negf import shift

def stationary(m,kind='selective',strength=.002):
    set_contacts(m,kind,strength); seed=None
    def ev(mu):
        nonlocal seed
        set_mu(m,mu);st=m.stat(seed=seed);seed=st['seed'];return np.trace(st['rho']).real-2
    center=brentq(ev,-.1,.30,xtol=2e-11);err=ev(center);return m.stat(seed=seed),center,float(err)

def response(m,st,s,B,lead=(0.,0.),tol=2e-10):
    # finite-frequency only; matched source terms for spatially uniform lead voltage
    N=len(m.en); mask=np.arange(N)+s<N; om=s*m.dE
    plus=lambda x:shift(x,s)
    G,Ga,gn,gp=(st[k] for k in ['G','Ga','gn','gp']);G1,Ga1,gn1,gp1=map(plus,[G,Ga,gn,gp])
    leadn=sum(a*(v-plus(v))/om for a,v in zip(lead,[m.lin,m.rin]));leadp=sum(a*(v-plus(v))/om for a,v in zip(lead,[m.lout,m.rout]));leadn[~mask]=0;leadp[~mask]=0
    dn=np.zeros_like(gn);dp=dn.copy();hc=np.zeros_like(B,dtype=complex)
    for it in range(900):
        dgam=dn+dp;dr=m.hilb(dgam);VR=B+hc+dr-.5j*dgam;VA=B+hc+dr+.5j*dgam
        dgn=G1@VR@gn+gn1@VA@Ga+G1@(dn+leadn)@Ga;dgp=G1@VR@gp+gp1@VA@Ga+G1@(dp+leadp)@Ga;dgn[~mask]=0;dgp[~mask]=0
        rho=m.dE*dgn.sum(0)/(2*np.pi);nn,pp=m.collide(dgn,dgp);nn[~mask]=0;pp[~mask]=0;hh,_=m.instantaneous(rho,False)
        res=max(np.max(abs(nn-dn)),np.max(abs(pp-dp)),np.max(abs(hh-hc)))
        if res<tol:break
        dn=.65*dn+.35*nn;dp=.65*dp+.35*pp;hc=.65*hc+.35*hh
    dgr=G1@VR@G;dga=Ga1@VA@Ga;dgr[~mask]=0;dga[~mask]=0
    ideal=(gn-gn1)/om;ideal[~mask]=0
    obs=np.trace(B@rho);fac=e*m.ns*(L*1e-9)/(2*epsilon_0);gain=om*e/hbar/(CFG['THz']['nr']*c)*fac*obs.imag/100
    return dict(energy_meV=1000*om,gain_cm=float(gain),chi=[float(obs.real),float(obs.imag)],trace_rho=[float(np.trace(rho).real),float(np.trace(rho).imag)],rho_norm=float(np.linalg.norm(rho)),gauge_rel_gn=float(np.linalg.norm(dgn-ideal)/np.linalg.norm(ideal)),residual=float(res),iterations=it+1,converged=bool(res<tol),spectral_defect=float(np.max(abs(1j*(dgr-dga)-dgn-dgp))))

def run(div,nq=24,span=.54,compact=False):
    m=Model(nq=nq,div=div,span=span,T=150.);st,center,err=stationary(m)
    # 15.75,16.875,18,20.25 meV are common to div=32,64,128.
    rows=[];B=m.B;off=B-np.diag(B.diagonal());pair=np.zeros_like(B)
    for a,b in [(2,1),(6,5)]:pair[a,b]=B[a,b];pair[b,a]=B[b,a]
    for meV in ([16.875] if compact else [15.75,16.875,18.,20.25]):
        s=round(meV/1000/m.dE); assert abs(s*m.dE*1000-meV)<1e-10
        for name,X,lead in [('full',B,(0,0)),('off_diagonal',off,(0,0)),('target_pair',pair,(0,0)),('uniform_fixed_leads',np.eye(m.m),(0,0)),('uniform_covariant',np.eye(m.m),(1,1))]:
            r=response(m,st,s,X,lead);r['drive']=name;rows.append(r)
            print(div,nq,span,meV,name,round(r['gain_cm'],5),r['gauge_rel_gn'],r['converged'],flush=True)
    return dict(div=div,nq=nq,span=span,grid=len(m.en),center=center,neutrality=err,stationary_defect=st['defect'],current_A=st['I_L_A'],current_balance=st['I_balance_A'],energy_balance=st['energy_defect_W'],response=rows)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--div',type=int,default=32);p.add_argument('--nq',type=int,default=24);p.add_argument('--span',type=float,default=.54);p.add_argument('--compact',action='store_true');a=p.parse_args()
    r=run(a.div,a.nq,a.span,a.compact); (D/f'r8_response_{a.div}_{a.nq}_{a.span}.json').write_text(json.dumps(r,indent=2))
