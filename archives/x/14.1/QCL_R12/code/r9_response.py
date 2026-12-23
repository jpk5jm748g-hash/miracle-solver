"""R9: terminal-inclusive optical work and common-origin diagnostics.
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
    obs=np.trace(B@rho)
    flow=[]
    for a,gam,n0 in zip(lead,[m.gl,m.gr],[m.lin,m.rin]):
        dn0=a*(n0-plus(n0))/om
        rr=-.5j*(gam@dgn+dgn@gam)+plus(n0)@dga-dgr@n0+dn0@Ga-G1@dn0;rr[~mask]=0
        flow.append(m.dE*np.trace(rr,axis1=1,axis2=2).sum()/(2*np.pi*om))
    work=obs-np.dot(lead,flow);fac=e*m.ns*(L*1e-9)/(2*epsilon_0);gain=om*e/hbar/(CFG['THz']['nr']*c)*fac*obs.imag/100
    return dict(work_gain_cm=float(om*e/hbar/(CFG['THz']['nr']*c)*fac*work.imag/100),lead_charge=[[float(v.real),float(v.imag)] for v in flow],continuity_abs=float(abs(np.trace(rho)-sum(flow))),lead=list(lead),energy_meV=1000*om,gain_cm=float(gain),chi=[float(obs.real),float(obs.imag)],trace_rho=[float(np.trace(rho).real),float(np.trace(rho).imag)],rho_norm=float(np.linalg.norm(rho)),gauge_rel_gn=float(np.linalg.norm(dgn-ideal)/np.linalg.norm(ideal)),residual=float(res),iterations=it+1,converged=bool(res<tol),spectral_defect=float(np.max(abs(1j*(dgr-dga)-dgn-dgp))))


def run(div,leak,strength,span):
    m=Model(nq=24,div=div,span=span,T=150.);a=np.full(m.m,leak);b=a.copy();a[[2,6]]=strength;b[[1,5]]=strength;m.gl=np.diag(a);m.gr=np.diag(b);seed=None
    def ev(mu):
        nonlocal seed
        set_mu(m,mu);st=m.stat(seed=seed);seed=st['seed'];return np.trace(st['rho']).real-2
    center=brentq(ev,-.1,.30,xtol=2e-11);err=ev(center);st=m.stat(seed=seed);B=m.B
    pos=[float(np.trace(g@B)/np.trace(g)) for g in [m.gl,m.gr]];s=round(.016875/m.dE);assert abs(s*m.dE-.016875)<1e-10
    rows={}
    for name,X,lead in [('fixed',B,(0.,0.)),('shift_fixed',B+.5*m.eye,(.5,.5)),('weighted',B,pos),('shift_weighted',B+.5*m.eye,[x+.5 for x in pos]),('diagonal',np.diag(B.diagonal()),(0.,0.)),('off_diagonal',B-np.diag(B.diagonal()),(0.,0.))]:
        rows[name]=response(m,st,s,X,lead);print(div,leak,strength,name,rows[name]['gain_cm'],rows[name]['work_gain_cm'],rows[name]['continuity_abs'],flush=True)
    result=dict(div=div,span=span,grid=len(m.en),leak_eV=leak,strength_eV=strength,mu=center,neutrality=err,current=st['I_L_A'],current_balance=st['I_balance_A'],stationary=st['defect'],contact_position=pos,Bdiag=B.diagonal().tolist(),rows=rows)
    (D/f'r9_response_{div}_{leak}_{strength}.json').write_text(json.dumps(result,indent=2));return result
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--div',type=int,default=32);p.add_argument('--leak',type=float,default=.0005);p.add_argument('--strength',type=float,default=.002);p.add_argument('--span',type=float,default=.54);a=p.parse_args();run(a.div,a.leak,a.strength,a.span)
