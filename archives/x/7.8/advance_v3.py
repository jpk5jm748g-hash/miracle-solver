"""NFTR V3 reproducible internal numerical checks; no external solver or measured material."""
import json, math, platform, sys
from pathlib import Path
import numpy as np
import scipy
from scipy.constants import Boltzmann as kb, elementary_charge as e, hbar
from scipy.special import roots_legendre, expit
from scipy.integrate import quad
from scipy.optimize import brentq
import mpmath as mp
from advance import coefficients, C, beta, s, a, w0, gam, Th, Tc
P=Path(__file__).resolve().parent

def lattice(nk,nw):
    # Gauss-Legendre in each quadrant coordinate; exact periodic symmetry only in the infinite alias sum.
    x,wx=roots_legendre(nk); k=(x+1)*np.pi/2; wx=wx/2
    X,Y=np.meshgrid(k,k,indexing='ij'); A=np.ones_like(X); g=np.zeros_like(X)
    for i in range(-3,4):
        for j in range(-3,4):
            r=np.hypot(X+2*np.pi*i,Y+2*np.pi*j)
            z=-np.expm1(-beta*r); f=np.exp(-s*s*r*r)*z/r
            A+=C*f; g+=C*.5*f*z*np.exp(-(5e-9/a-beta)*r)
    wk=np.outer(wx,wx).ravel(); A=A.ravel(); g=g.ravel()
    nodes,weights=roots_legendre(nw); lo=float(np.sqrt(np.min(A-g))); hi=float(np.sqrt(np.max(A+g)))
    edges=sorted(set([0.,max(0.,lo-.15),lo-.04,lo,hi,hi+.04,hi+.15,2.,4.,12.]))
    q=0.; clnum=0.
    for l,r in zip(edges[:-1],edges[1:]):
        for x,w in zip((r+l)/2+(r-l)/2*nodes,(r-l)/2*weights):
            t=4*gam**2*x*x*g*g/(((A-g-x*x)**2+(gam*x)**2)*((A+g-x*x)**2+(gam*x)**2))
            E=hbar*w0*x; ratio=E*(1/np.expm1(E/(kb*Th))-1/np.expm1(E/(kb*Tc)))/(kb*(Th-Tc))
            q+=w*np.dot(wk,t)*ratio; clnum+=w*np.dot(wk,t)
    scale=kb*(Th-Tc)*w0/a**2
    cl=scale*np.dot(wk,gam*g*g/(2*(g*g+gam*gam*A)))
    return {'nk':nk,'nw_per_interval':nw,'quantum_W_m2':q*scale/(2*np.pi),'classical_W_m2':cl,'classical_quadrature_rel_error':abs(clnum*scale/(2*np.pi)-cl)/cl}

def recovery(n,Tin=400.,T0=300.,Ch=1000.):
    r=brentq(lambda r: math.log(Tin*r*r/T0)-n*(1-r),math.sqrt(T0/Tin),1.,xtol=1e-15)
    To=T0/r**2; heat=Ch*(Tin-To); power=Ch*((Tin-To)-T0/r*math.log(Tin/To)); ex=Ch*((Tin-To)-T0*math.log(Tin/To)); exall=Ch*((Tin-T0)-T0*math.log(Tin/T0))
    return {'NTU':n,'r':r,'Tout_K':To,'heat_W':heat,'power_W':power,'eta':power/heat,'exergy_eff_removed':power/ex,'exergy_eff_inlet':power/exall}

def certify_recovery(row):
    # Exact decimal root bracket, sign checks via interval arithmetic, interval evaluation.
    iv=mp.iv; iv.dps=40
    I=lambda x:iv.mpf(str(x))
    center=round(row['r'],12); lo=f'{center-2e-12:.12f}'; hi=f'{center+2e-12:.12f}'
    f=lambda r:iv.ln(I(400)*r*r/I(300))-I(row['NTU'])*(1-r)
    assert f(I(lo)).b<0 and f(I(hi)).a>0
    r=iv.mpf([lo,hi]); To=I(300)/(r*r); W=I(1000)*(I(400)-To-I(300)/r*iv.ln(I(400)/To))
    return {'r_bracket':[lo,hi],'power_interval_W':str(W)}

def collision():
    Eh=.32; h=1000.; c=300.; theta=kb*c/e; ph=expit(-Eh/(kb*h/e));
    pc=lambda W:expit(-(Eh-W)/theta)
    F=lambda W:ph-pc(W)-W*pc(W)*(1-pc(W))/theta
    W=brentq(F,0,Eh*(1-c/h),xtol=1e-15)
    iv=mp.iv; iv.dps=40; I=lambda x:iv.mpf(str(x)); kb_ev=I('1.380649e-23')/I('1.602176634e-19')
    phiv=1/(1+iv.exp(I('.32')/(kb_ev*I(1000))))
    def f(v):
        p=1/(1+iv.exp((I('.32')-v)/(kb_ev*I(300))))
        return phiv-p-v*p*(1-p)/(kb_ev*I(300))
    lo=f'{W-1e-9:.10f}'; hi=f'{W+1e-9:.10f}'; assert f(I(lo)).a>0 and f(I(hi)).b<0
    # Exact arbitrary-angle resonant interaction in a finite two-qubit Hilbert space.
    p=np.array([(1-ph)*(1-pc(W)),(1-ph)*pc(W),ph*(1-pc(W)),ph*pc(W)])
    H=np.diag([0,Eh-W,Eh,2*Eh-W]); theta_swap=.91; U=np.eye(4,dtype=complex); U[1,1]=U[2,2]=np.cos(theta_swap); U[1,2]=U[2,1]=-1j*np.sin(theta_swap)
    rho=U@np.diag(p)@U.conj().T; Wdirect=np.trace(H@(np.diag(p)-rho)).real
    delta=np.sin(theta_swap)**2*(ph-pc(W)); assert abs(Wdirect-W*delta)<1e-15
    return {'optimal_work_quantum_eV':W,'root_bracket_eV':[lo,hi],'full_swap_work_eV_per_cycle':W*(ph-pc(W)), 'eta':W/Eh,'exergy_eff':W/Eh/(1-c/h),'partial_swap_work_eV':Wdirect,'energy_residual_eV':abs(Wdirect-W*delta)}

def matching():
    # dimensionless x = hbar omega/(k_B Th), Th/Tc = 4/3
    def w(x):
        if x==0:return .25
        if x>700:return 0.
        return x*(math.exp(-x)/(-math.expm1(-x))-math.exp(-4*x/3)/(-math.expm1(-4*x/3)))
    a0,b0=.25,.75; budget=math.pi*(b0-a0)
    def cutoff(l):return brentq(lambda x:w(x)-l,0,100)
    def cost(l):
        xc=cutoff(l); return quad(lambda x:math.log(w(x)/l),0,xc,epsabs=1e-11)[0]
    lam=brentq(lambda l:cost(l)-budget,1e-7,.25-1e-12,xtol=1e-14); xc=cutoff(lam)
    opt=quad(lambda x:w(x)-lam,0,xc,epsabs=1e-11)[0]
    ref=quad(lambda x:w(x)*(b0*b0-a0*a0)/(x*x+b0*b0),0,100,epsabs=1e-11)[0]
    logint=quad(lambda x:math.log1p((b0*b0-a0*a0)/(x*x+a0*a0)),0,np.inf,epsabs=1e-11)[0]
    assert abs(logint-budget)<1e-9 and ref<=opt
    return {'budget_dimensionless':budget,'budget_integral':logint,'lambda':lam,'cutoff':xc,'weighted_optimum_relaxation':opt,'weighted_realizable_one_pole':ref,'full_channel_weight_integral':math.pi**2/6*(1-.75**2)}

if __name__=='__main__':
    out={'environment':{'python':sys.version,'platform':platform.platform(),'numpy':np.__version__,'scipy':scipy.__version__,'mpmath':mp.__version__},'scope':'analytic-model numerical regressions; intervals assume correct mpmath.iv; no external solver, no experimental inputs'}
    out['recovery']=[recovery(n) for n in [.1,1.,5.,20.]]
    out['recovery_certificates']=[certify_recovery(r) for r in out['recovery']]
    out['collision']=collision(); out['matching']=matching(); out['lattice_5nm']=[lattice(n,m) for n,m in [(24,64),(48,96),(96,128),(144,192)]]
    (P/'v3_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
