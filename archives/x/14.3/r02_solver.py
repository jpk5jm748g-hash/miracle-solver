"""Optical refrigeration R02: Gaussian projected traveling mode; synthetic inputs.
Run python r02_solver.py. Requires NumPy, SciPy, Matplotlib.
"""
import json, math, platform, sys
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import solve_ivp, solve_bvp, quad
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from solver import k,E0,d,Ep,Ef,q,e,eta,a0,b,L,m,Pin,sigma,A,eps,G,Th,load,C,heat
ell=.005; area=25e-6; kap=5.; qe=1.602176634e-19; xs=1e-24; tau=1e-3; beam=25e-6
g=eta*Ef/Ep-1
# Optional synthetic models of differential saturation and low-T background.
variants={'R01_background':(math.inf,1.),'differential':(.1,1.),'differential_T':(.1,.25),'adverse':(10.,1.)}
def pars(T,variant='R01_background'):
    ratio,floor=variants[variant]; p=1/(1+np.exp(np.clip(d/(k*T),-700,700)))
    sr=beam*Ep*qe/(xs*tau*(1+p)); bb=b*(floor+(1-floor)*(T/300.)**2)
    return a0*p,sr,bb,ratio*sr

def rates(P,T,variant):
    ar,sr,bb,sb=pars(T,variant); P=np.maximum(P,0.)
    hr=L*ar*sr*np.log1p(P/sr)
    hb=L*bb*P if np.all(np.isinf(sb)) else L*bb*sb*np.log1p(P/sb)
    return hr,hb

def pass_(P,T,v,rtol=2e-10):
    if P==0:return 0.,0.,0.
    def rhs(x,y):
        r,bg=rates(y[0],T,v); return [-r-bg,r,bg]
    y=solve_ivp(rhs,(0,1),[P,0.,0.],rtol=rtol,atol=rtol*.01).y[:,-1]
    return tuple(y)
def demand(P,T,v):return P-(1-m)*pass_(P,T,v)[0]
def critical(T,v):return brentq(lambda P:demand(P,T,v)-Pin,0.,Pin/m,xtol=1e-9)
def Q(P,T,v):
    _,r,bg=pass_(P,T,v);return g*r-bg

def opt(T,v):
    cap=critical(T,v)
    def deriv_n(P):
        pl=pass_(P,T,v)[0];r,bg=rates(P,T,v);rl,bl=rates(pl,T,v)
        return g*(r-rl)-(bg-bl)
    # c'(0) exact; for Sb>Sr only interior maximum possible.
    ar,sr,bb,sb=pars(T,v); candidates=[0.,cap]
    if sb>sr and g*ar>bb and deriv_n(cap)<0:
        candidates.append(brentq(deriv_n,cap*1e-10,cap,xtol=1e-8))
    p=max(candidates,key=lambda P:Q(P,T,v))
    pl,r,bg=pass_(p,T,v); return p, g*r-bg,p-(1-m)*pl,r,bg,pl

def net(T,v):return opt(T,v)[1]-heat(T)
def root(v):return brentq(lambda T:net(T,v),45,300,xtol=1e-8)
def bvp(v,Tg, tol=1e-8, fixed=None):
    p0=critical(Tg,v) if fixed is None else fixed
    def rhs(x,y):
        P,T,J=y[0]*1000,y[1],y[2]/1000; r,bg=rates(P,T,v); cool=g*r-bg
        H=load+eps*sigma*A*(Th**4-T**4)
        return np.vstack(((-r-bg)/1000,-ell/(kap*area)*J,1000*(H-cool)))
    def bc(ya,yb):return [ya[0]-(1-m)*yb[0]-Pin/1000 if fixed is None else ya[0]-fixed/1000,ya[2]-1000*G/2*(Th-ya[1]),yb[2]+1000*G/2*(Th-yb[1])]
    x=np.linspace(0,1,61); pl=pass_(p0,Tg,v)[0]
    y=np.array([np.linspace(p0,pl,len(x))/1000,np.full_like(x,Tg),1000*np.linspace(G/2*(Th-Tg),-G/2*(Th-Tg),len(x))])
    sol=solve_bvp(rhs,bc,x,y,tol=tol,max_nodes=10000); assert sol.success,sol.message
    P,T,J=sol.sol(x); P=P*1000; r,bg=rates(P,T,v)
    R=quad(lambda z:float(rates(sol.sol(z)[0]*1000,sol.sol(z)[1],v)[0]),0,1,epsabs=1e-10)[0]
    B=quad(lambda z:float(rates(sol.sol(z)[0]*1000,sol.sol(z)[1],v)[1]),0,1,epsabs=1e-10)[0]
    H=quad(lambda z:load+eps*sigma*A*(Th**4-sol.sol(z)[1]**4),0,1,epsabs=1e-10)[0]+G/2*(2*Th-T[0]-T[-1])
    xfine=np.linspace(0,1,1001); pf,tf,jf=sol.sol(xfine)
    return dict(Tmean=float(quad(lambda z:sol.sol(z)[1],0,1)[0]),Tmin=float(min(tf)),Tmax=float(max(tf)),P0=float(P[0]),Pexit=float(P[-1]),round_trip_loss=float((P[0]-(1-m)*P[-1])/P[0]),input_W=float(P[0]-(1-m)*P[-1]),res_energy_W=float(abs(g*R-B-H)),res_pump_W=float(abs(P[0]-P[-1]-R-B)),max_collocation_rms=float(max(sol.rms_residuals)),nodes=len(sol.x),cool_W=float(g*R-B),heat_W=float(H)),sol

def main():
    results={'environment':dict(python=sys.version,platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__), 'inputs':dict(g=g,beam_m2=beam,ell_m=ell,area_m2=area,kappa=kap,sigma_m2=xs,tau_s=tau,Pin_W=Pin,variants={v:[str(x) for x in p] for v,p in variants.items()}), 'variants':{}}
    for v in variants:
        tr=root(v); best=opt(100,v); cap=critical(100,v)
        print(v,tr,best,cap,flush=True)
        r,s=bvp(v,tr,1e-6); rr,ss=bvp(v,tr,1e-8)
        # Cross-check derivative theorem and global optimum against a grid at 100 K.
        grid=np.linspace(0,cap,101); max_grid=max(Q(x,100,v) for x in grid)
        assert best[1]+1e-8>=max_grid
        assert rr['res_energy_W']<1e-8 and rr['res_pump_W']<1e-8
        assert abs(rr['Tmean']-r['Tmean'])<1e-5
        pdesign=opt(tr,v)[0]; design,ds=bvp(v,tr,1e-8,fixed=pdesign)
        if design["input_W"]>Pin+1e-6:design=rr
        print("design",design,flush=True)
        time=quad(lambda T:C(T)/net(T,v),100,300,epsabs=1e-5,epsrel=1e-7)[0] if tr<100 else None
        # Same-boundary 100 K electrical power for a 1-mW useful load (minimum input branch).
        need=heat(100); low=brentq(lambda p:Q(p,100,v)-need,0,best[0]) if best[1]>need else None
        el=(demand(low,100,v)/.4+5) if low is not None else None
        results['variants'][v]=dict(Tisothermal_K=tr,at100=dict(P0_W=best[0],max_cool_W=best[1],input_required_W=best[2],active_W=best[3],background_W=best[4],Pexit_W=best[5],critical_P0_W=cap,grid_max_W=max_grid),bvp_coarse=r,bvp_fine=rr,bvp_design=design,delta_mean_K=abs(rr['Tmean']-r['Tmean']),cool_time_to100_s=time,input_for_1mW_W=demand(low,100,v) if low is not None else None,wall_COP_1mW=.001/el if el else None)
        print(rr,flush=True)
    Path('r02_results.json').write_text(json.dumps(results,indent=2)+'\n')
    fig,ax=plt.subplots(figsize=(6.5,4.0)); Ts=np.linspace(50,150,71)
    for v in variants:ax.plot(Ts,[1000*net(T,v) for T in Ts],label=v.replace('_',' '))
    ax.axhline(0,color='black',lw=.8);ax.set(xlabel='Isothermal crystal temperature (K)',ylabel='Maximum net cooling (mW)');ax.legend(fontsize=8);ax.grid(alpha=.25);fig.tight_layout();fig.savefig('r02_net.pdf');plt.close(fig)
    fig,ax=plt.subplots(figsize=(6.5,4));
    for v in variants:
        r,sol=bvp(v,results['variants'][v]['Tisothermal_K']); x=np.linspace(0,1,201); y=sol.sol(x)[1]; ax.plot(x*ell*1000,(y-y.mean())*1000,label=v.replace('_',' '))
    ax.set(xlabel='Axial position (mm)',ylabel='Temperature minus spatial mean (mK)');ax.legend(fontsize=8);ax.grid(alpha=.25);fig.tight_layout();fig.savefig('r02_thermal.pdf');plt.close(fig)
if __name__=='__main__':main()
