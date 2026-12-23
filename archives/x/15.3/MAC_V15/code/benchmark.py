#!/usr/bin/env python3
"""Reduced radical-pair kinetics and two-site Langevin MD. Synthetic parameters only."""
from pathlib import Path
import json, csv
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.special import ndtr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'results'; FIG=ROOT/'figures'
OUT.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
# units: microseconds, B/20 mT, acoustic pressure perturbation/10 MPa
# state = [rho_SS,rho_TT,Re rho_ST,Im rho_ST,Y_S,Y_T,Y_E]
K0S,K0T,KE,GAMMA=1.,.7,.03,.15
TEND=4.; FREQ=1.

def generator(b,p,ke=KE):
    ks=K0S*np.exp(.2*p); kt=K0T*np.exp(-.12*p)
    omega=1.2-1.5*b; delta=.8+.6*p; d=(ks+kt)/2+ke+GAMMA
    M=np.zeros((7,7))
    M[0,[0,3]]=[-ks-ke,-omega]; M[1,[1,3]]=[-kt-ke,omega]
    M[2,[2,3]]=[-d,delta]; M[3,[0,1,2,3]]=[omega/2,-omega/2,-delta,-d]
    M[4,0]=ks; M[5,1]=kt; M[6,[0,1]]=ke
    return M
Y0=np.array([1.,0.,0.,0.,0.,0.,0.])

def solve(b,a,phase,rtol=1e-9,atol=1e-11,t_eval=None,ke=KE):
    return solve_ivp(lambda t,y:generator(b,a*np.cos(2*np.pi*FREQ*t+phase),ke)@y,
                     (0,TEND),Y0,method='DOP853',rtol=rtol,atol=atol,t_eval=t_eval)

def metrics(y):
    s,t,x,z,P,Q,E=y; c=P+Q
    return dict(Y=float(P),Q=float(Q),escape=float(E),remaining=float(s+t),
                selectivity=float(P/c) if c>0 else None,
                ledger_error=float(abs(s+t+P+Q+E-1)),
                min_eig=float((s+t-np.sqrt((s-t)**2+4*(x*x+z*z)))/2))

def midpoint(b,a,phase,n):
    y=Y0.copy(); h=TEND/n
    for i in range(n):
        p=a*np.cos(2*np.pi*FREQ*(i+.5)*h+phase)
        y=expm(h*generator(b,p))@y
    return y

def md(p,seed=20261124,dt=.025,n=6000,walkers=1024):
    # 1D relative displacement q of two sites, U/kBT=2q^2-pq; reduced mass=1.
    # exact OU thermostat and force-consistent BAOAB; dimensionless MD time.
    rng=np.random.default_rng(seed); q=rng.normal(p/4,.5,walkers); v=rng.normal(0,1,walkers)
    c=np.exp(-dt*2); noise=np.sqrt(1-c*c)
    accum=np.zeros(4); block=[]; nblocks=0
    for j in range(n):
        v+=.5*dt*(-4*q+p); q+=.5*dt*v
        v=c*v+noise*rng.normal(size=walkers)
        q+=.5*dt*v; v+=.5*dt*(-4*q+p)
        if j>=n//3 and j%10==0:
            accum+=np.array([q.mean(),(q*q).mean(),np.exp(.8*q-.08).mean(),np.exp(-.48*q-.0288).mean()]); nblocks+=1
    m,m2,ks,kt=accum/nblocks
    # independent endpoint walkers: diagnostic uncertainty for q mean only
    return dict(p=p,dt=dt,walkers=walkers,mean=float(m),variance=float(m2-m*m),
                rateS_factor=float(ks),rateT_factor=float(kt),target_mean=p/4,
                target_variance=.25,target_rateS=float(np.exp(.2*p)),target_rateT=float(np.exp(-.12*p)),
                endpoint_mean_se=float(q.std(ddof=1)/np.sqrt(walkers)))

def main():
    grid=[]
    # theorem reduces B search to cancellation b*=0.8 for every pressure protocol.
    for a in np.linspace(0,1,11):
        for phi in np.linspace(0,2*np.pi,24,endpoint=False):
            y=solve(.8,float(a),float(phi),rtol=2e-8,atol=2e-10).y[:,-1]
            grid.append((float(a),float(phi),float(y[4])))
    best=max(grid,key=lambda z:z[2]); a,phi,_=best
    cases={}
    for name,b,aa,pp in [('baseline',0,0,0),('magnetic',.8,0,0),('acoustic',0,a,phi),('combined',.8,a,phi),('off_cancellation',.4,a,phi)]:
        sol=solve(b,aa,pp,rtol=2e-12,atol=2e-14,t_eval=np.linspace(0,TEND,401))
        cases[name]=dict(b=b,a=aa,phase=pp,**metrics(sol.y[:,-1]),trajectory_min_eig=min(metrics(y)['min_eig'] for y in sol.y.T))
    interaction=cases['combined']['Y']-cases['magnetic']['Y']-cases['acoustic']['Y']+cases['baseline']['Y']
    ref=solve(.8,a,phi,rtol=2e-12,atol=2e-14).y[:,-1]
    conv=[dict(steps=n,max_abs_error=float(np.max(np.abs(midpoint(.8,a,phi,n)-ref)))) for n in [100,200,400,800]]
    mdrows=[md(p,dt=dt) for p in [-1.,0.,1.] for dt in [.05,.025]]
    # exact pressure-envelope bound over |p|<=1; constant pressure is not a zero-mean acoustic wave.
    k=np.exp(.2); envelope=k/(k+KE)*(-np.expm1(-(k+KE)*TEND))
    # analytic constant-control comparison and zero-escape finite-time check
    exact=1/(1+KE)*(-np.expm1(-(1+KE)*TEND))
    zero=metrics(solve(.8,0,0,ke=0).y[:,-1])
    assert abs(cases['magnetic']['Y']-exact)<1e-10
    assert max(x['ledger_error'] for x in cases.values())<1e-10
    assert min(x['trajectory_min_eig'] for x in cases.values())>-1e-10
    assert cases['combined']['Y']<=envelope+1e-10 and cases['combined']['Q']<1e-12
    assert max(abs(x['rateS_factor']-x['target_rateS']) for x in mdrows)<.015
    assert max(abs(x['rateT_factor']-x['target_rateT']) for x in mdrows)<.015
    assert conv[-1]['max_abs_error']<conv[0]['max_abs_error']
    res=dict(cases=cases,grid_best=dict(a=a,phase=phi,Y=best[2],size=len(grid)),interaction=interaction,
             pressure_envelope_bound=float(envelope),constant_analytic=float(exact),zero_escape_finite_time=zero,
             midpoint_convergence=conv,md=mdrows,tests='PASS',notes='Synthetic dimensionless benchmark; no chemical-specific fit or experimental data.')
    (OUT/'summary.json').write_text(json.dumps(res,indent=2)+'\n')
    with (OUT/'acoustic_grid.csv').open('w') as f:
        w=csv.writer(f); w.writerow(['amplitude','phase_rad','desired_yield']); w.writerows(grid)
    with (OUT/'md.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=mdrows[0].keys()); w.writeheader(); w.writerows(mdrows)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':150})
    fig,ax=plt.subplots(figsize=(6.4,3.3))
    for name,b,aa,pp in [('Neither',0,0,0),('Magnetic',.8,0,0),('Acoustic',0,a,phi),('Combined',.8,a,phi)]:
        sol=solve(b,aa,pp,t_eval=np.linspace(0,TEND,201)); ax.plot(sol.t,sol.y[4],label=name)
    ax.set(xlabel='Time (microseconds)',ylabel='Desired product fraction',ylim=(0,1.01)); ax.legend(loc='lower right',frameon=False,ncol=2); ax.grid(alpha=.2); fig.tight_layout(); fig.savefig(FIG/'yield.pdf'); plt.close(fig)
    fig,ax=plt.subplots(figsize=(6.4,3.3)); g=np.array(grid).reshape(11,24,3)
    im=ax.pcolormesh(g[0,:,1],g[:,0,0],g[:,:,2],shading='nearest'); fig.colorbar(im,ax=ax,label='Desired product fraction'); ax.plot(phi,a,'wx',ms=8,mew=2); ax.set(xlabel='Acoustic phase (rad)',ylabel='Normalized amplitude'); fig.tight_layout(); fig.savefig(FIG/'grid.pdf'); plt.close(fig)
    fig,ax=plt.subplots(figsize=(6.4,3.3)); x=np.linspace(-1,1,100); ax.plot(x,np.exp(.2*x),label='S: Gaussian integral'); ax.plot(x,np.exp(-.12*x),label='T: Gaussian integral');
    r=[r for r in mdrows if r['dt']==.025]; ax.scatter([i['p'] for i in r],[i['rateS_factor'] for i in r],marker='o',label='S: MD'); ax.scatter([i['p'] for i in r],[i['rateT_factor'] for i in r],marker='x',label='T: MD'); ax.set(xlabel='Normalized pressure perturbation',ylabel='Rate multiplier'); ax.legend(frameon=False,ncol=2,fontsize=8); ax.grid(alpha=.2); fig.tight_layout(); fig.savefig(FIG/'md.pdf'); plt.close(fig)
    print(json.dumps({k:v for k,v in res.items() if k!='md'},indent=2))
if __name__=='__main__': main()
