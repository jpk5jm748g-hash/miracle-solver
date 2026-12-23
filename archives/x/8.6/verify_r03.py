"""R03 independent floating-point checks (analytic proofs in manuscript)."""
import json, platform, math
import numpy as np
import scipy
from scipy.integrate import quad, solve_ivp
from scipy.linalg import expm, sqrtm, eigvalsh
from scipy.special import jvp, yvp
from scipy.optimize import brentq
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE=Path(__file__).resolve().parent

def slab(eps, lam=0., L=1.):
    q=np.sqrt(complex(eps-lam)); r=1j if lam==0 else -np.sqrt(lam-1)
    p=np.exp(1j*q*L)
    A,B=np.linalg.solve(np.array([[1,p],[(1j*q-r)*p,-1j*q-r]]),np.array([1/q**2,-r/q**2]))
    e=lambda z: -1/q**2+A*np.exp(1j*q*z)+B*np.exp(1j*q*(L-z))
    total=quad(lambda z:e(z).imag,0,L,epsabs=2e-13)[0]
    absorption=eps.imag*quad(lambda z:abs(e(z))**2,0,L,epsabs=2e-13)[0]
    port=abs(e(L))**2 if lam==0 else 0.
    assert abs(total-absorption-port)<2e-13
    assert abs(1j*q*(A*p-B)-r*e(L))<1e-12
    return dict(total=total,absorption=absorption,port=port,beta=port/total,ledger_error=abs(total-absorption-port))

def epsilon(nu):return 1+0.64/(1.56-1j*nu)

def root_neumann(m,a=.25,b=.5):
    # lambda brackets from analytic min-max. This is a floating root, not an interval certificate.
    lo=m/b;hi=m*math.sqrt(2*math.log(b/a)/(b*b-a*a))
    fun=lambda q:jvp(m,q*a)*yvp(m,q*b)-yvp(m,q*a)*jvp(m,q*b)
    x=np.linspace(lo,hi*(1+1e-10),2001)
    for l,r in zip(x[:-1],x[1:]):
        if fun(l)*fun(r)<=0:return brentq(fun,l,r,xtol=1e-13)**2
    raise RuntimeError('Neumann root not found')

def best_swap(d0,d1,g):
    mu=(d0+d1)/4;v2=g*g-(d0-d1)**2/16
    if mu==0:t=math.pi/(2*g)
    elif abs(v2)<1e-14:t=1/mu
    elif v2>0:
        v=math.sqrt(v2);t=math.atan(v/mu)/v
    else:
        v=math.sqrt(-v2);t=math.atanh(v/mu)/v
    B=-np.diag([d0,d1])/2-1j*g*np.array([[0.,1.],[1.,0.]])
    x=expm(B*t)[:,0];p=abs(x[1])**2
    assert abs(math.atan2(abs(x[1]),abs(x[0]))-math.atan2(2*g,d1))<2e-10
    return p,t

def optimality_checks():
    rows=[];rng=np.random.default_rng(20261201)
    for d0,d1,g in [(0,0,1),(1,0,1),(1,2,1),(0.1,20,1),(20,.1,1),(4,0,1),(2,2,1),(2,6,1)]:
        opt,t=best_swap(d0,d1,g);rev,tr=best_swap(d1,d0,g)
        assert abs(opt-rev)<1e-13
        # independent integrate constant pulse at optimum; sample arbitrary bounded complex controls
        B=lambda h,det: -np.diag([d0,d1])/2-1j*np.array([[det,h],[h.conjugate(),-det]])
        y=solve_ivp(lambda s,x:B(g,0)@x,(0,t),np.array([1.+0j,0j]),rtol=1e-11,atol=1e-13).y[:,-1]
        err=abs(abs(y[1])**2-opt);assert err<1e-10
        peak=0.
        for _ in range(80):
            x=np.array([1.+0j,0j]);dt=t*rng.uniform(.01,.4)
            for _ in range(10):
                h=g*rng.random()*np.exp(1j*rng.uniform(0,2*np.pi));det=rng.uniform(-2*g,2*g)
                x=expm(B(h,det)*dt)@x;peak=max(peak,abs(x[1])**2)
        assert peak<=opt+1e-12
        rows.append(dict(d0=d0,d1=d1,g=g,opt=opt,t=t,reverse_opt=rev,ode_error=err,largest_sampled_control=peak))
    return rows

def gramian_check():
    # independent midpoint temporal discretization of complete write/store/read map
    C=np.array([[.6,.2j]]);loss=np.diag([.4,.1]);H=np.array([[.1,.3],[.3,.7]])
    B=-1j*H-(C.conj().T@C+loss)/2
    S=expm(B*1.5);T=3.;n=600;dt=T/n
    U=[expm(B*((j+.5)*dt)) for j in range(n)]
    W=np.concatenate([u@C.conj().T*np.sqrt(dt) for u in U],axis=1)
    O=np.concatenate([C@u*np.sqrt(dt) for u in U],axis=0)
    Gw=W@W.conj().T;Gr=O.conj().T@O
    w,V=np.linalg.eigh(Gw);Groot=(V*np.sqrt(np.maximum(w,0)))@V.conj().T
    eta=eigvalsh(Groot@S.conj().T@Gr@S@Groot)[-1]
    # temporal map has rank <=2; directly test its optimal input with smaller SVD of 2 x n product
    Q,R=np.linalg.qr(O@S);s=np.linalg.svd(R@W,compute_uv=False)[0]**2
    assert abs(eta-s)<1e-13
    return dict(eta=float(eta),svd_error=float(abs(eta-s)),temporal_midpoints=n)

if __name__=='__main__':
    nu_values=[.0002,.002,.02,.2];slabs=[]
    for nu in nu_values:
        e=epsilon(nu);b=slab(e)
        slabs.append(dict(nu=nu,eps_real=e.real,eps_imag=e.imag,**b))
    cert=json.loads((HERE/'r03_slab_intervals.json').read_text())
    assert all(abs(row['beta']-float(c['beta'][0]))<1e-12 for row,c in zip(slabs,cert))
    ep=epsilon(.02);b=slab(ep);dark=[]
    for m in (1,2,4,8):
        lam=root_neumann(m);r=slab(ep,lam=lam)
        upper=ep.imag/((m/.5)**2-ep.real)**2/b['total'];ratio=r['total']/b['total']
        assert ratio>0 and ratio<=upper
        dark.append(dict(m=m,transverse_eigenvalue=lam,rate_ratio=ratio,rigorous_rate_upper=upper,ledger_error=r['ledger_error']))
    d=dark[2]['rate_ratio'];du=dark[2]['rigorous_rate_upper'];g=1000.;Tw=Tr=16.;Ts=100.
    eta_wr=b['beta']*(1-math.exp(-Tw));p,t=best_swap(1.,d,g)
    eta=eta_wr**2*p*p*math.exp(-d*Ts)
    # exact full-swap bound, no mode filtering: angle crosses pi/2 at bounded time.
    delta_bound=.25;bound=eta_wr**2*math.exp(-math.pi/(g-delta_bound)-du*Ts)
    assert eta>=bound and bound>.99
    # explicit full swap times forward and reverse, using first zero of source amplitude.
    def full_swap(d0,d1):
        mu=(d0+d1)/4;delta=(d0-d1)/4;v=math.sqrt(g*g-delta*delta)
        t=math.atan2(v,delta)/v # cos(vt) - delta/v sin(vt)=0
        x=expm((-np.diag([d0,d1])/2-1j*g*np.array([[0.,1.],[1.,0.]]))*t)[:,0]
        assert abs(x[0])<1e-12
        return abs(x[1])**2,t
    pp,tt=full_swap(1.,d);pr,tr=full_swap(d,1.)
    eta_full=eta_wr**2*pp*pr*math.exp(-d*Ts);assert eta_full>=bound
    result=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),slabs=slabs,dark_te=dark,control=optimality_checks(),gramian=gramian_check(),cycle=dict(bright_branch=b['beta'],dark_rate=d,dark_rate_upper=du,g=g,write_window=Tw,read_window=Tr,storage=Ts,write_or_read=eta_wr,optimal_filtered_swap=p,swap_time=t,filtered_cycle=eta,full_swap_forward_time=tt,full_swap_reverse_time=tr,unfiltered_full_swap_cycle=eta_full,analytic_lower_bound=bound))
    (HERE/'r03_verification.json').write_text(json.dumps(result,indent=2)+'\n')
    fig,ax=plt.subplots(figsize=(6.2,3.6));ax.loglog(nu_values,[1-x['beta'] for x in slabs],'o-',label='Exact TEM slab');ax.set_xlabel(r'Lorentz damping $\nu/\omega_0$');ax.set_ylabel('Absorbed fraction');ax.grid(True,which='both',alpha=.25);ax.legend();fig.tight_layout();fig.savefig(HERE/'r03_absorption.pdf');plt.close(fig)
    fig,ax=plt.subplots(figsize=(6.2,3.6));ax.semilogy([x['m'] for x in dark],[x['rate_ratio'] for x in dark],'o-',label='TE scalar solution (numerical)');ax.semilogy([x['m'] for x in dark],[x['rigorous_rate_upper'] for x in dark],'s--',label='Analytic upper bound');ax.set_xlabel('Angular index m');ax.set_ylabel('Dark absorption / bright total rate');ax.grid(True,which='both',alpha=.25);ax.legend();fig.tight_layout();fig.savefig(HERE/'r03_te.pdf');plt.close(fig)
    print(json.dumps(result,indent=2))
