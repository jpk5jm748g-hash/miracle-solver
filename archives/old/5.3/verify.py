"""Numerical illustrations, not interval-certified. i psi_t=-Delta psi+(|psi|^2-1)psi."""
import numpy as np
from scipy.integrate import solve_bvp, simpson
from scipy.optimize import root
from pathlib import Path
import json,csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent

def core(R):
    x=np.geomspace(1e-5,R,1200)
    def fun(x,y): return np.vstack((y[1],-3*y[1]/x-(1-x*x*y[0]**2)*y[0]))
    def bc(a,b): return np.array([a[1]+x[0]*a[0]/4,b[0]-1/R])
    guess=1/np.sqrt(x*x+3)
    sol=solve_bvp(fun,bc,x,np.vstack((guess,-x*guess**3)),tol=1e-9,max_nodes=40000)
    if not sol.success: raise RuntimeError(sol.message)
    r=np.geomspace(x[0],R,20000); h,hp=sol.sol(r); f=r*h; fp=h+r*hp
    integ=simpson((fp*fp+(f/r)**2+.5*(f*f-1)**2)*r,x=r)
    return dict(R=R,slope=float(sol.sol(x[0])[0]),energy=float(integ),offset=float(integ-np.log(R)),max_rms=float(sol.rms_residuals.max())),r,f

def init(N):
    x=np.arange(N)*2*np.pi/N; k=np.fft.fftfreq(N,1/N)
    X,Y,Z=np.meshgrid(x,x,x,indexing='ij',sparse=True)
    K2=k[:,None,None]**2+k[None,:,None]**2+k[None,None,:]**2
    return np.sin(Z)+.35*(2-np.cos(X)-np.cos(Y))+1j*(np.cos(Y)-np.cos(X)),k,K2

def ledger(psi,K2,sigma=.3):
    n=psi.size; q=abs(psi)**2-1
    p=np.fft.fftn(psi)/n; Q=np.fft.fftn(q)/n
    A=np.fft.ifftn(K2*np.fft.fftn(psi)); B=q*psi
    qdot=2*np.imag(np.conj(psi)*A)
    Bh=np.fft.fftn(B)/n; Qdh=np.fft.fftn(qdot)/n
    T=2*np.imag(np.conj(p)*K2*Bh); U=np.real(np.conj(Q)*Qdh)
    ek=K2*abs(p)**2; eu=.5*abs(Q)**2; W=np.exp(-sigma*sigma*K2)
    return dict(mass=float(np.mean(abs(psi)**2)),energy=float((ek+eu).sum()),kinetic=float(ek.sum()),interaction=float(eu.sum()),d_kinetic=float(T.sum()),d_interaction=float(U.sum()),d_total=float((T+U).sum()),filtered=float((W*(ek+eu)).sum()),flux=float(-(W*(T+U)).sum()),edge_fraction=float((ek+eu)[K2>=(psi.shape[0]/3)**2].sum()/(ek+eu).sum()))

def advance(p,K2,t,dtmax):
    n=max(1,int(np.ceil(abs(t)/dtmax))); dt=t/n; e=np.exp(-1j*dt*K2)
    for _ in range(n):
        p=p*np.exp(-.5j*dt*(abs(p)**2-1)); p=np.fft.ifftn(e*np.fft.fftn(p)); p=p*np.exp(-.5j*dt*(abs(p)**2-1))
    return p

def distance(p,k,t):
    N=len(k); h=np.fft.fftn(p)/N**3; H=h.sum(axis=0 if t>0 else 1)
    def F(a):
        s,z=a; val=np.exp(1j*k*s)@H@np.exp(1j*k*z); return [val.real,val.imag]
    sol=root(F,[np.sqrt(1.4*abs(t)),-.35*.7*abs(t)],tol=1e-11)
    if np.linalg.norm(F(sol.x))>1e-9 or sol.x[0]<=0: raise RuntimeError(sol.message)
    return 2*sol.x[0],float(np.linalg.norm(F(sol.x)))

def main():
    rows=[]; fig,ax=plt.subplots(figsize=(5.5,3.2))
    for R in [10,20,40,80]:
        a,r,f=core(R); rows.append(a)
        if R==80: ax.plot(r,f,label='BVP, R=80'); ax.set_xlim(0,10)
    ax.set(xlabel=r'$r/\xi$',ylabel=r'$f(r/\xi)$'); ax.grid(alpha=.2); ax.legend(frameon=False); fig.tight_layout(); fig.savefig(P/'core.pdf'); plt.close(fig)
    events=[]; convergence=[]
    for N in [24,32,48]:
        p,k,K2=init(N); L0=ledger(p,K2)
        for dtmax in [.001,.0005]:
            for t in [-.02,-.01,-.005,.005,.01,.02]:
                pt=advance(p,K2,t,dtmax); d,res=distance(pt,k,t); l=ledger(pt,K2)
                events.append(dict(N=N,dt=dtmax,t=t,d=d,scaled=d/np.sqrt(abs(t)),root_residual=res,energy_rel=(l['energy']-L0['energy'])/L0['energy'],mass_rel=(l['mass']-L0['mass'])/L0['mass'],instant_ledger=l['d_total'],edge_fraction=l['edge_fraction']))
            pt=advance(p,K2,.04,dtmax); l=ledger(pt,K2); back=advance(pt,K2,-.04,dtmax)
            h=1e-5; plus=advance(pt,K2,h,h); minus=advance(pt,K2,-h,h)
            fd=-(ledger(plus,K2)['filtered']-ledger(minus,K2)['filtered'])/(2*h)
            convergence.append(dict(N=N,dt=dtmax,energy_rel=(l['energy']-L0['energy'])/L0['energy'],mass_rel=(l['mass']-L0['mass'])/L0['mass'],reversal_rel=float(np.linalg.norm(back-p)/np.linalg.norm(p)),flux=l['flux'],flux_fd=fd,flux_abs_error=abs(fd-l['flux']),instant_ledger=l['d_total'],edge_fraction=l['edge_fraction']))
    fig,ax=plt.subplots(figsize=(5.5,3.2)); sel=[r for r in events if r['N']==48 and r['dt']==.0005]
    for sign,label in [(-1,'Before'),(1,'After')]:
        rr=sorted([r for r in sel if r['t']*sign>0],key=lambda r:abs(r['t'])); ax.plot([abs(r['t']) for r in rr],[r['scaled'] for r in rr],'o-',label=label)
    ax.axhline(2*np.sqrt(1.4),ls='--',color='k',label='Local jet limit'); ax.set(xlabel=r'$|t|$',ylabel=r'$d/\sqrt{|t|}$'); ax.grid(alpha=.2); ax.legend(frameon=False); fig.tight_layout(); fig.savefig(P/'reconnection.pdf'); plt.close(fig)
    for name,data in [('core',rows),('events',events),('convergence',convergence)]:
        with open(P/(name+'.csv'),'w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=data[0]); w.writeheader(); w.writerows(data)
    (P/'results.json').write_text(json.dumps(dict(core=rows,events=events,convergence=convergence),indent=2)); print(json.dumps(dict(core=rows,finest=convergence[-1],events=sel),indent=2))
if __name__=='__main__': main()
