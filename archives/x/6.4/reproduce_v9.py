"""V9: prescribed homogeneous Wilson pulse, positive port work, twist and collection.
Ordinary floating point; no physical apparatus or interval-certified computation.
"""
import json, math, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.constants import m_e,c,e,hbar,epsilon_0
P=Path(__file__).resolve().parent

def mode_data(N,twist=0.,a=1.,m=1.):
    k=2*np.pi*(np.fft.fftfreq(N)+twist/N)
    x,y,z=np.meshgrid(k,k,k,indexing='ij');x,y,z=x.ravel(),y.ravel(),z.ravel()
    return np.hypot(np.sin(x),np.sin(y))/a,m+(2-np.cos(x)-np.cos(y))/a,z

def run(bvec,N=3,T=20.,steps=4000,twist=0.,phase=0.,a=1.,m=1.,q=1.):
    bvec=np.atleast_1d(bvec); perp,M,z=mode_data(N,twist,a,m); V=(a*N)**3
    def d(u):
        z1=z[None,:]+a*u[:,None]; return np.stack([np.sin(z1)/a,np.broadcast_to(perp,z1.shape),M+(1-np.cos(z1))/a],axis=-1)
    def field(t):
        h=np.sin(np.pi*t/T)**2; hp=np.pi/T*np.sin(2*np.pi*t/T); w=2*m*t+phase
        return bvec*h*np.cos(w),bvec*(hp*np.cos(w)-2*m*h*np.sin(w))
    D0=d(np.zeros(1))[0];om0=np.linalg.norm(D0,axis=-1); n0=D0/om0[:,None]
    s=np.broadcast_to(-n0,(2,len(bvec),N**3,3)).copy(); dt=T/steps
    wpos=np.zeros(len(bvec));wneg=wpos.copy();last=wpos.copy();peak=wpos.copy();normmax=0.
    times=[]; energytrace=[]
    for i in range(steps):
        u,_=field((i+.5)*dt); D=d(u);om=np.linalg.norm(D,axis=-1);nh=D/om[...,None]
        C=np.cos(2*om*dt)[None,...,None];S=np.sin(2*om*dt)[None,...,None]*np.array([1,-1])[:,None,None,None]
        s=C*s+S*np.cross(nh,s)+(1-C)*nh*np.sum(nh*s,axis=-1,keepdims=True)
        u,du=field((i+1)*dt); D=d(u)
        # Energy relative to initial filled sea, not instantaneous ground-state subtraction.
        F=np.sum(np.sum(s*D[None,...],axis=-1)+om0[None,None,:],axis=(0,2))+V*du**2/(2*q*q)
        diff=F-last;wpos+=np.maximum(diff,0);wneg+=np.maximum(-diff,0);last=F;peak=np.maximum(peak,F)
        if len(bvec)==1 and (i+1)%max(1,steps//200)==0:times.append((i+1)*dt);energytrace.append(float(F[0]))
    prob=np.clip((1+np.sum(n0*s,axis=-1))/2,0,1).transpose(1,0,2).reshape(len(bvec),-1)
    pairs=prob.sum(axis=1); omega=np.tile(om0,2); U=2*(prob*omega).sum(axis=1);normmax=float(np.max(abs(np.linalg.norm(s,axis=-1)-1)))
    eta=np.divide(2*m*pairs,U,out=np.zeros_like(U),where=U>0);gross=np.divide(2*m*pairs,wpos,out=np.zeros_like(U),where=wpos>0)
    out=[]
    for i,b in enumerate(bvec):
        out.append(dict(b=float(b),N=N,T=T,steps=steps,twist=twist,phase=phase,a=a,m=m,q=q,pairs=float(pairs[i]),density=float(pairs[i]/V),energy=float(U[i]),positive_work=float(wpos[i]),returned_work=float(wneg[i]),eta_net=float(eta[i]),eta_port=float(gross[i]),max_stored_relative_energy=float(peak[i]),energy_balance_residual=float(abs(wpos[i]-wneg[i]-U[i])),spin_norm_error=normmax,variance=float(np.sum(prob[i]*(1-prob[i]))),probabilities=prob[i].tolist()))
    return out,dict(time=times,F=energytrace)

def dop(b=.212,N=3,T=20.,tol=2e-10):
    perp,M,z=mode_data(N);V=N**3;n=len(z)
    def d(u):return np.stack((np.sin(z+u),perp,M+1-np.cos(z+u)),axis=-1)
    d0=d(0);om=np.linalg.norm(d0,axis=-1);s0=-d0/om[:,None]
    def rhs(t,y):
        w=2*t;h=np.sin(np.pi*t/T)**2;hp=np.pi/T*np.sin(2*np.pi*t/T);hpp=2*(np.pi/T)**2*np.cos(2*np.pi*t/T)
        u=b*h*np.cos(w);du=b*(hp*np.cos(w)-2*h*np.sin(w));ddu=b*(hpp*np.cos(w)-4*hp*np.sin(w)-4*h*np.cos(w))
        s=y[:-2].reshape(2,n,3);der=2*np.cross(d(u)[None,:,:],s)*np.array([1,-1])[:,None,None];dp=np.stack((np.cos(z+u),np.zeros(n),np.sin(z+u)),axis=-1)
        power=du*(np.sum(dp*s)+V*ddu)
        return np.r_[der.ravel(),max(power,0.),max(-power,0.)]
    sol=solve_ivp(rhs,(0,T),np.r_[np.stack([s0,s0]).ravel(),0.,0.],method='DOP853',rtol=tol,atol=tol/100,max_step=.04)
    assert sol.success
    ss=sol.y[:-2,-1].reshape(2,n,3);f=(1+np.sum(ss*d0[None,:,:],axis=-1)/om)/2
    pairs=float(f.sum());U=float(np.sum(2*om*f));wp,wn=sol.y[-2:,-1]
    return dict(b=b,pairs=pairs,energy=U,positive_work=float(wp),returned_work=float(wn),eta_net=2*pairs/U,eta_port=2*pairs/wp,energy_balance_residual=abs(wp-wn-U),evaluations=sol.nfev,rtol=tol)

def pmf(f,accept=1.):
    p=np.array([1.]);
    for v in f:p=np.convolve(p,[1-accept*v,accept*v])
    return p

def main():
    # A 91-point exploratory gross-port sweep, then time refinements and an independent integration.
    grid=np.linspace(.10,.46,91); sweep,_=run(grid,steps=2000)
    feasible=[x for x in sweep if x['pairs']>=1.5];best=max(feasible,key=lambda x:x['eta_port']);
    variants=[];trace=None
    for b in sorted({.212,round(best['b'],12)}):
        for h in [2000,4000,8000]:
            rows,tr=run([b],steps=h);variants+=rows
            if b==.212 and h==8000:trace=tr
    independent=[dop(b) for b in sorted({.212,round(best['b'],12)})]
    volumes=[]
    for N in [3,5,7,9]:
        for twist in [0.,.5]:volumes+=run([.212],N=N,twist=twist,steps=4000)[0]
    spacing=[]
    for N in [3,6,9,12]:spacing+=run([.212],N=N,a=3/N,steps=4000)[0]
    phases=[]
    for ph in [-.2,-.1,0.,.1,.2]:phases+=run([.212],phase=ph,steps=4000)[0]
    ref=next(r for r in variants if r['b']==.212 and r['steps']==8000);f=ref['probabilities'];stats=[]
    for k in [1.,.95,.8,.5]:
        p=pmf(f,k);idx=np.arange(len(p));stats.append(dict(matched_acceptance=k,mean=float(p@idx),variance=float(p@(idx**2)-(p@idx)**2),P0=float(p[0]),P_ge_2=float(p[2:].sum()),normalization_error=float(abs(p.sum()-1))))
    cases=[]
    for eta_s,k,recovery,aux in [(1.,1.,0.,0.),(.5,.8,0.,.1),(.5,.8,.9,.1),(.2,.5,.5,.25)]:
        wi=ref['positive_work']/eta_s+aux*ref['energy'];credit=recovery*ref['returned_work'];rest=2*k*ref['pairs']
        cases.append(dict(source_efficiency=eta_s,matched_acceptance=k,recovery_fraction=recovery,auxiliary_fraction_of_matter_energy=aux,gross_input=wi,returned_credit=credit,eta_wall_gross=rest/wi,eta_wall_net=rest/(wi-credit)))
    # Exact spectral lower energy of free Wilson modes for specified twists.
    twistbounds=[]
    for N in [3,5,7,9]:
        for tw in [0.,.5]:
            p,M,z=mode_data(N,tw);w=np.sqrt(p*p+np.sin(z)**2+(M+1-np.cos(z))**2);twistbounds.append(dict(N=N,twist=tw,min_energy=float(w.min()),eta_ceiling=float(1/w.min())))
    # A classical, source-free 1+1 plane-pulse overlap benchmark, per transverse area.
    # f+=exp[-(t-z)^2/2], f-=exp[-(t+z-delay)^2/2], c=1. Invariant product integral=pi independent of delay.
    from scipy.special import erf
    overlap=[]
    t=np.linspace(-9,9,1501);z=t.copy();
    for delay in [0.,.5,1.,2.,4.]:
        fprod=np.exp(-((t[:,None]-z[None,:])**2+(t[:,None]+z[None,:]-delay)**2)/2)
        full=float(np.trapezoid(np.trapezoid(fprod,z,axis=1),t));tw=np.linspace(-1.,1.,1001);fw=np.exp(-((tw[:,None]-tw[None,:])**2+(tw[:,None]+tw[None,:]-delay)**2)/2);window=float(np.trapezoid(np.trapezoid(fw,tw,axis=1),tw));
        overlap.append(dict(delay=delay,full_overlap=full,full_error=abs(full-math.pi),window_overlap=window,window_analytic_exact=float(math.pi/4*(erf(1-delay/2)+erf(1+delay/2))**2)))
    assert max(r['energy_balance_residual'] for r in variants+volumes+phases+spacing)<1e-9
    assert max(x['energy_balance_residual'] for x in independent)<1e-7
    assert max(abs(x['normalization_error']) for x in stats)<1e-12
    assert max(x['full_error'] for x in overlap)<1e-10
    out=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),scope='Prescribed classical homogeneous pulse at fixed Wilson spacing; sampled positive variation; independent ODE; modeled collection and power conversion, not apparatus test.',sweep=[{k:v for k,v in r.items() if k!='probabilities'} for r in sweep],best_sampled_port=best,refinements=variants,independent=independent,volume_twist=volumes,fixed_length_spacing=spacing,phase_variants=phases,matched_count=stats,wall_scenarios=cases,twist_ceilings=twistbounds,plane_overlap=overlap,trace=trace)
    (P/'results_v9.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:out[k] for k in ['environment','independent','matched_count','wall_scenarios','twist_ceilings','plane_overlap']},indent=2));print('best sampled gross:',best['b'],best['eta_port']);print('V8 candidate refined:',{k:ref[k] for k in ['pairs','positive_work','returned_work','eta_port','eta_net','energy_balance_residual']});print('PASS')
if __name__=='__main__':main()
