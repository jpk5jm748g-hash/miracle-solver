"""Phase-resolved harmonic Mathieu flight with stochastic elastic collisions.
Tube acceptance (sufficient in exact linear model); no 3D nonlinear aperture or real scattering.
All random seeds, gas parameters and phase table convergence are explicit.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, json, math
from scipy.constants import e,k,atomic_mass,epsilon_0,pi
from scipy.integrate import solve_ivp
from scipy.stats import beta as betadist
from pathlib import Path
P=Path(__file__).resolve().parents[1]; j=json.load(open(P/'data/v10_system.json'))
O=2*pi*30e6; m=3.022926*atomic_mass; q=j['trap']['H3+']['q'];a=j['trap']['H3+']['a'];wz=j['trap']['H3+']['axial_Hz']*2*pi
Rlim=.6; Zlim=2.5; temp=15.; N=8192
# Velocities in mm per RF radian, positions in mm.
def make_frame(q,a,n):
    phases=np.linspace(0,2*pi,n+1)
    def rhs(t,y):return (np.array([[0,1],[-a/4-q/2*np.cos(t),0]])@y.reshape(2,2)).ravel()
    sol=solve_ivp(rhs,(0,2*pi),np.eye(2).ravel(),t_eval=phases,rtol=2e-12,atol=2e-14,method='DOP853')
    F=sol.y.T.reshape(-1,2,2); ev,V=np.linalg.eig(F[-1]); ix=np.argmax(ev.imag); nu=np.angle(ev[ix])/(2*pi); v=V[:,ix]; z=np.einsum('tij,j->ti',F,v)*np.exp(-1j*nu*phases[:,None]); B=np.stack((z.real,z.imag),axis=-1)
    # periodicity and determinant tests; scale determinant magnitude to unity.
    B/=math.sqrt(abs(np.linalg.det(B[0]))); assert np.max(abs(B[-1]-B[0]))<1e-9
    # Analytic envelope in a sampled period: row norm of B for x is row norm of F V0 (phase rotation invariant).
    # B' = A B - B G, G = [[0,nu],[-nu,0]]. Frobenius norm Gronwall on a half-step bounds the missing row norm.
    norm=np.linalg.norm(B,axis=(1,2)); cap=np.linalg.norm(B[:,0,:],axis=1).max()
    L=max(1.,abs(a)/4+abs(q)/2)+abs(nu); d=pi/n
    envelope=cap+max(norm)*(math.exp(L*d)-1) # exact for exact nodal B; numerically evaluated
    return B,nu,envelope,float(np.linalg.det(F[-1])),float(np.trace(F[-1]))

def gas_k(mg,alpha):
    mu=m*mg/(m+mg); return 2*pi*math.sqrt(e*e/(4*pi*epsilon_0)*alpha/mu)

def experiment(n,gas,tmax,seed):
    Bx,nux,ex,detx,trx=make_frame(q,a,n);By,nuy,ey,dety,try_=make_frame(-q,a,n)
    nu=np.array([nux,nuy,wz/O]); tables=np.stack([Bx,By],axis=0)
    rng=np.random.default_rng(seed); t=np.zeros(N); ph=rng.uniform(0,2*pi,N)
    r=rng.uniform(-.025,.025,(N,3)); dirs=rng.normal(size=(N,3)); dirs/=np.linalg.norm(dirs,axis=1)[:,None]
    v=dirs*math.sqrt(2*e*.425/m)*1000/O
    def getB(ph):
        f=ph/(2*pi)*n;i=np.floor(f).astype(int)%n; w=f-np.floor(f)
        B=np.zeros((len(ph),3,2,2));
        for ax in (0,1):B[:,ax]=tables[ax,i]*(1-w[:,None,None])+tables[ax,i+1]*w[:,None,None]
        B[:,2,0,0]=1; B[:,2,1,1]=wz/O
        return B
    u=np.linalg.solve(getB(ph),np.stack((r,v),axis=-1)[...,None])[...,0]
    def tube(u):
        amps=np.linalg.norm(u,axis=-1); return (np.hypot(ex*amps[:,0],ey*amps[:,1])<Rlim)&(amps[:,2]<Zlim)
    good=tube(u); initial_good=int(good.sum()); count=np.zeros(N,int); active=np.ones(N,bool)
    n_gas=np.array([g[0] for g in gas]);mg=np.array([g[1] for g in gas])*atomic_mass;ks=np.array([gas_k(mass,g[2]) for mass,g in zip(mg,gas)]); rates=n_gas*ks; total=sum(rates)
    # Conditional on independently sampled flights, use event-driven Floquet propagation.
    while np.any(active):
        ix=np.flatnonzero(active); rem=tmax-t[ix]
        flight=rng.exponential(1/total,len(ix)) if total>0 else np.full(len(ix),np.inf)
        hit=flight<rem; dt=np.minimum(flight,rem); theta=dt*O
        ang=np.remainder(theta[:,None]*nu,2*pi); C=np.cos(ang);S=np.sin(ang); ui=u[ix].copy();u[ix,:,0]=C*ui[:,:,0]+S*ui[:,:,1];u[ix,:,1]=-S*ui[:,:,0]+C*ui[:,:,1]
        # Axial basis is diag(1,wz/O), same rotation convention.
        ph[ix]=np.remainder(ph[ix]+np.remainder(theta,2*pi),2*pi);t[ix]+=dt
        active[ix[~hit]]=False; ix=ix[hit]
        if not len(ix):continue
        count[ix]+=1;B=getB(ph[ix]);state=(B@u[ix,...,None])[...,0]; vel=state[:,:,1]
        sp=rng.choice(len(gas),len(ix),p=rates/total); mass=mg[sp]; vg=rng.normal(size=(len(ix),3))*np.sqrt(k*temp/mass)[:,None]*1000/O
        cm=(m*vel+mass[:,None]*vg)/(m+mass)[:,None]; rel=vel-vg; speed=np.linalg.norm(rel,axis=1); d=rng.normal(size=(len(ix),3));d/=np.linalg.norm(d,axis=1)[:,None]; relative=d*speed[:,None]; vel2=cm+mass[:,None]/(m+mass)[:,None]*relative
        # Event conservation follows algebraically; verify on all jumps numerically.
        vg2=cm-m/(m+mass)[:,None]*relative
        assert np.max(np.linalg.norm(m*vel+mass[:,None]*vg-m*vel2-mass[:,None]*vg2,axis=1)/(m+mass))<1e-10
        E0=m*np.sum(vel**2,axis=1)+mass*np.sum(vg**2,axis=1);E1=m*np.sum(vel2**2,axis=1)+mass*np.sum(vg2**2,axis=1)
        assert np.max(abs(E1-E0)/(E0+1e-300))<2e-12
        state[:,:,1]=vel2;u[ix]=np.linalg.solve(B,state[...,None])[...,0];good[ix]&=tube(u[ix])
    passed=int(good.sum()); lower=0. if passed==0 else float(betadist.ppf(.025,passed,N-passed+1)); upper=1. if passed==N else float(betadist.ppf(.975,passed+1,N-passed));
    return dict(phase_grid=n,time_s=tmax,seed=seed,n=N,q=q,a=a,gas_density_m3=n_gas.tolist(),gas_mass_amu=(mg/atomic_mass).tolist(),k_L_m3_s=ks.tolist(),total_collision_rate_s=float(total),mean_jumps=float(count.mean()),initial_tube_pass=initial_good,tube_pass=passed,tube_pass_fraction=passed/N,CP95=[lower,upper],floquet_trace=[trx,try_],det=[detx,dety],row_norm_envelope=[ex,ey],scope='Tube pass is a conservative sufficient geometric test in the linear harmonic collision model (numerical Floquet frame); tube failures are not proven escape. Confidence intervals concern only the sampled model.')
if __name__=='__main__':
    he=(6e18,4.002603,.205e-30);h2=(1e17,2.01588,.802e-30)
    rows=[]
    for gas,name,ts in [([he],'He',.001),([he],'He',.02),([he,h2],'He+H2 elastic',.02),([(6e18,2.01588,.802e-30)],'H2 elastic comparison',.02),([(0.,4.002603,.205e-30)],'vacuum',.02)]:
        for n in (1024,4096):
            row=experiment(n,gas,ts,20261213);row['case']=name;rows.append(row);print(json.dumps(row),flush=True)
    (P/'data/v11_collisions.json').write_text(json.dumps(rows,indent=2))
