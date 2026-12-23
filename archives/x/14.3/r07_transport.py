"""Polarization-resolved specular geometric photon transport. Synthetic constants.
Random initial linear polarization samples an unpolarized incoherent mixture.
"""
import numpy as np, math, json, time
from pathlib import Path
from scipy.linalg import solve
from scipy.stats import beta
L=np.array([.024,.024,.005]); n=1.45; q=.999; z=.99; crit=np.sqrt(1-1/n**2)

def launch(pos,alpha,rng):
    N=len(pos); u=rng.normal(size=(N,3));u/=np.linalg.norm(u,axis=1)[:,None]
    E=rng.normal(size=(N,3));E-=np.sum(E*u,axis=1)[:,None]*u;E=(E/np.linalg.norm(E,axis=1)[:,None]).astype(complex)
    dist=rng.exponential(1/alpha,N); dest=pos.copy(); esc=np.zeros(N,bool)
    trapped=np.max(abs(u),axis=1)<crit
    v=pos[trapped]+u[trapped]*dist[trapped,None];dest[trapped]=L-abs(np.mod(v,2*L)-L)
    idx=np.where(~trapped)[0]; p=pos[idx].copy();u=u[idx];E=E[idx];dist=dist[idx]; nb=0
    while len(idx):
        nb+=1
        if nb>10000:raise RuntimeError('unresolved ray, no silent assignment')
        t=np.divide(np.where(u>0,L,0)-p,u,out=np.full_like(p,np.inf),where=u!=0)
        axis=np.argmin(t,axis=1); rr=np.arange(len(idx)); d=t[rr,axis]
        absorb=dist<=d; dest[idx[absorb]]=p[absorb]+dist[absorb,None]*u[absorb]
        keep=~absorb;idx=idx[keep];p=p[keep];u=u[keep];E=E[keep];dist=dist[keep];axis=axis[keep];d=d[keep]
        if not len(idx):break
        rr=np.arange(len(idx));p+=d[:,None]*u;dist-=d;p[rr,axis]=np.where(u[rr,axis]>0,L[axis],0)
        normal=np.zeros_like(u);normal[rr,axis]=np.sign(u[rr,axis]);ci=abs(u[rr,axis]);ct=np.sqrt((1-n*n*(1-ci*ci)).astype(complex))
        rs=(n*ci-ct)/(n*ci+ct);rp=(ci-n*ct)/(ci+n*ct)
        s=np.cross(u,normal);s/=np.linalg.norm(s,axis=1)[:,None];pi=np.cross(s,u)
        ur=u-2*ci[:,None]*normal;pr=np.cross(s,ur)
        Es=np.sum(E*s,axis=1)*rs;Ep=np.sum(E*pi,axis=1)*rp
        R=np.clip(abs(Es)**2+abs(Ep)**2,0,1); refl=rng.random(len(idx))<R
        E=(Es[refl,None]*s[refl]+Ep[refl,None]*pr[refl])/np.sqrt(R[refl,None]);u=ur[refl];esc[idx[~refl]]=True;dest[idx[~refl]]=p[~refl];p=p[refl];dist=dist[refl];idx=idx[refl]
    assert np.all(dest>=-1e-10) and np.all(dest<=L+1e-10)
    return np.clip(dest,0,L),esc,nb

def index(p,shape):return np.ravel_multi_index(np.minimum((p/L*np.array(shape)).astype(int),np.array(shape)-1).T,shape)
def kernel(shape,alpha,N,seed):
    rng=np.random.default_rng(seed); nc=math.prod(shape); counts=np.zeros((nc,nc),np.int32); escapes=np.zeros(nc,np.int32);bounces=0
    for start in range(0,nc,32):
        ids=np.repeat(np.arange(start,min(start+32,nc)),N); cells=np.array(np.unravel_index(ids,shape)).T
        p=(cells+rng.random((len(ids),3)))*L/shape;dest,esc,nb=launch(p,alpha,rng);bounces=max(bounces,nb)
        np.add.at(counts,(index(dest[~esc],shape),ids[~esc]),1);escapes+=np.bincount(ids[esc],minlength=nc).astype(np.int32)
    assert np.all(counts.sum(0)+escapes==N)
    return counts,escapes,bounces

def geometric_bounds(alpha):
    ci=math.sqrt(3)/2; ct=math.sqrt(1-n*n*(1-ci*ci));Rs=((n*ci-ct)/(n*ci+ct))**2
    return (1-ci)*math.exp(-alpha*L[2]/ci)*(1-Rs),3*(1-crit)

def cascade(shape,weights,alpha,N,seed):
    rng=np.random.default_rng(seed); total=0; bounces=0; maxgen=0
    for batch in range(0,N,100000):
        m=min(100000,N-batch);ids=rng.choice(len(weights),size=m,p=weights/weights.sum());cells=np.array(np.unravel_index(ids,shape)).T;p=(cells+rng.random((m,3)))*L/shape
        gen=0
        while len(p):
            gen+=1;p=p[rng.random(len(p))<q]
            if not len(p):break
            dest,esc,nb=launch(p,alpha,rng);bounces=max(bounces,nb);total+=int(esc.sum());p=dest[~esc];p=p[rng.random(len(p))<z]
        maxgen=max(maxgen,gen)
    low=beta.ppf(.025,total,N-total+1) if total else 0.;high=beta.ppf(.975,total+1,N-total) if total<N else 1.
    return dict(N=N,escaped=total,eta=total/N,CP95=[float(low),float(high)],maxgen=maxgen,maxbounces=bounces)

if __name__=='__main__':
    out=[]
    for shape,N,alpha,seed in [((6,6,3),8192,1.,701),((12,12,6),2048,1.,702),((6,6,3),8192,10.,703),((6,6,3),8192,50.,704)]:
        start=time.time();C,e,b=kernel(shape,alpha,N,seed);fn=f'r07_kernel_{shape[0]}_a{int(alpha)}.npz';np.savez_compressed(fn,counts=C,escapes=e,shape=shape,alpha=alpha,N=N,seed=seed)
        K=C/N;v=solve(np.eye(len(e))-q*z*K.T,q*e/N);lo,hi=geometric_bounds(alpha);row=dict(shape=shape,Npercell=N,alpha_m1=alpha,seed=seed,filename=fn,escape_min=float(e.min()/N),escape_max=float(e.max()/N),escape_mean=float(e.mean()/N),eta_min=float(v.min()),eta_max=float(v.max()),eta_mean=float(v.mean()),continuation_l1=float(q*z*K.sum(0).max()),uniform_escape_geometric_bounds=[lo,hi],maxbounces=b,seconds=time.time()-start);out.append(row);print(row,flush=True)
    Path('r07_transport.json').write_text(json.dumps(out,indent=2)+'\n')
