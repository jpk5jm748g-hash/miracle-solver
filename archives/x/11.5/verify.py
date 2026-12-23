"""Reproducible finite-dimensional quantum optics and inverse benchmarks.
All outputs synthetic; no experimental data. Python 3, numpy, scipy, matplotlib.
"""
from pathlib import Path
import json, math, itertools
import numpy as np
from scipy.linalg import svdvals
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
rng=np.random.default_rng(20261128)

def simulate(t,N,q=1.,d=1.):
    """Sample before parasitic loss; unnormalized one-photon no-loss branch."""
    x=np.array([1+0j,0j]); A=L=V=0.
    c,s=np.cos(np.pi/(2*N)),np.sin(np.pi/(2*N))
    R=np.array([[c,-s],[s,c]])
    for _ in range(N):
        y=R@x; V+=abs(y[1])**2
        A+=(1-abs(t)**2)*abs(y[1])**2
        y[1]*=t; L+=(1-q)*np.vdot(y,y).real; x=np.sqrt(q)*y
    p=d*abs(x)**2; D=(1-d)*np.vdot(x,x).real
    return x,A,L,D,p,V

def opaque(N,q=1.,d=1.):
    z=np.sin(np.pi/(2*N))**2; r=q*(1-z)
    if r==0: return 0.,z,1-z
    A=z*(-np.expm1(N*np.log(r)))/(1-r)
    return d*r**N,A,r**N

def probs(t,beta,d=1.):
    # Balanced two-arm input and phase analyzer: +/- and unregistered.
    p=d*np.array([abs(1+np.exp(-1j*beta)*t)**2,abs(1-np.exp(-1j*beta)*t)**2])/4
    return np.array([*p,1-p.sum()])

def direct_est(t,n,d=1.):
    ps=[probs(t,b,d) for b in (0,np.pi/2)]
    count=[rng.multinomial(n,p) for p in ps]
    return complex(count[0][0]-count[0][1],count[1][0]-count[1][1])/(n*d)

def qfi(t,N,q=1.):
    eta=abs(t)**2; phi=np.angle(t); eps=1e-6
    x,*_=simulate(t,N,q); s=np.vdot(x,x).real
    der=[]
    for de,dp in [(eps,0),(0,eps)]:
        xp=simulate(np.sqrt(eta+de)*np.exp(1j*(phi+dp)),N,q)[0]
        xm=simulate(np.sqrt(eta-de)*np.exp(1j*(phi-dp)),N,q)[0]
        der.append((xp-xm)/(2*eps))
    ds=np.array([2*np.vdot(x,z).real for z in der]); u=x/np.sqrt(s)
    du=[z/np.sqrt(s)-x*v/(2*s**1.5) for z,v in zip(der,ds)]
    F=np.array([[4*s*(np.vdot(a,b)-np.vdot(a,u)*np.vdot(u,b)).real for b in du] for a in du])+np.outer(ds,ds)/(s*(1-s))
    return F

def ray_matrix(n):
    vox=list(itertools.product(range(n),repeat=3)); rows=[]
    dirs=[v for v in itertools.product((-1,0,1),repeat=3) if any(v) and next(x for x in v if x)!=-1]
    for v in dirs:
        groups={}
        for j,x in enumerate(vox):
            key=tuple(np.cross(v,x))
            groups.setdefault(key,[]).append(j)
        for js in groups.values():
            row=np.zeros(len(vox)); row[js]=1; rows.append(row)
    return np.array(rows),dirs

def main():
    maxledger=0; maxformula=0; minqfigap=1e9; maxhybrid=0
    for N in [2,5,10,50,100,300,1000,10000]:
        for t in [0,1,.2,.65*np.exp(.3j),np.exp(.5j)]:
            x,A,L,D,p,V=simulate(t,N,.995,.9)
            maxledger=max(maxledger,abs(A+L+D+p.sum()-1))
            assert abs(A-(1-abs(t)**2)*V)<2e-10
            if t==0:
                S,aa,_=opaque(N,.995,.9); maxformula=max(maxformula,abs(p[0]-S),abs(A-aa))
    for N in [2,10,40]:
        for eta in [.1,.4,.8,.97]:
            for phi in [0,.3,1.7]:
                t=np.sqrt(eta)*np.exp(1j*phi); x,A,*_=simulate(t,N)
                F=qfi(t,N); B=np.diag([A/(eta*(1-eta)**2),4*eta*A/(1-eta)**2]); gap=np.linalg.eigvalsh(B-F).min(); minqfigap=min(minqfigap,gap)
                assert gap>-1e-5
    for _ in range(30):
        ts=rng.uniform(.15,.9,2)*np.exp(1j*rng.uniform(-2,2,2)); n=int(rng.integers(2,60))
        x0,a0,*_=simulate(ts[0],n); x1,a1,*_=simulate(ts[1],n)
        rhs=abs(1-ts[0].conjugate()*ts[1])*np.sqrt(a0*a1/np.prod(1-abs(ts)**2)); lhs=abs(1-np.vdot(x0,x1)); maxhybrid=max(maxhybrid,lhs/rhs)
        assert lhs<=rhs+1e-12
    assert maxledger<5e-11 and maxformula<5e-11
    ring=[(N,*opaque(N,.995,.9)) for N in range(2,1001)]
    best=min((r for r in ring if r[1]>=.5),key=lambda r:r[2]/r[1]); assert best[0]<1000
    bestfree=min(ring,key=lambda r:r[2]/r[1]); N,S,A,_=best
    # Detector-loss channel for the same ring, one-photon versus positive-P benchmark.
    Ng=100; qg=.9999; dg=.99; s0=dg*qg**Ng; s1,ag,_=opaque(Ng,qg,dg)
    eq=(1-max(s0,s1))/2; ec=(1-np.sqrt(-np.expm1(-(s0+s1))))/2
    # Gaussian coherent imaging, calibrated finite torus, additive synthetic quadrature count noise.
    n=32; y,x=np.mgrid[-1:1:complex(n),-1:1:complex(n)]
    amp=.95-.75*((x+.33)**2+(y+.1)**2<.23**2)-.45*((abs(x-.30)<.20)&(abs(y-.20)<.30)); ph=.6*np.exp(-((x-.2)**2+(y+.4)**2)/.12)
    T=amp*np.exp(1j*ph); k=2*np.pi*np.fft.fftfreq(n); ky,kx=np.meshgrid(k,k,indexing='ij'); H=np.exp(-.5*.45**2*(kx*kx+ky*ky))
    blurred=np.fft.ifft2(H*np.fft.fft2(T)); assert abs(blurred).max()<=1+1e-12
    # Exact count model valid for direct calibrated effective t, not local absorbed dose after mixing.
    measured=np.array([direct_est(t,4000,.95) for t in blurred.flat]).reshape(T.shape)
    rec=np.fft.ifft2(np.fft.fft2(measured)/H); err=np.linalg.norm(rec-T)/np.linalg.norm(T)
    bound=np.linalg.norm(measured-blurred)/H.min(); assert np.linalg.norm(rec-T)<=bound+1e-10
    # 3D discrete ray sums, ideal point/voxel line model (not an electromagnetic scattering simulation).
    M,dirs=ray_matrix(4); sv=svdvals(M); rank=np.linalg.matrix_rank(M)
    assert rank==64
    a=.005+rng.uniform(0,.06,64); b=rng.uniform(-.04,.04,64)
    tau=np.exp(-M@a+1j*(M@b)); noisy=np.array([direct_est(z,16000,.98) for z in tau]); ar=np.linalg.lstsq(M,-np.log(abs(noisy)),rcond=None)[0]; br=np.linalg.lstsq(M,np.angle(noisy),rcond=None)[0]
    ea=np.linalg.norm(ar-a); eb=np.linalg.norm(br-b)
    da=np.linalg.norm(-np.log(abs(noisy))-M@a); db=np.linalg.norm(np.angle(noisy)-M@b)
    assert ea<=da/sv[-1]+1e-10 and eb<=db/sv[-1]+1e-10
    # Figure 1: survival and dose with ideal and realistic model.
    ns=np.arange(2,601); sr=np.array([opaque(int(n),.995,.9)[:2] for n in ns]); si=np.array([opaque(int(n))[:2] for n in ns]);
    fig,ax=plt.subplots(figsize=(7.0,4.0)); ax.plot(ns,si[:,0],label='Ideal conclusive success'); ax.plot(ns,sr[:,0],label='Lossy registered success'); ax.plot(ns,si[:,1],'--',label='Ideal absorption'); ax.plot(ns,sr[:,1],'--',label='Lossy absorption'); ax.axvline(N,ls=':',color='k',label=f'Constrained N={N}'); ax.set(xlabel='Round trips N',ylabel='Probability per launched photon',xscale='log',ylim=(0,1.03)); ax.grid(alpha=.2); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(ROOT/'ring.pdf'); plt.close(fig)
    fig,ax=plt.subplots(2,3,figsize=(7.2,4.7)); arrays=[abs(T),abs(blurred),abs(rec),np.angle(T),np.angle(blurred),np.angle(rec)]; titles=['True amplitude','Blurred amplitude','Recovered amplitude','True phase','Blurred phase','Recovered phase'];
    for j,(a0,im,title) in enumerate(zip(ax.flat,arrays,titles)):
        m=a0.imshow(im,cmap='viridis' if j<3 else 'coolwarm',vmin=0 if j<3 else -.1,vmax=1 if j<3 else .7); a0.set_title(title,fontsize=9); a0.set_xticks([]); a0.set_yticks([]); fig.colorbar(m,ax=a0,shrink=.72)
    fig.tight_layout(); fig.savefig(ROOT/'reconstruction.pdf'); plt.close(fig)
    result=dict(max_probability_residual=maxledger,max_opaque_formula_residual=maxformula,min_QFI_bound_eigenvalue=minqfigap,max_overlap_bound_ratio=maxhybrid,ring_constrained=dict(N=N,success=S,absorption=A,dose_per_success=A/S),ring_unconstrained=dict(N=bestfree[0],success=bestfree[1],absorption=bestfree[2],dose_per_success=bestfree[2]/bestfree[1]),benchmark=dict(N=Ng,q=qg,d=dg,s0=s0,s1=s1,absorption=ag,single_photon_error=eq,positive_P_error_lower_bound=ec),image2d=dict(relative_complex_error=err,min_multiplier=H.min(),absolute_error_bound=bound),image3d=dict(shape=M.shape,rank=int(rank),directions=len(dirs),sigma_min=sv[-1],attenuation_l2=ea,phase_l2=eb,attenuation_bound=da/sv[-1],phase_bound=db/sv[-1]),ideal={str(N):opaque(N)[1] for N in (10,100,1000,10000)})
    (ROOT/'results.json').write_text(json.dumps(result,indent=2)); print(json.dumps(result,indent=2)); np.savez_compressed(ROOT/'synthetic_data.npz',T=T,blurred=blurred,measured=measured,reconstruction=rec,H=H,M=M,a=a,b=b,tau=tau,noisy=noisy,ar=ar,br=br)
if __name__=='__main__': main()
