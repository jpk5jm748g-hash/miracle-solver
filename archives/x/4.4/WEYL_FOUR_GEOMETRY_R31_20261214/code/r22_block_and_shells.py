"""Finite-matrix checks for R22. Units t=a=hbar=c_A=1.
No external solver, no dc extrapolation. Gaussian Wegner estimates are
expectation bounds: deterministic checks use the observed projector/rank.
"""
import json
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad

ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(20261127)
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]],complex); sz=np.diag([1.,-1.]); I=np.eye(2)
hops=[(sz-1j*sx)/2,(sz-1j*sy)/2,sz/2]; G=35/32

def model(shape,L,sigma):
    sites=list(product(*(range(n) for n in shape))); ids={p:i for i,p in enumerate(sites)}; N=len(sites)
    H=np.zeros((2*N,2*N),complex); K=H.copy(); D=H.copy(); X=H.copy(); Y=H.copy(); Z=H.copy()
    for p,i in ids.items():
        a=slice(2*i,2*i+2); H[a,a]=sigma*rng.normal()*I-2*sz
        for j in range(3):
            q=tuple(p[k]+(k==j) for k in range(3))
            if q not in ids: continue
            b=slice(2*ids[q],2*ids[q]+2); T=hops[j]*np.exp(1j*np.pi/2*p[0]*(j==1))
            H[a,b]=T; H[b,a]=T.conj().T
            if j==2:
                K[a,b]=1j*T; K[b,a]=K[a,b].conj().T; D[a,b]=-T; D[b,a]=D[a,b].conj().T
            if any(p[k]//L!=q[k]//L for k in range(3)):
                X[a,b]=H[a,b]; X[b,a]=H[b,a]; Y[a,b]=K[a,b]; Y[b,a]=K[b,a]; Z[a,b]=D[a,b]; Z[b,a]=D[b,a]
    return N,(H,K,D),(H-X,K-Y,D-Z)

def trn(A,N):return float(np.linalg.svd(A,compute_uv=False).sum()/N)
def fun(U,F):return (U*F)@U.conj().T
def f(E,x):
    y=np.clip(E/x,-1.,1.)
    return np.clip(.5-G*(y-y**3+3*y**5/5-y**7/7),0.,1.)
def g(E,x):
    y=np.clip(E/x,-1.,1.);return G/x*(1-y*y)**3

def opt(E,U,K,N):
    w=E[None,:]-E[:,None]; k=U.conj().T@K@U
    opp=(E[:,None]<0)!=(E[None,:]<0)
    mass=np.divide(abs(k)**2*opp,2*N*abs(w),out=np.zeros_like(w),where=abs(w)>1e-13)
    return abs(w),mass

def sresp(nu,m,eta):return float(np.sum(2*eta/(eta*eta+nu*nu)*m))

blocks=[]; shells=[]
for shape,L,sigma in [((4,2,2),2,.1),((4,4,2),2,1.),((4,2,4),2,10.),((8,4,4),4,2.)]:
    N,(H,K,D),(Hp,Kp,Dp)=model(shape,L,sigma)
    E,U=eigh(H); Ep,Up=eigh(Hp)
    P=fun(U,(E<0).astype(float)); Pp=fun(Up,(Ep<0).astype(float)); B=trn(P-Pp,N)
    delta=trn(H-Hp,N); dz=max(trn(K-Kp,N),trn(D-Dp,N))
    assert delta<=6/L+1e-9 and dz<=2/L+1e-9
    assert B<=2+1e-9
    nu,m=opt(E,U,K,N); nup,mp=opt(Ep,Up,Kp,N)
    assert abs(m.sum()-np.trace(P@D).real/(2*N))<1e-8
    assert abs(mp.sum()-np.trace(Pp@Dp).real/(2*N))<1e-8
    for x in [.1,.4,1.]:
        FF=fun(U,f(E,x)); FP=fun(Up,f(Ep,x)); sm=trn(FF-FP,N)
        assert sm<=5*delta/x+1e-8
    for eta in [.2,1.,3.]:
        v=sresp(nu,m,eta); vp=sresp(nup,mp,eta)
        bound=(B+dz+(2*B+4*dz)/eta+4*delta/eta**2)/eta
        assert abs(v-vp)<=bound+1e-8 and 0<=v<=2/eta+1e-8
        v2=sresp(nu,m,eta*1.1); assert v/1.1<=v2+1e-9 and v2<=v*1.1+1e-9
        blocks.append(dict(shape=shape,L=L,sigma=sigma,eta=eta,actual_projector_distance=B,cut_H_norm=delta,cut_vertex_norm=dz,response=v,cut_response=vp,error=abs(v-vp),deterministic_sample_bound=bound))
    # Exact finite-sample version of the shell estimate. Use actual rank, not an expected Wegner estimate.
    for x in [.07,.2,.5]:
        d=np.sqrt(x); w=E[:,None]-E[None,:]; ff=f(E,x); k=U.conj().T@K@U
        q=np.divide(ff[:,None]-ff[None,:],-w,out=np.broadcast_to(g(E,x)[:,None],w.shape).copy(),where=abs(w)>1e-13)
        mass=q*abs(k)**2/(2*N); resid=-d*q*k/(d+1j*w)
        masks=[abs(w)<=x]; lows=[0.]; highs=[x]; r=x
        while r<abs(w).max():
            masks.append((abs(w)>r)&(abs(w)<=2*r)); lows.append(r); highs.append(2*r); r*=2
        bound=0.; subtotal=0.
        for mask,low,high in zip(masks,lows,highs):
            A=np.where(mask,resid,0); supp=abs(E)<=x+high+1e-12
            assert np.linalg.norm(A[~supp])<1e-8
            rank=np.count_nonzero(supp)/N; qmax=G/x if low==0 else 1/low; mult=1. if low==0 else min(1.,d/low)
            b=mult*np.sqrt(max(0.,2*rank*qmax*mass[mask].sum())); act=trn(A,N)
            assert act<=b+1e-8; subtotal+=act; bound+=b
        val=trn(resid,N); assert val<=subtotal+1e-8 and subtotal<=bound+1e-8
        shells.append(dict(shape=shape,sigma=sigma,x=x,d=d,shell_count=len(masks),residual_norm=val,sum_shell_norm=subtotal,bound=bound))

# Deterministic exact exponent balances and independent scalar examples.
powers=[]
for a in [Q(1,8),Q(1,2),Q(1)]:
    q=Q(1)/(1+a); v=a*q/2; m=2+q; z=2*(1+a)/(5*a+6)
    assert z*v==a/(5*a+6) and 1-z*m==z*v and Q(1,2)+2*q<=m
    powers.append(dict(alpha=str(a),smoothing_exponent=str(z),rate=str(z*v)))
scalar=[]
for p in [.5,1.,1.5]:
    vals=[]
    for b in [.1,.01,.001]:
        # density p*r**(p-1) on (0,1); rescale to avoid endpoint singularity
        S=quad(lambda u:2*b/(b*b+u**(2/p)),0,1,epsabs=1e-9)[0]
        vals.append(S)
    assert (vals[-1]>vals[0]) if p<=1 else (vals[-1]<vals[0])
    scalar.append(dict(p=p,eta=[.1,.01,.001],abel=vals))
assert 2*np.sqrt(52.5)/np.pi<5
out=dict(scope='Finite floating-point consistency checks and exact rational exponent balances. No infinite-volume sequence or external solver run.',units='t=a=hbar=c_A=1',block_checks=blocks,shell_checks=shells,rate_exponents=powers,abstract_measure_examples=scalar,checks=len(blocks)+len(shells)+len(powers)+len(scalar)+1)
(ROOT/'data/r22_verification.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS',out['checks'],'grouped checks')
