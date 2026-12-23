"""R28: finite-matrix consistency checks, not an infinite transport simulation.
Uses the original two-orbital Weyl hopping and the pi/2 magnetic Peierls flux.
The Gaussian concentration and thermodynamic estimates are analytical proofs.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from itertools import product
from pathlib import Path
from math import sqrt,pi,log,ceil
import json,platform
import numpy as np
import scipy
from scipy.linalg import eigh,eigvalsh
from scipy.special import ndtr
from scipy.integrate import quad
ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(20261209)
sx=np.array([[0,1],[1,0]],complex)
sy=np.array([[0,-1j],[1j,0]],complex)
sz=np.diag([1.,-1.]); ident=np.eye(2)
hops=[(sz-1j*sx)/2,(sz-1j*sy)/2,sz/2]
checks=[]
def record(test,s,error,bound,**kw):
    assert np.isfinite(error) and np.isfinite(bound)
    assert error<=bound+1e-8*max(1.,abs(bound)),(test,s,error,bound)
    checks.append(dict(test=test,s=s,error=float(error),bound=float(bound),**kw))
def model(shape,s):
    sites=list(product(*(range(n) for n in shape))); ids={p:i for i,p in enumerate(sites)}; N=len(sites)
    h=np.zeros((2*N,2*N),complex); k=h.copy(); d=h.copy(); hc=h.copy(); kc=h.copy(); dc=h.copy()
    V=s*rng.normal(size=N)
    for p,i in ids.items():
        a=slice(2*i,2*i+2); h[a,a]=V[i]*ident-2*sz
        for j in range(3):
            q=tuple(p[l]+(j==l) for l in range(3))
            if q not in ids:continue
            z=slice(2*ids[q],2*ids[q]+2); T=hops[j]*np.exp(1j*pi/2*p[0]*(j==1)); h[a,z]=T; h[z,a]=T.conj().T
            if j==2:
                k[a,z]=1j*T; k[z,a]=k[a,z].conj().T; d[a,z]=-T; d[z,a]=d[a,z].conj().T
            if any(p[l]//4!=q[l]//4 for l in range(3)):
                hc[a,z]=h[a,z];hc[z,a]=h[z,a];kc[a,z]=k[a,z];kc[z,a]=k[z,a];dc[a,z]=d[a,z];dc[z,a]=d[z,a]
    return N,(h,k,d),(h-hc,k-kc,d-dc),np.repeat([p[2]-(shape[2]-1)/2 for p in sites],2)
def norm1(x,N):return float(np.sum(np.abs(eigvalsh((x+x.conj().T)/2)))/N)
def mat(E,U,f):return (U*f(E))@U.conj().T
def project(E,U,I):return mat(E,U,lambda x:(x>I[0])&(x<=I[1]))
def filt(E,U,I,e):return mat(E,U,lambda x:ndtr((I[1]-x)/e)-ndtr((I[0]-x)/e))
def mass(A,B,k,N):return float(np.trace(A@k@B@k).real/N)
def occ(E,e,z=0.):return ndtr((z-E)/e)
def miss(E,e,z=0.):return ndtr(-abs(E-z)/e).sum()
def heat(E,V,b,N):return float(np.sum(abs(V)**2*np.exp(-(E[:,None]-E[None,:])**2/(2*b*b)))/N)
def response(E,V,d_diag,f,b,N):
    gap=E[:,None]-E[None,:]
    fd=f[:,None]-f[None,:]
    return float((np.dot(f,d_diag)+np.sum(fd*gap*abs(V)**2/(gap*gap+b*b)))/(N*b))
def optical_response(E,V,f,b,N):
    gap=E[:,None]-E[None,:]; fd=f[:,None]-f[None,:]
    # diagonal current vanishes for open boxes; use zero at exact degeneracy
    q=np.divide(-fd,gap,out=np.zeros_like(gap),where=abs(gap)>1e-11)
    return float(np.sum(q*abs(V)**2*b/(b*b+gap*gap))/N)
for s,shape in [(0.25,(8,4,4)),(1.,(4,8,4)),(4.,(4,4,8)),(128.,(4,4,8))]:
    N,(h,k,d),(hc,kc,dc),z=model(shape,s); E,U=eigh(h); Ec,Uc=eigh(hc)
    V=U.conj().T@k@U; Vc=Uc.conj().T@kc@Uc
    d_diag=np.diag(U.conj().T@d@U).real
    # deterministic sample cut comparisons (expectation theorem separately proved)
    kcut=norm1(k-kc,N);record('cut_current',s,kcut,2/4)
    for I,J in [((-1.,0.),(0.,1.)),((-.3,.3),(-.3,.3)),((-3.,-1.),(-1.,2.))]:
        A,B=project(E,U,I),project(E,U,J); Ac,Bc=project(Ec,Uc,I),project(Ec,Uc,J)
        m,mc=mass(A,B,k,N),mass(Ac,Bc,kc,N)
        record('trace_linear_rectangle_cut',s,abs(m-mc),norm1(A-Ac,N)+norm1(B-Bc,N)+2*kcut)
        e=.4; FA,FB=filt(E,U,I,e),filt(E,U,J,e)
        D=sum(miss(E,e,z0) for z0 in I+J)/N
        record('sharp_smooth_rectangle',s,abs(m-mass(FA,FB,k,N)),D)
    # independent perturbation of the same realization; current vertices fixed
    dv=rng.normal(size=N)*.13
    hp=h+np.diag(np.repeat(dv,2)); Ep,Up=eigh(hp); Vp=Up.conj().T@k@Up; dp=np.diag(Up.conj().T@d@Up).real
    delta=2*np.sum(abs(dv))/N
    for e,b in [(.15,.2),(.5,.7),(1.2,2.)]:
        a=1/(sqrt(2*pi)*e); K=1/b+2/b**2
        f,fp=occ(E,e),occ(Ep,e)
        F,Fp=mat(E,U,lambda x:occ(x,e)),mat(Ep,Up,lambda x:occ(x,e))
        D,Dp=miss(E,e)/N,miss(Ep,e)/N
        record('smoothed_operator_trace_lip',s,norm1(F-Fp,N),a*delta)
        record('mismatch_trace_lip',s,abs(D-Dp),a*delta)
        I,J=(-1.,0.),(0.,1.)
        R=mass(filt(E,U,I,e),filt(E,U,J,e),k,N);Rp=mass(filt(Ep,Up,I,e),filt(Ep,Up,J,e),k,N)
        record('smooth_rectangle_trace_lip',s,abs(R-Rp),4*a*delta)
        H,Hp=heat(E,V,b,N),heat(Ep,Vp,b,N)
        record('heat_trace_lip',s,abs(H-Hp),2*sqrt(2/pi)/b*delta)
        S,Sp=response(E,V,d_diag,f,b,N),response(Ep,Vp,dp,fp,b,N)
        record('smooth_abel_trace_lip',s,abs(S-Sp),(K*a+4/b**3)*delta)
        sharp=(E<0).astype(float); SS=response(E,V,d_diag,sharp,b,N)
        record('sharp_smooth_abel',s,abs(SS-S),K*D)
        record('abel_contact_vs_optical',s,abs(S-optical_response(E,V,f,b,N)),1e-9)
        record('sharp_abel_contact_vs_optical',s,abs(SS-optical_response(E,V,sharp,b,N)),1e-9)
    # exact position commutator and deterministic finite-volume infrared bounds
    Z=np.diag(z); Zb=U.conj().T@Z@U; gap=E[:,None]-E[None,:]
    record('position_commutator',s,np.linalg.norm(V-1j*gap*Zb,'fro')/sqrt(N),1e-9)
    for r in [.2,.6,1.5]:
        mask=(E[:,None]<0)&(E[None,:]>=0)&(-gap<=r)&(-gap>0)
        opt=np.sum((-gap[mask])*abs(Zb[mask])**2)/N
        count=np.count_nonzero((E>=-r)&(E<0))/N
        record('finite_volume_optical_mass',s,float(opt),r*np.max(abs(z))**2*count)
        inside=abs(E)<=r; joint=np.sum(abs(V[np.ix_(inside,inside)])**2)/N
        record('finite_volume_joint_square',s,float(joint),(2*r)**2*np.max(abs(z))**2*np.count_nonzero(inside)/N)
# scalar smoothing integral and elementary tent-mass identity
scalar=[]
for e in [.001,.05,.5,2.]:
    val=2*quad(lambda y:ndtr(-y),0,np.inf,epsabs=1e-12)[0]*e
    err=abs(val-e*sqrt(2/pi)); assert err<1e-11
    scalar.append(dict(test='gaussian_mismatch_integral',epsilon=e,error=err))
for c,Q in [(.2,.001),(1.,.5),(10.,.02),(100.,.9)]:
    A=sqrt(c*Q/2); val=2*quad(lambda y:A-c*y,0,A/c,epsabs=1e-12)[0]
    err=abs(val-Q/2); assert err<1e-12
    scalar.append(dict(test='pointwise_tent_bound_equality',c=c,Q=Q,error=err))
# Analytic schedules: volumes are counts, not allocated arrays or simulated data.
schedules=[]
for n in [2,10,100,1000]:
    Lr=4*ceil(n**(10/3)); Lh=4*n*n; La=4*ceil(n**4*log(n+1)**(1/3))
    schedules.append(dict(n=n,rectangle_side=Lr,rectangle_sites=Lr**3,old_rectangle_total_sites=64*n**18,
        heat_side=Lh,heat_sites=Lh**3,old_heat_total_sites=64*n**10,
        abel_side=La,abel_sites=La**3,old_abel_total_sites=64*n**12*ceil(8*n**4*log(n+1))))
result=dict(date='2026-12-09 KST',seed=20261209,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
    finite_check_count=len(checks),scalar_check_count=len(scalar),finite_checks=checks,scalar_checks=scalar,analytical_schedules=schedules,
    limitations='Ordinary finite double-precision checks. No empirical concentration probabilities or infinite sequences were evaluated. No external solver.')
(ROOT/'data/r28_verification.json').write_text(json.dumps(result,indent=2)+'\n')
print('PASS',len(checks),'finite matrix inequalities;',len(scalar),'scalar identities')
print('maximum optical-vs-contact error',max(c['error'] for c in checks if 'contact_vs_optical' in c['test']))
