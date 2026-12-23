"""R27 reproducibility: exact rational barrier inequalities, exact integer
separation selection, and floating-point consistency of finite-volume certificates.
No simulation of an infinite dc limit, no external solver, no interval eigensolver.
"""
from fractions import Fraction as Q
from pathlib import Path
from itertools import product
from math import pi, sqrt, log
import json, platform
import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.integrate import quad
ROOT=Path(__file__).resolve().parents[1]
K=65536
rng=np.random.default_rng(20261202)
barriers=[]; selections=[]; finite=[]; diagnostics=[]
# Exact rational inequalities at the smallest permitted M (the bounds decrease with M).
for d in [2,4,8,16,32,64,128,256]:
    M=K*(d+1); b=Q(1,2**d*M**(d-1)); delta=b/512
    tail=(1-Q(14,M))**(-d-1)-1
    # Bound the Schur shift and high-block leakage using b<=1/8, so no huge fraction needed.
    shift=25*(2+Q(1,512))/((M-7-Q(2,8)-Q(1,4096))*(M-7))
    high=Q(5,1)/(M-7-Q(2,8)-Q(1,4096))
    exterior=Q(50,8)*Q(2048,M)**d/M**2
    current=Q(31,16)*(Q(d,2)-Q(7*d,128))-Q(1,14)
    assert tail<Q(1,512) and shift<Q(1,512) and high<Q(1,512)
    assert 2*(Q(1,252)**2+high**2)<Q(1,128**2)
    assert exterior<Q(1,128) and current>1
    barriers.append(dict(d=d,M=M,tail_over_b=float(tail),shift_over_b=float(shift),high_block_norm_bound=float(high),exterior_over_b_squared=float(exterior),projected_current_over_b_bound=float(current)))
# b=2^-n. Maximal even d is selected without floating-point logarithms.
for n in [256,512,1024,2048,4096,8192,16384]:
    def ok(d):return 2**d*(K*(d+1))**(d-1)<=2**n
    d=2
    assert ok(d)
    while ok(d+2):d+=2
    assert ok(d) and not ok(d+2)
    if d>=64:
        # M^{d-1}=2^{n-d}; upper bound using integers only.
        assert (2*K*(d+3))**(d-1)>=2**(n-d)
        assert (2*K*(d+3))**2<=2**(d-1)
    x=n*log(2); M=2**((n-d)/(d-1))
    selections.append(dict(n=n,d=d,M_approx=M,upper_bound_applicable=d>=64,asymptotic_d_over_x_logx=d*log(x)/x))

sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]],complex); sz=np.diag([1.,-1.]); ident=np.eye(2)
hops=[(sz-1j*sx)/2,(sz-1j*sy)/2,sz/2]
def model(shape,L,s):
    sites=list(product(*(range(n) for n in shape))); ids={p:i for i,p in enumerate(sites)}; N=len(sites)
    h=np.zeros((2*N,2*N),complex); k=h.copy(); d=h.copy(); cut=h.copy(); ck=h.copy(); cd=h.copy()
    for p,i in ids.items():
        a=slice(2*i,2*i+2);h[a,a]=s*rng.normal()*ident-2*sz
        for j in range(3):
            q=tuple(p[l]+(j==l) for l in range(3))
            if q not in ids:continue
            z=slice(2*ids[q],2*ids[q]+2);T=hops[j]*np.exp(1j*pi/2*p[0]*(j==1));h[a,z]=T;h[z,a]=T.conj().T
            if j==2:k[a,z]=1j*T;k[z,a]=k[a,z].conj().T;d[a,z]=-T;d[z,a]=d[a,z].conj().T
            if any(p[l]//L!=q[l]//L for l in range(3)):
                cut[a,z]=h[a,z];cut[z,a]=h[z,a];ck[a,z]=k[a,z];ck[z,a]=k[z,a];cd[a,z]=d[a,z];cd[z,a]=d[z,a]
    return N,(h,k,d),(h-cut,k-ck,d-cd)
def norm2(X,N):return float(np.linalg.norm(X,'fro')/sqrt(N))
def norm1(X,N):return float(np.linalg.svd(X,compute_uv=False).sum()/N)
def proj(E,U,I):return (U*((E>I[0])&(E<=I[1])))@U.conj().T
def f(E,e):
    y=np.clip(E/e,-1.,1.)
    return np.clip(.5-(35/32)*(y-y**3+3*y**5/5-y**7/7),0.,1.)
def gp(E,e):
    y=np.clip(E/e,-1.,1.);return (35/32)/e*(1-y*y)**3
for s,shape in [(0.25,(8,4,4)),(1.,(4,8,4)),(4.,(4,4,8)),(128.,(4,4,8))]:
    L=4; N,(h,k,d),(hp,kp,dp)=model(shape,L,s)
    E,U=eigh(h);Ep,Up=eigh(hp); V=U.conj().T@k@U;Vp=Up.conj().T@kp@Up
    w=E[:,None]-E[None,:];wp=Ep[:,None]-Ep[None,:]
    hcut=norm1(h-hp,N);kcut=norm1(k-kp,N);kcut2=norm2(k-kp,N)
    assert hcut<=6/L+1e-9 and kcut<=2/L+1e-9 and kcut2<=1/sqrt(L)+1e-9
    for I,J in [((-1.,0.),(0.,1.)),((-.3,.3),(-.3,.3)),((-3.,-1.),(-1.,2.))]:
        A,B=proj(E,U,I),proj(E,U,J);Ap,Bp=proj(Ep,Up,I),proj(Ep,Up,J)
        m=norm2(A@k@B,N)**2;mp=norm2(Ap@kp@Bp,N)**2
        bound=norm2(A-Ap,N)+norm2(B-Bp,N)+kcut2
        err=abs(sqrt(m)-sqrt(mp));assert err<=bound+1e-10
        # Independent eigenbasis rectangle sum.
        direct=float(np.sum(abs(V[np.ix_((E>I[0])&(E<=I[1]),(E>J[0])&(E<=J[1]))])**2)/N)
        assert abs(m-direct)<1e-10
        finite.append(dict(test='rectangle',s=s,I=I,J=J,mass=m,cut_mass=mp,sqrt_error=err,sample_bound=bound))
    for b in [.2,1.,3.]:
        H=float(np.sum(abs(V)**2*np.exp(-w*w/(2*b*b)))/N);Hp=float(np.sum(abs(Vp)**2*np.exp(-wp*wp/(2*b*b)))/N)
        bound=2*kcut+2*sqrt(2/pi)/b*hcut
        assert 0<=H<=1+1e-9 and 0<=Hp<=1+1e-9 and abs(H-Hp)<=bound+1e-9
        finite.append(dict(test='heat',s=s,b=b,heat=H,cut_heat=Hp,error=abs(H-Hp),sample_bound=bound))
    # Check pointwise identity at finite volume with exact sample Fermi projectors.
    for e in [.15,.5,1.]:
        occ=f(E,e); q=np.divide(occ[:,None]-occ[None,:],-w,out=np.broadcast_to(gp(E,e)[:,None],w.shape).copy(),where=abs(w)>1e-11)
        mass=q*abs(V)**2/(2*N);same=E[:,None]*E[None,:]>0
        W=float(np.trace((U*(E<0))@U.conj().T@d).real/(2*N));We=float(np.trace((U*occ)@U.conj().T@d).real/(2*N))
        Ash=float(mass[same].sum());cross=(E[:,None]<0)!=(E[None,:]<0)
        strict=float(np.divide(abs(V)**2*cross,2*N*abs(w),out=np.zeros_like(w),where=abs(w)>1e-11).sum())
        assert abs(We-mass.sum())<1e-8 and abs(W-strict)<1e-8 and We-Ash<=strict+1e-8
        assert abs(W-We)<=np.sum(abs((E<0).astype(float)-occ))/(2*N)+1e-9
        finite.append(dict(test='same_side',s=s,epsilon=e,sharp_mass=W,smooth_mass=We,same_side=Ash,sharp_crossing=strict,finite_drude=W-strict))
# R26's abstract ray measure (zero diagonal, nonzero sharp atom) is intentionally not a Weyl model.
# Smooth triangular g in scaled coordinates. q integrated over same-sign rays.
for eps in [.5,.05,.005,.0005]:
    def F(x):z=min(1.,max(0.,x));return z-z*z/2
    v=quad(lambda x:(F(2*x)-F(x))/x if x else 1.,0,1,points=[.5],epsabs=1e-12)[0]/2
    assert abs(v-log(2)/4)<1e-12
    diagnostics.append(dict(epsilon=eps,same_side_mass=v,exact=log(2)/4,diagonal_mass=0.))
result=dict(scope='Exact finite rational/integer inequalities and ordinary floating-point finite-matrix diagnostics. No thermodynamic or dc simulation, no solver certification of eigenvalues.',python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,seed=20261202,barriers=barriers,selections=selections,finite=finite,abstract_ray=diagnostics,counts=dict(exact_barrier=len(barriers),exact_selection=len(selections),finite_matrix=len(finite),abstract_ray=len(diagnostics)))
(ROOT/'data/r27_verification.json').write_text(json.dumps(result,indent=2)+'\n')
print(result['counts'])
print('max relative tail bound:',max(x['tail_over_b'] for x in barriers))
print('largest exact separation:',selections[-1]['d'])
print('max absolute heat error:',max(x['error'] for x in finite if x['test']=='heat'))
print('max open-block Drude roundoff:',max(abs(x['finite_drude']) for x in finite if x['test']=='same_side'))
