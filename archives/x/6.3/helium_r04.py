#!/usr/bin/env python3
"""Cone-polynomial proposals and exact packed integer continuum certificates."""
import math,json,sys,time
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.special import roots_laguerre,roots_legendre,eval_genlaguerre,eval_jacobi,eval_legendre
from scipy.linalg import eigh
import hylleraas_cert as h
import helium_r03 as r3

def pmul(p,q):
    if not p or not q:return {}
    da=math.lcm(*(F(v).denominator for v in p.values()));db=math.lcm(*(F(v).denominator for v in q.values()))
    a={k:int(v*da) for k,v in p.items()};b={k:int(v*db) for k,v in q.items()}
    maxima=[max(k[i] for k in a)+max(k[i] for k in b) for i in range(3)]
    R=maxima[1]+1; S=maxima[2]+1
    bound=min(len(a),len(b))*max(map(abs,a.values()))*max(map(abs,b.values()))
    nbytes=(bound.bit_length()+9)//8;bits=8*nbytes;base=1<<bits;half=base//2
    N=(maxima[0]+1)*R*S
    def pack(p):
        pos=bytearray(N*nbytes);neg=bytearray(N*nbytes)
        for (i,j,k),v in p.items():
            ix=((i*R+j)*S+k)*nbytes
            (pos if v>=0 else neg)[ix:ix+nbytes]=abs(v).to_bytes(nbytes,'little')
        return int.from_bytes(pos,'little')-int.from_bytes(neg,'little')
    z=pack(a)*pack(b);raw=(z%(1<<(bits*N))).to_bytes(N*nbytes,'little');out={};den=da*db;carry=0
    for ix in range(N):
        v=int.from_bytes(raw[ix*nbytes:(ix+1)*nbytes],'little')+carry
        carry=int(v>=half)
        if carry:v-=base
        if v:
            i,j=divmod(ix,R*S);j,k=divmod(j,S);out[i,j,k]=F(v,den)
    assert carry==int(z<0)
    return out
oldmul=h.pmul;h.pmul=pmul

def testmul():
    import random
    rng=random.Random(2718)
    for _ in range(20):
        pp=[{tuple(rng.randrange(5) for i in range(3)):F(rng.randrange(-40,41),rng.randrange(1,11)) for _ in range(30)} for j in range(2)]
        assert pmul(*pp)==oldmul(*pp)
    print('packed product 20 exact comparisons PASS',flush=True)
@lru_cache(None)
def jacobi_coeff(j,k):
    v=[0]*(j+1)
    for i in range(j+1):
        a=math.comb(j,i)*math.comb(j+2*k+2,j-i)
        for l in range(j-i+1):v[i+l]+=a*math.comb(j-i,l)*(-1)**(j-i-l)
    return v
@lru_cache(None)
def legendre_coeff(k):
    return {k-2*i:F((-1)**i*math.factorial(2*k-2*i),2**k*math.factorial(i)*math.factorial(k-i)*math.factorial(k-2*i)) for i in range(k//2+1)}
def expansion(n,j,k,z):
    d=j+k; alpha=2*d+5
    L=[F((-1)**i*math.comb(n+alpha,n-i),math.factorial(i))*(2*z)**i for i in range(n+1)]
    return {(i+j-l,l+k-m,m):a*b*c for i,a in enumerate(L) for l,b in enumerate(jacobi_coeff(j,k)) for m,c in legendre_coeff(k).items() if a*b*c}

def propose(deg,parity,z,M,target):
    nrad=max(30,deg+8); nang=max(20,deg+3)
    a,wa=roots_laguerre(nrad);b,wb=roots_legendre(nang);c,wc=roots_legendre(nang)
    a=a/(2*float(z));wa=wa/(2*float(z));b=(b+1)/2;wb=wb/2
    s,x,y=np.meshgrid(a,b,c,indexing='ij');u=s*x;t=u*y
    W=(s*s-t*t)*u/4;wt=np.sqrt(wa[:,None,None]*wb[None,:,None]*wc[None,None,:]*s*u*W).ravel()
    s,x,y,u,t=map(np.ravel,(s,x,y,u,t));r1=(s+t)/2;r2=(s-t)/2
    zf=float(z);a=2*zf*s
    ex=[(n,j,k) for k in range(parity,deg+1,2) for j in range(deg-k+1) for n in range(deg-k-j+1)]
    A=np.empty((len(s),len(ex)),order='F');B=np.empty_like(A)
    for l,(n,j,k) in enumerate(ex):
        d=j+k; alpha=2*d+5
        L=eval_genlaguerre(n,alpha,a);Lp=-2*zf*eval_genlaguerre(n-1,alpha+1,a) if n else np.zeros_like(s);Lpp=(2*zf)**2*eval_genlaguerre(n-2,alpha+2,a) if n>=2 else np.zeros_like(s)
        F0=s**d*L;F1=s**d*(Lp+(d/s-zf)*L);F2=s**d*(Lpp+2*(d/s-zf)*Lp+(d*(d-1)/s**2-2*zf*d/s+zf*zf)*L)
        J=eval_jacobi(j,0,2*k+2,2*x-1);Jp=(j+2*k+3)*eval_jacobi(j-1,1,2*k+3,2*x-1) if j else np.zeros_like(s);Jpp=(j+2*k+3)*(j+2*k+4)*eval_jacobi(j-2,2,2*k+4,2*x-1) if j>=2 else np.zeros_like(s)
        G=x**k*J;Gp=x**k*Jp+k*x**(k-1)*J;Gpp=x**k*Jpp+2*k*x**(k-1)*Jp+k*(k-1)*x**(k-2)*J
        P=eval_legendre(k,y);Pp=(k+1)/2*eval_jacobi(k-1,1,1,y) if k else np.zeros_like(s);Ppp=(k+1)*(k+2)/4*eval_jacobi(k-2,2,2,y) if k>=2 else np.zeros_like(s)
        f=F0*G*P;Fs=F1*G-F0*x/s*Gp
        ds=Fs*P;dt=F0*G/u*Pp;du=F0/s*Gp*P-F0*G*y/u*Pp
        dss=(F2*G-2*F1*x/s*Gp+F0/s**2*(x*x*Gpp+2*x*Gp))*P
        dtt=F0*G/u**2*Ppp
        duu=F0/s**2*Gpp*P-2*F0/s*Gp*y/u*Pp+F0*G/u**2*(2*y*Pp+y*y*Ppp)
        dsu=(F1/s*Gp-F0/s**2*(Gp+x*Gpp))*P-Fs*y/u*Pp
        dtu=F0/s*Gp/u*Pp-F0*G/u**2*(Pp+y*Ppp)
        d1=ds+dt;d2=ds-dt
        H=-(dss+dtt+duu)-d1/r1-d2/r2-2*du/u-(s*t+u*u)/(2*r1*u)*(dsu+dtu)-(-s*t+u*u)/(2*r2*u)*(dsu-dtu)-2*(1/r1+1/r2)*f+f/u
        if M:H-=(2*(dss+dtt)+(r1*r1+r2*r2-u*u)/(r1*r2)*(dss-dtt)+2*d1/r1+2*d2/r2)/(2*float(M))
        A[:,l]=wt*f;B[:,l]=wt*(H-target*f)
    norms=np.linalg.norm(A,axis=0);A/=norms;B/=norms
    S=A.T@A; C=B.T@B; del A,B
    ev,vec=eigh(C,S,subset_by_index=[0,0],check_finite=False)
    co=vec[:,0]/norms;poly={}
    for a,v in zip(ex,co):
        v=F(float(v))
        for p,w in expansion(*a,z).items():poly[p]=poly.get(p,F(0))+v*w
    mx=max(map(abs,poly.values()));out_ex=sorted(poly);out_co=[round(poly[a]/mx*10**42) for a in out_ex]
    return out_ex,out_co,len(ex),float(ev[0]),float(np.linalg.cond(S))

def plus(*args):
    out={}
    for p,c in args:
        for k,v in p.items():out[k]=out.get(k,F(0))+c*v
    return {k:v for k,v in out.items() if v}
def diff(p,axis):
    out={}
    for k,v in p.items():
        if k[axis]:
            a=list(k);a[axis]-=1;out[tuple(a)]=v*k[axis]
    return out
def hnum_dict(f,z,M=None):
    ds=lambda p:plus((diff(p,0),1),(p,-z));dt=lambda p:diff(p,2);du=lambda p:diff(p,1)
    d1=lambda p:plus((ds(p),1),(dt(p),1));d2=lambda p:plus((ds(p),1),(dt(p),-1))
    # small fixed factors, direct sparse product is faster here
    s={(1,0,0):F(1)};u={(0,1,0):F(1)};t={(0,0,1):F(1)}
    m=oldmul;r1=plus((s,F(1,2)),(t,F(1,2)));r2=plus((s,F(1,2)),(t,-F(1,2)));r12=m(r1,r2);w=m(r12,u)
    S=m(s,t);U=m(u,u)
    H=plus((m(w,plus((ds(ds(f)),1),(dt(dt(f)),1),(du(du(f)),1))),-1),
           (m(m(r2,u),d1(f)),-1),(m(m(r1,u),d2(f)),-1),(m(r12,du(f)),-2),
           (m(m(r2,plus((S,1),(U,1))),d1(du(f))),-F(1,2)),
           (m(m(r1,plus((S,-1),(U,1))),d2(du(f))),-F(1,2)),(m(m(s,u),f),-2),(m(r12,f),1))
    if M:
        recoil=plus((m(w,plus((d1(d1(f)),1),(d2(d2(f)),1))),1),
          (m(m(u,plus((m(r1,r1),1),(m(r2,r2),1),(U,-1))),d1(d2(f))),1),
          (m(m(r2,u),d1(f)),2),(m(m(r1,u),d2(f)),2))
        H=plus((H,1),(recoil,-1/(2*M)))
    return H

def certify(ex,co,M,z,beta):
    r3.configure(z)
    f={tuple(k):F(v) for k,v in zip(ex,co) if v};p=hnum_dict(f,z,M)
    den=h.I(oldmul(pmul(f,f),h.dict_poly(h.w)));e=h.I(pmul(f,p))/den
    q=h.norm_h2(p);v=q[1]/den-e*e
    assert den>0 and v>=0 and e<beta
    return e,v,e-v/(beta-e)

def check_hnum():
    for M in (None,F(7294)):
        for z in (F(1),F(2)):
            r3.configure(z);f=3*h.ss**2*h.uu-7*h.tt**2+h.ss*h.tt
            assert hnum_dict(h.dict_poly(f),z,M)==h.dict_poly(r3.hnum(f,M))
    print('direct H numerator 4 exact comparisons PASS',flush=True)

def run(deg,p,z,M):
    beta=F(-17,8) if p else -F(67,30)
    target=(-2.174930190 if M else -2.17522937823679) if p else (-2.9033045577 if M else -2.903724377034119)
    print('start',deg,p,z,M,flush=True);t=time.monotonic()
    path=Path(f'he_r04_{deg}_{p}_{"finite" if M else "inf"}.json')
    if path.with_suffix('.proposal').exists():
        old=json.loads(path.with_suffix('.proposal').read_text());ex,co,n,obj,cond=old['exponents'],old['coefficients'],old['basis_size'],old['objective'],old['overlap_condition']
    else:ex,co,n,obj,cond=propose(deg,p,z,M,target)
    print('proposal',n,obj,'cond',cond,'secs',time.monotonic()-t,flush=True)
    path=Path(f'he_r04_{deg}_{p}_{"finite" if M else "inf"}.json')
    rec={'degree':deg,'parity':p,'zeta':str(z),'mass':str(M) if M else 'infinite','basis_size':n,'objective':obj,'overlap_condition':cond,'beta':str(beta),'exponents':ex,'coefficients':co}
    path.with_suffix('.proposal').write_text(json.dumps(rec))
    e,v,L=certify(ex,co,M,z,beta)
    rec.update({'rayleigh':str(e),'variance_upper':str(v),'variance_decimal':float(v),'lower':str(h.floor12(L)),'upper':str(h.ceil12(e)),'interval':[float(h.floor12(L)),float(h.ceil12(e))]})
    path.write_text(json.dumps(rec,indent=2)+'\n');path.with_suffix('.proposal').unlink()
    print('CERTIFIED',rec['interval'],float(v),'seconds',time.monotonic()-t,flush=True)
if __name__=='__main__':
    testmul();check_hnum()
    for arg in sys.argv[1:]:
        d,p,m,z=arg.split(',');run(int(d),int(p),F(z),F('7294.29954171') if m=='finite' else None)
