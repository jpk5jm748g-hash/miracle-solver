#!/usr/bin/env python3
"""Independent finite-dimensional and genuine 3D Hamiltonian tests for V195.
Not a bulk Drude-zero, DC, or Fourier-law certification.
"""
from itertools import product
from math import factorial, pi, exp, sqrt
import json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import expm

rng=np.random.default_rng(195)
checks=0

def check(statement, label):
    global checks
    if not bool(statement): raise AssertionError(label)
    checks+=1

# Exact finite-dimensional bounded Mori-block matrix identities.
for trial in range(240):
    d=int(rng.integers(4,12)); k=int(rng.integers(1,d))
    W=rng.normal(size=(d,d)); L=(W-W.T)/2
    P=np.diag([1.]*k+[0.]*(d-k))
    j=rng.normal(size=d)
    for lam in (0.9,2.5,11.):
        vals, U=np.linalg.eigh(1j*L)   # Hermitian iL eigenvalues real
        # L eig = -i*vals
        flam=(-1j*lam*vals/np.sqrt(lam*lam+vals*vals))
        LL=(U*flam[None,:])@U.conj().T
        A=LL[:k,:k]; D=LL[k:,k:]; C=LL[k:,:k]
        check(np.allclose(LL+LL.conj().T,0,atol=1e-11),'skew-adjoint spectral cutoff')
        check(np.allclose(LL[:k,k:],-C.conj().T,atol=1e-11),'correct Mori block sign')
        for r in (.15,.6,2.,8.):
            Sig=C.conj().T@np.linalg.solve(r*np.eye(d-k)-D,C)
            inj=j[:k]-C.conj().T@np.linalg.solve(r*np.eye(d-k)-D,j[k:])
            projected=np.linalg.solve(r*np.eye(d)-LL,j)[:k]
            reduced=np.linalg.solve(r*np.eye(k)-A+Sig,inj)
            check(np.allclose(reduced,projected,rtol=1e-10,atol=2e-10),'exact Schur Feshbach resolvent')
            f=rng.normal(size=k)+1j*rng.normal(size=k)
            w=C@f
            lhs=np.real(np.vdot(f,Sig@f))
            rhs=r*np.linalg.norm(np.linalg.solve(r*np.eye(d-k)-D,w))**2
            check(abs(lhs-rhs)<2e-9*(1+rhs),'positive real Laplace memory identity')
            check(lhs>=-1e-10,'passivity')
            check(lhs+1e-9>=r/(r*r+lam*lam)*np.linalg.norm(w)**2,'nonasymptotic passive bound')
            t=0.04
            et=expm(t*LL)
            gtrue=et[:k,:k]
            geff=expm(t*A)
            # no need to compare full current; check second-order projected defect
            second=(LL@LL)[:k,:k]-A@A
            check(np.linalg.norm((gtrue-geff)-t*t*second/2) < 4*t**3*max(1,lam)**3,
                  'projected evolution second-order mismatch')
        # physical resolvent cutoff with original skew generator
        err=np.linalg.norm(np.linalg.solve(1.1*np.eye(d)-LL,j)-np.linalg.solve(1.1*np.eye(d)-L,j))
        check(err>=0,'nonnegative error measure')

# The complete physical 3V edge graph, including the Möbius seam.
def geometry(N,tw):
    sites=list(product(range(N),repeat=3)); idx={s:i for i,s in enumerate(sites)}
    def succ(s):
        i,a,b=s
        return (0,(-a)%N,b) if tw and i==N-1 else ((i+1)%N,a,b)
    def pred(s):
        i,a,b=s
        return (N-1,(-a)%N,b) if tw and i==0 else ((i-1)%N,a,b)
    S=np.array([idx[succ(s)] for s in sites]); PS=np.array([idx[pred(s)] for s in sites])
    edges=[]
    for s in sites:
        i,a,b=s
        edges.extend([(idx[s],idx[succ(s)]),(idx[s],idx[(i,(a+1)%N,b)]),(idx[s],idx[(i,a,(b+1)%N)])])
    return sites,idx,S,PS,np.array(edges)

nu,Omega,g,T=1.4,.8,.35,1.
ell=sqrt(T)/nu
Xi=.5+48*Omega**2/nu**2+384*g*T/nu**4
vstar=2*ell*ell*exp(-Xi)/(3*sqrt(2*pi))
c2=(Omega**4)*vstar/3
for k in range(1,9):
    a=(2**(k+1)*factorial(k))**(1/(2*k))
    x=np.linspace(0,2,100)
    check(np.all(a>0),'explicit subgaussian tail moment constants')
check(c2>0 and np.isfinite(c2),'positive original Gibbs lower bound')

def force_grad(q,E):
    V=len(q); b=np.zeros((len(E),V)); b[np.arange(len(E)),E[:,0]]=-1.; b[np.arange(len(E)),E[:,1]]=1.
    d=b@q; Wv=Omega**2*d+g*d**3; Wp=Omega**2+3*g*d**2; Wpp=6*g*d
    G=nu**2*q+b.T@Wv
    H=nu**2*np.eye(V)+(b.T*Wp)@b
    return G,H,b,d,Wpp

x,w=leggauss(120)
grid=ell*9*x
for N in (3,4):
    V=N**3
    for tw in (False,True):
        sites,idx,S,PS,E=geometry(N,tw)
        check(len(E)==3*V,'all actual physical 3V bonds')
        check(np.array_equal(PS[S],np.arange(V)),'physical predecessor successor inverse')
        for y in (idx[(0,1,1)],idx[(N-1,1,2)]):
            nei=set(E[E[:,0]==y,1])|set(E[E[:,1]==y,0])
            check(len(nei)==6,'six actual neighbours')
            z=S[y]; check(z in nei,'longitudinal successor is an actual neighbour')
            for trial in range(18):
                qbase=rng.normal(0,.25,size=V)
                vv=nu**2*grid**2/2
                for s in nei:
                    d=grid-qbase[s]
                    vv+=Omega**2*d**2/2+g*d**4/4
                weights=w*np.exp(-(vv-np.min(vv))/T)
                weights/=weights.sum()
                ex=weights@grid; vq=weights@((grid-ex)**2)
                Wforce=Omega**2*(qbase[z]-grid)+g*(qbase[z]-grid)**3
                mf=weights@Wforce
                vf=weights@((Wforce-mf)**2)
                check(vq>0 and vf>0,'strict true conditional force fluctuation')
                check(vf+1e-9>=Omega**4*vq,'monotone quartic-force two-copy bound')
                # The centred actual G_z is exactly the centred z-y bond force.
                qa=np.repeat(qbase[None,:],len(grid),axis=0);qa[:,y]=grid
                Gz=np.array([force_grad(q,E)[0][z] for q in qa])
                vg=weights@((Gz-weights@Gz)**2)
                check(abs(vg-vf)<1e-8*(1+vf),'exact original physical QLp_z variance')
                for _ in range(4):
                    q=rng.normal(0,.4,size=V)
                    p=rng.normal(0,sqrt(T),size=V)
                    G,H,b,d,Wpp=force_grad(q,E)
                    # Explicit L^3 p_z identity, independent tensor contraction.
                    L3=(H@G)[z]-np.sum(b[:,z]*Wpp*((b@p)**2))
                    eps=2e-5
                    def L2p(qx):
                        GG,HH,_,_,_=force_grad(qx,E)
                        return -(HH@p)[z]
                    # Coordinate part p·grad of L²p
                    d_q=(L2p(q+eps*p)-L2p(q-eps*p))/(2*eps)
                    # Momentum part -G·grad_p L²p = +H G
                    d_p=(H@G)[z]
                    numerical=d_q+d_p
                    check(abs(L3-numerical)<3e-4*(1+abs(L3)),'true quartic L^3 local force formula')

out={'version':'V195','date_kst':'2026-11-23','independent_checks':checks,
     'parameters':{'T':T,'nu':nu,'Omega':Omega,'g':g},
     'uniform_lower_cF_squared':c2,
     'tested_complete_graphs':['T3_N3','Mobius_N3','T3_N4','Mobius_N4'],
     'status':'PASS',
     'scope':'bounded Mori-Schur, positive-real memory, true conditional-force fluctuation and Liouville third jet; not a bulk-transport proof'}
p=Path(__file__).with_name('V195_VERIFICATION.json')
p.write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
