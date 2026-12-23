"""Independent float quadrature of the exact clean switched quantum response and strong-damping coefficient."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from pathlib import Path
import csv
P=Path(__file__).parent
mu=np.sqrt(2)+.002

def vectors(k):
    u,v,w=k.T;z=np.zeros_like(u)
    d=np.stack([2-np.cos(u),-np.sin(u),3-np.cos(v)-np.cos(w)],axis=-1)
    dy=np.stack([z,z,np.sin(v)],axis=-1);dyy=np.stack([z,z,np.cos(v)],axis=-1)
    vx=np.stack([np.sin(u),-np.cos(u),z],axis=-1)
    return d,dy,dyy,vx

def outer(a,b):return a[..., :,None]*b[...,None,:]
def crossmat(a):
    x,y,z=a.T;o=np.zeros_like(x)
    return np.stack([o,-z,y,z,o,-x,-y,x,o],axis=-1).reshape(-1,3,3)
def R(s,d,p,q):
    e=np.einsum('ni,ni->n',d,d);e1=2*np.einsum('ni,ni->n',d,p);e2=2*(np.einsum('ni,ni->n',p,p)+np.einsum('ni,ni->n',d,q))
    den=(s*s+4*e)[:,None,None];a=4*e1[:,None,None];b=4*e2[:,None,None]
    num=s*s*np.eye(3)[None]+4*outer(d,d)-2*s*crossmat(d)
    num1=4*(outer(d,p)+outer(p,d))-2*s*crossmat(p)
    num2=4*(outer(d,q)+2*outer(p,p)+outer(q,d))-2*s*crossmat(q)
    r=num/den;r1=(num1-a*r)/den;r2=(num2-b*r-2*a*r1)/den
    return r,r1,r2

def integrand(k,eta):
    d,p,q,v=vectors(k); n=d/np.linalg.norm(d,axis=-1)[:,None]
    vals=[]
    for s in [eta,-eta]:
        a,a1,_=R(s,d,p,q);_,b1,b2=R(2*s,d,p,q)
        vv=np.einsum('nij,nj->ni',a1@b1+a@b2,v)
        vals.append(np.einsum('ni,ni->n',n,vv))
    # Odd part of eta^2 chi kernel, divided by eta. (f_plus-f_minus) multiplies this.
    return -(vals[0]-vals[1])/(4*eta)

def pocket(N):
    z,wz=leggauss(N); ph=2*np.pi*(np.arange(2*N)+.5)/(2*N)
    zz,pp=np.meshgrid(z,ph,indexing='ij');dirs=np.stack([np.sqrt(1-zz**2)*np.cos(pp),np.sqrt(1-zz**2)*np.sin(pp),zz],axis=-1).reshape(-1,3)
    lo=np.zeros(len(dirs));hi=np.full(len(dirs),.2)
    for j in range(55):
        mid=(lo+hi)/2;d,*_=vectors(dirs*mid[:,None]);inside=np.sum(d*d,axis=1)<mu**2;lo=np.where(inside,mid,lo);hi=np.where(inside,hi,mid)
    x,wx=leggauss(N);r=(lo+hi)/2;rr=r[:,None]*(x+1)/2
    points=(dirs[:,None,:]*rr[:,:,None]).reshape(-1,3)
    ww=(np.repeat(wz,2*N)[:,None]*np.pi/N*(r[:,None]/2)*wx[None,:]*rr**2).ravel()/(2*np.pi)**3
    return points,ww

def bcd(k):
    u,v,w=k.T;d,*_=vectors(k);e=np.linalg.norm(d,axis=1)
    return (2*np.cos(u)-1)/(2*e**3)*(np.cos(v)-3*d[:,2]*np.sin(v)**2/e**2)
rows=[]
for N in [16,24]:
    k,ww=pocket(N);D=ww@bcd(k);assert 8.91436219e-7<D<8.95636858e-7
    n=2*N;x=2*np.pi*(np.arange(n)+.5)/n-np.pi
    kk=np.stack(np.meshgrid(x,x,x,indexing='ij'),axis=-1).reshape(-1,3)
    for eta in [.1,.03,.01,.003,.001,.0003,.0001,1e-5,1e-6]:
        res=ww@integrand(k,eta)-np.mean(integrand(kk,eta));err=abs(res-D)
        rows.append([N,eta,D,res,err]);print('bulk',N,eta,D,res,err)
        assert err<=3840*eta**2/(1-4*eta**2)
with open(P/'clean_bulk_v7.csv','w') as f:
    w=csv.writer(f);w.writerow(['angular_order','eta','BCD_pocket','eta_chi','abs_diff']);w.writerows(rows)
# Strong damping: terminal groups from existing V5 device, not a bulk nonlinear transport model.
from device_model_v5 import H, N, masks, labels, A1, A0, mu as mud, lap
M0=mud*np.eye(N)-H
M2=M0@M0;M3=M2@M0
block=lambda X,p,q:X[np.ix_(masks[p],masks[q])]
W=np.array([[np.sum(block(M0,p,q)**2) if p!=q else 0 for q in range(4)] for p in range(4)])
L0=lap(W);b0=np.r_[.5,-.5,np.linalg.solve(L0[2:,2:],-L0[2:,:2]@np.array([.5,-.5]))]

def c_lim(A):
    Q=np.zeros(4)
    for p in range(4):
        for q in range(4):
            if p==q:continue
            B=np.diag(A@b0-(b0[p]+b0[q])/2);d2=M0@B+B@M0;d3=M2@B+M0@B@M0+B@M2
            C=-2*np.sum(block(M2,p,q)*block(d2,p,q))+2*np.sum(block(M0,p,q)*block(d3,p,q))
            Q[p]+=(b0[p]-b0[q])*C
    c=-np.linalg.solve(L0[2:,2:],Q[2:]);return c[0]-c[1]
rows=[]
for A,name in [(A0,'A0'),(A1,'A1')]:
    limit=c_lim(A);print('strong damping limit g^-2 z',name,limit)
    for gamma in [10,20,40,80,160,320,640]:
        g=2/gamma;G=np.linalg.inv(M0+1j/g*np.eye(N));T=np.array([[gamma**2*np.sum(abs(block(G,p,q))**2) for q in range(4)] for p in range(4)]);L=lap(T);b=np.r_[.5,-.5,np.linalg.solve(L[2:,2:],-L[2:,:2]@np.array([.5,-.5]))]
        Q=np.zeros(4)
        for p in range(4):
            for q in range(4):
                if p==q:continue
                B=A@b-(b[p]+b[q])/2;dG=(G*B[None,:])@G;D=2*gamma**2*np.real(np.vdot(block(G,p,q),block(dG,p,q)));Q[p]+=(b[p]-b[q])*D
        c=-np.linalg.solve(L[2:,2:],Q[2:]);res=(c[0]-c[1])/g**2;rows.append([name,gamma,c[0]-c[1],res,limit,abs(res-limit)]);print('strong',rows[-1]);
with open(P/'strong_damping_v7.csv','w') as f:
    w=csv.writer(f);w.writerow(['profile','gamma','quadratic_probe_voltage','g^-2_z','limit','abs_error']);w.writerows(rows)
