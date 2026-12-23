"""Numerical corroboration only: angular Fermi-surface Nyström quadrature.
Dimensionless collision rate on probability-normalized surface; not interval arithmetic.
"""
import numpy as np
from scipy.special import roots_legendre
from scipy.linalg import solve
import csv

def surface(n):
    # polar cosine along v, positive half; midpoint azimuth with reflection pairing
    x,wt=roots_legendre(n)
    z=(x+1)/2; wt=wt/2
    phi=(np.arange(4*n)+.5)*2*np.pi/(4*n)
    z,phi=np.meshgrid(z,phi,indexing='ij')
    dirs=np.stack((np.sqrt(1-z*z)*np.cos(phi),z,np.sqrt(1-z*z)*np.sin(phi)),axis=-1).reshape(-1,3)
    ang=np.repeat(wt,4*n)*2*np.pi/(4*n)
    mu=np.sqrt(2)+.002
    lo=np.zeros(len(dirs)); hi=np.full(len(dirs),.2)
    for _ in range(55):
        r=(lo+hi)/2; u,v,w=(r[:,None]*dirs).T
        E2=5-4*np.cos(u)+(3-np.cos(v)-np.cos(w))**2
        lo=np.where(E2<mu**2,r,lo); hi=np.where(E2<mu**2,hi,r)
    r=(lo+hi)/2; k=r[:,None]*dirs; u,v,w=k.T
    dz=3-np.cos(v)-np.cos(w)
    d=np.stack((2-np.cos(u),-np.sin(u),dz),axis=1)/mu
    vel=np.stack((2*np.sin(u),dz*np.sin(v),dz*np.sin(w)),axis=1)/mu
    radial=np.sum(vel*dirs,axis=1)
    weight=ang*r*r/radial/(2*np.pi)**3
    curvature=(2*np.cos(u)-1)*np.sin(v)/(2*mu**3)
    return k,d,vel,weight,curvature

def G(q,xi):
    if xi==0: return np.ones_like(q)
    # image-sum approximation (all omitted tails negligible for xi>=1)
    j=np.arange(-6,7)
    y=np.zeros_like(q)
    for m in j: y+=np.exp(-.5*xi**2*(q+2*np.pi*m)**2)
    return y/np.exp(-.5*xi**2*(2*np.pi*j)**2).sum()

def matrices(k,d,xi):
    diff=k[:,None,:]-k[None,:,:]
    ov=(1+d@d.T)/2
    common=G(diff[:,:,0],xi)*G(diff[:,:,2],xi)*ov
    same=common*G(diff[:,:,1],xi)
    cross=common*G(k[:,None,1]+k[None,:,1],xi)
    return same,cross

rows=[]
for n in [6,10,14]:
    k,d,b,nu,o=surface(n); b=b[:,1]
    dos=2*nu.sum(); p=nu/dos
    D=2*np.dot(nu,o*b)
    for xi in [0,1,5,15,30]:
        S,T=matrices(k,d,xi)
        A=(S+T)@p; B=(S-T)*p[None,:]
        C=np.diag(A)-B
        h=solve(C,b,assume_a='gen')
        hd=b/A
        ratio=np.dot(p,o*h)/np.dot(p,b*h)
        enhancement=np.dot(p,o*h)/np.dot(p,o*hd)
        res=np.max(np.abs(C@h-b)); q=np.max(B.sum(axis=1)/A)
        assert np.min(S-T)>-1e-13 and np.min(h)>0
        assert .24858878079075<ratio<.24859176249310
        assert enhancement>1-1e-11 and res<1e-10 and q<1
        fullerr=float('nan')
        if n==6:
            W=np.block([[S,T],[T,S]]); pp=np.r_[p,p]; bb=np.r_[b,-b]
            CC=np.diag(W@pp)-W*pp[None,:]
            # fix constant nullspace with normalized mean projector
            hh=solve(CC+np.ones((len(pp),1))*pp[None,:],bb)
            fullerr=np.max(np.abs(hh-np.r_[h,-h]))
            assert fullerr<1e-9 and np.max(np.abs(CC@np.ones_like(pp)))<1e-13
        rows.append([n,len(k)*2,xi,D,ratio,enhancement,q,res,fullerr])
        print(*rows[-1],flush=True)
with open('collision_checks.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(['polar_n','full_surface_nodes','xi','D_yz','normalized_ratio','in_scattering_enhancement','contraction_q','residual_inf','full_vs_odd_inf']);w.writerows(rows)
