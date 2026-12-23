"""Stationary finite Corbino-like annular lattice, no adiabatic switch.
Float checks + exact rational residual enclosure for the clean zero-T device.
Units t0=e=hbar=a=1; current scaled by e*t0/h; v is energy shift /t0.
"""
import numpy as np, csv, json
from fractions import Fraction as F
from scipy.linalg import solve
from scipy.integrate import quad_vec
from scipy.optimize import root
from pathlib import Path
P=Path(__file__).parent
sites=[(x,y,z) for x in range(-2,3) for y in range(-2,3) if x or y for z in range(2)]
M=len(sites); N=2*M; gamma=2.; mu=1.4162
sx=np.array([[0,1],[1,0]]); sz=np.diag([1,-1]); Tx=np.array([[0,0],[1,0]])
H=np.kron(np.eye(M),2*sx+3*sz); ix={p:i for i,p in enumerate(sites)}
for i,p in enumerate(sites):
    for ax,T in enumerate([Tx,sz/2,-sz/2]):
        q=list(p);q[ax]+=1;j=ix.get(tuple(q))
        if j is not None:
            H[2*i:2*i+2,2*j:2*j+2]=T;H[2*j:2*j+2,2*i:2*i+2]=T.T
labels=[]
for x,y,z in sites:
    labels.append(0 if x*x+y*y==1 else 1 if max(abs(x),abs(y))==2 else 2 if x>0 else 3)
labels=np.repeat(labels,2); masks=[np.flatnonzero(labels==p) for p in range(4)]
A0=np.full((N,4),.25); A1=np.eye(4)[labels]
I=np.eye(N); vdrive=np.array([.5,-.5]); fidx=[2,3]

def green(E,U): return np.linalg.inv((E+1j*gamma/2)*I-H-np.diag(U))
def matT(G): return np.array([[gamma**2*np.sum(abs(G[np.ix_(p,q)])**2) for q in masks] for p in masks])
def dT(G,B):
    dG=(G*B[None,:])@G
    return np.array([[2*gamma**2*np.real(np.vdot(G[np.ix_(p,q)],dG[np.ix_(p,q)])) for q in masks] for p in masks])
def lap(T):return np.diag(T.sum(axis=1))-T
G=green(mu,np.zeros(N)); T=matT(G); L=lap(T); b=np.r_[vdrive,solve(L[2:,2:],-L[2:,:2]@vdrive)]

def coefficients(A,G=G,b=b):
    Q=(dT(G,A@b)*(b[:,None]-b[None,:])-.5*dT(G,np.ones(N))*(b[:,None]**2-b[None,:]**2)).sum(axis=1)
    c=solve(L[2:,2:],-Q[2:]);return Q,c

def currents(v,A):
    U=A@v; out=np.zeros(4)
    for p in range(4):
        for q in range(p+1,4):
            # Independently integrate the exact finite-bias Landauer current.
            val=quad_vec(lambda E:gamma**2*np.sum(abs(green(E,U)[np.ix_(masks[p],masks[q])])**2),mu+v[q],mu+v[p],epsabs=1e-12,epsrel=1e-10)[0]
            out[p]+=val;out[q]-=val
    return out
