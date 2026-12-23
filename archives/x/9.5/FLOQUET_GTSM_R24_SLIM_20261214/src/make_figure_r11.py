#!/usr/bin/env python3
"""Plot exact R11 Floquet and T3 energy ledgers from the verified 6-qubit model."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.linalg import eigh
from pathlib import Path
OUT=Path(__file__).resolve().parents[1]/'figures'
OUT.mkdir(exist_ok=True)
I2=np.eye(2,dtype=complex); X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]],complex); Z=np.diag([1,-1]).astype(complex)
L=3; nq=2*L; Id=np.eye(2**nq, dtype=complex)
def op(terms):
    m=np.array([[1]],complex)
    for i in range(nq): m=np.kron(m,terms.get(i,I2))
    return m
xx=[op({i:X}) for i in range(nq)]; zz=[op({i:Z}) for i in range(nq)]
J,g,h,lam=.61,.43,.17,.26
H0=np.zeros_like(Id)
for r in range(L-1):
    for a in (0,1): H0+=J*zz[2*r+a]@zz[2*(r+1)+a]
for a in (0,1): H0+=J*zz[2*(L-1)+a]@zz[1-a]
for r in range(L):
    for a in (0,1): H0+=g*xx[2*r+a]+h*zz[2*r+a]
    H0+=lam*zz[2*r]@zz[2*r+1]
S2=.5*(np.kron(I2,I2)+np.kron(X,X)+np.kron(Y,Y)+np.kron(Z,Z))
K=np.zeros_like(Id)
for r in range(L):
    x=np.array([[1]],complex)
    for rr in range(L): x=np.kron(x,S2 if rr==r else np.eye(4))
    K+=(Id-x)/2
E0,V0=eigh(H0); Ek,Vk=eigh(K)
om=18.;T=2*np.pi/om
rng=np.random.default_rng(20261122)
psi=rng.normal(size=2**nq)+1j*rng.normal(size=2**nq); psi/=np.linalg.norm(psi)
start=float(np.vdot(psi,H0@psi).real)
def U0(t):return (V0*np.exp(-1j*t*E0))@V0.conj().T
def theta(t):return .5*om*t-.5*np.sin(om*t)
def dtheta(t):return .5*om*(1-np.cos(om*t))
def G(t):return (Vk*np.exp(-1j*theta(t)*Ek))@Vk.conj().T

ts=np.linspace(0,2*T,251)
er=[]; ep=[]
for t in ts:
    gt=G(t); q=gt@U0(t)@psi
    er.append(float(np.vdot(q,H0@q).real)-start)
    Hphys=gt@H0@gt.conj().T+dtheta(t)*K
    ep.append(float(np.vdot(q,Hphys@q).real)-start)
fig, ax=plt.subplots(figsize=(7.1,3.1))
ax.plot(ts/T,np.array(er)/L,label='Reference energy / rung')
ax.plot(ts/T,np.array(ep)/L,label='Physical inclusive energy / rung')
ax.axhline(0,linewidth=.8, color='gray')
for t in [1,2]:ax.axvline(t,linestyle=':',color='gray',linewidth=.75)
ax.set(xlabel='Time / T',ylabel='Energy-density change',title='Exact two-cycle exchange holonomy: physical work ledger')
ax.grid(alpha=.2); ax.legend(fontsize=8); fig.tight_layout()
fig.savefig(OUT/'r11_exact_work.png',dpi=170);plt.close(fig)

Oms=om*np.array([1,np.sqrt(2),np.sqrt(3)])
cmat=np.array([[.10,.07,.09],[.08,.11,.05],[.06,.07,.13]])
fig,ax=plt.subplots(figsize=(7.1,3.1))
vals=[];bound=[]
for t in np.linspace(0,.75,200):
    zeta=(cmat*np.sin(Oms*t)[:,None]).sum(axis=0)
    diag=np.sum([zeta[r]*np.diag(zz[2*r]) for r in range(L)],axis=0)
    qt=np.exp(-1j*diag)*(U0(t)@psi)
    vals.append(abs(float(np.vdot(qt,H0@qt).real)-start)/L)
    bound.append(2*abs(g)*np.abs(np.sin(zeta)).sum()/L)
ax.plot(np.linspace(0,.75,200),vals,label='Actual |bare energy-density change|')
ax.plot(np.linspace(0,.75,200),bound,label='Exact analytic upper bound')
ax.set(xlabel='Time',ylabel='Energy density',title='Three-frequency quasiperiodic exact solution')
ax.grid(alpha=.2);ax.legend(fontsize=8);fig.tight_layout()
fig.savefig(OUT/'r11_T3_bound.png',dpi=170);plt.close(fig)
print('figures generated')
