#!/usr/bin/env python3
"""Finite-density four-tool exact-diagonalization diagnostic on a *thin* T^3.
Fixed Nup=Ndown=2, 2x2x1 cells, two Möbius-exchanged orbitals.
This is a 2D-thin torus comparison, NOT a 3D bulk 300K superconductor.
"""
from itertools import combinations
from pathlib import Path
import numpy as np, scipy.linalg as sla
from scipy.special import logsumexp
from scipy.constants import Boltzmann, elementary_charge
import sys,json,time,math
ROOT=Path(__file__).resolve().parent.parent
nspin=2
KT=Boltzmann*300/elementary_charge
BETA=1/KT
SITES=[(x,y,0,a) for x in range(2) for y in range(2) for a in range(2)]
N=len(SITES)
IX={s:i for i,s in enumerate(SITES)}
f=np.array([(-1)**x*np.exp(-0.5*y*y/0.85**2) for x,y,z,a in SITES])

def bitbits(b):return tuple(i for i in range(N) if (b>>i)&1)

def annih(b,j):
    if not b&(1<<j):return None,0
    sign=(-1)**((b&((1<<j)-1)).bit_count())
    return b^(1<<j),sign

def create(b,i):
    if b&(1<<i):return None,0
    sign=(-1)**((b&((1<<i)-1)).bit_count())
    return b^(1<<i),sign

def one(flux=0.,t=(.042,.027)):
    h=np.zeros((N,N),complex)
    for i,(x,y,z,a) in enumerate(SITES):
        dest=[((1-x,y,z,1-a if x==1 else a),t[0],bool(x==1)),((x,1-y,z,a),t[1],False)]
        for tup,amp,cross in dest:
            j=IX[tup]; v=-amp*np.exp(2j*np.pi*flux) if cross else -amp
            h[i,j]+=v; h[j,i]+=v.conjugate()
    return h

def spin_h(h,n):
    B=[sum(1<<i for i in c) for c in combinations(range(N),n)]
    idx={v:i for i,v in enumerate(B)}
    mat=np.zeros((len(B),len(B)),complex)
    for col,bit in enumerate(B):
        for j in range(N):
            if not bit>>j&1:continue
            bit2,sg1=annih(bit,j)
            for i in range(N):
                if abs(h[i,j])<1e-13 or bit2>>i&1:continue
                dst,sg2=create(bit2,i)
                mat[idx[dst],col]+=sg1*sg2*h[i,j]
    return mat,B

def ham(n=2,nph=2,g=.055,flux=0.):
    h=one(flux); hs,B=spin_h(h,n); ns=len(B)
    Ie=np.eye(ns,dtype=complex)
    He=np.kron(hs,Ie)+np.kron(Ie,hs)
    U=.070*np.eye(N)+.016*np.array([[np.exp(-np.linalg.norm(np.subtract(s1[:3],s2[:3]))) for s2 in SITES] for s1 in SITES])
    row=[]; diag=[]
    for a in B:
        ups=bitbits(a)
        for b in B:
            dwn=bitbits(b)
            diag.append(sum(U[i,j] for i in ups for j in dwn))
            row.append(sum(f[i] for i in ups)+sum(f[j] for j in dwn))
    He+=np.diag(diag)
    npvec=np.arange(nph); b=np.diag(np.sqrt(npvec[1:]),1)
    Ph=np.diag(.112*(npvec+.5))
    H=np.kron(He,np.eye(nph))+np.kron(np.eye(ns*ns),Ph)+g*np.kron(np.diag(row),b+b.T)
    return H,B

def pair_matrix(V,p,B,nph):
    ns=len(B)
    V4=V.reshape(ns,ns,nph,-1)
    smaller=[sum(1<<i for i in c) for c in combinations(range(N),len(bitbits(B[0]))-1)]
    sm_ix={b:i for i,b in enumerate(smaller)}
    # (site, both-spin-remnant, phonon, eigenstate)
    AA=np.zeros((N,len(smaller)**2,nph,len(p)),dtype=complex)
    for ia,a in enumerate(B):
        for ib,b in enumerate(B):
            for j in range(N):
                aa,sign1=annih(a,j); bb,sign2=annih(b,j)
                if aa is None or bb is None:continue
                rem=sm_ix[aa]*len(smaller)+sm_ix[bb]
                AA[j,rem,:,:]+=sign1*sign2*V4[ia,ib,:,:]
    P=np.einsum('irpm,jrpm,m->ij',AA.conj(),AA,p,optimize=True)
    return P

def run(n=2,nph=2,g=.055):
    start=time.perf_counter()
    H,B=ham(n,nph,g)
    evals,V=sla.eigh(H,check_finite=False,driver='evr')
    lp=-BETA*(evals-evals.min());pp=np.exp(lp-logsumexp(lp))
    P=pair_matrix(V,pp,B,nph)
    vals=np.linalg.eigvalsh(P)
    return dict(Nup=n,Ndown=n,sites=4,orbital_count=N,spatial_lattice='2x2x1 thin T3',
                phonon_cutoff=nph,coupling_eV=g,dim=H.shape[0],temperature_K=300,
                pair_trace=float(vals.sum()),pair_eigen_max=float(vals[-1]),pair_eigen_per_orbital=float(vals[-1]/N),
                pair_eig_min=float(vals[0]),positive_eigen_count=int(sum(v>0 for v in vals)),
                bound_npair=n,run_s=round(time.perf_counter()-start,3),
                comment='Thermal exact finite-volume pair density eigenvalue; no thermodynamic-limit extrapolation.')
if __name__=='__main__':
    rows=[]
    for n in [1,2]:
        for nph in ([2,3] if n==1 else [2,3,4]):
            ans=run(n,nph);rows.append(ans)
            print(json.dumps(ans),flush=True)
    path=ROOT/'results/r16_finite_density.json';path.write_text(json.dumps(rows,indent=2))
