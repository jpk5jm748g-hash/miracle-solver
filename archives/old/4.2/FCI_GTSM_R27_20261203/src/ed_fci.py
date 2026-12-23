#!/usr/bin/env python3
"""Number-conserving two-orbital QWZ Chern band plus density-density interaction.
Finite Fock-space exact (basis-untruncated) diagonalization; no thermodynamic claim.
Units: hopping coefficient one, charge e=1, hbar=1.
"""
import argparse, itertools, json, math, os, sys
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh

SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.diag([1., -1.]).astype(complex)
TX = (SZ + 1j * SX)/2
TY = (SZ + 1j * SY)/2

def orbital(x,y,a,Lx): return 2*(y*Lx+x)+a

def bitstates(norb,N):
    return [sum(1<<j for j in picks) for picks in itertools.combinations(range(norb),N)]

def fermion_sign(state,source,target):
    """matrix element of c^+_target c_source from state to changed state."""
    if (state>>source)&1 == 0 or (state>>target)&1 == 1: return None
    before_source=(state&((1<<source)-1)).bit_count()
    reduced=state^(1<<source)
    before_target=(reduced&((1<<target)-1)).bit_count()
    sign=-1 if (before_source+before_target)%2 else 1
    return state^(1<<source)^(1<<target),sign

def onebody(Lx,Ly,theta_x=0.,theta_y=0.,phi=0., mass=-1.):
    ns=2*Lx*Ly
    h=np.zeros((ns,ns),complex)
    for y in range(Ly):
        for x in range(Lx):
            i=orbital(x,y,0,Lx)
            h[i:i+2,i:i+2]+=mass*SZ
            for dx,dy,T,th in [(1,0,TX,theta_x),(0,1,TY,theta_y)]:
                nx=(x+dx)%Lx; ny=(y+dy)%Ly
                j=orbital(nx,ny,0,Lx)
                phase=1.+0j
                if dx and x+dx>=Lx: phase*=np.exp(-1j*th)
                if dy and y+dy>=Ly: phase*=np.exp(-1j*th)
                # Local physical Wilson phase, a defect flux dipole.
                if dx==1 and dy==0 and x==0 and y==0: phase*=np.exp(-1j*phi)
                h[j:j+2,i:i+2]+=phase*T
                h[i:i+2,j:j+2]+=np.conj(phase)*T.conj().T
    return h

def neighbor_edges(Lx,Ly):
    """Undirected geometric edges; each counted once even if Lx or Ly equals 2."""
    edges=set()
    for y in range(Ly):
        for x in range(Lx):
            i=y*Lx+x
            for dx,dy in [(1,0),(0,1)]:
                j=((y+dy)%Ly)*Lx+(x+dx)%Lx
                if i!=j: edges.add(tuple(sorted((i,j))))
    return sorted(edges)

def interaction_diagonal(states,Lx,Ly,U,V,eta=None):
    norb=2*Lx*Ly
    ns=Lx*Ly
    edges=neighbor_edges(Lx,Ly)
    if eta is None: eta=np.zeros(norb)
    diag=np.empty(len(states))
    for j,s in enumerate(states):
        n=np.array([((s>>(2*r))&1)+((s>>(2*r+1))&1) for r in range(ns)])
        onsite=sum(((s>>(2*r))&1)*((s>>(2*r+1))&1) for r in range(ns))
        ee=sum(n[a]*n[b] for a,b in edges)
        disorder=sum(eta[a] for a in range(norb) if (s>>a)&1)
        diag[j]=U*onsite + V*ee + disorder
    return diag

def fock_hamiltonian(Lx,Ly,N,U,V,theta_x=0.,theta_y=0.,phi=0.,eta=None,mass=-1.,return_aux=False):
    nsite=Lx*Ly
    norb=2*nsite
    states=bitstates(norb,N)
    which={s:i for i,s in enumerate(states)}
    h=onebody(Lx,Ly,theta_x,theta_y,phi,mass)
    terms=[(i,j,h[i,j]) for i in range(norb) for j in range(norb) if i!=j and abs(h[i,j])>1e-14]
    diag=interaction_diagonal(states,Lx,Ly,U,V,eta)+np.array([sum(h[a,a].real for a in range(norb) if (s>>a)&1) for s in states])
    ii=list(range(len(states))); jj=list(range(len(states))); vv=list(diag.astype(complex))
    for k,s in enumerate(states):
        for i,j,amp in terms:
            fs=fermion_sign(s,j,i)
            if fs is not None:
                new,sign=fs
                ii.append(which[new]);jj.append(k);vv.append(amp*sign)
    H=coo_matrix((np.array(vv,complex),(ii,jj)),shape=(len(states),)*2).tocsr()
    H.sum_duplicates()
    if return_aux: return H, states, h
    return H

def low_levels(H,k=6,dense_threshold=1200):
    n=H.shape[0]
    if n<=dense_threshold: return eigh(H.toarray(),eigvals_only=True,subset_by_index=(0,min(k,n)-1),driver='evr')
    values=eigsh(H,k=min(k,n-2),which='SA',tol=1e-11,maxiter=20000,return_eigenvectors=False)
    return np.sort(values)

def verify_residuals(H,k=6,dense_threshold=1200):
    n=H.shape[0]
    if n<=dense_threshold:
        val,vec=eigh(H.toarray(),subset_by_index=(0,k-1),driver='evr')
    else:
        val,vec=eigsh(H,k=k,which='SA',tol=1e-12,maxiter=20000)
        idx=np.argsort(val);val,vec=val[idx],vec[:,idx]
    residuals=np.linalg.norm(H@vec-vec*val[None,:],axis=0)
    return val,residuals,np.linalg.norm((H-H.getH()).toarray(),ord='fro')

def band_chern(mass=-1.):
    # exact for m=-1 supplied in the paper; numeric Berry plaquettes for cross-check.
    nk=61
    uu=np.empty((nk,nk,2),complex)
    for a in range(nk):
        kx=2*np.pi*a/nk
        for b in range(nk):
            ky=2*np.pi*b/nk
            h=np.sin(kx)*SX+np.sin(ky)*SY+(mass+np.cos(kx)+np.cos(ky))*SZ
            uu[a,b,:]=eigh(h)[1][:,0]
    flux=0.
    minimum=1.
    for a in range(nk):
        for b in range(nk):
            u=uu[a,b];ux=uu[(a+1)%nk,b];uy=uu[a,(b+1)%nk];uxy=uu[(a+1)%nk,(b+1)%nk]
            uxlink=np.vdot(u,ux);uylink=np.vdot(u,uy)
            uppery=np.vdot(ux,uxy); upperx=np.vdot(uy,uxy)
            z=uxlink*uppery*np.conj(upperx)*np.conj(uylink)
            if abs(z)<1e-15: raise RuntimeError('singular link')
            flux+=np.angle(z)
    return float(-flux/(2*np.pi))

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--Lx',type=int,default=3);p.add_argument('--Ly',type=int,default=3)
    p.add_argument('--N',type=int,default=3);p.add_argument('--U',type=float,default=2.0);p.add_argument('--V',type=float,default=1.0)
    p.add_argument('--phi',type=float,default=0.);p.add_argument('--theta-x',type=float,default=0.)
    p.add_argument('--theta-y',type=float,default=0.)
    p.add_argument('--grid',type=int,default=3)
    p.add_argument('--seed',type=int,default=18);p.add_argument('--sigma',type=float,default=0.)
    p.add_argument('--out',default='')
    args=p.parse_args()
    eta=np.random.default_rng(args.seed).normal(0,args.sigma,size=2*args.Lx*args.Ly)
    H,states,h=fock_hamiltonian(args.Lx,args.Ly,args.N,args.U,args.V,args.theta_x,args.theta_y,args.phi,eta,return_aux=True)
    spectrum,resid,herm=verify_residuals(H,k=6)
    out={'Lx':args.Lx,'Ly':args.Ly,'N':args.N,'U':args.U,'V':args.V,'phi':args.phi,
         'dimension':len(states),'theta_x':args.theta_x,'theta_y':args.theta_y,'sigma':args.sigma,
         'seed':args.seed,'one_body_gap_lower_bound':2.0,'chern_band':band_chern(),
         'eigenvalues':spectrum.tolist(),'eigen_residuals':resid.tolist(),'hermiticity_fro':float(herm),
         'gap_3_at_twist_origin':float(spectrum[3]-spectrum[2]),
         'gap_4_at_twist_origin':float(spectrum[4]-spectrum[3]),
         'sampled_grid':args.grid,'sampled_gap_3':None,'sampled_min_gap_3':None,'sampled_min_gap_4':None}
    if args.grid:
        tab=[]
        for a in range(args.grid):
            for b in range(args.grid):
                thx=2*np.pi*a/args.grid;thy=2*np.pi*b/args.grid
                HH=fock_hamiltonian(args.Lx,args.Ly,args.N,args.U,args.V,thx,thy,args.phi,eta)
                vals=low_levels(HH,k=6)
                tab.append({'theta_x':float(thx),'theta_y':float(thy),'gap_3':float(vals[3]-vals[2]),'width_3':float(vals[2]-vals[0]),'gap_4':float(vals[4]-vals[3]),'width_4':float(vals[3]-vals[0])})
        out['sampled_gap_3']=tab
        out['sampled_min_gap_3']=min(v['gap_3'] for v in tab)
        out['sampled_min_gap_4']=min(v['gap_4'] for v in tab)
    print(json.dumps(out,indent=2))
    if args.out:
        Path(args.out).write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
