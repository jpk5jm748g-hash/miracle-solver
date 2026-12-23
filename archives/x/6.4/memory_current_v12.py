"""Prescribed spatially inhomogeneous Dirac pulses with common free endpoints.
Full 3D momentum box, transverse blocks (not coupled continuum backreaction).
Outgoing relative current evaluated directly from covariance. Ordinary floating point.
"""
import numpy as np
import json,time,platform
from pathlib import Path
P=Path(__file__).resolve().parent
S=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]],complex),np.diag([1.,-1.]).astype(complex)]
Z=np.zeros((2,2)); al=[np.block([[Z,s],[s,Z]]) for s in S];be=np.diag([1.,1.,-1.,-1.]); eye=np.eye(4)

def run(K,steps,b):
    t0=time.time();m=1.;T=3.;xs=np.linspace(0,2*np.pi,65);px=np.arange(-K,K+1);n=len(px);d=4*n;dt=T/steps
    yz=np.array([(y,z) for y in px for z in px]);ns=len(yz)
    H=np.zeros((ns,d,d),complex);V=np.zeros((d,d),complex)
    for i,p in enumerate(px):
        H[:,4*i:4*i+4,4*i:4*i+4]=p*al[0]+yz[:,0,None,None]*al[1]+yz[:,1,None,None]*al[2]+m*be
        if i+1<n:V[4*i:4*i+4,4*i+4:4*i+8]=-al[2]/2;V[4*i+4:4*i+8,4*i:4*i+4]=-al[2]/2
    w,v=np.linalg.eigh(H);C=v[:,:,:d//2].copy();P0=C@C.conj().swapaxes(-1,-2);maxnorm=0
    for j in range(steps):
        s=(j+.5)/steps;g=b*np.exp(4-1/(s*(1-s)))
        w1,v1=np.linalg.eigh(H+g*V);C=v1@(np.exp(-1j*dt*w1)[:,:,None]*(v1.conj().swapaxes(-1,-2)@C))
    R=C@C.conj().swapaxes(-1,-2)-P0;norm=np.max(np.abs(C.conj().swapaxes(-1,-2)@C-np.eye(d//2)))
    # local current density, after switch-off. q=1, volume=(2pi)^3.
    def coeff(R,M):
        rr=R.sum(0).reshape(n,4,n,4);C=np.einsum('ab,ibja->ij',M,rr);return C
    phase=np.exp(1j*(px[:,None]-px[None,:])[...,None]*xs);vol=(2*np.pi)**3
    j=[]
    for M in [eye,*al]:j.append(np.real(np.einsum('ij,ijk->k',coeff(R,M),phase))/vol)
    dr=-1j*(H@R-R@H);dcharge=np.real(np.einsum('ij,ijk->k',coeff(dr,eye),phase))/vol
    div=np.real(np.einsum('ij,ijk->k',coeff(R,al[0]),1j*(px[:,None]-px[None,:])[...,None]*phase))/vol
    pair=float(np.real(np.trace((np.eye(d)-P0)@R,axis1=-2,axis2=-1).sum())); energy=float(np.real(np.trace(H@R,axis1=-2,axis2=-1).sum()));
    out=dict(K=K,steps=steps,amplitude=b,pairs=pair,energy=energy,max_current_z=float(np.max(abs(j[3]))),max_charge=float(np.max(abs(j[0]))),continuity_free_endpoint=float(np.max(abs(dcharge+div))),orthogonality_residual=float(norm),seconds=time.time()-t0)
    np.savetxt(P/f'memory_v12_K{K}_N{steps}_b{b:.3f}.csv',np.column_stack([xs,*j]),delimiter=',',header='x,j0,jx,jy,jz',comments='')
    print(json.dumps(out),flush=True);return out,np.array(j)
if __name__=='__main__':
    rows=[];dif=[]
    for K,steps in [(2,120),(3,120),(4,120),(4,240),(5,240),(6,240)]:
        a,j=run(K,steps,.2);b,jb=run(K,steps,.21);rows.extend([a,b]);dif.append(dict(K=K,steps=steps,current_difference=float(np.max(abs(j-jb))),jz_difference=float(np.max(abs(j[3]-jb[3])))));(P/'memory_current_v12.json').write_text(json.dumps(dict(rows=rows,differences=dif,python=platform.python_version(),numpy=np.__version__,scope='free endpoints; continuum Fourier Galerkin; no bare-lattice current or coupled field evolution'),indent=2)+'\n')
