#!/usr/bin/env python3
"""R22: local two-site diagnostic of the R21 Gaussian-Holstein parameters.

The calculation is *unprojected*: one Holstein oscillator per site and exact
fermion-phonon diagonalization at fixed (N_up,N_down)=(1,0),(1,1).
The dimer does not certify the 3D bulk or engineered Möbius seam.
"""
from __future__ import annotations
import json, argparse, math
from pathlib import Path
import numpy as np
from scipy.sparse import eye, diags, kron, csr_matrix
from scipy.sparse.linalg import eigsh

G0=0.320
OMEGA0=0.300
T0=0.504
U=0.086
V1=0.016*math.exp(-1)
S=G0**2/OMEGA0**2
UIND=G0**2/OMEGA0
TVAC=T0*math.exp(-S)

def electronic(n_up, n_dn, t):
    if (n_up,n_dn)==(1,0):
        H=np.array([[0.,-t],[-t,0.]])
        n0=np.array([1.,0.]); n1=1-n0
        doub=np.zeros(2)
    elif (n_up,n_dn)==(1,1):
        H=np.zeros((4,4));n0=np.zeros(4);doub=np.zeros(4)
        for u in range(2):
          for d in range(2):
            i=2*u+d
            n0[i]=int(u==0)+int(d==0)
            doub[i]=int(u==d)
            H[i,i]=U*doub[i]+V1*(1-doub[i])
            H[2*(1-u)+d,i]=-t
            H[2*u+1-d,i]=-t
        n1=2-n0
    else:
        raise ValueError
    return csr_matrix(H), n0, n1, doub

def oscillator(ncut,Omega):
    b=diags(np.sqrt(np.arange(1,ncut)),1,shape=(ncut,ncut),format='csr')
    nn=diags(np.arange(ncut,dtype=float),0,format='csr')
    I=eye(ncut,format='csr')
    Q0=kron(b+b.T,I,format='csr')
    Q1=kron(I,b+b.T,format='csr')
    Nb=kron(nn,I,format='csr')+kron(I,nn,format='csr')
    return Q0,Q1,Nb

def calc(ncut, Omega, verbose=False):
    u=UIND
    g=math.sqrt(u*Omega)
    bare=TVAC*math.exp(u/Omega) # projected hopping EXACTLY TVAC for all Omega
    osc0,osc1,Nb=oscillator(ncut,Omega)
    PhDim=ncut*ncut
    Iph=eye(PhDim,format='csr')
    e_min=[]; state_stats=[]
    for occ in [(1,0),(1,1)]:
        H_e,n0,n1,doub=electronic(*occ,bare)
        H=kron(H_e,Iph,format='csr')+kron(eye(H_e.shape[0],format='csr'),Omega*Nb,format='csr')
        H+=g*kron(diags(n0,format='csr'),osc0,format='csr')
        H+=g*kron(diags(n1,format='csr'),osc1,format='csr')
        E, psi=eigsh(H,k=1,which='SA',tol=2e-11, maxiter=15000)
        z=psi[:,0].reshape((len(n0),PhDim))
        z3=z.reshape((len(n0),ncut,ncut))
        r_sq=g*g*ncut*(float(np.sum(n0[:,None]**2 * abs(z3[:,-1,:])**2))
                         +float(np.sum(n1[:,None]**2 * abs(z3[:,:,-1])**2)))
        residual_to_full_fock=math.sqrt(r_sq)
        doubl=float(np.sum(doub[:,None]*abs(z)**2))
        mean_n=float(np.vdot(psi[:,0],kron(eye(len(n0),format='csr'),Nb,format='csr')@psi[:,0]).real)
        boundaryprob=float(sum(np.sum(abs(z.reshape((len(n0),ncut,ncut))[:,j,:])**2)+np.sum(abs(z.reshape((len(n0),ncut,ncut))[:,:,j])**2) for j in [ncut-1]))
        e_min.append(float(E[0]))
        state_stats.append(dict(double_occ=doubl,phonon_number=mean_n,osc_boundary_weight_sum=boundaryprob,full_Fock_Ritz_residual_eV=residual_to_full_fock))
    # projected electron-only Hamiltonian (exact oscillator vacuum compression in LF basis)
    proj=[]
    for occ in [(1,0),(1,1)]:
        H_e,n0,n1,doub=electronic(*occ, TVAC)
        H_p=H_e.toarray()-u*np.diag(n0*n0+n1*n1)
        proj.append(float(np.linalg.eigvalsh(H_p)[0]))
    ans=dict(n_ph_states_per_site=ncut,Omega_eV=Omega,g_eV=g,t_bare_eV=bare,t_projected_eV=TVAC,
             exact_E1_eV=e_min[0],exact_E2_eV=e_min[1],exact_pair_binding_eV=e_min[1]-2*e_min[0],
             projected_E1_eV=proj[0],projected_E2_eV=proj[1],projected_pair_binding_eV=proj[1]-2*proj[0],
             binding_difference_eV=e_min[1]-2*e_min[0]-(proj[1]-2*proj[0]),
             state_1=state_stats[0],state_2=state_stats[1],
             note='T=0 ground-state diagnostics of a 2-site/one-electronic-channel reduction. No bulk Meissner or 300K certification.')
    if verbose:print(json.dumps(ans))
    return ans

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--quick',action='store_true')
    a=ap.parse_args()
    grid=([(0.3,8),(0.3,12),(0.6,8),(1.2,8),(2.4,6),(4.8,5)] if a.quick else
          [(0.3,6),(0.3,8),(0.3,10),(0.3,12),(0.3,14),(0.3,16),(0.3,18),(0.3,20),(0.6,8),(0.6,12),
           (1.2,6),(1.2,8),(2.4,5),(2.4,7),(4.8,5),(4.8,7),(4.8,9),(9.6,6),(19.2,5)])
    arr=[calc(n,Omega,True) for Omega,n in grid]
    path=Path(__file__).resolve().parent.parent/'results'/'r22_exact_dimer.json'
    path.write_text(json.dumps({'parameters':dict(T0=T0,Omega0=OMEGA0,g0=G0,U=U,V1=V1,UIND=UIND,S=S,TVAC=TVAC),
          'results':arr},indent=2))
    print('WROTE',path)

if __name__=='__main__':main()
