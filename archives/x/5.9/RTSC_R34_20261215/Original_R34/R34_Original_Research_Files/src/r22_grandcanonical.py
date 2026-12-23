#!/usr/bin/env python3
"""Grand-canonical finite-size diagnostic at R21 target 1.28 e/site.
One-channel two-site Holstein with exact phonons in retained sectors.
No inference about 3D thermodynamic superconductivity.
"""
import itertools, json,math
from pathlib import Path
import numpy as np
from scipy.sparse import eye,diags,kron,csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import brentq
from scipy.constants import Boltzmann, elementary_charge
from r22_full_phonon_ed import T0,G0,OMEGA0,TVAC,UIND,U,V1,oscillator
THETA=300*Boltzmann/elementary_charge
N=2

def electron_sector(nup,ndn,t):
  ups=[a for a in range(4) if a.bit_count()==nup]
  dns=[a for a in range(4) if a.bit_count()==ndn]
  states=[(u,d) for u in ups for d in dns]
  lookup={q:i for i,q in enumerate(states)}
  H=np.zeros((len(states),len(states)))
  ne=np.zeros((len(states),2))
  pdiag=np.zeros((len(states),2))
  pairmove=np.zeros((len(states),len(states)))
  for i,(up,dn) in enumerate(states):
    n0=(up&1!=0)+(dn&1!=0);n1=(up&2!=0)+(dn&2!=0)
    ne[i]=[n0,n1]
    pdiag[i]=[(up&1!=0 and dn&1!=0),(up&2!=0 and dn&2!=0)]
    H[i,i]=U*sum(pdiag[i])+V1*n0*n1
    for spin in [0,1]:
      a=up if spin==0 else dn
      if (a&1!=0)!=(a&2!=0):
        new=(3^a,dn) if spin==0 else (up,3^a)
        H[lookup[new],i]=-t
    # pair transfer |1,1> at site1 to site0 (and reverse), no extra sign
    if (up,dn)==(2,2) and (1,1) in lookup:pairmove[lookup[(1,1)],i]=1
    if (up,dn)==(1,1) and (2,2) in lookup:pairmove[lookup[(2,2)],i]=1
  return H,ne,pdiag,pairmove

def eval_sector(ncut,nup,ndn,kmax):
   He,ne,pdiag,pmove=electron_sector(nup,ndn,T0)
   Q0,Q1,Nb=oscillator(ncut,OMEGA0)
   d=ncut*ncut;L=len(ne)
   H=kron(csr_matrix(He),eye(d,format='csr'))+kron(eye(L,format='csr'),OMEGA0*Nb)
   H+=G0*kron(diags(ne[:,0],format='csr'),Q0)
   H+=G0*kron(diags(ne[:,1],format='csr'),Q1)
   k=min(kmax,L*d-2)
   E,Y=eigsh(H,k=k,which='SA',tol=2e-10,maxiter=16000)
   ix=np.argsort(E);E=E[ix];Y=Y[:,ix].reshape((L,d,k))
   w=np.exp(-(E-E[0])/THETA)
   Z=w.sum()
   rho=np.einsum('apk,bpk,k->ab',Y,Y,w,optimize=True)
   pair=np.eye(2)*np.einsum('ik,i->k',pdiag,np.diag(rho)) if False else np.zeros((2,2))
   pair[0,0]=np.dot(pdiag[:,0],np.diag(rho))
   pair[1,1]=np.dot(pdiag[:,1],np.diag(rho))
   pair[0,1]=pair[1,0]=float(np.sum(pmove*rho.T)/2)
   # pmove symmetric; Tr rho O: trace(rho @ pmove). Factor /2 because both offdiag.
   pair[0,1]=pair[1,0]=float(np.trace(rho@pmove)/2)
   tail=(L*d-k)*math.exp(-(E[-1]-E[0])/THETA)/Z
   return dict(Eground=float(E[0]),Z_relative=float(Z),logZ=math.log(Z)-E[0]/THETA,
               pair_unnormalized=pair.tolist(),discarded_thermal_weight_upper=tail,
               retained_states=k,sector=[nup,ndn])

def projected_sector(nup,ndn):
   He,ne,pdiag,pmove=electron_sector(nup,ndn,TVAC)
   Hp=He-UIND*np.sum(ne*ne,axis=1)[:,None]*np.eye(len(ne))
   E,Y=np.linalg.eigh(Hp)
   w=np.exp(-(E-E.min())/THETA)
   rho=(Y*w)@Y.T
   pair=np.zeros((2,2))
   pair[0,0]=np.dot(pdiag[:,0],np.diag(rho))
   pair[1,1]=np.dot(pdiag[:,1],np.diag(rho))
   pair[0,1]=pair[1,0]=float(np.trace(rho@pmove)/2)
   return dict(logZ=math.log(sum(w))-min(E)/THETA,pair_unnormalized=pair.tolist(),sector=[nup,ndn])

def grand(D,target=1.28):
    C=list(D.values())
    def weights(mu):
       logs=np.array([x['logZ']+sum(x['sector'])*mu/THETA for x in C]);m=logs.max()
       z=np.exp(logs-m);return z/z.sum()
    mu=brentq(lambda m:sum(w*sum(x['sector']) for w,x in zip(weights(m),C))/2-target,-3.,3.,xtol=1e-14)
    w=weights(mu)
    P=sum(v*np.array(x['pair_unnormalized'])/np.exp(x['logZ']+0) if False else v*np.array(x['pair_unnormalized'])/(x.get('Z_relative',0) or 1) for v,x in zip(w,C))
    # For the projected sector, rho was unnormalized, so normalize with exp(logZ+ E0/T) not stored. Fix below.
    return mu,P,w

def run(ncut,kmax=60):
  sectors=[(u,d) for u in range(3) for d in range(3)]
  D={};J={}
  for u,d in sectors:
    x=eval_sector(ncut,u,d,kmax)
    D[u,d]=x
    He,ne,pdiag,pmove=electron_sector(u,d,TVAC)
    Hp=He.copy();Hp[np.diag_indices(len(He))]-=UIND*np.sum(ne*ne,axis=1)
    E,Y=np.linalg.eigh(Hp)
    w=np.exp(-(E-min(E))/THETA)
    r=(Y*w)@Y.T
    p=np.zeros((2,2))
    for i in range(2):p[i,i]=np.dot(pdiag[:,i],np.diag(r))
    p[0,1]=p[1,0]=np.trace(r@pmove)/2
    J[u,d]=dict(logZ=math.log(w.sum())-min(E)/THETA,Z_relative=w.sum(),pair_unnormalized=p.tolist(),sector=[u,d])
  mu,P,ws=grand(D)
  mp,Pp,wsp=grand(J)
  # projected and original both match target electron filling
  tail_bound=sum(ws[i]*D[s]['discarded_thermal_weight_upper'] for i,s in enumerate(sectors))
  out=dict(ncut=ncut,kmax=kmax,mu_unprojected_eV=mu,mu_projected_eV=mp,
          target_density=1.28,exact_pair_matrix=P.tolist(),projected_pair_matrix=Pp.tolist(),
          exact_pair_max_eigen=float(np.linalg.eigvalsh(P)[-1]),
          projected_pair_max_eigen=float(np.linalg.eigvalsh(Pp)[-1]),
          exact_nuclear_weights={str(s):float(ws[i]) for i,s in enumerate(sectors)},
          total_retained_gibbs_error_ub=float(tail_bound),
          note='Grand-canonical two-site/one-channel 300K diagnostic at density 1.28/electronic site. Not bulk superconductivity or infinite phonon certification.')
  print(json.dumps(out))
  return out

if __name__=='__main__':
  data=[run(10,45),run(12,55),run(14,65),run(16,75)]
  (Path(__file__).resolve().parent.parent/'results'/'r22_grandcanonical_300K.json').write_text(json.dumps({'data':data},indent=2))
