#!/usr/bin/env python3
"""Codeword robust mean/covariance acceptance; finite numerical pairwise enumeration."""
import json,numpy as np
from pathlib import Path
from scipy.spatial.distance import cdist
P=Path(__file__).resolve().parent;d=np.load(P/'r04_codebook.npz');z=d['words'];fo=d['tones_Hz'];w=2*np.pi*fo*1e-9;flux=float(d['photonflux']);rr=[]
for k,t in enumerate(d['times_ns']):
 s=1j*(w[None,:]-w[:,None]);G=np.where(abs(s)<1e-14,1,np.expm1(s*t)/np.where(abs(s)<1e-14,1,s*t));ev,U=np.linalg.eigh(G);W=U@np.diag(1/np.sqrt(ev))@U.conj().T
 M=d['means'][k]@W.T*np.sqrt(flux*1e-9*6.5e9/fo.max());ph=[]
 for j in range(12):
  ii=np.flatnonzero(z[:,j]==-1);ph.append(np.angle(np.mean(M[ii+(1<<j),j]-M[ii,j])))
 H=(M*np.exp(-1j*np.array(ph))).real
 # Actual mean perturbation <=0.01 in Euclidean units; nominal nearest-neighbor decoder.
 etas=[.45,.48,.50];maxs=np.zeros(3)
 for start in range(0,4096,256):
  D=np.sqrt(cdist(H[start:start+256],H,'sqeuclidean'));D[np.arange(len(D)),np.arange(start,start+len(D))]=np.inf
  for l,e in enumerate(etas):
   x=np.sqrt(e)*np.maximum(D-.02,0);mx=np.exp(-x*x/2)/(np.sqrt(2*np.pi)*x);maxs[l]=max(maxs[l],mx.sum(axis=1).max())
 for l,e in enumerate(etas):
  rr.append(dict(pulse_ns=float(t),eta=e,mean_error_norm=.01,group_mills_upper=float(maxs[l]),word_error_with_tail=float(4*maxs[l]+48*334*(t+159.154943)*1e-9)))
(P/'r04_receiver.json').write_text(json.dumps(rr,indent=2));print(*rr,sep='\n')
