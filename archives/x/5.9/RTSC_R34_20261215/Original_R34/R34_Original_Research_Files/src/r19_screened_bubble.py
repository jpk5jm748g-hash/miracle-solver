#!/usr/bin/env python3
"""Finite-temperature free-electron Lindhard function for R17 local phonons.
Preliminary sample; not yet a conserving superconducting solution.
"""
import time
import numpy as np
from scipy.special import expit
from scipy.optimize import brentq
from scipy.constants import Boltzmann, elementary_charge
TH=300*Boltzmann/elementary_charge; B=1/TH
TX,TY,TZ=.042,.027,.024; g=.055; Om=.112

def run(Nk=32,Nq=12):
 t0=time.time();p=2*np.pi*np.arange(Nk)/Nk
 xp=p[:,None,None];yp=p[None,:,None];zp=p[None,None,:]
 eps=-2*(TX*np.cos(xp)+TY*np.cos(yp)+TZ*np.cos(zp))
 mu=brentq(lambda m: float(expit((m-eps)/TH).mean()-.64),-.5,.5,xtol=1e-14)
 f=expit((mu-eps)/TH); flat=f.reshape(-1)
 xq=2*np.pi*np.arange(Nq)/Nq
 results=[]
 for i,qx in enumerate(xq):
  for qy in xq:
   for qz in xq:
    eps2=-2*(TX*np.cos(xp+qx)+TY*np.cos(yp+qy)+TZ*np.cos(zp+qz))
    f2=expit((mu-eps2)/TH)
    delta=eps2-eps
    L=np.empty_like(delta)
    small=np.abs(delta)<1e-7
    L[small]=B*f[small]*(1-f[small])
    L[~small]=(f[~small]-f2[~small])/delta[~small]
    chis=2*L.mean()
    results.append((i,int(np.round(qy/(2*np.pi)*Nq)),int(np.round(qz/(2*np.pi)*Nq)),chis))
 arr=np.array(results)
 best=arr[np.argmax(arr[:,3])]
 print('time',time.time()-t0,'Nk',Nk,'Nq',Nq,'mu',mu,'max chi',best, 'q0',arr[0,3], 'min',arr[:,3].min(), flush=True)
 return arr
if __name__=='__main__':
 import sys
 run(int(sys.argv[1]) if len(sys.argv)>1 else 32,int(sys.argv[2]) if len(sys.argv)>2 else 12)
