import numpy as np,time
from scipy.special import j0
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
from scipy.special import expit
KT=300*8.617333262145e-5
nu=2*np.pi*KT

def chi(q,mu=.78422,nt=40,ds=.125,smax=400):
 ts,ws=leggauss(nt);t=(ts+1)/2;wt=ws/2
 x=np.arange(0,smax+ds/2,ds)
 sx=np.array([4*q[0],q[1],q[2]],dtype=float)
 r=np.sqrt(np.maximum(0,1-4*t[:,None]*(1-t[:,None])*np.sin(sx[None,:]/2)**2))
 s=np.broadcast_to(x[None,:],(nt,len(x)))
 P=np.prod([j0(1.6*r[:,i,None]*s) for i in range(3)],axis=0)
 F=np.empty_like(x);u=np.pi*KT*x;F[0]=1;F[1:]=u[1:]/np.sinh(u[1:])
 Z=(F*np.cos(mu*x))*ds; Z[0]*=.5; Z[-1]*=.5
 Y=2*3/np.pi*(P@Z)
 return float(np.dot(Y,wt))
for q in [(0,0,0),(0,20*2*np.pi/64,0),(0,np.pi,np.pi),(0,2,0),(.1,2,0)]:
 for nt in [24,48,96]:
  st=time.perf_counter();val=chi(q,nt=nt);print(q,'nt',nt, 'chi',val,'sec',time.perf_counter()-st)
