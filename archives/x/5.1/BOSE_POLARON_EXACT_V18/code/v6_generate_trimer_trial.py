import numpy as np
from scipy.linalg import eigh
from itertools import product
# symmetric under exchange, use A in eigenbasis of sum and diff coordinate, plus non-symmetric included as pairs
# unnormalized gaussian overlap omit (2pi)^3; normalized individually for conditioning
K=np.array([[1.,.5],[.5,1.]])
lam=1.34027255; u=.001
# trial matrices scale with rational parameters, symmetric in particle indices
mats=[]
for a,b in product([.00001,.00004,.00016,.00064,.00256,.01024,.04096,.16384,.65536,2.62144],repeat=2):
    mats.append(np.array([[(a+b)/2,(a-b)/2],[(a-b)/2,(a+b)/2]]))
for a,b in product([.00001,.00004,.00016,.00064,.00256,.01024,.04096,.16384,.65536,2.62144],repeat=2):
    if a<b: mats.append(np.diag([a,b])); mats.append(np.diag([b,a]))
for a,b in product([.00016,.00064,.00256,.01024,.04096,.16384,.65536,2.62144],repeat=2):
    if a<b:
        for c in [-.5,.5]:
            cc=c*a
            mats.append(np.array([[a,cc],[cc,b]])); mats.append(np.array([[b,cc],[cc,a]]))
A=np.array(mats); n=len(A)
S=np.empty((n,n)); H=S.copy(); fac=np.linalg.det(2*A)**.75
for i,a in enumerate(A):
 for j,b in enumerate(A):
    C=a+b; det=np.linalg.det(C); inv=np.linalg.inv(C)
    s=fac[i]*fac[j]*det**(-1.5); S[i,j]=s
    v=sum((det/np.linalg.det(C+q))**1.5 for q in [np.diag([1,0]),np.diag([0,1])]); vbb=(det/np.linalg.det(C+np.array([[1,-1],[-1,1]])))**1.5
    H[i,j]=s*(3*np.trace(a@K@b@inv)-lam*v+u*vbb)
w,z=eigh(S); z=z[:,w>1e-10]/np.sqrt(w[w>1e-10]); vals,vec=eigh(z.T@H@z); c=fac*(z@vec[:,0]); print(n,vals[:5], 'maxc',np.max(abs(c))); print('sym',np.max(abs(c-np.array([c[np.argmin(np.sum((A-a[::-1,::-1])**2,axis=(1,2)))] for a in A]))))
# sym enforce, normalize then round
c=np.array([(c[i]+c[np.argmin(np.sum((A-a[::-1,::-1])**2,axis=(1,2)))])/2 for i,a in enumerate(A)]); c=c/max(abs(c)); print(c@((H/fac[:,None])/fac[None,:])@c/(c@((S/fac[:,None])/fac[None,:])@c))
import json
json.dump([{'a':round(a[0,0]*200000),'b':round(a[0,1]*200000),'d':round(a[1,1]*200000),'coef':round(cc*10**8)} for a,cc in zip(A,c)],open(str(__import__('pathlib').Path(__file__).resolve().parents[1]/'verification/v6/trimer_trial.json'),'w'),indent=2)
