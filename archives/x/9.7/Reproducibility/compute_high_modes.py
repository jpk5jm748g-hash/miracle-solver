import numpy as np,json
from pathlib import Path
from scipy.special import jv,jn_zeros,iv,kv
from numpy.polynomial.legendre import leggauss
P=Path(__file__).resolve().parent
R,b,s,L,Z=20.,0.5,1.,30.,2.
for mm in range(12,29):
 xr,xw=leggauss(40);r=(xr+1)/2;rw=xw/2
 ph=2*np.pi*np.arange(72)/72; alpha=jn_zeros(1,1)[0]
 norm=1/(np.pi*jv(2,alpha)**2)
 vals=[]
 for k in (1,3,5,7):
  kap=k*np.pi/(2*Z)
  a=iv(mm,kap*s)*kv(mm,kap*b)-kv(mm,kap*s)*iv(mm,kap*b)
  D=iv(mm,kap*L)*kv(mm,kap*b)-kv(mm,kap*L)*iv(mm,kap*b)
  tot=0.
  for ri,wi in zip(r,rw):
   rad=R+ri*np.cos(ph);z=ri*np.sin(ph)
   g=a*(iv(mm,kap*L)*kv(mm,kap*rad)-kv(mm,kap*L)*iv(mm,kap*rad))/D
   tot+=np.mean(g*np.cos(k*np.pi*z/(2*Z)))*wi*ri*2*np.pi*norm*jv(1,alpha*ri)**2
  vals.append(tot)
 print(mm,4/Z*sum(vals),flush=True)
