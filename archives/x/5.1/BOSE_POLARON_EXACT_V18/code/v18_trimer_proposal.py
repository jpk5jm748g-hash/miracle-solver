"""Variational proposal only. The independent integer checker certifies its upper bound."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
root=Path(__file__).resolve().parents[1]; D=20_000_000
old=json.loads((root/'verification/v11/trimer_trial.json').read_text())
oldmap={(r['a'],r['b'],r['d']):r['coef'] for r in old}
keys=sorted(k for k in oldmap if k[0]<=k[2]); n0=len(keys)
rng=np.random.default_rng(20261213)
# Add independent correlated matrices, preferentially sampling the halo and short/long pair scales.
new=set(keys)
for a,b,c in zip(np.exp(rng.uniform(np.log(2e-7),np.log(5),500)),np.exp(rng.uniform(np.log(2e-7),np.log(5),500)),rng.uniform(-.94,.94,500)):
    x,z=sorted([round(a*D),round(b*D)]); y=round(c*np.sqrt(a*b)*D)
    if x>0 and x*z>y*y and max(x,z)<=100_000_000:new.add((x,y,z))
keys=sorted(new); A=np.array(keys)/D; B=A[:,[2,1,0]]; n=len(A)
S=np.zeros((n,n));H=np.zeros_like(S)
def mats(A,B):
    a,b,d=A.T[:,:,None];e,f,k=B.T[:,None,:];x=a+e;y=b+f;z=d+k;det=x*z-y*y
    t00=(a+.5*b)*e+(b+.5*a)*f;t01=(a+.5*b)*f+(b+.5*a)*k
    t10=(b+.5*d)*e+(d+.5*b)*f;t11=(b+.5*d)*f+(d+.5*b)*k
    kin=3*(t00*z-(t01+t10)*y+t11*x)/det
    s=det**(-1.5)
    h=s*kin-1.34027255*(((x+1)*z-y*y)**(-1.5)+(x*(z+1)-y*y)**(-1.5))+.001*((x+1)*(z+1)-(y-1)**2)**(-1.5)
    return s,h
for i in range(0,n,128):
    sl=slice(i,min(i+128,n));s,h=mats(A[sl],A);s2,h2=mats(A[sl],B);S[sl]=s+s2;H[sl]=h+h2
f=1/np.sqrt(np.diag(S)); S*=f[:,None]*f[None,:]; H*=f[:,None]*f[None,:]
S=(S+S.T)/2;H=(H+H.T)/2
w,z=eigh(S,check_finite=False); print('old symmetric basis',n0,'new',n,flush=True)
# Rank truncation only proposes a trial. Exact verification does not depend on eigensolver error.
sel=w>1e-9; Q=z[:,sel]/np.sqrt(w[sel]);G=Q.T@H@Q
v,U=eigh((G+G.T)/2,subset_by_index=[0,0],check_finite=False); c=f*(Q@U[:,0]);c/=max(abs(c)); coeff=np.rint(c*1e12).astype(np.int64)
out=[]
for (a,b,d),cc in zip(keys,coeff):
    if not cc:continue
    if a==d:out.append(dict(a=a,b=b,d=d,coef=int(2*cc)))
    else:out.extend([dict(a=a,b=b,d=d,coef=int(cc)),dict(a=d,b=b,d=a,coef=int(cc))])
(root/'verification/v18/trimer_trial.json').write_text(json.dumps(out,indent=2)+'\n'); print('rank',sum(sel),'terms',len(out),'Rayleigh proposal',v[0],flush=True)
