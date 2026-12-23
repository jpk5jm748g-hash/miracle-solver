"""Floating-point proposal only; integer verifier supplies the variational certificate."""
import numpy as np,json
from scipy.linalg import eigh
from pathlib import Path
from itertools import product
root=Path(__file__).resolve().parents[1]; D=20000000
old=json.loads((root/'verification/v6/trimer_trial.json').read_text())
keys={(a['a']*100,a['b']*100,a['d']*100) for a in old}
# Increase the logarithmic range and add asymmetric, off-diagonal correlations.
vals=np.geomspace(1e-6,5,19)
for a,b in product(vals,repeat=2):
    x=round((a+b)*D/2);y=round((a-b)*D/2)
    if x*x>y*y: keys.add((x,y,x))
for a,b in product(vals,repeat=2):
    if a>b:continue
    for k in [0,-.72,-.35,.35,.72]:
        x,y,z=round(a*D),round(k*np.sqrt(a*b)*D),round(b*D)
        if x*z>y*y and x>0:keys.update([(x,y,z),(z,y,x)])
# Use normalized symmetric Gaussian combinations. Matrix elements evaluated in batches.
keys=sorted(k for k in keys if k[0]<=k[2]); A=np.array(keys)/D
# Direct and exchanged matrix element arrays.
def matrices(A,B):
    a,b,d=A.T[:, :,None];e,f,k=B.T[:,None,:];x=a+e;y=b+f;z=d+k;det=x*z-y*y
    # explicit tr(A K B C^-1); K=[[1,.5],[.5,1]]
    t00=(a+.5*b)*e+(b+.5*a)*f;t01=(a+.5*b)*f+(b+.5*a)*k
    t10=(b+.5*d)*e+(d+.5*b)*f;t11=(b+.5*d)*f+(d+.5*b)*k
    kin=3*(t00*z-(t01+t10)*y+t11*x)/det
    S=det**(-1.5)
    H=S*kin-1.34027255*(((x+1)*z-y*y)**(-1.5)+(x*(z+1)-y*y)**(-1.5))+.001*((x+1)*(z+1)-(y-1)**2)**(-1.5)
    return S,H
B=A[:,[2,1,0]];S,H=matrices(A,A);S2,H2=matrices(A,B);S+=S2;H+=H2
fac=1/np.sqrt(np.diag(S));S*=fac[:,None]*fac[None,:];H*=fac[:,None]*fac[None,:]
S=(S+S.T)/2;H=(H+H.T)/2
w,z=eigh(S,check_finite=False);sel=w>1e-10;z=z[:,sel]/np.sqrt(w[sel]);G=z.T@H@z;ev,vec=eigh((G+G.T)/2,subset_by_index=[0,0],check_finite=False);c=fac*(z@vec[:,0]);c/=max(abs(c));c=np.round(c*1e11).astype(np.int64)
out=[]
for (a,b,d),cc in zip(keys,c):
 if not cc:continue
 if a==d:out.append(dict(a=a,b=b,d=d,coef=int(2*cc)))
 else:out.extend([dict(a=a,b=b,d=d,coef=int(cc)),dict(a=d,b=b,d=a,coef=int(cc))])
(root/'verification/v11/trimer_trial.json').write_text(json.dumps(out,indent=2)+'\n');print('symmetric basis',len(keys),'rank',sum(sel),'terms',len(out),'proposal',ev[0])
