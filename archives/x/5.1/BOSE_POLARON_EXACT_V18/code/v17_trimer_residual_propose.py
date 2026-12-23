"""Floating-point proposal, not the certified residual evaluation."""
import numpy as np,json
from scipy.linalg import eigh
from pathlib import Path
root=Path(__file__).resolve().parents[1];D=20000000; e=-.0001782
old=json.loads((root/'verification/v11/trimer_trial.json').read_text())
keys=sorted((r['a'],r['b'],r['d']) for r in old if r['a']<=r['d']);A=np.array(keys,dtype=float)/D;B=A[:,[2,1,0]]
K=np.array([[1.,.5],[.5,1.]]);P=np.array([[0,0,0],[1,0,0],[0,0,1],[1,-1,1]],float);v=np.array([1,-1.34027255,-1.34027255,.001]);n=len(A)
def prep(A):
 M=np.zeros((len(A),2,2));M[:,0,0]=A[:,0];M[:,0,1]=M[:,1,0]=A[:,1];M[:,1,1]=A[:,2];return M@K@M,3*np.einsum('ij,nji->n',K,M)-e
FA,ca=prep(A)
def mats(B):
 FB,cb=prep(B); S=np.empty((n,n));RR=np.empty_like(S)
 for l in range(0,n,64):
  h=min(l+64,n); C=A[l:h,None,:]+B[None,:,:];f=FA[l:h,None,:,:];g=FB[None,:,:,:];rr=np.zeros(C.shape[:2]);
  for i in range(4):
   for j in range(4):
    d=C+P[i]+P[j];x,y,z=d[:,:,0],d[:,:,1],d[:,:,2];det=x*z-y*y;ss=det**(-1.5);inv=np.empty((*det.shape,2,2));inv[:,:,0,0]=z/det;inv[:,:,0,1]=inv[:,:,1,0]=-y/det;inv[:,:,1,1]=x/det
    val=ss*v[i]*v[j]
    if i==0:
     fi=f@inv;mi=ca[l:h,None]-3*(fi[:,:,0,0]+fi[:,:,1,1]);val=val*mi
    if j==0:
     gi=g@inv;mj=cb[None,:]-3*(gi[:,:,0,0]+gi[:,:,1,1]);val=val*mj
    if i==j==0:
     val=val+ss*6*np.einsum('...ij,...ji->...',fi,gi);S[l:h]=ss
    rr+=val
  RR[l:h]=rr
 return S,RR
S,R=mats(A);S2,R2=mats(B);S+=S2;R+=R2;fac=1/np.sqrt(np.diag(S));S*=fac[:,None]*fac[None,:];R*=fac[:,None]*fac[None,:];S=(S+S.T)/2;R=(R+R.T)/2
w,z=eigh(S,check_finite=False);print('basis',n,'overlap max',w[-1],flush=True)
for cutoff in [1e-6,1e-8,1e-10]:
 sel=w>cutoff;Q=z[:,sel]/np.sqrt(w[sel]);G=Q.T@R@Q;ev,vec=eigh((G+G.T)/2,subset_by_index=[0,0],check_finite=False); c=fac*(Q@vec[:,0]);c/=max(abs(c));print('cutoff',cutoff,'rank',sum(sel),'res^2',ev[0],flush=True)
 if cutoff==1e-8:
  coeff=np.round(c*10**13).astype(np.int64);out=[]
  for (a,b,d),cc in zip(keys,coeff):
   if not cc:continue
   if a==d:out.append(dict(a=a,b=b,d=d,coef=int(2*cc)))
   else:out.extend([dict(a=a,b=b,d=d,coef=int(cc)),dict(a=d,b=b,d=a,coef=int(cc))])
  (root/'verification/v17/trimer_residual_trial.json').write_text(json.dumps(out,indent=2)+'\n')
