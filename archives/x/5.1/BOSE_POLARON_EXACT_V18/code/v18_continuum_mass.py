"""Exact-rational residual enclosure of a 3-particle continuum curvature.
Floating SciPy proposals only; acceptance uses integer actions, rational norm
bounds, full Gaussian Fourier tails, and a certified odd-sector gap.
L=2*pi, m=M=1, sigma=3, N=2; Gaussian Fourier mean amplitudes b=1, gamma=4.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from itertools import product
import json, numpy as np
from scipy.sparse.linalg import LinearOperator,eigsh,cg
root=Path(__file__).resolve().parents[1]; out=root/'verification/v18'; B=10**10; LIMIT=2**63-1
# exp(-9/2) interval: positive exponential Taylor + geometric tail.
x=F(9,2);term=s=F(1)
for j in range(1,81):term*=x/j;s+=term
rem=term*x/81/(1-x/82);ql=1/(s+rem);qh=1/s
S=1+2*qh/(1-qh**3);tail=3*(2*qh**4/(1-qh**5))*S*S
def up(x,scale=10**12):return F(-((-x.numerator*scale)//x.denominator),scale)
P=up(9*(S**3-1)); assert P<1
poterr=up(9*tail+F(78,B))
K=2;h=2*K+1;shape=(h,)*6;ex=(h+2,)*6;g=np.indices(shape,dtype=np.int64)-K
kin=np.sum(g*g,axis=0)+np.sum(g[:3]*g[3:],axis=0); cur=-(g[0]+g[3]);center=(slice(1,-1),)*6
shifts=[]
for k in product(range(-1,2),repeat=3):
 if not any(k):continue
 lo=ql**sum(i*i for i in k);hi=qh**sum(i*i for i in k)
 for sh,amp in [(k+tuple(-i for i in k),1),(k+(0,0,0),4),((0,0,0)+k,4)]:
  c=int(B*amp*lo);assert 0<=amp*hi-F(c,B)<F(1,B)
  shifts.append((tuple(slice(1+i,1+i+h) for i in sh),c))
assert len(shifts)==78
N=int(np.prod(shape));Ne=int(np.prod(ex))
def ceilroot(n):r=isqrt(int(n));return r+int(r*r<n)
def n2(a):
 a=a.ravel(); mx=int(np.max(np.abs(a)))
 if not mx:return 0
 if mx*mx>LIMIT:return sum(int(x)**2 for x in a)
 n=max(1,LIMIT//(mx*mx));return sum(int(np.sum(a[i:i+n]**2,dtype=np.int64)) for i in range(0,len(a),n))
def nup(a):return F(ceilroot(n2(a)),B)
def nlo(a):return F(isqrt(n2(a)),B)
def sqrtup(r):
 assert r>=0; z=(r.numerator*B*B+r.denominator-1)//r.denominator
 return F(ceilroot(z),B)
def dot(a,b):return F(sum(int(x)*int(y) for x,y in zip(a.ravel(),b.ravel())),B*B)
def act(v):
 mx=int(np.max(np.abs(v)));assert int(kin.max())*mx+sum((abs(c)*mx+B-1)//B+1 for _,c in shifts)<LIMIT
 a=np.zeros(ex,dtype=np.int64);a[center]=kin*v
 for sl,c in shifts:
  assert abs(c)*mx<=LIMIT
  a[sl]+=(c*v)//B
 return a
roundH=F(len(shifts)*ceilroot(Ne),B)
def floatH(v):
 v=v.reshape(shape); a=np.zeros(ex);a[center]=kin*v
 for sl,c in shifts:a[sl]+=c/B*v
 return a[center].ravel()
H=LinearOperator((N,N),matvec=floatH,dtype=float);e,v=eigsh(H,k=1,which='SA',tol=1e-13,v0=np.ones(N));e=F(round(e[0]*B),B)
v=v[:,0].reshape(shape); rev=(slice(None,None,-1),)*6;v=(v+v[rev])/2
v=(v+v.transpose(3,4,5,0,1,2))/2;v=v/np.linalg.norm(v);v=np.rint(v*B).astype(np.int64)
if v[(K,)*6]<0:v=-v
assert np.array_equal(v,v[rev]);assert np.array_equal(v,v.transpose(3,4,5,0,1,2))
nv,nvl=nup(v),nlo(v);nerr=max(abs(nv-1),abs(nvl-1));evint=int(e*B);a=act(v)
assert abs(evint)*int(np.max(np.abs(v)))<=LIMIT
a[center]-=(evint*v)//B
r=nup(a)+roundH+F(ceilroot(N),B)+poterr*nv
sep=1-P-e;eps=r/nvl; assert sep>0 and e+eps<1-P
# Entire Hamiltonian has at most one eigenvalue below 1-P by min-max.
perp=r/sep
v_err=sqrtup(2*((abs(e)+P)*perp*perp+perp*r))+(nerr+perp)*sqrtup(2*P)
Jvec=cur*v; vv=Jvec.ravel()/B
rows=[]; vectors={}
for eta in [F(0),F(1,20),F(1,10),F(1,2)]:
 A=LinearOperator((N,N),matvec=lambda x:floatH(x)+float(eta-e)*x,dtype=float)
 w,info=cg(A,vv,rtol=1e-12,atol=1e-14,maxiter=300);assert info==0
 w=w.reshape(shape);w=(w-w[rev])/2;w=np.rint(w*B).astype(np.int64);assert np.array_equal(w,-w[rev]);nw=nup(w); vectors["w_"+str(eta).replace("/","_")]=w
 wact=act(w);kint=int((eta-e)*B); assert (eta-e)*B==kint
 assert abs(kint)*int(np.max(np.abs(w)))<=LIMIT
 wact[center]+=(kint*w)//B
 roundA=roundH+F(ceilroot(N),B)+poterr*nw
 # exact quadratic functional with residual/energy/ground-vector errors
 q=2*dot(Jvec,w)-dot(w,wact[center]); err=2*v_err*nw+nw*roundA+eps*nw*nw
 res=wact.copy();res[center]-=Jvec;rw=nup(res)+roundA+eps*nw+v_err
 gap=1-P+eta; assert gap>0
 lo=max(F(0),q-err);hi=q+err+rw*rw/gap
 klo=1-2*hi;khi=1-2*lo;assert 0<klo<=khi<=1
 row={'eta':str(eta),'I_lower_exact':str(lo),'I_upper_exact':str(hi),'I_lower':float(lo),'I_upper':float(hi),'K_lower':float(klo),'K_upper':float(khi),'mass_lower':float(1/khi),'mass_upper':float(1/klo),'residual_bound':float(rw)};rows.append(row); print(row,flush=True)
# Independent kick-Stieltjes numerical check, on the Galerkin proposal only.
phi=v.ravel()/B;phi/=np.linalg.norm(phi);ev=float(e); bvec=cur.ravel(); kick=[]
for eta in [.05,.1,.5]:
 for q in [.01,.025,.05,.1]:
  a=q*q/2;A=LinearOperator((N,N),matvec=lambda x:floatH(x)+(q*bvec+a+eta-ev)*x,dtype=float)
  ww,info=cg(A,phi,rtol=2e-13,atol=1e-14,maxiter=300);assert info==0
  est=(-a-eta+(a+eta)**2*np.dot(phi,ww))/q**2
  j,info=cg(A,bvec*phi,rtol=2e-13,atol=1e-14,maxiter=300);assert info==0
  direct=np.dot(bvec*phi,j)
  kick.append({'eta':eta,'q':q,'stieltjes_estimate':float(est),'current_resolvent':float(direct),'difference':float(est-direct)})
result={'N_bath':2,'L':'2*pi','sigma':3,'gamma':4,'bath_gamma':1,'basis':N,'potential_oscillation_bound':float(P),'potential_omission_error':float(poterr),'ground_energy_center':str(e),'ground_energy_error':float(eps),'ground_residual':float(r),'current_vector_error':float(v_err),'records':rows,'kick_galerkin_only':kick}
(out/'CONTINUUM_MASS_CERT.json').write_text(json.dumps(result,indent=2)+'\n');np.savez_compressed(out/'CONTINUUM_MASS_TRIAL.npz',ground=v,scale=B,**vectors)
print('PASS: full-continuum residual certificate, kick test separate',flush=True)
