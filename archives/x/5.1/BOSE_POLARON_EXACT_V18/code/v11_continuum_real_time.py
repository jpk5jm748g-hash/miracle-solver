"""Deterministic finite-continuum real-time error certificate.
Only the bath eigenvector proposal uses SciPy. All acceptance tests and
propagation/residual bounds use rational or guarded integer arithmetic.
L=2*pi, m=M=1, sigma=5/2, N=2, b=1, gamma=12, in Haar Fourier basis.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from itertools import product
import json, numpy as np
from scipy.sparse.linalg import LinearOperator,eigsh
R=Path(__file__).resolve().parents[1]; outdir=R/'verification/v11';B=10**8;LIMIT=2**63-1
x=F(25,8);term=s=F(1)
for j in range(1,81):term*=x/j;s+=term
rem=term*x/81/(1-x/82);ql=1/(s+rem);qh=1/s
S=1+2*qh/(1-qh**3);tail=3*(2*qh**4/(1-qh**5))*S*S
# round every retained Fourier coefficient downward; use exact q lower.
def terms(n):
 a=[]
 for k in product(range(-1,2),repeat=3):
  if not any(k):continue
  q=ql**sum(i*i for i in k);qhi=qh**sum(i*i for i in k)
  if n==1:
   c=int(B*q);assert 0<=qhi-F(c,B)<F(1,B);a.append((k,c))
  else:
   for sh,b in [(k+(-k[0],-k[1],-k[2]),1),(k+(0,0,0),12),((0,0,0)+k,12)]:
    c=int(B*b*q);assert 0<=b*qhi-F(c,B)<F(1,B);a.append((sh,c))
 return a

def norm2(a):
 a=a.ravel();mx=int(np.max(np.abs(a))) if a.size else 0
 if not mx:return 0
 assert mx*mx<=LIMIT
 chunk=max(1,LIMIT//(mx*mx))
 return sum(int(np.sum(a[i:i+chunk]**2,dtype=np.int64)) for i in range(0,len(a),chunk))
def ceilroot(n):
 n=int(n);r=isqrt(n);return r+int(r*r<n)
def norm(a,b=None):return F(ceilroot(norm2(a)+(norm2(b) if b is not None else 0)),B)
def geom(K,n):
 d=3*n;sh=(2*K+1,)*d;ex=(2*K+3,)*d;g=np.indices(sh,dtype=np.int64)-K
 diag=np.sum(g*g,axis=0)
 if n==2:diag+=np.sum(g[:3]*g[3:],axis=0)
 center=(slice(1,-1),)*d;t=terms(n)
 shifts=[(tuple(slice(1+i,1+i+2*K+1) for i in s),c) for s,c in t]
 return sh,ex,diag,center,shifts

def act(v,G):
 sh,ex,diag,center,shifts=G;mx=int(np.max(np.abs(v)));bound=int(diag.max())*mx
 assert bound+sum((abs(c)*mx+B-1)//B+1 for _,c in shifts)<LIMIT
 a=np.zeros(ex,dtype=np.int64);a[center]=diag*v
 for sl,c in shifts:
  assert abs(c)*mx<LIMIT
  a[sl]+=(c*v)//B
 return a
# Bath trial from a small floating eigensolver, then exact residual in the entire
# continuum, including all omitted Fourier terms and integer rounding.
K=3;G=geom(K,1);sh,ex,diag,center,shifts=G

def float_bath(v):
 v=v.reshape(sh);a=np.zeros(ex);a[center]=diag*v
 for sl,c in shifts:a[sl]+=c/B*v
 return a[center].ravel()
w,z=eigsh(LinearOperator((np.prod(sh),)*2,matvec=float_bath,dtype=float),k=1,which='SA',tol=1e-12,v0=np.ones(np.prod(sh)))
v=np.rint(z[:,0].reshape(sh)*B).astype(np.int64);v=(v+v[::-1,::-1,::-1])//2
if v[K,K,K]<0:v=-v
E=F(round(float(w[0])*B),B);a=act(v,G);a[center]-=(int(E*B)*v)//B
nb=norm(v);nblo=F(isqrt(norm2(v)),B)
# 27 rounded terms in extended real vector, including the energy multiplication.
dB=tail+F(26,B);r=norm(a)+F(27*ceilroot(np.prod(ex)),B)+dB*nb
potmax=(S**3-1);gap=1-potmax-E
assert gap>0 and E+r/nblo<1-potmax
# The bottom is <=0, second eigenvalue >=1-potmax. Projection error.
prep=max(abs(nblo-1),abs(nb-1))+F(3,2)*r/gap
assert prep<F(1,100)
# Same basis in 6-dimensional relative coordinates; exact exchange symmetry.
Kfull=3;G=geom(Kfull,2);sh,ex,diag,center,shifts=G
vr=np.zeros(sh,dtype=np.int64);vi=np.zeros(sh,dtype=np.int64)
for k in product(range(-K,K+1),repeat=3):vr[tuple(i+Kfull for i in k)+tuple(-i+Kfull for i in k)]=v[tuple(i+K for i in k)]
v0=vr.copy();dt=F(1,32);order=10;err=F(0);delta=25*tail+F(78,B);records=[]
# Integer vector Hamiltonian action on enlarged grid (finite Fourier kernel).
# Each action differs from the exact rational one by <=78/B per component.
roundH=F(78*ceilroot(2*int(np.prod(ex))),B)
roundw=F(ceilroot(2*int(np.prod(sh))),B)
for step in range(1,17):
 wr,wi=vr.copy(),vi.copy();pr,pi=wr.copy(),wi.copy();res=F(0)
 for j in range(order+1):
  hr,hi=act(wr,G),act(wi,G)
  if j==order:
   res+=dt/(j+1)*(norm(hr,hi)+roundH);break
  # Split numerical residual into in-band arithmetic and out-of-band leakage.
  ir,ii=hr[center].copy(),hi[center].copy();hr[center]=0;hi[center]=0
  res+=dt/(j+1)*(norm(hr,hi)+roundH)+roundw
  den=dt.denominator*(j+1);num=dt.numerator
  # real = H*imag, imag = -H*real for -i H.
  assert max(int(np.max(np.abs(ir))),int(np.max(np.abs(ii))))*num<LIMIT
  wr=(num*ii)//den;wi=(-num*ir)//den
  assert int(np.max(np.abs(pr)))+int(np.max(np.abs(wr)))<LIMIT
  assert int(np.max(np.abs(pi)))+int(np.max(np.abs(wi)))<LIMIT
  pr+=wr;pi+=wi
 vr,vi=pr,pi;err+=res;t=step*dt
 if step%4:continue
 # Exact dot products; using Python integers avoids any overflow.
 re=F(sum(int(a)*int(b) for a,b in zip(v0.ravel(),vr.ravel())),B*B)
 im=F(sum(int(a)*int(b) for a,b in zip(v0.ravel(),vi.ravel())),B*B)
 # compare exact H with retained Fourier operator, then exact normalized bath.
 radius=nb*(err+t*delta*nb)+(1+nb)*prep
 radius=F(-((-radius.numerator*10**10)//radius.denominator),10**10)
 # exact rational outward magnitude bounds via triangle inequality in C.
 q=re*re+im*im;mr=F(isqrt((q*B*B).numerator//(q*B*B).denominator),B)
 maglo=max(F(0),mr-radius);maghi=min(F(1),mr+F(1,B)+radius)
 row={'t':float(t),'re':float(re),'im':float(im),'radius':float(radius),'radius_exact':str(radius),'abs_lower':float(F(maglo.numerator*10**8//maglo.denominator,10**8)),'abs_upper':float(F(-((-maghi.numerator*10**8)//maghi.denominator),10**8)),'polynomial_defect':float(err),'potential_error':float(t*delta*nb),'prep_error':float(prep)}
 records.append(row);print(row,flush=True)
result={'N':2,'sigma':2.5,'L':'2*pi','gamma':12,'b':1,'basis':int(np.prod(sh)),'bath_basis':int(np.prod((2*K+1,)*3)),'bath_trial_energy':float(E),'bath_residual_bound':float(r),'bath_state_error_bound':float(prep),'potential_norm_error_bound':float(delta),'records':records,'meaning':'centered amplitude <Omega_B, exp(-it(H_g-25)) Omega_B>; magnitude equals physical RF amplitude; original continuum Gaussian potentials retained in the error bound'}
(outdir/'REALTIME_CERT.json').write_text(json.dumps(result,indent=2)+'\n')
