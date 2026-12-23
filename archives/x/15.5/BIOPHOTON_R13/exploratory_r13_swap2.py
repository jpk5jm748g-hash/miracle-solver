from fractions import Fraction as F
from math import isqrt,factorial
import numpy as np, sys,time
N=int(sys.argv[1]); M=int(sys.argv[2]); D=10**11; R=10**7; E=10**9; m=2**16
U=np.arange(M,dtype=np.int64); I,J=np.meshgrid(U,U,indexing='ij'); rlo=M*M+I*I+J*J; rhi=M*M+(I+1)**2+(J+1)**2
sl=np.array([isqrt(int(k)*R*R)//M for k in rlo.flat],dtype=np.int64).reshape(M,M); sh=np.array([isqrt(int(k)*R*R)//M+1 for k in rhi.flat],dtype=np.int64).reshape(M,M)
# only Python integers for bound construction; int64 squares of E-scaled values <= E^2.
al=51*(rhi-M*M)<=49*M*M; ah=51*(rlo-M*M)<=49*M*M
ceil=lambda a,b:(a+b-1)//b
def probs(d0,d1):
 den=N*R*m
 lo=np.array([E*(den-d1*int(v))//den for v in sh.flat],dtype=np.int64).reshape(M,M); hi=np.array([ceil(E*den,den+d0*int(v)) for v in sl.flat],dtype=np.int64).reshape(M,M)
 assert np.min(lo)>0
 for _ in range(16):lo=lo*lo//E;hi=ceil(hi*hi,E)
 lo=np.array([int(e)*D*113*R//(E*4*355*int(k)*int(r)) for e,k,r in zip(lo.flat,rhi.flat,sh.flat)],dtype=np.int64).reshape(M,M)*al
 hi=np.array([ceil(int(e)*D*106*R,E*4*333*int(k)*int(r)) for e,k,r in zip(hi.flat,rlo.flat,sl.flat)],dtype=np.int64).reshape(M,M)*ah
 return lo,hi
# interval count of two signs in any union of intervals, all in units N*M
x=np.arange(2*N,dtype=np.int64)[:,None];u=U[None,:]
def counts(d0,d1,segments):
 lplus=x*M+d0*u;hplus=(x+1)*M+d1*(u+1);lminus=x*M-d1*(u+1);hminus=(x+1)*M-d0*u
 lo=np.zeros_like(lplus);hi=np.zeros_like(lplus)
 for l,h in [(lplus,hplus),(lminus,hminus)]:
  for a,b in segments:
   lo+=(l>=a*N*M)&(h<=b*N*M)
   hi+=(l<=b*N*M)&(h>=a*N*M)
 return lo,np.minimum(hi,2)
def face(d0,d1):
 lo,hi=probs(d0,d1); a,A=counts(d0,d1,[(0,1),(3,4)]); b,B=counts(d0,d1,[(1,3)])
 # score outer x inner y minus inner x outer y
 low=a@lo@b.T-B@hi@A.T; high=A@hi@B.T-b@lo@a.T
 return low,high
mask=np.triu(np.ones((2*N,2*N),dtype=bool)); min_e=0; min_o=0;arg_e=arg_o=None
for z in range(3*N//2):
 l,h=face(z,z+1);ll,hh=face(3*N-z-1,3*N-z)
 if 2*(z+1)<=N:l=np.maximum(l,0)
 ee=l+ll; oo=l-hh
 for name,v in [('e',ee),('o',oo)]:
  idx=np.argmin(np.where(mask,v,10*D)); val=int(v.flat[idx]);
  if name=='e' and val<min_e:min_e=val;arg_e=(*np.unravel_index(idx,v.shape),z)
  if name=='o' and val<min_o:min_o=val;arg_o=(*np.unravel_index(idx,v.shape),z)
print(N,M,min_e/D,arg_e,min_o/D,arg_o,flush=True)
