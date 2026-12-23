#!/usr/bin/env python3
"""R13 exact integer outward quadrature for two exchange-odd stationary modes.
No random numbers; no floating point used in certificate comparisons.
"""
from fractions import Fraction as F
from math import isqrt, factorial
from pathlib import Path
import numpy as np, json, sys, platform, csv
P=Path(__file__).resolve().parent
N=48; M=96; D=10**11; R=10**7; E=10**9; m=2**16
U=np.arange(M,dtype=np.int64); I,J=np.meshgrid(U,U,indexing='ij'); rlo=M*M+I*I+J*J; rhi=M*M+(I+1)**2+(J+1)**2
sl=np.array([isqrt(int(k)*R*R)//M for k in rlo.flat],dtype=np.int64).reshape(M,M); sh=np.array([isqrt(int(k)*R*R)//M+1 for k in rhi.flat],dtype=np.int64).reshape(M,M)
assert all(int(l)**2*M*M<=int(k)*R*R for l,k in zip(sl.flat,rlo.flat))
assert all(int(h)**2*M*M>=int(k)*R*R for h,k in zip(sh.flat,rhi.flat))
al=51*(rhi-M*M)<=49*M*M; ah=51*(rlo-M*M)<=49*M*M
ceil=lambda a,b:(a+b-1)//b
# Red-band t=1/mm; angular tile mass dOmega/(4pi) exp(-d*r).
def probs(d0,d1):
 den=N*R*m
 lo=np.array([E*(den-d1*int(v))//den for v in sh.flat],dtype=np.int64).reshape(M,M); hi=np.array([ceil(E*den,den+d0*int(v)) for v in sl.flat],dtype=np.int64).reshape(M,M)
 assert np.min(lo)>0 and np.max(hi)<=E
 for _ in range(16):lo=lo*lo//E;hi=ceil(hi*hi,E)
 assert E*E+E<2**63 and np.all(lo<=hi)
 lo=np.array([int(e)*D*113*R//(E*4*355*int(k)*int(r)) for e,k,r in zip(lo.flat,rhi.flat,sh.flat)],dtype=np.int64).reshape(M,M)*al
 hi=np.array([ceil(int(e)*D*106*R,E*4*333*int(k)*int(r)) for e,k,r in zip(hi.flat,rlo.flat,sl.flat)],dtype=np.int64).reshape(M,M)*ah
 assert np.all(lo<=hi) and np.min(lo)>=0
 # Max absolute intermediate/final matrix products, including subtraction.
 assert 8*M*M*int(hi.max())<2**63
 return lo,hi
# Count +/- slopes with hits in outer or inner intervals on a four-mm axis.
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
 lo,hi=probs(d0,d1);a,A=counts(d0,d1,[(0,1),(3,4)]);b,B=counts(d0,d1,[(1,3)])
 low=a@lo@b.T-B@hi@A.T;high=A@hi@B.T-b@lo@a.T
 assert np.all(low<=high)
 return low,high
mask=np.triu(np.ones((2*N,2*N),dtype=bool));mins=[0,0];args=[None,None]
for z in range(3*N//2):
 l,h=face(z,z+1);ll,hh=face(3*N-z-1,3*N-z)
 # Analytic near-face nonnegativity for ordered x<=y<=2 and depth<=1/2.
 if 2*(z+1)<=N:l=np.maximum(l,0)
 for j,v in enumerate([l+ll,l-hh]):
  idx=int(np.argmin(np.where(mask,v,10*D)));val=int(v.flat[idx]);
  if val<mins[j]:mins[j]=val;args[j]=[*map(int,np.unravel_index(idx,v.shape)),z]
assert mins==[-505886177,-505886177],mins
# Fractional upper bounds for collision norm on the double-odd wedge (volume 12),
# and triple-odd wedge (volume 6). Gaussian reflection positivity.
for rad,vol,upper in [(F(3,2),12,F(5)),(F(6,5),6,F(10,3))]:
 assert F(4,3)*F(333,106)*rad**3>vol
 assert sum(rad**k/factorial(k) for k in range(24))+rad**24/factorial(24)/(1-rad/25)<upper
c=[F(49,50)*F(4,5),F(49,50)*F(7,10)]
# At (.5,1.5,.5), all accepted near-z hits have positive weight. The
# cap cos(theta)>=3/4 gives >1/16; far-z absolute mass <1/80.
assert sum(F(2,3)**k/factorial(k) for k in range(24))+F(2,3)**24/factorial(24)/(1-F(2,3)/25)<2
assert sum(F(5,2)**k/factorial(k) for k in range(11))>12
B=[F(-v,D) for v in mins];h=[F(1,20)-ci/(1-ci)*bi for ci,bi in zip(c,B)]
# Exact group action and orthogonality in archived original geometry.
b=np.load(P/'benchmark.npz');coords=b['coords'];ports=b['ports'];old=np.load(P/'r12_contrasts.npz');U0=old['source_contrasts'];W0=old['red_port_contrasts']
assert coords.shape==(48,3) and ports.shape==(80,3)
outer=lambda i: int(i in (0,3))
u=np.array([outer(x)-outer(y) if z!=1 else 0 for x,y,z in coords],dtype=np.int64)
zsign=np.array([1-z for x,y,z in coords],dtype=np.int64)
w=np.array([outer(coords[j,0])-outer(coords[j,1]) if ax==2 else 0 for j,ax,sg in ports],dtype=np.int64)
wz=w*np.array([-sg for j,ax,sg in ports],dtype=np.int64)
UU=np.column_stack([U0,u,u*zsign]);WW=np.column_stack([W0,w,wz]);assert np.array_equal(UU.T@UU,np.diag([8]*8+[16,16]));assert np.array_equal(WW.T@WW,np.diag(np.diag(WW.T@WW))) and np.all(np.diag(WW.T@WW)[8:]==16)
lut={tuple(p):i for i,p in enumerate(ports)}
perm=np.ravel_multi_index(coords[:,[1,0,2]].T,(4,4,3));pport=np.array([lut[perm[j],1-ax if ax<2 else 2,sg] for j,ax,sg in ports]);assert np.array_equal(UU[perm,8:],-UU[:,8:]);assert np.array_equal(WW[pport,8:],-WW[:,8:]);assert np.array_equal(UU[perm][:,[0,3]],UU[:,[0,3]])
for ax in range(3):
 cc=coords.copy();cc[:,ax]=[3,3,2][ax]-cc[:,ax];pp=np.ravel_multi_index(cc.T,(4,4,3));rr=np.array([lut[pp[j],a,-sg if a==ax else sg] for j,a,sg in ports]);s=np.array([1,-1 if ax==2 else 1]);assert np.array_equal(UU[pp,8:],UU[:,8:]*s) and np.array_equal(WW[rr,8:],WW[:,8:]*s)
new_sigma=[F(7,50)*a for a in h];sigma8=F(48418533289,15700000000000);assert min(new_sigma)>sigma8
res=dict(environment={'python':sys.version,'numpy':np.__version__,'platform':platform.platform()},source_cells=(2*N)**2*(3*N//2),angular_tiles=M*M,scale=D,lower_numerators=mins,worst_indices=args,negative_upper=list(map(str,B)),collision_norm_upper=list(map(str,c)),witness_lower=list(map(str,h)),new_mode_singular_lower=list(map(str,new_sigma)),new_mode_singular_lower_decimal=list(map(float,new_sigma)),deterministic_rank_lower=10,sigma10_lower=str(sigma8),sigma10_lower_decimal=float(sigma8),exact_integer_checks='PASS')
(P/'results_r13_rank.json').write_text(json.dumps(res,indent=2)+'\n');np.savez_compressed(P/'r13_contrasts.npz',source_contrasts=UU,red_port_contrasts=WW)
with open(P/'r13_port_map.csv','w',newline='') as f:
 cw=csv.writer(f);cw.writerow(['port','cell_x','cell_y','cell_z','axis','outward_sign','even','x','y','z','xy','xz','yz','xyz','exchange_odd','exchange_odd_z']);cw.writerows([[i,*coords[j],a,sg,*WW[i]] for i,(j,a,sg) in enumerate(ports)])
print(json.dumps(res,indent=2))
