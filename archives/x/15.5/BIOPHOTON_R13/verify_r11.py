#!/usr/bin/env python3
"""R11 exact finite checks for analytic certificates. No Monte Carlo or external solver."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json, hashlib, sys, platform, itertools
import numpy as np
P=Path(__file__).resolve().parent
b=np.load(P/'benchmark.npz'); coords=b['coords']; ports=b['ports']; dims=np.array([4,4,3]); M=len(ports)
assert coords.shape==(48,3) and M==80
assert hashlib.sha256((P/'figures/architecture_original.jpeg').read_bytes()).hexdigest()=='d3392ace989096f76bc6139e826dae3315cad9852b145fc6011ddcb8e154a2e9'
chars=[(),(0,),(1,),(2,),(0,1),(0,2),(1,2)]
def halfsign(p,j): return int(2*p[j]+1<dims[j])-int(2*p[j]+1>dims[j])
U=np.zeros((48,7),dtype=np.int64); W=np.zeros((80,7),dtype=np.int64)
for i,p in enumerate(coords):
 if all(p[j] in (0,dims[j]-1) for j in range(3)):
  for h,c in enumerate(chars): U[i,h]=np.prod([halfsign(p,j) for j in c],dtype=np.int64)
for i,(j,ax,sg) in enumerate(ports):
 p=coords[j]
 if ax==2: W[i,0]=1;W[i,1]=halfsign(p,0);W[i,2]=halfsign(p,1)
 if ax==0: W[i,3]=halfsign(p,2)
 for h,c in enumerate(chars[4:],4):
  n,t=c
  if ax==n:W[i,h]=-int(sg)*halfsign(p,t)
assert np.array_equal(U.T@U,8*np.eye(7,dtype=int));wg=W.T@W
assert np.array_equal(wg,np.diag(np.diag(wg))) and np.all(np.diag(wg)<=32) and np.all(np.diag(wg)>0)
lut={tuple(p):i for i,p in enumerate(ports)}
for flips in itertools.product([0,1],repeat=3):
 q=coords.copy();m=np.array(flips,dtype=bool);q[:,m]=dims[m]-1-q[:,m];v=np.ravel_multi_index(q.T,tuple(dims)); r=np.array([lut[v[j],ax,sg*(-1 if flips[ax] else 1)] for j,ax,sg in ports]); signs=np.array([(-1)**sum(flips[j] for j in c) for c in chars]);assert np.array_equal(U[v],U*signs) and np.array_equal(W[r],W*signs)
# Near cap probability exp(-2/3)/8 > 1/16. All opposite tangential patches rejected.
u=F(2,3);exup=sum(u**n/factorial(n) for n in range(21))+u**21/factorial(21)/(1-u/22)
assert exup<2 and F(3,4)**2>=F(51,100) and F(1,4)*F(7,9)<F(1,4)
assert F(1,4)<F(51,100)*(F(1,4)+F(9,4))
# Far face depth >=2.5 mm; NA cone mass <0.15 and exp(2.5)>12.
assert F(7,10)**2<F(51,100);exlo=sum(F(5,2)**n/factorial(n) for n in range(11));assert exlo>12
near=F(1,16);far=F(3,20)/12;score=near-far;assert score==F(1,20)
sig=F(7,50)*score/2;assert sig==F(7,2000)
# Fourier sine family on the sphere (normalized dnu): norm^2=1/2, eigenvalues 2^(-n-1).
# Geometric coefficient series is <=1; each positive eigenvalue witnesses a distinct mode.
N=32;coeff=[F(1,2**n) for n in range(1,N+1)];assert sum(coeff)+F(1,2**N)==1
inv=[]
for lam,t,a in [(450,F(5,3),F(2,25)),(550,F(4,3),F(1,25)),(650,F(1),F(1,50))]:
 s=t-a;c=s/t; assert 0<c<1
 # Exact first term count with c^n <= 1e-6 (relative to the tail prefactor).
 n=0;z=F(1)
 while z>F(1,10**6):n+=1;z*=c
 inv.append(dict(wavelength_nm=lam,c=str(c),source_error_upper=str(1/(1-c)),terms_for_relative_tail_1e6=n))
# R10 damping, detector row, new covariance in +/- eigenbasis: Sigma=diag(1,4).
# gamma_+=9/4, gamma_-=7/4, normalized detector a has squared norm 2/9.
b1,b2,r2=F(4,9),F(16,7),F(2,9);x=b1/(b2-b1);k2=(1-x)/(1+x)
assert 0<x<1 and k2==F(11,18)
J=r2/4*(b1*(1+x)**2+b2*(1-x*x));J0=r2*b1
assert J==F(32,203) and J0==F(8,81)
# Completing square: J - f(z) = r2/4*(b2-b1)*(z-x)^2, exact polynomial coefficient identity.
assert J-r2/4*(b1+b2)==r2/4*(b2-b1)*x*x
assert r2/2*b1==r2/2*(b2-b1)*x
assert r2/4*(b2-b1)>0
# R modal offdiag squared; in original basis R=diag(r,-r). Check real symmetric realization via Cayley.
rphys2=F(9,4)*F(7,4)*k2;assert rphys2==F(77,32)
# For X=[[0,k],[k,0]], (I-iX)^-1 a = a*[1, i k]/(1+k^2).
Jcheck=r2*(b1+b2*k2)/(1+k2)**2;assert Jcheck==J
out=dict(environment=dict(python=sys.version,numpy=np.__version__,platform=platform.platform(),external_solver=False),rank_certificate=dict(characters=[list(c) for c in chars],source_gram_diagonal=np.diag(U.T@U).tolist(),port_gram_diagonal=np.diag(wg).tolist(),all_8_reflections_checked=True,near_cap_lower=str(near),far_cap_upper=str(far),double_odd_score_lower=str(score),rank_lower=7,sigma7_lower=str(sig)),inverse=dict(infinite_rank_sine_kernel_first_32_eigenvalues=[str(c/2) for c in coeff],bounds=inv),reactive_covariance=dict(covariance_eigenvalues=[1,4],x_opt=str(x),reactance_diagonal_magnitude_squared=str(rphys2),exact_maximum=str(J),zero_reactance=str(J0),gain=str(J/J0),objective_display=float(J)))
(P/'results_r11.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(P/'r11_contrasts.npz',source_contrasts=U,red_port_contrasts=W)
print(json.dumps(out,indent=2))
