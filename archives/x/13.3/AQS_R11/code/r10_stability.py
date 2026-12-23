#!/usr/bin/env python3
"""A posteriori stability for the actual R9 209-row frame; binary64 candidates,
conservative rounding ledger, no assumption of SVD accuracy. Replay locally.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='4'; os.environ['OMP_NUM_THREADS']='4'
from pathlib import Path
from itertools import combinations,product
import numpy as np, scipy.linalg as la, scipy, json, math, time, sys
from fractions import Fraction as Q
D=Path(__file__).resolve().parents[1]/'data'; N=51; M=209; den=32750
v=np.loadtxt(D/'r9_frame_209.csv',delimiter=',',skiprows=1,dtype=np.int64).reshape(M,N,6); assert (v*v).reshape(M,N,2,3).sum(-1).max()<=den**2
coords=list(product(range(4),repeat=2))[1:]; ij=np.array([(a,b) for a,b in product(range(15),repeat=2) if a>=3 or b>=3]); a,b=ij.T; edges=list(combinations(range(N),2)); E=len(edges); K=E*7; R=M*N
r,q=v[:,:,:3],v[:,:,3:]
num=np.stack([-(r*q).sum(-1)*r[:,:,j-1] if i==0 else q[:,:,i-1]*den**2 if j==0 else q[:,:,i-1]*r[:,:,j-1]*den for i,j in coords],axis=2)
assert np.abs(num).max()<2**53 and den**3<2**53
f=num.astype(float)/float(den**3); g=np.zeros_like(f);g[:,:,:3]=r.astype(float)/den
# A rounded entry of any C,T,D differs from its exact rational value by < 2^-49.
# Standard dot-product gamma_n < 2*n*u for n<=11000, u=2^-53.
# Infinity norm upper bound from computed row sums: 2*sum, rounded up to a dyadic grid.
def ub(A): return Q(math.ceil(2*float(np.abs(A).sum(axis=1).max())*2**30)+1,2**30)
def val(x): return float(x)
def sqrtup(q,scale=10**9):
    # exact upward rational square-root bound
    v=(q.numerator*scale**2+q.denominator-1)//q.denominator
    return Q(math.isqrt(v)+1,scale)
def n2(A): return sqrtup(ub(A)*ub(A.T))
def frobup(A):
    # exact dyadic bound on computed sum of squares (factor two exceeds gamma_n)
    return sqrtup(Q(math.ceil(2*float(np.sum(A*A))*2**30)+1,2**30))
def gamma(n): return Q(n,2**52)
def diff(n): return Q(n,2**49)
T=[f[:,i,3:] for i in range(N)]; U=[]; Proj=[]; umax=Q(0); rmax=Q(0); rtmax=Q(0); ures=Q(0)
for t in T:
 u=la.pinv(t); p=np.eye(M)-t@u
 # p, u treated as exact dyadic matrices; p*T small. Also certify U*T-I.
 # Frobenius input perturbation bound: 209*12 entries, sqrt < 51.
 terr=Q(51,2**49)
 # use both row and column bounds, plus rounding of the products
 ru=n2(u@t-np.eye(12))+n2(u)*terr+sqrtup((ub(u)*ub(t))*(ub(u.T)*ub(t.T)))*gamma(M)+Q(1,2**40)
 rt=n2(p@t)+n2(p)*terr+sqrtup((ub(p)*ub(t))*(ub(p.T)*ub(t.T)))*gamma(M)+Q(1,2**40)
 assert ru<Q(1,1000000)
 U.append(u);Proj.append(p);umax=max(umax,n2(u));rmax=max(rmax,n2(p));rtmax=max(rtmax,rt);ures=max(ures,ru)
H=np.zeros((R,K),dtype=float); pmax=zmax=etamax=dmax=Q(0); hblockerr=Q(0)
for e,(i,j) in enumerate(edges):
 C=f[:,i,a]*f[:,j,b]
 # QR of C^T gives 7 complementary columns; no reliance on QR correctness.
 ort,tri=la.qr(C.T,mode='full',check_finite=False)
 z=np.ascontiguousarray(ort[:,M:]); p=la.solve_triangular(tri[:M,:].T,np.eye(M),lower=True,check_finite=False);p=ort[:,:M]@p
 # ||I-PC-ZZ^T||, exact dyadic P,Z, rational C.
 bp,bz,bzt=ub(p),ub(z),ub(z.T)
 # Both infinity and one norm rounding bounds. Treat candidate P,Z as exact dyadics.
 En=np.eye(216)-p@C-z@z.T
 ei=ub(En)+bp*(diff(216)+gamma(M)*ub(C))+gamma(7)*bz*bzt+Q(8,2**52)*(1+bp*ub(C)+bz*bzt)
 ej=ub(En.T)+ub(p.T)*(diff(M)+gamma(M)*ub(C.T))+gamma(7)*bzt*bz+Q(8,2**52)*(1+ub(p.T)*ub(C.T)+bzt*bz)
 eta=sqrtup(ei*ej)
 # Z spectral norm certified by the small Z^T Z Gram, including dot rounding.
 z2=sqrtup(ub(z.T@z)+gamma(216)*bzt*bz)
 pmax=max(pmax,n2(p));zmax=max(zmax,z2);etamax=max(etamax,eta)
 for x,y,ix,jx in [(i,j,a,b),(j,i,b,a)]:
  d=f[:,x,ix]*g[:,y,jx]; dp=Proj[x]; dnorm=frobup(d)+Q(213,2**49);dmax=max(dmax,dnorm)
  dz=d@z; h=dp@dz
  H[x*M:(x+1)*M,e*7:(e+1)*7]=h
  # Exact block P_i D_ie Z_e vs rounded block. Matrix norm bound incl input representation.
  # H block has 209x7 shape. Convert infinity bound to spectral via sqrt(209)<15.
  err=15*(ub(dp)*(diff(216)*bz+gamma(216)*ub(d)*bz+gamma(M)*ub(dz))+Q(1,2**40))
  hblockerr=max(hblockerr,err)
 if e%200==0:print('pair',e,'time',time.time(),flush=True)
print('local',*[float(x) for x in (pmax,zmax,etamax,dmax,umax,rmax,rtmax,hblockerr)],flush=True)
# Ghat is computed in binary64; exact Hhat is the stored dyadic matrix.
hrow=ub(H); hcol=ub(H.T); print('Gram',float(hrow),float(hcol),flush=True)
G=H.T@H
# Symmetrize by copying lower triangle exactly; dot error unchanged.
for i in range(K): G[i,i+1:]=G[i+1:,i]
gnorm=ub(G); ge=gamma(R)*hrow*hcol+Q(1,2**35)
print('Gram norm, error',float(gnorm),float(ge),flush=True)
# Candidate inverse from Cholesky. Gram may be ill conditioned; verify not trust.
chol=la.cho_factor(G,lower=True,check_finite=False); B=la.cho_solve(chol,np.eye(K),check_finite=False); del chol
bnorm=ub(B); print('candidate inverse norm',float(bnorm),flush=True)
# Block residual avoids high temporary memory. Use bound on ||I-B Ghat||_infty
rr=Q(0)
for i in range(0,K,128):
 b2=B[i:i+128]; err=-(b2@G); ix=np.arange(len(b2));err[ix,i+ix]+=1
 rr=max(rr,ub(err))
etaG=rr+gamma(K)*bnorm*gnorm+bnorm*ge+Q(1,2**39)*(1+bnorm*gnorm)
assert etaG<1, float(etaG)
invnorm=bnorm/(1-etaG)
# Symmetric exact H^T H => spectral inverse <= induced infinity bound.
# Rational integer upper bound on sqrt, no floating rounding trust.
s=math.isqrt((invnorm.numerator+invnorm.denominator-1)//invnorm.denominator)+1
# Global Euclidean block norm: each edge contributes to two incident sites,
# each site has <=50 incident edges, so ||D||2<=sqrt(100) max ||D_ie||2.
# Likewise Hhat-Hexact has spectral norm <=10 max local block error.
# For all tangent entries bounded by e, ||c||2<=517e, ||d||2<=104e.
deg=50; dglobal=10*dmax; hglobal=10*hblockerr; ucert=umax/(1-ures)
a0=s*(rmax*(104+dglobal*pmax*517)+rtmax*ucert*104)
a1=s*(rmax*dglobal*etamax+rtmax*ucert*dglobal)
a2=s*hglobal
assert a2<1
alpha=a0/(1-a2); beta=a1/(1-a2)
absorb=etamax+zmax*beta
print('spectral global',float(invnorm),s,float(absorb),flush=True)
assert absorb<1,float(absorb)
cb=(517*pmax+zmax*alpha)/(1-absorb);cl=ucert*(104+dglobal*cb)
res={'sites':N,'settings':M,'pairs':E,'reduced_shape':[R,K],'P_2_upper':str(pmax),'Z_2_upper':str(zmax),'pair_identity_residual_upper':str(etamax),'D_block_2_upper':str(dmax),'U_2_upper':str(umax),'projector_2_upper':str(rmax),'projector_T_residual_upper':str(rtmax),'H_block_residual_upper':str(hblockerr),'H_inf_upper':str(hrow),'HT_inf_upper':str(hcol),'Gram_error_upper':str(ge),'Gram_inverse_candidate_inf_upper':str(bnorm),'Gram_inverse_residual_upper':str(etaG),'sigma_min_inverse_upper':s,'absorption_upper':str(absorb),'joint_pair_coordinate_amplification_upper':math.ceil(cb),'joint_singleton_coordinate_amplification_upper':math.ceil(cl),'incident_diamond_amplification_upper':math.ceil(216*deg*cb+12*cl),'numpy':np.__version__,'scipy':scipy.__version__,'python':sys.version,'method':'dyadic candidate and conservative IEEE binary64 matrix norm ledger; full joint real-frame estimate'}
(D/'r10_stability_certificate.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2),flush=True)
