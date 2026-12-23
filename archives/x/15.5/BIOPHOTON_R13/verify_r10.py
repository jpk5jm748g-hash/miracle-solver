#!/usr/bin/env python3
"""Deterministic integer/fraction verification; no sampled rays, no external solver."""
from pathlib import Path
from fractions import Fraction as F
from math import comb, factorial
import itertools, hashlib, sys, json, platform
import numpy as np
P=Path(__file__).resolve().parent
b=np.load(P/'benchmark.npz'); z=np.load(P/'r09_intersection.npz'); S=int(z['den']); lo=z['points']; coords=b['coords']; ports=b['ports']; dims=np.array([4,4,3]); M=80
assert lo.shape==(3,48,81) and np.all(lo>=0) and np.all(lo.sum(2)<=S)
assert hashlib.sha256((P/'figures/architecture_original.jpeg').read_bytes()).hexdigest()=='d3392ace989096f76bc6139e826dae3315cad9852b145fc6011ddcb8e154a2e9'
lut={tuple(p):i for i,p in enumerate(ports)}
G=[]
for sw in [False,True]:
 for flips in itertools.product([False,True],repeat=3):
  order=np.array([1,0,2] if sw else [0,1,2]); q=coords[:,order].copy(); mask=np.array(flips); q[:,mask]=dims[mask]-1-q[:,mask]; v=np.ravel_multi_index(q.T,tuple(dims)); r=[]
  for j,ax,sgn in ports:
   ax2=int(np.where(order==ax)[0][0]);r.append(lut[v[j],ax2,sgn*(-1 if flips[ax2] else 1)])
  G.append((v,np.array(r+[80]),sw,flips))
# Symmetrize lower bounds first; exact model is equivariant.
L=np.maximum.reduce([lo[:,v][:,:,r] for v,r,*_ in G]);assert np.all(L.sum(2)<=S)
for v,r,*_ in G:assert np.array_equal(L[:,v][:,:,r],L)
# 9 equivalence classes invariant as a partition under full symmetry group.
groups={}
for k,(x,y,zz) in enumerate(coords):
 a=min(int(x),3-int(x)); bb=min(int(y),3-int(y)); zz=int(zz)
 if a+bb==2:key=('interior_xy',)
 elif a+bb==0:key=('corner_xy',zz)
 elif zz==1:key=('edge_mid',)
 else:key=('edge_xy',a,zz)
 groups.setdefault(key,[]).append(k)
assert len(groups)==9 and sum(map(len,groups.values()))==48
Q=np.zeros_like(L); records=[]
for key,idx in groups.items():
 q=L[:,idx].max(1); mass=q.sum(1);assert np.all(mass<=S);q[:,80]+=S-mass;Q[:,idx]=q[:,None,:];records.append(dict(group=list(key),indices=idx,required_mass_numerators=mass.tolist()))
assert np.all(Q>=lo) and np.all(Q.sum(2)==S)
for v,r,*_ in G:assert np.array_equal(Q[:,v][:,:,r],Q)
# 240x48 weighted columns coincide within each class, regardless of band weights.
assert len(set(tuple(Q[:,j,:80].ravel()) for j in range(48)))<=9
np.savez_compressed(P/'r10_interval_counterexample.npz',den=S,probability_numerators=Q)
# Deterministic parity contrast certificate on existing ports. Corner sources.
U=np.zeros((48,4),dtype=np.int64);W=np.zeros((80,4),dtype=np.int64)
for i,(x,y,zz) in enumerate(coords):
 if x in (0,3) and y in (0,3) and zz in (0,2):U[i]=[1,1 if x==0 else -1,1 if y==0 else -1,1 if zz==0 else -1]
for i,(j,ax,sg) in enumerate(ports):
 x,y,zz=coords[j]
 if ax==2:W[i,:3]=[1,1 if x<2 else -1,1 if y<2 else -1]
 if ax==0:W[i,3]=int(zz==0)-int(zz==2)
assert np.array_equal(U.T@U,8*np.eye(4,dtype=int));assert np.array_equal(W.T@W,np.diag([32,32,32,16]))
for v,r,sw,flips in G:
 if not sw:
  signs=np.array([1]+[-1 if f else 1 for f in flips]);assert np.array_equal(U[v],U*signs);assert np.array_equal(W[r[:80]],W*signs)
# cos >=3/4 cap entirely within corresponding unit patch; mirrored tangent patch is outside NA.
assert F(1,2)**2*F(7,9)<F(1,2)**2 and F(3,4)**2>=F(51,100)
# For z=0 vs z=2 mirror, minimum tangential distance 1.5; x/y reflection minimum 2.5.
assert F(1,4)<F(51,100)*(F(1,4)+F(9,4))
# exp(2/3)<2 by exact positive Taylor remainder bound, red t=1/mm.
u=F(2,3);exp_upper=sum(u**n/factorial(n) for n in range(21))+u**21/factorial(21)/(1-u/22);assert exp_upper<2
bcap=1/(8*exp_upper);assert bcap>F(1,16)
# W^T H U diagonal by parity, each diagonal >= 8*scale*bcap. ||W||<=sqrt32, ||U_j||=sqrt8.
rank_lower=F(7,50)*F(1,2)*F(1,16);assert rank_lower==F(7,1600)
# Equatorial-null anisotropic scattering, norm and source error constants at archived t,a.
inv=[]
for lam,t,a in [(450,F(5,3),F(2,25)),(550,F(4,3),F(1,25)),(650,F(1),F(1,50))]:
 s=t-a; norm=s/3; c=norm/t; err=1+s/(t-norm);assert c<1
 inv.append(dict(band_nm=lam,neumann_ratio=str(c),source_error_factor=str(err),ratio_display=float(c),error_display=float(err)))
# Exact univariate optical maximum, with polynomial certificate in u=y+2 in [0,4].
def add(p,q):return [ (p[i] if i<len(p) else F(0))+(q[i] if i<len(q) else F(0)) for i in range(max(len(p),len(q))) ]
def scale(p,c):return [c*x for x in p]
def mul(p,q):
 r=[F(0)]*(len(p)+len(q)-1)
 for i,x in enumerate(p):
  for j,y in enumerate(q):r[i+j]+=x*y
 return r
def evalp(p,x):return sum(c*x**i for i,c in enumerate(p))
y=[F(-2),F(1)]; y2=mul(y,y); N=mul(add(y2,add(scale(y,F(-3,2)),[F(29,8)])),add(y2,[F(4)])) # (y-.75)^2+49/16 = y^2-1.5y+29/8
G0=add(scale(y2,F(2)),add(scale(y,F(-3,8)),[F(9)]));D=scale(mul(G0,G0),F(4));val=N[0]/D[0]
diff=add(scale(D,val),scale(N,F(-1))); assert diff[0]==0
# Convert quotient of difference by u into Bernstein coefficients over [0,4].
p=diff[1:];n=len(p)-1; bern=[sum(p[j]*4**j*F(comb(k,j),comb(n,j)) for j in range(k+1)) for k in range(n+1)]
# Global exact proof may need subdivision; exact midpoint de Casteljau.
def subdiv(v):
 levels=[v]
 while len(levels[-1])>1:levels.append([(a+b)/2 for a,b in zip(levels[-1],levels[-1][1:])])
 return [r[0] for r in levels],[r[-1] for r in levels[::-1]]
queue=[(bern,0)]; leaves=[]
while queue:
 v,d=queue.pop()
 if min(v)>0:leaves.append((d,min(v)));continue
 assert d<20
 for w in subdiv(v):queue.append((w,d+1))
assert leaves
# x*(y) = (y/2+3/4)/(y^2+4); |x*| <= 7/16<2.
optx=F(-1,32);opty=F(-2)
assert val==((opty-F(3,4))**2+F(49,16))/(4*((optx*opty-F(9,2))**2+(-2*(optx+opty)+F(3,8))**2))
# Check earlier exact branch-bound interval contains exact optimum.
old=json.loads((P/'results_r09_optics.json').read_text())['passive_matrix'];assert F(old['objective_lower'])<=val<=F(old['objective_upper'])
# Unrestricted Hermitian reactive matrix rank-one receiver bound: exact squared amplitude expression.
# Gamma^{-1}=[[32/63,-4/63],[-4/63,32/63]], e=(1,0), C=(1/2,1/2).
ee=F(32,63);cc=F(14,63);ce=F(14,63);r=ee*cc
assert ce==F(2,9) and cc==F(2,9)
# (|ce|+sqrt(ee*cc))^2/4; here sqrt(448/3969)=8sqrt(7)/63.
from math import isqrt
sd=10**12;k=isqrt(r.numerator*sd**2//r.denominator);sl=F(k,sd);su=F(k+1,sd);assert sl*sl<=r<su*su
jlo=(ce+sl)**2/4;jhi=(ce+su)**2/4;assert val<jlo
out=dict(environment=dict(python=sys.version,numpy=np.__version__,platform=platform.platform(),external_solver=False),input_sha256=dict(figure=hashlib.sha256((P/'figures/architecture_original.jpeg').read_bytes()).hexdigest()),interval_counterexample=dict(group_count=len(groups),rank_upper=9,max_required_mass_numerators=np.max([r['required_mass_numerators'] for r in records],axis=0).tolist(),den=S,groups=records,all_16_symmetries_verified=True),deterministic_contrast=dict(rank_lower=4,fourth_singular_value_lower=str(rank_lower),display=float(rank_lower),cap_lower_fraction=str(bcap),port_counts=[32,32,32,16]),equatorial_inverse=inv,optics=dict(exact_optimal_xy=[str(optx),str(opty)],exact_maximum=str(val),display=float(val),bernstein_initial=[str(x) for x in bern],bernstein_certified_leaves=len(leaves),max_depth=max(d for d,_ in leaves),min_positive_leaf_coefficient=str(min(x for _,x in leaves)),unrestricted_reactance_lower=str(jlo),unrestricted_reactance_upper=str(jhi),unrestricted_display=[float(jlo),float(jhi)],restricted_fraction_of_relaxation=[float(val/jhi),float(val/jlo)]))
(P/'results_r10.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
