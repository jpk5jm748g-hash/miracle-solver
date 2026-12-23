#!/usr/bin/env python3
"""Exact integer angular interval integration and rational checks. No RNG."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt, factorial
import numpy as np, json, csv, sys, platform
P=Path(__file__).resolve().parent
# Slopes u,v in [0,1]; d and x,y partition in units 1/N.
# Radial mass density in positive slope quadrant is bounded by integer
# floor/ceil per angular tile at scale D, using monotonicity in d and r.
N=48; M=64; D=10**9; R=10**6; E=10**9; m=4096
U=np.arange(M,dtype=np.int64); I,J=np.meshgrid(U,U,indexing='ij')
rlo=M*M+I*I+J*J; rhi=M*M+(I+1)**2+(J+1)**2
sqrtlo=np.array([isqrt(int(k)*R*R)//M for k in rlo.flat],dtype=np.int64).reshape(M,M)
sqrthi=np.array([(isqrt(int(k)*R*R)+M-1)//M+1 for k in rhi.flat],dtype=np.int64).reshape(M,M)
assert np.all(sqrtlo*sqrtlo*M*M<=rlo*R*R) # may exceed int64? max ~1.2e16
assert np.all(sqrthi*sqrthi*M*M>=rhi*R*R)
acc_lo=51*(rhi-M*M)<=49*M*M; acc_hi=51*(rlo-M*M)<=49*M*M
# pi between 3.14159 and 3.14160 (classical rational bounds 333/106, 355/113 suffice instead)
# exp lower/upper via (1-z/m)^m, (1+z/m)^(-m), each rounded outward.
def ceildiv(a,b):return (a+b-1)//b
def exp_bounds(d0,d1):
    # z<= d1*sqrthi/(N*R), z>=d0*sqrtlo/(N*R)
    den=N*R*m
    zhi=d1*sqrthi; zlo=d0*sqrtlo
    # E*den < 2^63 for these N,R,m? den~2e11, too large: Python integers for initial quotient
    lo=np.array([int(E*(den-int(v))//den) for v in zhi.flat],dtype=np.int64).reshape(M,M)
    hi=np.array([int((E*den+den+int(v)-1)//(den+int(v))) for v in zlo.flat],dtype=np.int64).reshape(M,M)
    for _ in range(12):lo=lo*lo//E; hi=ceildiv(hi*hi,E)
    return lo,hi
# tile probability p du dv = exp(-dr)/(4 pi r^3 M^2).
# r^3 M^2 = (M^2 + i^2+j^2)*r, use rational pi bounds.
def probs(d0,d1):
    el,eh=exp_bounds(d0,d1)
    lo=np.array([int(int(e)*D*113*R//(E*4*355*int(k)*int(r))) for e,k,r in zip(el.flat,rhi.flat,sqrthi.flat)],dtype=np.int64).reshape(M,M)*acc_lo
    hi=np.array([ceildiv(int(e)*D*106*R,E*4*333*int(k)*int(r)) for e,k,r in zip(eh.flat,rlo.flat,sqrtlo.flat)],dtype=np.int64).reshape(M,M)*acc_hi
    assert np.all(lo<=hi);return lo,hi
# signed tangential weight on [0,2) +1, (2,4] -1, outside 0.
# interval endpoints in units 1/(N*M); boundary values irrelevant a.e.
def signrange(l,h):
    # closed intervals for conservatism, including endpoints
    a=(l<=2*N*M)&(h>=0);b=(l<=4*N*M)&(h>=2*N*M);c=(l<=0)|(h>=4*N*M)
    return np.where(b,-1,np.where(c,0,1)),np.where(a,1,np.where(c,0,-1))
def signed(d0,d1):
    x=np.arange(2*N,dtype=np.int64)[:,None];u=U[None,:]
    l1,h1=signrange(x*M+d0*u,(x+1)*M+d1*(u+1))
    l2,h2=signrange(x*M-d1*(u+1),(x+1)*M-d0*u)
    l=l1+l2;h=h1+h2
    # x-t lies in lower half or outside. A negative pair requires t>=max(x,2-x).
    xlo=x*M; xhi=(x+1)*M; tlo=d0*u; thi=d1*(u+1)
    minmax=N*M+np.maximum(np.maximum(xlo-N*M,N*M-xhi),0)
    maxmin=N*M-np.maximum(np.maximum(xlo-N*M,N*M-xhi),0)
    l=np.maximum(l,np.where(thi<minmax,0,-1))
    h=np.minimum(h,np.where(tlo>2*N*M-xlo,0,np.where(tlo>maxmin,1,2)))
    assert np.all(l<=h)
    return np.maximum(l,0),np.maximum(h,0),np.maximum(-h,0),np.maximum(-l,0)
def face(d0,d1):
    lo,hi=probs(d0,d1);p,P,n,Nn=signed(d0,d1)
    lower=p@lo@p.T+n@lo@n.T-P@hi@Nn.T-Nn@hi@P.T
    upper=P@hi@P.T+Nn@hi@Nn.T-p@lo@n.T-n@lo@p.T
    assert np.all(lower<=upper);return lower,upper
# near lower z face minus far upper z face. Both x,y use half signs.
worst=0; arg=None
for z in range(3*N//2):
    l,h=face(z,z+1);lf,hf=face(3*N-z-1,3*N-z)
    b=l-hf; v=int(b.min())
    if v<worst:worst=v;arg=[*map(int,np.unravel_index(b.argmin(),b.shape)),z]
print('N,M,worst',N,M,worst,'arg',arg,flush=True)
# reflected triple collision norm <= mass of sphere of radius 6/5 (contains at least equal volume).
# pi >333/106, volume sphere >6; rearrangement of radial decreasing kernel.
assert F(4,3)*F(333,106)*F(6,5)**3>6
# e^(6/5)<10/3 -> 1-e^-1.2<7/10; include s/t=49/50.
x=F(6,5); exup=sum(x**k/factorial(k) for k in range(24))+x**24/factorial(24)/(1-x/25)
assert exup<F(10,3); c=F(49,50)*F(7,10)
B=F(-worst,D); lower=F(1,20)-c/(1-c)*B
print('B',float(B),'c',float(c),'corner h lower',float(lower),flush=True)
# Source/port symmetries exact.
a=np.load(P/'r11_contrasts.npz');b=np.load(P/'benchmark.npz');coords=b['coords'];ports=b['ports'];dims=[4,4,3]
def sign(i,j):return int(2*i+1<dims[j])-int(2*i+1>dims[j])
u=np.array([sign(p[0],0)*sign(p[1],1)*sign(p[2],2) if all(p[j] in (0,dims[j]-1) for j in range(3)) else 0 for p in coords],dtype=np.int64)
w=np.array([-int(s)*sign(coords[i,0],0)*sign(coords[i,1],1) if ax==2 else 0 for i,ax,s in ports],dtype=np.int64)
UU=np.column_stack([a['source_contrasts'],u]);WW=np.column_stack([a['red_port_contrasts'],w]);assert np.array_equal(UU.T@UU,8*np.eye(8,dtype=int));assert np.array_equal(WW.T@WW,np.diag(np.diag(WW.T@WW)));assert w@w==32
# Check all reflection characters for the new columns, as well as the retained ones.
import itertools
lut={tuple(p):i for i,p in enumerate(ports)}
chars=[(),(0,),(1,),(2,),(0,1),(0,2),(1,2),(0,1,2)]
for flips in itertools.product([0,1],repeat=3):
    q=coords.copy(); mask=np.array(flips,dtype=bool); q[:,mask]=np.array(dims)[mask]-1-q[:,mask]
    v=np.ravel_multi_index(q.T,tuple(dims)); r=np.array([lut[v[j],ax,sg*(-1 if flips[ax] else 1)] for j,ax,sg in ports])
    signs=np.array([(-1)**sum(flips[j] for j in c) for c in chars]); assert np.array_equal(UU[v],UU*signs) and np.array_equal(WW[r],WW*signs)
assert lower>0 and worst==-2720311
# same corner cap and far depth bounds as R11. lower is sufficient if positive.
rank=8 if lower>0 else 7; sigma=min(F(7,2000),F(7,100)*lower) if lower>0 else F(7,2000)
res={'angular_partitions':{'source_step_mm':str(F(1,N)),'slope_step':str(F(1,M)),'scale':D,'source_cells':(2*N)**2*(3*N//2),'worst_lower_integer':worst,'worst_index':arg},'triple':{'negative_direct_upper':str(B),'collision_contraction_upper':str(c),'corner_score_lower':str(lower),'rank_lower':rank,'sigma_lower':str(sigma),'sigma_decimal':float(sigma)},'environment':{'python':sys.version,'numpy':np.__version__,'platform':platform.platform(),'external_solver':False}}
np.savez_compressed(P/'r12_contrasts.npz',source_contrasts=UU,red_port_contrasts=WW)
with open(P/'r12_port_map.csv','w',newline='') as f:
    cw=csv.writer(f);cw.writerow(['port','cell_x','cell_y','cell_z','axis','outward_sign','even','x','y','z','xy','xz','yz','xyz']);cw.writerows([[i,*coords[j],ax,s,*WW[i]] for i,(j,ax,s) in enumerate(ports)])
(P/'results_r12.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
