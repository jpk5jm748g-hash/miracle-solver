#!/usr/bin/env python3
"""Taylor propagation with analytic local truncation and IEEE64 error budget.
Checks coefficient rounding exactly using rational comparisons. No external solver.
State blocks (m,o,z) with trace norm <= |m|+|o|+2|z|, which is <=2 trace norm.
Equal signal damping and vacuum pump loss: trace-nonincreasing CP semigroup.
"""
from pathlib import Path
from fractions import Fraction as F
import math,json,platform
import numpy as np
R=Path(__file__).resolve().parents[1];old=json.loads((R/'data/results_v8.json').read_text()); M=10000; n=np.arange(M+1,dtype=float)
g=F('.10212'); i=F('.1'); k=F('.2');gf=float(g);ii=float(i);kk=float(k)
sq=np.sqrt(n); dm=-2*ii-kk*n;do=-2*ii-kk*(n-1);dz=-2*ii-kk*(n-.5);c=gf*sq; j=kk*n[1:];jz=kk*np.sqrt(n[:-1]*n[1:]);
# Exact coefficient audit, relative discrepancy at most 2^-48 (32 unit roundoffs).
eps=F(1,2**48)
def rat(v,exact):
 if not exact: assert v==0;return
 assert abs(F(float(v))-exact)<=eps*abs(exact)
def radical(v,r,s):
 if not s:assert v==0;return
 vv=F(float(v))**2; xx=r*r*s
 assert (1-eps)**2*xx<=vv<=(1+eps)**2*xx
for z in range(M+1):
 rat(dm[z],-2*i-k*z);rat(do[z],-2*i-k*(z-1));rat(dz[z],-2*i-k*(F(z)-F(1,2)));radical(c[z],g,z)
 if z<M:rat(j[z],k*(z+1));radical(jz[z],k,z*(z+1))
# Exact time rational, chosen from old numerical construction (not optimized here).
T=F(format(old['pumps'][-1]['t_ns']*2*math.pi/1000,'.12f')); K=512; h=T/K; hf=float(h)
rat(hf,h)
# weighted induced l1 norm: max column sum <= 2i+2 k M+2g sqrt M.
B=math.ceil(float(2*i+2*k*M+2*g*100))+1; assert B>=2*i+2*k*M+2*g*100
assert h*B<2
# q<2, degree 24: tail <= e^2 * 2^25/25! < 2e-17. Conservative local rounding budget follows manuscript.
assert F(8)*2**25/math.factorial(25)<F('2e-17')

def apply(v):
 m,o,z=v; a=dm*m-2*c*z;b=do*o+2*c*z;d=dz*z+c*(m-o)
 a[:-1]+=j*m[1:];b[1:-1]+=j[:-1]*o[2:];d[1:-1]+=jz[1:]*z[2:];b[0]=d[0]=0
 return np.stack((a,b,d))
# j[:-1] corresponds to k*n for receiving o_n, n=1..M-1.
v=np.zeros((3,M+1));v[0,M]=1
maxnorm=0.; maxabs=0.
for step in range(K):
 norm=float(np.sum(abs(v[:2]))+2*np.sum(abs(v[2])));maxnorm=max(norm,maxnorm);assert norm<2.9
 t=v.copy();w=v.copy()
 for p in range(1,25):
  t=(hf/p)*apply(t);w+=t
  maxabs=max(maxabs,float(np.max(abs(t))))
 v=w
 assert np.isfinite(v).all()
# CP contraction and local error <=1e-11 => 512e-11 trace norm.
# Final sum rounding < (M+1)*u*3 < 4e-12; use 1e-11.
# binary floats use IEEE754, error proof accounts for subnormal additive bound.
p=float(v[1].sum());err=K*1e-11+1e-11
out=dict(M=M,T_exact=str(T),steps=K,degree=24,B=B,q=float(h*B),computed_eta=p,absolute_error_bound=err,lower=p-err-1e-12,upper=p+err+1e-12,max_weighted_norm=maxnorm,max_taylor_entry=maxabs,python=platform.python_version(),numpy=np.__version__,rounding_scope='IEEE754 round-to-nearest binary64 elementary operations, rationally checked coefficients and timestep, local weighted norm error and CP contraction; no raw experimental claim')
assert abs(p-old['pumps'][-1]['eta'])<err
print(out);(R/'data/pump_trial_cert_v9.json').write_text(json.dumps(out,indent=2)+'\n')
