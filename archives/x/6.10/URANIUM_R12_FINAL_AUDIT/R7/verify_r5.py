#!/usr/bin/env python3
"""Exact rational checks for abstract 2x2 heat operators, no material inputs."""
from fractions import Fraction as Q
from pathlib import Path
import json
from verify_r1 import exp_minus_interval, outward_decimal

def add(a,b): return a[0]+b[0],a[1]+b[1]
def sub(a,b): return a[0]-b[1],a[1]-b[0]
def scale(a,k):
    assert k>=0
    return a[0]*k,a[1]*k
def square(a):
    assert a[0]>=0
    return a[0]**2,a[1]**2

t=Q(1,2)
u=exp_minus_interval(t)
v=exp_minus_interval(3*t)
w=exp_minus_interval(2*t)
f=scale(add(u,v),Q(1,2))
leak=scale(sub(u,v),Q(1,2))
quad=sub(f,w)
assert quad[0]>=0
assert leak[1]<scale(u,t)[0]
assert quad[1]<scale(u,t*t/2)[0]
# Symbolic polynomial coefficients in u^2,uv,v^2:
# (u^2+v^2)/2 - ((u+v)/2)^2 == ((u-v)/2)^2.
left=tuple(a-b for a,b in zip((Q(1,2),Q(0),Q(1,2)),(Q(1,4),Q(1,2),Q(1,4))))
right=(Q(1,4),Q(-1,2),Q(1,4))
assert left==right
D=square(leak)
# Scalar observed F1=F(t)+d1, F2=F(2t)+d2, exact known errors in this test.
d1=Q(1,100); d2=Q(1,200)
rho=add((d2+d1*d1,d2+d1*d1),scale(u,2*d1))
shift=sub((d2-d1*d1,d2-d1*d1),scale(f,2*d1))
assert max(abs(shift[0]),abs(shift[1]))<=rho[0]
Dtilde=add(D,shift)
assert Dtilde[0]>0
assert max(Q(0),Dtilde[1]-rho[0])<=D[0]
assert D[1]<=Dtilde[0]+rho[0]
# L=diag(1,3), H=diag(5/4,3), P=diag(1,0); both lower bounded by 1.
mis=sub(u,exp_minus_interval(Q(5,4)*t))
assert mis[0]>=0 and mis[1]<scale(u,t*Q(1,4))[0]
fullerr=(max(mis[0],v[0]),max(mis[1],v[1]))
bound=add(scale(u,t*Q(1,4)),v)
assert fullerr[1]<bound[0]
intervals={'leakage':leak,'retained_block_error':quad,'two_time_defect':D,
           'noise_error_radius':rho,'noisy_defect':Dtilde,'diagonal_cutoff_error':fullerr}
assert all(b-a<Q(1,10**30) for a,b in intervals.values())
result={'scope':'Pure dimensionless 2x2 matrices, no material-specific simulation',
        'time':'1/2','matrix_eigenvalues':[1,3],
        'intervals':{k:outward_decimal(v) for k,v in intervals.items()},
        'internal_interval_width_lt':'1e-30','exact_defect_polynomial_coefficients':[str(x) for x in left],
        'all_assertions':'PASS'}
Path(__file__).with_name('verification_r5.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
