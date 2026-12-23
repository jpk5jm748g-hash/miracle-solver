#!/usr/bin/env python3
"""Stable pure-Pauli design and exact rational high-order time schedule."""
from pathlib import Path
from itertools import product,combinations
from fractions import Fraction as F
import csv,json,math,sys
import numpy as np
import sympy as sp
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data';N=51
C=json.loads((D/'r8_certificate.json').read_text());basis=C['pauli_basis_settings']
# GF(16), irreducible polynomial x^4+x+1. Verify field laws and inverses.
def mul(a,b):
    v=0
    while b:
        if b&1:v^=a
        b>>=1;a<<=1
        if a&16:a^=19
    return v
for a,b,c in product(range(16),repeat=3):
    assert mul(a,b^c)==mul(a,b)^mul(a,c)
    assert mul(a,mul(b,c))==mul(mul(a,b),c)
for a in range(1,16):assert sum(mul(a,b)==1 for b in range(1,16))==1
# Two digit projections: distinct sites have distinct slopes in at least one block.
A=np.array([[min(mul(i//16 if k else i%16,x)^y,14) for i in range(N)] for k,x,y in product(range(2),range(16),range(16))],dtype=np.int64)
A=np.unique(A,axis=0);assert A.shape==(495,51)
checks=0
for i,j in combinations(range(N),2):
    counts=np.bincount(15*A[:,i]+A[:,j],minlength=225)
    assert np.all(counts>0);checks+=len(counts)
assert checks==286875
np.savetxt(D/'r8_pure_frame_495.csv',A,fmt='%d',delimiter=',',header=','.join(f'site{i+1}' for i in range(N)),comments='')
with (D/'r8_pure_basis_15.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['index_0based','prep_axis_1X_2Y_3Z','readout_axis','prep_sign']);w.writerows([i,*b] for i,b in enumerate(basis))
# Rational nodes approximating Chebyshev extrema on [0,1], exact weights.
# Choosing approximate nodes is NOT a numerical assumption in subsequent proof:
# use actual stored rational nodes; compute every derivative weight exactly.
m=16;scale=10**8;T=F(1,4)
x=[F(round((1-math.cos(math.pi*j/m))*scale/2),scale) for j in range(m+1)]
assert x[0]==0 and x[-1]==1 and all(a<b for a,b in zip(x,x[1:]))
t=[T*y for y in x]
w=[]
for j in range(m+1):
    den=math.prod(t[j]-t[k] for k in range(m+1) if k!=j)
    if j==0:
        # L_0(0)=1, derivative equals -sum 1/t_k
        val=-sum(F(1)/t[k] for k in range(1,m+1))
    else:
        # Numerator has the t=0 factor; derivative is remaining product at zero.
        val=math.prod(-t[k] for k in range(1,m+1) if k!=j)/den
    w.append(val)
assert all(sum(a*b**d for a,b in zip(w,t))==int(d==1) for d in range(m+1))
W=sum(abs(a) for a in w);assert W<F(204801,100)
bias=W*4*(m+2)*F(1,4)**(m+1);assert bias<F(1,100000)
with (D/'r8_rational_time_schedule.csv').open('w') as f:
    writer=csv.writer(f);writer.writerow(['node','J_times_t_exact','weight_over_J_exact','weight_over_J_decimal']);writer.writerows([j,str(a),str(b),format(float(b),'.15g')] for j,(a,b) in enumerate(zip(t,w)))
# Pure-frame worst-case deterministic infinity-norm propagation, full graph degree 50.
d=50;pair_entry=4;one_entry=2*(1+12*d);incident=12*one_entry+d*216*pair_entry
assert one_entry==1202 and incident==57624
res={'status':'PASS','pure_fixed_settings':len(A),'pure_basis_count':len(basis),'field':'GF(16), x^4+x+1','pair_choice_checks':checks,'pair_coordinate_error_amplification':4,'singleton_error_amplification_at_degree_50':one_entry,'incident_diamond_error_amplification_at_degree_50':incident,'m':m,'nodes':m+1,'W_over_J_upper':'2048.01','W_over_J_approx':float(W),'bias_over_J_upper':'0.00001','bias_over_J_approx':float(bias),'rational_schedule_moment_checks':m+1,'not_hardware':True}
(D/'r8_stable_certificate.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
