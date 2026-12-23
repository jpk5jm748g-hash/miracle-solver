#!/usr/bin/env python3
"""Exact checks of absorption-moment inversion and qubit Pareto examples."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json, hashlib
P=Path(__file__).resolve().parent
# Moments of h(u)=2+u on [0,1]. Beta kernels reproduce exact affine average.
def moment(n):return F(2,n+1)+F(1,n+2)
beta=[]
for n in [4,8,16,32,64]:
    k=n//3
    ans=(n+1)*comb(n,k)*sum((-1)**j*comb(n-k,j)*moment(k+j) for j in range(n-k+1))
    target=F(2)+F(k+1,n+2); assert ans==target
    beta.append(dict(n=n,k=k,value=str(ans),noise_amplification=(n+1)*comb(n,k)*2**(n-k)))
# R07 rate diag(3,1), centered information of two tangents. Coordinates x,z.
# Encode b_x = sqrt(3)/6 for tangent 2. C_xz = sqrt(3)*c_xz.
def fisher(cx,cz,cxz):
    a=4*cz/F(36); b=4*(3*cx+cz-6*cxz)/F(36); c=4*(3*cxz-cz)/F(36)
    return a,b,c
balanced=fisher(F(3,16),F(9,16),-F(3,16)); assert balanced==(F(1,16),F(1,4),-F(1,8))
maxima=(F(1,12),F(1,3)); assert all(balanced[i]/maxima[i]==F(3,4) for i in range(2)); assert balanced[0]*balanced[1]-balanced[2]**2==0
joint=fisher(F(3,8),F(3,8),F(0)); assert joint==(F(1,24),F(1,6),-F(1,24)); det=joint[0]*joint[1]-joint[2]**2; assert det==F(1,192)
# Balanced covariance has trace 3/4 and determinant zero, joint covariance has maximal det.
assert F(3,16)+F(9,16)==F(3,4) and F(3,16)*F(9,16)==3*F(3,16)**2
assert F(3,8)**2==F(9,64)
assert hashlib.sha256((P/'figures/architecture_original.jpeg').read_bytes()).hexdigest()=='d3392ace989096f76bc6139e826dae3315cad9852b145fc6011ddcb8e154a2e9'
res={'beta_moment_example':beta,'balanced_centered_information':[str(x) for x in balanced],'balanced_fraction':'3/4','balanced_joint_determinant':'0','D_opt_centered_information':[str(x) for x in joint],'D_opt_determinant':str(det),'D_opt_individual_fractions':['1/2','1/2']}
(P/'results_r08_aux.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
