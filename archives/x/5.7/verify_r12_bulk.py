#!/usr/bin/env python3
"""Checks local CAR identities and evaluates analytic full-model bounds.
The infinite-volume proofs are in the manuscript; the script is not a proof by sampling.
"""
from pathlib import Path
import json, math
import numpy as np
import sympy as sp

def annihilate(m,j):
    a=sp.zeros(2**m)
    for k in range(2**m):
        if (k>>j)&1:
            a[k^(1<<j),k]=(-1)**((k&((1<<j)-1)).bit_count())
    return a

m=4; cs=[annihilate(m,j) for j in range(m)]; eye=sp.eye(16)
ns=[c.T*c for c in cs]; N=sum(ns,sp.zeros(16)); Q=sum(((ns[i]+ns[i+1]-eye)**2 for i in (0,2)),sp.zeros(16))
u=sp.Symbol('u',real=True)
K=u*Q/2
T=-(cs[0].T*cs[2]+cs[2].T*cs[0]+cs[1].T*cs[3]+cs[3].T*cs[1])
for H,expect in [(K,u*(3*N/2-2*(ns[0]*ns[1]+ns[2]*ns[3])-2*eye)),(T,-T)]:
    got=sum((c*(H*c.T-c.T*H) for c in cs),sp.zeros(16))
    assert sp.simplify(got-expect)==sp.zeros(16)
idx=[i for i in range(16) if i.bit_count()==2]
assert sp.simplify((u*(3*N/2-2*(ns[0]*ns[1]+ns[2]*ns[3])-2*eye)-u*(eye-Q)).extract(idx,idx))==sp.zeros(len(idx))
x,a,b,d,z,s=sp.symbols('x a b d z s',real=True)
assert sp.expand((a*x+d)**2-b*b*x*(1-x)-((a*a+b*b)*x*x+(2*a*d-b*b)*x+d*d))==0
assert sp.expand((a*x+d)**2-z*s*s*(1-x*x)-((a*a+z*s*s)*x*x+2*a*d*x+d*d-z*s*s))==0
# Numerically evaluate the proved formulas (not interval-enclosed values).
rows=[]; th=1.;z=6;g=.01;om=1.;r=math.exp(-(g/om)**2); b=2*z*th
for U in [12.,16.,64.,256.]:
    u=U-2*g*g/om; d=4*r*r*th*th/(math.hypot(u,4*r*th)+u)
    a=u/2-z*th; A=a*a+b*b; B=2*a*d-b*b;disc=B*B-4*A*d*d
    # stable small root; for these parameters ax+d is positive throughout [0,1].
    assert d+min(a,0)>0 and disc>=0
    xm=2*d*d/(-B+math.sqrt(disc));xp=(-B+math.sqrt(disc))/(2*A)
    ad=u/2;delta=(-ad*d+math.sqrt(z*th*th*(ad*ad+z*th*th-d*d)))/(ad*ad+z*th*th)
    threshold=min(delta,xp)
    assert 0<xm<=xp<=1 and 0<threshold<1
    dcupper=min(u*(1-2*xm)+2*math.sqrt(z)*th,z*th+math.hypot(u-z*th,2*z*th))
    rows.append(dict(U=U,u=u,r=r,d=d,defect_density_lower=xm,defect_density_upper=min(xp,2*(math.sqrt(z)*th-d)/u),doping_threshold_cauchy=delta,doping_threshold_combined=threshold,charge_gap_upper=dcupper,contact_per_site_lower=d/3))
# A sample exact Gaussian-tail integral, computed from the closed-form moments.
# Integral (1+y)^3 exp(-y^2/(2 tau^2)) dy from y=0 to infinity.
tau=.4; m0=tau*math.sqrt(math.pi/2);m1=tau*tau;m2=tau*tau*m0;m3=2*tau**4;M=m0+3*m1+3*m2+m3
out=dict(local_CAR_checks='PASS',algebraic_checks='PASS',numeric_values='rounded illustrations',rows=rows,gaussian_tail_moment_example=M)
Path('results/r12_bulk_bounds.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
