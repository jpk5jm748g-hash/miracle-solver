#!/usr/bin/env python3
"""Exact rational regressions of the V208 new estimates. Not a proof assistant or trajectory simulator."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from math import isqrt
import json, platform
from pathlib import Path
from verify_v207 import step
rng=Random(208)
checks={'signed_energy_form':0,'local_force_boundary_identity':0,'clock_probability_certificates':0}
# Euler/Cauchy signed weighted energy form inequality on actual periodic/reflected graphs.
for N,tw in [(3,False),(3,True),(4,False),(4,True)]:
    X=list(product(range(N),repeat=3)); E=[(x,step(x,a,N,tw)) for x in X for a in range(3)]
    for case in range(32):
        q={x:Q(rng.randint(-7,7),4) for x in X}; v={x:Q(rng.randint(-7,7),5) for x in X}
        a={x:Q(rng.randint(-10,10),10) for x in X}; b={x:Q(rng.randint(5,15),10) for x in X}; bmin=min(b.values())
        B=D2B=DA=Q(0)
        def terms(c,d,u,w,aa,bb):
            return bb*c*u**d, bb*c*d*(d-1)*u**(d-2)*w*w, aa*c*d*u**(d-1)*w
        for x in X:
            t=terms(Q(1,2),2,q[x],v[x],a[x],b[x]);B+=t[0];D2B+=t[1];DA+=t[2]
        for x,y in E:
            for c,d in [(Q(1,2),2),(Q(1,4000),4)]:
                t=terms(c,d,q[y]-q[x],v[y]-v[x],(a[x]+a[y])/2,(b[x]+b[y])/2);B+=t[0];D2B+=t[1];DA+=t[2]
        assert DA*DA*bmin*bmin<=2*B*D2B;checks['signed_energy_form']+=1
    # Independent local free-subgraph force residual: original-minus-free generator
    # applied to a fixed local polynomial f=sum p_x*q_x^2; only crossing terms remain.
    S={x for x in X if x[0]<=1 and x[1]<=1 and x[2]<=1}
    for case in range(24):
        q={x:Q(rng.randint(-9,9),3) for x in X};p={x:Q(rng.randint(-9,9),5) for x in X}
        force=lambda u:u+Q(1,1000)*u**3
        full={x:-q[x] for x in X}; free={x:-q[x] for x in X};cross=Q(0)
        for x,y in E:
            f=force(q[y]-q[x]);full[x]+=f;full[y]-=f
            if x in S and y in S:free[x]+=f;free[y]-=f
            elif x in S:cross+=f*q[x]**2
            elif y in S:cross-=f*q[y]**2
        lf=sum(2*p[x]**2*q[x]+full[x]*q[x]**2 for x in S)
        lr=sum(2*p[x]**2*q[x]+free[x]*q[x]**2 for x in S)
        assert lf-lr==cross; checks['local_force_boundary_identity']+=1
# Exact probability bound using e > 2; e^{-(2-log 2)V} <= e^{-V}.
# beta=1, Omega=nu=1, g=1/1000, |a|<=1, Lip(a)<=1, eps=1/200,
# delta=3/20, S=N^2. No sampled trajectories.
rows=[];eps=Q(1,200);delta=Q(3,20)
for N in [33,65,129,257]:
    V=N**3;root=isqrt(isqrt(V));root+=int(root**4<V)
    assert root**4>=V and (root-1)**4<V
    # sqrt(6)<5/2, 4^(5/4)<6, (1/1000)^(1/4)<1/5.
    d=Q(20+12*root,N);m=2+(-(-(2*d*N*N/delta).numerator//(2*d*N*N/delta).denominator))
    x=V*(1-6*eps**2);y=V*(delta**2/48-6*eps**2)
    kx=x.numerator//x.denominator;ky=y.numerator//y.denominator
    assert kx>=ky; P2=Q(1+4*m,2**ky)
    # Largest integer k with certified bound <=10^-k, or trivial 1.
    k=0
    while P2*10**(2*(k+1))<=1:k+=1
    if k:assert P2<=Q(1,10**(2*k))
    rows.append({'N':N,'V':V,'grid_count_bound_per_half':m,'d_bound':str(d),'decay_exponent_floor':ky,'probability_upper_bound':f'1e-{k}' if k else '1 (trivial)'})
    checks['clock_probability_certificates']+=1
out={'version':'V208','python':platform.python_version(),'exact_checks':checks,'total_checks':sum(checks.values()),'parameters':{'beta':'1','nu2':'1','Omega2':'1','g':'1/1000','epsilon':'1/200','delta':'3/20','Lip_a_upper':'1','clock':'N^2'},'certified_path_probability':rows,'limitations':'Analytic bounds and exact rational algebra only; no trajectory, numerical integration, formal proof solver, or infrared limit certification.'}
Path('V208_VERIFICATION.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
