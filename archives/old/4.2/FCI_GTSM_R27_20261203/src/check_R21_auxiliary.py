#!/usr/bin/env python3
"""Rational checks of analytic constants; diagnostic independent gauge check."""
from fractions import Fraction as F
from pathlib import Path
import json, math
import numpy as np
from certify_R21_flux_line import matrix, st
from ed_fci import fock_hamiltonian
ROOT=Path(__file__).resolve().parent.parent
flux=json.loads((ROOT/'results/R21_flux_line.json').read_text())
assert flux['exact_inertia_comparisons']==150
for v in flux['certificates']:
    for c in v['cuts']:
        assert c['negative']==6 and c['zero']==0 and F(c['error'])<F(c['margin'])
assert min(F(v['gap_lower']) for v in flux['certificates'])==F(7,100)
assert F(7,100)-F(3,64)==F(37,1600)
assert F(37,1600)-F(1,100)==F(21,1600)
assert 3*F(74,128)**2>1
# Exact curvature and quantum metric at Gamma and (pi,pi).
F0,Fpi=F(1,2),-F(1,18)
assert F(1,4)*2+F0==1 and F(1,36)*2-Fpi==F(1,9)
# Exact Gaussian bound e^8>96 from a positive partial Taylor sum.
assert sum(F(8)**j/math.factorial(j) for j in range(8))>96
cases=[]
for q,sigma,eps in [(1,F(1),F(1)),(3,F(1,100),F(1,10)),(6,F(1,10),F(1,100)),(3,F(1,1000),F(1,2))]:
    C=12*(16+4*sigma);s=eps/(4*q);n=1+math.ceil((2*C+4)/s);S=9*n+6;B=2*S-n;T=4*S;delta=eps/2;R=C+T+16*B/delta+1
    n0=2+4*q*(2*C+4);S0=9*n0+6;R0=C+3+68*S0
    assert n*eps<=n0 and S*eps<=S0 and B*eps<=2*S0 and (R+2)*eps**2<=R0
    assert -C-2+(q-1)*s+s/4 < -C
    assert -C-2+(n-q)*s-s/4>C
    assert 3*q*s/2+delta<eps and R-C-T-16*B/delta==1
    cases.append(dict(q=q,sigma=str(sigma),epsilon=str(eps),active=n,barriers=B))
# A separate floating builder is only a diagnostic, not input to inertia proof.
checks=[]
for j in [0,32,74]:
    t=F(j,128); theta=6*math.atan(float(t)); A,B,d=matrix(t)
    H=fock_hamiltonian(3,3,3,2,1,theta,0).toarray()
    xs=np.array([sum((i//2)%3 for i in range(18) if s>>i&1) for s in st])
    u=np.exp(-1j*theta*xs/3);G=u[:,None]*H*u.conj()[None,:]
    err=float(np.max(np.abs((A.toarray()+1j*B.toarray())/d-G)))
    assert err<1e-12
    checks.append(dict(mesh_index=j,max_entry_error=err))
out=dict(status='PASS',strict_inertia_records_checked=150,exact_rational_patch_cases=cases,curvature_exact=['1/2','-1/18'],residual_lower_bounds_squared=['1','1/9'],gauge_matrix_diagnostics=checks,scope='analytic-constant checks and independent floating gauge diagnostics; no infinite-volume simulation')
(ROOT/'results/R21_auxiliary.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
