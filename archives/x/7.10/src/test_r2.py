#!/usr/bin/env python3
"""Assertions independent of paper generation."""
import math
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.linalg import expm
from lattice import Parameters
from r2_holonomy import (cycle_matrix, rational_profile, exact_verification, strict_rational_inequalities,
                          heterogeneous_full_graph, exact_mode_heterogeneous)

def run():
    # Exact certificates are computed in the rational field.
    results=exact_verification()
    assert strict_rational_inequalities()['heat_trace_strict_lower_gt']=='0.0003452509'
    assert len(results)==6
    for N in (3, 4, 7, 12):
        k=rational_profile(N)
        G=cycle_matrix(k,-1,exact=True).inv(method='DM')
        R=sum(1/c for c in k)
        assert sp.trace(G)==N*R/4
        for i in range(N):assert G[i,i]==R/4
        for z in (0,sp.Rational(17,13)):
            qp=cycle_matrix(k,1,exact=True)+z*sp.eye(N)
            qm=cycle_matrix(k,-1,exact=True)+z*sp.eye(N)
            assert qm.det(method='domain-ge')-qp.det(method='domain-ge')==4*sp.prod(k)
    # Positivity and heat-trace sign in finite floating-point model.
    N=12;kk=np.array([float(k) for k in rational_profile(N)])
    qp=cycle_matrix(kk,1);qm=cycle_matrix(kk,-1)
    assert np.linalg.eigvalsh(qm)[0]>0
    for beta in (1.,6.,12.,20.):
        diff=float(np.trace(expm(-beta*qp))-np.trace(expm(-beta*qm)))
        lower=4*N*(beta**N)/math.factorial(N)*np.prod(kk)*math.exp(-2*max(kk)*beta)
        assert diff>=lower-3e-12,(beta,diff,lower)
    p,mat=heterogeneous_full_graph(rational_profile(12))
    u,lam,_=exact_mode_heterogeneous(p,rational_profile(12))
    assert np.linalg.norm(mat@u-lam*u)<1e-12
    assert mat.shape==(1752,1752)
    assert abs(np.linalg.norm(u)-1)<1e-12
    print('PASS: R2 exact symbolic invariants, strict heat bounds, 1752D eigenvector lift')

if __name__=='__main__':run()
