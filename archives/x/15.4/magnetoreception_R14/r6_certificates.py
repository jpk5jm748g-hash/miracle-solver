"""Numerical checks of analytical RF and local-trajectory certificates.
Run after r6 full/reduced simulations. Calculations are floating point.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np, json, math
from pathlib import Path
import r6_trajectories as r6
import r5_quadrupoles as q5
import r3_spin as r3
ROOT=Path(__file__).resolve().parent
q5.r4.radical=q5.quadrupole
checks=[]
for th in (0,90):
    A,B=[r3.A[0]],[r3.B[0]];M=r6.build(A,B,th)
    for s,(sc,r,J) in enumerate([(1,1.8,0),(1.01,2,5)]):
        H,*_=q5.r4.make(A,B,.05*r3.direction(th),sc,r,J)
        checks.append(float(np.max(abs(H-M['H'][s].toarray()))))
    for g in M['groups']:
        D=sum(o.getH()@o for o in g).toarray();assert np.max(abs(D-np.eye(M['d'])))<1e-14
full=[r6.build(r3.A,r3.B,t) for t in (0,90)]
operator_bound=max(float(np.sqrt(np.asarray(abs(A).sum(axis=0)).max()*np.asarray(abs(A).sum(axis=1)).max())) for M in full for A in M['A'])
rf=[]
# electron-only sinusoidal perturbation; field amplitude nT -> mT = 1e-6
for b in (1.,5.,10.):
    D=2*r3.G*b*1e-6;k=.7;delta=min(1,D**2/(4*k*k));eps=.1
    rf.append(dict(B_nT=b,diam_rad_us=D,kmin_per_us=k,bound_fraction=delta,bound_pp=delta*100,necessary_N_equal_prior_95_if_p_and_q_in_0p1_0p9=1.62*eps*(1-eps)/delta**2))
# Example finite Taylor remainder at ||A||h <= 1, order 16.
res=dict(reduced_dense_sparse_H_max_error=max(checks),full_generator_norm_upper_float=operator_bound,taylor_order=16,taylor_bound_per_substep=1/math.factorial(17),rf=rf,native_d=221184,native_vector_bytes=221184*16,native_density_bytes=221184**2*16)
(ROOT/'r6_certificates.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
