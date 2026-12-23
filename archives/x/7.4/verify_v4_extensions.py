#!/usr/bin/env python3
"""V4 independent regression: 3D spin-twisted noninteracting fourth optical moment
and interacting 64-state fourth-moment spectral identity.
All tests are exact finite-dimensional algebra up to floating arithmetic; no
transport dc limit is claimed. Run in a directory holding verify_transport.py.
"""
import contextlib, io, json, runpy
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix, diags

TS = (1.0, 0.7, 0.4)
W = 0.8


def one_particle_hj(L, twist):
    V = L**3
    dimension = 2 * V
    def idx(x, s):
        return (x[0] + L * x[1] + (L**2) * x[2]) * 2 + s
    r_h=[]; c_h=[]; a_h=[]; r_j=[]; c_j=[]; a_j=[]
    for x in np.ndindex((L,L,L)):
        for direction, hopping in enumerate(TS):
            y=list(x); y[direction]=(y[direction]+1) % L; y=tuple(y)
            for spin in range(2):
                target_spin = 1-spin if twist and direction==0 and x[0]==L-1 else spin
                a=idx(x,spin); b=idx(y,target_spin)
                r_h += [a,b]; c_h += [b,a]; a_h += [-hopping,-hopping]
                if direction == 0:
                    r_j += [a,b]; c_j += [b,a]; a_j += [1j*hopping,-1j*hopping]
    h=coo_matrix((a_h,(r_h,c_h)),shape=(dimension,dimension)).tocsr()
    j=coo_matrix((a_j,(r_j,c_j)),shape=(dimension,dimension)).tocsr()
    return V,h,j


def moment_coefficients(L, twist):
    V,h0,j = one_particle_hj(L,twist)
    hj = h0@j - j@h0
    kinetic_current_residual = float(np.max(np.abs(hj.data)) if hj.nnz else 0.0)
    assert kinetic_current_residual < 1e-12
    # The coefficient of W^2 is the exact Gaussian-Wick average of the
    # one-particle tracial Hilbert-Schmidt norm of [h0,[v,j]].
    coefficient = 0.0
    for x in range(V):
        projector = diags(np.repeat(np.arange(V) == x,2).astype(float)).tocsr()
        q = projector@j - j@projector
        r = h0@q - q@h0
        coefficient += float(np.sum(np.abs(r.data)**2))/(4*V)
    generic = TS[0]**2*(6*TS[0]**2+8*(TS[1]**2+TS[2]**2))
    expected = generic - (2*TS[0]**4 if L == 4 and not twist else 0.0)
    assert abs(coefficient-expected) < 3e-12, (L,twist,coefficient,expected)
    second_moment = 2*TS[0]**2*W**2
    fourth_moment = TS[0]**2*12*W**4 + coefficient*W**2
    assert abs(fourth_moment-(TS[0]**2 * (12*W**4 +
             (6*TS[0]**2+8*(TS[1]**2+TS[2]**2))*W**2)
             if twist else fourth_moment))<3e-12
    return {'L': L, 'V': V, 'spin_exchange_Z2': twist,
        'commutator_h0_j_max_abs': kinetic_current_residual,
        'fourth_W2_coefficient_computed': coefficient,
        'fourth_W2_coefficient_prediction': expected,
        'mean_second_moment': second_moment,
        'mean_fourth_moment': fourth_moment,
        'fourth_coefficient_residual': coefficient - expected}

out={'parameter_point': {'hopping': list(TS), 'W': W, 'U': 0},
     'three_dimensional_one_particle_wick': []}
for L in (3,4,5):
    for twist in (False,True):
        out['three_dimensional_one_particle_wick'].append(moment_coefficients(L,twist))

# An independent genuinely many-body interacting three-site exact-diagonalization
# check of the fourth-moment commutator identity and the global cos(t) corridor.
with contextlib.redirect_stdout(io.StringIO()):
    old=runpy.run_path(str(Path(__file__).parent/'verify_transport.py'))
h=old['h']; j=old['j']; V=int(old['N_SITE']); dim=old['DIM']
comm=h@j-j@h
second_comm=h@comm-comm@h
m0=float(np.trace(j@j).real/(V*dim))
m2=float(np.trace(comm.conj().T@comm).real/(V*dim))
m4_direct=float(np.trace(second_comm.conj().T@second_comm).real/(V*dim))
en,u=np.linalg.eigh(h)
je=u.conj().T@j@u
weights=np.abs(je)**2/(V*dim)
delta=en[None,:]-en[:,None]
m4_spectral=float(np.sum(weights*delta**4))
m2_spectral=float(np.sum(weights*delta**2))
assert abs(m4_direct-m4_spectral)<5e-11
assert abs(m2-m2_spectral)<5e-12
corridor=[]
for time in (0.1,0.25,0.5,0.75):
    c_t=float(np.sum(weights*np.cos(delta*time)))
    lo=m0-time**2*m2/2
    hi=lo+time**4*m4_direct/24
    assert lo-1e-12 <= c_t <= hi+1e-12, (time,lo,c_t,hi)
    corridor.append({'time':time,'lower':lo,'direct':c_t,'upper':hi})
out['interacting_three_site_ED']={
    'dimension':dim, 'sites':V,'U':old['U'],
    'm0':m0,'m2':m2,'m4_by_nested_commutators':m4_direct,
    'm4_by_Lehmann_spectrum':m4_spectral,
    'm4_residual':m4_direct-m4_spectral,
    'cosine_corridor':corridor}
q=2*W**2
r=12*W**4+(6*TS[0]**2+8*(TS[1]**2+TS[2]**2))*W**2
out['infinite_volume_noninteracting_bound']={
    'threshold_absolute_omega':W,
    'normalized_m2':q,
    'normalized_m4':r,
    'guaranteed_spectral_weight_outside_threshold':TS[0]**2*W**4/r,
    'guaranteed_short_time_loss_for_abs_t_less_than':float(np.sqrt(12*q/r)),
    'fourth_order_spectral_tail_omega_eq_5_bound':TS[0]**2*r/5**4}
with open('verified_v4_results.json','w') as f:json.dump(out,f,indent=2)
print(json.dumps(out,indent=2))
