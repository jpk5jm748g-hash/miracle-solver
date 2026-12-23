#!/usr/bin/env python3
"""R14: three simultaneous original-QWZ interfaces, pure-integer core.

1. 2x3 rank-three origin gap and a two-flux collar (exact Bareiss inertia)
2. 3x2 nonzero local off-diagonal density transition in exact ground twist
   states, certified by a rational vector and ground/eigenvalue separation
3. 2x3 rank-three non-Abelian curvature norm bound on the same collar

No diagonalization, floating-point eigenvalues, or interval extrapolation
enters a claimed rigorous inequality. Thermodynamic FCI not claimed.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from exact_matrix import build_zero_twist_exact,realification_integer_shift
from certify_exact_bareiss import bareiss_inertia
ROOT=Path(__file__).resolve().parent.parent

def inertia_at(A,B,t):
    Z=realification_integer_shift(A,B,t.numerator,t.denominator)
    r=bareiss_inertia(Z)
    assert r['negative']%2==0 and r['positive']%2==0
    return {'threshold':str(t),'negative_real':r['negative'],
            'negative_complex':r['negative']//2,'positive_real':r['positive'],
            'integer_multiplier':2*t.denominator,
            'nonzero_pivots':r['all_pivots_nonzero'],
            'exact_divisions':r['all_divisions_exact'],
            'determinant_digits':r['last_determinant_decimal_digits']}

def certify_triplet_collar():
    A,B=build_zero_twist_exact(2,3,2,2,1,-1)
    checks=[inertia_at(A,B,F(-3377,1000)), inertia_at(A,B,F(-801,250))]
    assert all(r['negative_complex']==3 for r in checks)
    gap0=F(173,1000)
    smax=F(1,50)  # bound on 3|theta_x|+2|theta_y|
    gap=gap0-2*smax
    assert gap==F(133,1000)
    Jx=3;Jy=2;q=3
    bound=F(2*q*Jx*Jy)/gap**2
    assert bound < 2036
    dis_diam=F(50203,1000000) # R05 same 99% common disorder event
    gap_dis=gap-dis_diam
    assert gap_dis==F(82797,1000000)
    bound_dis=F(2*q*Jx*Jy)/gap_dis**2
    assert bound_dis<5252
    return {'model':'unchanged QWZ Lx=2,Ly=3,N=2,U=2,V=1',
      'origin_inertia':checks,'gap3_origin_strict_lower':str(gap0),
      'collar':'3*abs(theta_x)+2*abs(theta_y) <= 1/50 (principal-value angles)',
      'gap3_collar_strict_lower':str(gap),'current_norm_x_bound':Jx,
      'current_norm_y_bound':Jy,'rank3_Riesz_projector_smooth_on_collar':True,
      'nonabelian_trace_curvature_abs_strict_upper':str(bound),
      'disorder_common_event_from_R05':'probability >= 99/100; spectral diameter W < 50203/10^6',
      'gap3_disordered_collar_strict_lower':str(gap_dis),
      'nonabelian_disordered_curvature_abs_strict_upper':str(bound_dis)}

def certify_local_transition():
    d=json.loads((ROOT/'results/R14_rational_ground_vector.json').read_text())
    w=list(zip(d['real'],d['imag']));N=len(w)
    assert N==66
    A,B=build_zero_twist_exact(3,2,2,2,1,-1)
    norm2=sum(u*u+v*v for u,v in w)
    t=F(-17,5)
    inertia=inertia_at(A,B,t)
    assert inertia['negative_complex']==1  # exactly one eigenvalue E<-3.4
    lam=F(-4827731,10**6); num=lam.numerator;den=lam.denominator
    exact_ray_num=0
    residual_num=0
    for j in range(N):
        a=sum(A[j][k]*w[k][0]-B[j][k]*w[k][1] for k in range(N))
        b=sum(A[j][k]*w[k][1]+B[j][k]*w[k][0] for k in range(N))
        exact_ray_num+=w[j][0]*a+w[j][1]*b
        residual_num+=(den*a-2*num*w[j][0])**2+(den*b-2*num*w[j][1])**2
    ray=F(exact_ray_num,2*norm2)
    residue2=F(residual_num,4*den*den*norm2)
    assert ray < -F(24,5)  # w overlaps the single ground level
    sep=t-lam
    assert sep>0
    distance_cap=F(1,10**6)
    #  ||normalized(w)-Omega||^2 <= 2 residual^2/(E2-lam)^2
    assert 2*residue2<distance_cap**2*sep**2
    states=[sum(1<<j for j in occ) for occ in combinations(range(12),2)]
    S=[0,0,0]
    for j,m in enumerate(states):
        if m&1:
            x=sum((a//2)%3 for a in range(12) if (m>>a)&1)
            S[x%3]+=w[j][0]**2+w[j][1]**2
    # real (n_{00} e^{2pi i X/3}) = (S0-(S1+S2)/2)/norm2
    real_amp=F(2*S[0]-S[1]-S[2],2*norm2)
    assert real_amp < -F(155,1000)
    assert -real_amp-2*distance_cap>F(3,20)
    return {'model':'unchanged QWZ Lx=3,Ly=2,N=2,U=2,V=1, zero flux',
      'threshold_inertia':inertia,'witness_norm_square':str(norm2),
      'rational_test_energy':str(lam),'witness_Rayleigh_exact':str(ray),
      'witness_residual_norm_squared_exact':str(residue2),
      'separation_lower':str(sep),
      'normalized_witness_to_exact_ground_distance_strict_upper':str(distance_cap),
      'observable':'n_{0,0,0} (one-orbital number projector)',
      'ground_state_twist_operator':'U=exp(2*pi*i*X/Lx)',
      'rational_witness_transition_real_part':str(real_amp),
      'exact_local_transition_modulus_strict_lower':'3/20',
      'interpretation':'This exact finite-volume pair of R10/R13 TRIAL states fails full local code; it is NOT an infinite-volume failure of a genuine gapped rank-3 projector.'}

def main():
    a=certify_triplet_collar()
    b=certify_local_transition()
    # algebraic Hall trace relation is a standard conditional identity,
    # not a numerical topological certificate on the actual original model.
    c={'conditional_identity':'sigma_xy^{geometric,twist-average}=(e^2/h)*C_xy(P3)/3',
       'requires':'all-flux isolated rank-3 Riesz projector plus C_xy(P3)=1',
       'local_projector_collar_not_global':'no integer Chern number on contractible collar',
       'previous_exact_obstruction':'R04: 2x3 original rank3 gap closes at a flux',
       'thermodynamic_FCI_Status':'NOT CLOSED'}
    out={'status':'PASS','date_KST':'2026-11-22','rank3_collar':a,'exact_local_code_witness':b,
         'Hall_Chern_interface':c,
         'meaning':'All proven numerical bounds use integer inertia or rational inequalities, not approximate eigenvalue extrapolation.'}
    dest=ROOT/'results/R14_three_interfaces.json'
    dest.write_text(json.dumps(out,indent=2)+'\n')
    print('PASS: exact rank-3 gap and non-Abelian curvature collar; local transition >3/20; Chern/Hall logical interface')
    print('R14 data:',dest)

if __name__=='__main__':main()
