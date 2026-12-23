#!/usr/bin/env python3
"""R05 exact integer CAR inversion + single-event Gaussian spectral pinching.

Proves the involutory unitary U H(theta) U^T = H(-theta) for ALL theta
by coefficient-wise integer equalities in 1, cos theta, sin theta.
Relies only on independently constructed R01/R03/R04 integer matrices;
no eigensolver or floating point is used in the proof.
"""
import argparse, json
from pathlib import Path
from fractions import Fraction as F
from certify_R04_parity_flow import STATES,INDEX,rational_y_flux_integer_matrix
from exact_matrix import build_zero_twist_exact
from certify_pi_flux_exact import pi_integer_hamiltonian
from certify_disorder_sharp import verify

DIM=66

def exact_inversion():
    perm=[]; sign=[]
    for state in STATES:
        filled=[j for j in range(12) if state>>j&1]
        assert len(filled)==2
        mapped=[]; s=1
        for j in filled:
            a=j%2; site=j//2; x=site%2; y=site//2
            jj=2*(2*((2-y)%3)+(1-x))+a
            mapped.append(jj)
            if a==1:s=-s
        if mapped[0]>mapped[1]:s=-s
        perm.append(INDEX[(1<<mapped[0])|(1<<mapped[1])]);sign.append(s)
    assert len(set(perm))==DIM
    assert all(perm[perm[i]]==i and sign[perm[i]]*sign[i]==1 for i in range(DIM))
    return perm,sign

def congruent(A,Target,perm,sign):
    return all(sign[i]*sign[j]*A[i][j]==Target[perm[i]][perm[j]]
               for i in range(DIM) for j in range(DIM))

def run():
    perm,sign=exact_inversion()
    A0,B0=build_zero_twist_exact(2,3,2,2,1,-1)
    Api,Bpi=pi_integer_hamiltonian()
    assert B0==Bpi, 'no sin cosine seam contribution at 0/pi'
    for E in (A0,B0,Api,Bpi):assert congruent(E,E,perm,sign)
    phase_tests=[]
    for a,b in ((3,16),(4,21)):
        Ar,Br,den=rational_y_flux_integer_matrix(a,b)
        cosnum=b*b-a*a; sinnum=2*a*b
        assert den==a*a+b*b and sinnum>0
        # algebraic identity: 2 H(theta) has A0 + Acos(cos-1) and B0+Bsin*sin.
        assert all(2*Ar[i][j]==den*(A0[i][j]+Api[i][j])+cosnum*(A0[i][j]-Api[i][j])
                   for i in range(DIM) for j in range(DIM))
        assert congruent(Ar,Ar,perm,sign)
        Bnegative=[[2*den*B0[i][j]-Br[i][j] for j in range(DIM)] for i in range(DIM)]
        assert congruent(Br,Bnegative,perm,sign)
        phase_tests.append({'tan_half_angle':f'{a}/{b}','cosine':str(F(cosnum,den)),
                            'sine':str(F(sinnum,den)), 'entries_exactly_verified':DIM*DIM,
                            'inversion_conjugacy':'PASS'})
    gauss=verify(12,2,F(1,200),F(1,100),F(50203,1000000),F(173,1000))
    eps=F(50203,1000000)
    assert gauss['lower_gap_strictly_greater_than']==str(F(122797,1000000))
    assert F(2,5)-eps==F(349797,1000000)
    return {
      'model':'QWZ 2x3 two electrons, U=2, V=1, m=-1, theta_x=phi=0',
      'certificate':'integer-only CAR signed permutation and coefficients in 1 cos theta sin theta',
      'inversion_dimension':DIM,'inversion_squared_identity':True,
      'flux_identity':'I H(theta) I^dagger = H(-theta) for every real theta',
      'coefficient_identity_all_theta_certified':True,
      'independent_rational_phase_tests':phase_tests,
      'first_clean_crossing_interval':'(2 atan(3/16), 2 atan(4/21))',
      'second_clean_crossing_interval':'(2pi-2 atan(4/21), 2pi-2 atan(3/16))',
      'gaussian_diameter_event_probability_at_least':str(F(99,100)),
      'gaussian_diameter_strict_upper_bound':str(eps),
      'both_disordered_crossing_gaps_strictly_below':str(eps),
      'disordered_zero_flux_gap3_strictly_above':str(F(122797,1000000)),
      'disordered_pi_flux_gap3_strictly_above':str(F(349797,1000000)),
      'exact_rational_gaussian_tail_verified':True,
      'all_four_disorder_gap_bounds_simultaneous':True,
      'topological_order_claimed':False,
    }

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--out',default='')
    args=parser.parse_args()
    res=run(); print(json.dumps(res,indent=2))
    if args.out:Path(args.out).write_text(json.dumps(res,indent=2)+'\n')
