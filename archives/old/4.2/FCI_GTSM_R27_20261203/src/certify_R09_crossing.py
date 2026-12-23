#!/usr/bin/env python3
"""Exact-rational, integer-Bareiss refinement of R04's crossing.
The executable proof contains NO floating-point arithmetic.
Computes inertia counts of rational-flux, signed-translation parity blocks.
"""
import json,sys
from pathlib import Path
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from certify_R04_parity_flow import (rational_y_flux_integer_matrix,
  signed_translation_x,verify_commutation,parity_basis,restrict_quadratic,
  signed_realification)
from certify_exact_bareiss import bareiss_inertia

# tan(theta/2)=a/b. Strict bracket uses 188140395/10^9 < 188140396/10^9.
# Thresholds exactly separate two parity eigenvalues near -3.3008094873.
POINTS=[
    {'a':188140395,'b':10**9,'cut':F(-330080948727,10**11),
     'expected':{'+':1,'-':2}},
    {'a':188140396,'b':10**9,'cut':F(-330080948735,10**11),
     'expected':{'+':2,'-':1}},
]

def main():
    perm,sgn=signed_translation_x()
    basis={'+':parity_basis(perm,sgn,+1),'-':parity_basis(perm,sgn,-1)}
    output={'model':'original QWZ 2x3 N2 U2 V1 m=-1, theta_x=phi=0',
         'arithmetic':'exact integers and rational fractions only',
         'bracket_in_tan_half_angle':['188140395/1000000000','188140396/1000000000'],
         'bracket_in_theta':'2 atan(188140395/1000000000) < theta_* < 2 atan(188140396/1000000000)',
         'crossing_count':'at least one, not necessarily unique',
         'endpoint_parity_counts':[],
         'verified':False}
    for inp in POINTS:
        a,b,cut=inp['a'],inp['b'],inp['cut']
        A,B,den=rational_y_flux_integer_matrix(a,b)
        verify_commutation(A,B,perm,sgn)
        ret={'a':a,'b':b,'phase_cos_num':b*b-a*a,'phase_sin_num':2*a*b,
             'phase_den':den,'rational_eigen_cut':str(cut),'counts':{},'certificates':{}}
        for name,cols in basis.items():
            re,im,gram=restrict_quadratic(A,B,cols)
            matrix=signed_realification(re,im,gram,cut,scale=den)
            print('Certifying point',a,'/',b,'sector',name,'real dim',len(matrix),flush=True)
            cert=bareiss_inertia(matrix)
            assert cert['negative']%2==0
            count=cert['negative']//2
            assert count==inp['expected'][name],(a,name,count)
            ret['counts'][name]=count
            ret['certificates'][name]=cert
        assert sum(ret['counts'].values())==3
        output['endpoint_parity_counts'].append(ret)
    output['verified']=True
    dst=Path(__file__).resolve().parent.parent/'results'/'R09_exact_crossing.json'
    dst.parent.mkdir(parents=True,exist_ok=True)
    dst.write_text(json.dumps(output,indent=2)+'\n')
    print('PASS: R09 exact crossing bracket; JSON',dst)

if __name__=='__main__': main()
