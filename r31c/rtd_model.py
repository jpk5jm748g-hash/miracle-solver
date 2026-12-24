#!/usr/bin/env python3
"""R1 RTD current model of book Sec. 14.2 (Theorem 5, Table 14.2.4): the archived binary64 cubic
spline coefficients of the R1 mA spline (RTD_R12/data/r2_spline_coefficients.npz, written by
r2_bound.py) read as exact rationals, current = coefficients/1000 A.  For an ODE (vector field must be
continuous) the constant term of each piece j>=1 is replaced by the exact right-end value of piece j-1
("stitching", same rule as RTD r3_global.py).  The size of this change is printed."""
import numpy as np, json, os
from fractions import Fraction as Q
HERE=os.path.dirname(os.path.abspath(__file__)); DD=os.path.join(HERE,'rtd_data')
def raw_pieces():
    z=np.load(os.path.join(DD,'r2_spline_coefficients.npz'))
    V=z['knots_V']; raw=z['coefficients_mA']
    kn=[Q(float(x)) for x in V]
    ps=[[Q(float(x))/1000 for x in raw[::-1,j]] for j in range(len(V)-1)]
    return kn,ps
def stitched():
    kn,ps=raw_pieces(); ps=[list(p) for p in ps]; shift=Q(0)
    for j in range(1,len(ps)):
        h=kn[j]-kn[j-1]; new=sum(c*h**k for k,c in enumerate(ps[j-1])); shift=max(shift,abs(new-ps[j][0])); ps[j][0]=new
    return kn,ps,shift
if __name__=='__main__':
    kn,ps,shift=stitched()
    json.dump(dict(knots_V=list(map(str,kn)),stitched_coefficients_A=[[str(x) for x in f] for f in ps]),open(os.path.join(DD,'r31_R1_stitched.json'),'w'))
    print('knots',len(kn),'domain',float(kn[0]),float(kn[-1]),'max stitch shift (A)',float(shift))
