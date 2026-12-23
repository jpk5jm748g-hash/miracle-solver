#!/usr/bin/env python3
"""Directed mpmath interval transcendental enclosures + exact integer Rayleigh/LDL certificate."""
from fractions import Fraction
from pathlib import Path
import math,json
import numpy as np
from scipy.linalg import eigh_tridiagonal
from mpmath import iv
iv.dps=45
M=10000; xstr='1.5689084106786095'; S=10**18
x=iv.mpf(xstr); alpha=iv.mpf('0.1')/(iv.mpf('0.10212')*iv.sqrt(M))
def scaled_lower(z):
    q=Fraction.from_float(math.nextafter(float(z.a),-math.inf))*S
    return max(0,q.numerator//q.denominator)
def scaled_upper(z):
    q=Fraction.from_float(math.nextafter(float(z.b),math.inf))*S
    return -(-q.numerator//q.denominator)
def ceildiv(a,b): return -(-a//b)
lo=[]; hi=[]
for n in range(1,M+1):
    r=iv.sqrt(iv.mpf(n)/M)
    lo.append(scaled_lower(iv.exp(-alpha*x)*iv.sin(r*x)))
    xs=iv.atan2(r,alpha)/r
    hi.append(scaled_upper(iv.exp(-alpha*xs)*r/iv.sqrt(r*r+alpha*alpha)))
# Pick a rational trial vector using floating numerical eigenvector; proof uses only exact integer sums.
b=np.array(lo,dtype=float)/S
_,vec=eigh_tridiagonal(np.r_[0,b*b],b,select='i',select_range=(M,M))
v=[int(round(abs(float(vv))*10**15)) for vv in vec[:,0]]
den=sum(z*z for z in v)*S*S
num=sum(lo[j-1]**2*v[j]**2+2*lo[j-1]*S*v[j-1]*v[j] for j in range(1,M+1))
F_L=(1+Fraction(num,den))/4
# LDL positivity of U I - A for exact rational entrywise upper matrix.
F_U=Fraction('0.98472048'); U=4*F_U-1; Us=U*S; assert Us.denominator==1
L=int(Us); d=L; dmin=d
for B in hi:
    d=L-ceildiv(B*B,S)-ceildiv(B*B,d)
    assert d>0,'nonpositive interval LDL pivot'
    dmin=min(dmin,d)
assert F_L>Fraction('0.98471425') and F_L<F_U
result={'M':M,'x_exact':xstr,'interval_decimal_precision':iv.dps,'integer_scale':S,'lower_bound_exact_numerator':F_L.numerator,'lower_bound_exact_denominator':F_L.denominator,'reported_outward_lower':'0.98471425','reported_upper':str(float(F_U)),'upper_LDL_min_pivot_lower':dmin/S,'width':float(F_U-Fraction('0.98471425')),'scope':'vacuum equal signal loss, no pump damping; arbitrary phase/amplitude pulses |g|<=g0 with hard cutoff; upper all time, lower one constant pulse. Transcendental values enclosed using mpmath.iv; spectral verification exact integer arithmetic.'}
root=Path(__file__).resolve().parents[1]; (root/'data/pump_interval_v7.json').write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2))
