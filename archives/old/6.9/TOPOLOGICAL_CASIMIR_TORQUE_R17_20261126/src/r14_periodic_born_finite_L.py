#!/usr/bin/env python3
"""Exact finite-cell static-Born correction-sign certificate.

For cubic, mean-zero periodic Poisson Green Hessian B_L, prove the
explicit Taylor image remainder via the absolutely convergent
fourth Coulomb derivatives and a finite exact-rational lattice sum.
Pass/fail decisions use Fraction only.
"""
from collections import Counter
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parents[1]
# Rational lattice bound for Z^3 Epstein sum S5=sum_{n neq0} |n|^{-5}.
N=4
qct=Counter(i*i+j*j+k*k for i in range(-N,N+1)
    for j in range(-N,N+1) for k in range(-N,N+1) if i*i+j*j+k*k)
# sqrt(q) > floor(1000 sqrt(q))/1000, hence q^-5/2 <= 1000/(q^2 floor(...)).
inner_hi=sum(F(1000*cnt, q*q*isqrt(1000000*q)) for q,cnt in qct.items())
tail_hi=F(12,N*N)+F(1,2*N**4)
S5_hi=inner_hi+tail_hi
assert S5_hi<11

L0=F(260)
D=F(259,100)
g=F(141,100)
G=F(539041543268,12490208085033)
pi_lo=F(333,106);pi_hi=F(355,113)
# Hessian Coulomb kernel K_ij = d_i d_j (1/r).
# The operator norm of its second directional derivative is <=204/r^5.
# Pair n and -n -> 102 factor. S5<11 implies 1122.
def bound(L):
    L=F(L)
    assert L>D
    e=F(1122)*D**2/(L**5*(1-D/L)**5)
    c_lo=F(4,3)*pi_lo/L**3
    c_hi=F(4,3)*pi_hi/L**3
    # I_AB/(VA VB)<-G; original Born correction is negative if
    # c*G > 4*e/g^3 + (c+e)^2.
    lhs=c_lo*G
    rhs=4*e/g**3+(c_hi+e)**2
    return e,c_lo,c_hi,lhs,rhs,lhs-rhs

vals={}
for L in [250,251,260,300,500]:
    e,cL,cH,lhs,rhs,margin=bound(L)
    vals[str(L)]={'positive_sign_margin':bool(margin>0),
        'c_G_lower_um_minus6':format(float(lhs),'.16g'),
        'error_upper_um_minus6':format(float(rhs),'.16g'),
        'margin_um_minus6':format(float(margin),'.16g')}
assert bound(260)[-1]>F(7,10**10)
assert bound(250)[-1]<0
# For L>=L0: e/c = C*L^3/(L-D)^5 is strictly decreasing,
# c is decreasing, thus 4(e/c)/g^3 + c(1+e/c)^2 decreases.
# A strict check at L0 proves all L>=L0.
report={'date_kst':'2026-11-24','problem':'negative finite-L correction for full-volume STATIC SECOND-BORN torque',
'cubic_cell_L_um':'L>=260',
'lattice_inner_upper':str(inner_hi), 'lattice_tail_upper':str(tail_hi),
'S5_upper':str(S5_hi),'S5_certified_less_than':11,
'G_um_minus3':str(G), 'min_interbody_gap_um':str(g), 'max_separation_um':str(D),
'explicit_kernel_remainder':'1122*D^2/(L^5*(1-D/L)^5)',
'sign_certificate':'(4*pi_lo/(3*260^3))*G > 4*e(260)/g^3+(4*pi_hi/(3*260^3)+e(260))^2',
'values':vals,'limitations':'Static second Born finite-L, not full finite-contrast thermal Maxwell determinant'}
(ROOT/'results/r14_finite_L_static_born.json').write_text(json.dumps(report,indent=2)+'\n')
print('R14 FINITE-L STATIC SECOND-BORN EXACT CERTIFICATE PASS')
print('S5 inner+tail upper',float(S5_hi),'< 11')
for L,z in vals.items():
 print('L_um',L, 'sign proof',z['positive_sign_margin'], 'signed budget',z['margin_um_minus6'])
print('ALL L >=260 um: finite-L static Born torque correction is strictly negative at m=+1')
