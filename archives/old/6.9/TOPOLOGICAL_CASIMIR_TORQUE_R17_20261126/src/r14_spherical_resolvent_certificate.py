#!/usr/bin/env python3
"""R14 exact-rational sign certificate for the full static Maxwell L^-3 coefficient.

Source: exact R13 I_AB geometry enclosure, self-consistent projected-field
resolvent equations, and exact depolarization P_BB (constant vector)=v/3
for a spherical body. All PASS/FAIL predicates are in Fraction arithmetic.
No finite-cell threshold or real-material measurement is inferred.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parents[1]
R=F(1,2); a=F(3,100); b=F(3,200); rB=F(3,50); d=F(2)
g=d-R-a-rB
G=F(539041543268,12490208085033)  # R13 proved |I_AB|/(VA VB)>G, micrometre^-3
assert g==F(141,100)

# Machin identity: pi = 16 atan(1/5)-4 atan(1/239).
# Alternating Taylor sums at consecutive orders give EXACT rational brackets.
def atan_bracket(den,even_n):
    assert even_n%2==0
    def series(N):
        x=F(1,den)
        return sum(((-1)**k)*x**(2*k+1)/F(2*k+1) for k in range(N+1))
    return series(even_n+1),series(even_n)
a5_lo,a5_hi=atan_bracket(5,8)
a239_lo,a239_hi=atan_bracket(239,2)
pi_lower=16*a5_lo-4*a239_hi
pi_upper=16*a5_hi-4*a239_lo
pi_lo, pi_hi=F(333,106),F(355,113)
assert pi_lo < pi_lower < pi_upper < pi_hi

sqrt2_hi=F(99,70); sqrt6_hi=F(49,20)
assert sqrt2_hi*sqrt2_hi>2 and sqrt6_hi*sqrt6_hi>6
VA_hi=F(445,100000)       # 0.00445 um^3
VB_hi=F(906,1000000)      # 0.000906 um^3
VA_coeff=2*R*a*b          # V_A=VA_coeff*pi^2
VB_coeff=F(4,3)*rB**3     # V_B=VB_coeff*pi
assert VA_coeff*pi_hi*pi_hi <VA_hi
assert VB_coeff*pi_hi <VB_hi

gamma=sqrt6_hi/(4*pi_lo*g**3)
lead=G/(2*pi_hi)

def margin(eps):
    """Worst-case rational sign margin for x,y in (0,eps]."""
    eps=F(eps)
    den=(1-eps)**2-eps**2*gamma**2*VA_hi*VB_hi
    assert den>0 and eps<1
    u_hi=((1-eps)+eps*gamma*VB_hi)/den
    v_hi=((1-eps)+eps*gamma*VA_hi)/den
    eA_hi=eps*u_hi + eps*gamma*VB_hi*v_hi
    transfer_bound=2*sqrt2_hi*gamma*eA_hi
    selfround_bound=eps*gamma**2*VA_hi*u_hi**2/(1-eps)**2
    # Exact spherical response factor f_B = (1+y/3)^-1 >= (1+eps/3)^-1.
    result=(lead-transfer_bound)/(1+eps/3)-selfround_bound
    return {'ceiling':eps,'den':den,'u':u_hi,'v':v_hi,
        'eA':eA_hi,'born':lead,'transfer_error':transfer_bound,
        'round_trip_error':selfround_bound,'margin':result}

rows=[]
for eps,claimed in [(F(1,200),F(5,1000)),(F(1,50),F(1,400)),
                    (F(4,125),F(1,3000)),(F(33,1000),F(1,7000))]:
    z=margin(eps)
    # First historic 0.005 checkpoint may have >0.005 margin; verify first.
    assert z['margin']>claimed,(eps,float(z['margin']),float(claimed))
    rows.append({'contrast_ceiling':str(eps),'margin_lower_decimal':format(float(z['margin']),'.15g'),
        'margin_certified_greater_than':str(claimed),
        'leading_lower_um_minus3':format(float(z['born']),'.13g'),
        'projected_cross_remainder_upper_um_minus3':format(float(z['transfer_error']),'.13g'),
        'multiple_scattering_round_trip_upper_um_minus3':format(float(z['round_trip_error']),'.13g'),
        'rational_margin':str(z['margin'])})

assert margin(F(34,1000))['margin']<0  # No extension by this particular enclosure to 0.034.
result={
  'date_kst':'2026-11-24','title':'R14 exact spherical depolarization and uniform all-orders L^-3 sign',
  'reference_r13_G':str(G),
  'arithmetic':'Python fractions.Fraction throughout; Machin pi bounds from alternating series',
  'pi_rational_bounds':{'lower':str(pi_lo),'upper':str(pi_hi)},
  'rational_upper_bounds':{'sqrt2':str(sqrt2_hi),'sqrt6':str(sqrt6_hi),'volume_A_um3':str(VA_hi),
   'volume_B_um3':str(VB_hi),'gamma_um_minus3':str(gamma)},
  'rows':rows,
  'theorem':"For x,y in (0,33/1000], Q'_+(0) < -(x*y*VA*VB)/(7000 um^3), Q'_-(0)=-Q'_+(0)",
  'original_contrast_corollary':"For x,y in (0,1/50], Q'_+(0) < -(x*y*VA*VB)/(400 um^3)",
  'scope':'Leading infinite-period L^-3 coefficient of the full static relative Maxwell determinant; not finite L or measured torque',
  'claims_independent_3d_solver':False,
}
(ROOT/'results/r14_exact_spherical_resolvent.json').write_text(json.dumps(result,indent=2)+'\n')
print('R14 EXACT FRACTION CERTIFICATE PASS')
print('pi bracket accepted; sqrt and volumes checked with rational inequalities')
for r in rows:
 print('ceiling',r['contrast_ceiling'],'margin >',r['margin_certified_greater_than'],
       'actual conservative fraction =',r['margin_lower_decimal'],'um^-3')
print('FULL STATIC MAXWELL LARGE-L COEFFICIENT UNIFORM SIGN: CONTRASTS <=0.033')
