#!/usr/bin/env python3
"""R6 d=6: exact rational + Q(sqrt(3)) near-SIC certificate.

All acceptance predicates use fractions.Fraction and integer isqrt only:
no floating-point quantities participate in verification. We take the 95-digit
DECIMAL STRINGS from R5 and treat them as exact rational complex numbers;
these are NOT asserted to be an exact SIC. Thus psi=z/sqrt(z^dagger z)
consists of exact algebraic coordinates. omega=(1+i*sqrt(3))/2.

For every nonidentity (p,q), calculate
    e_pq = |<psi|X^p Z^q|psi>|^2 - 1/7 = a_pq+b_pq*sqrt(3)
exactly in Q(sqrt(3)), and enclose using rational endpoints L<sqrt(3)<U.
Acceptance: all 35 absolute deviations < 10^-95.
"""
import hashlib
import json
import math
from fractions import Fraction as F
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
INPUT=ROOT/'certificates/d6_numerical_100digits.json'
OUTPUT=ROOT/'certificates/r6_d6_rational_interval_exact.json'
LOG=ROOT/'logs/R6_D6_INTERVAL_EXACT.txt'

def cadd(x,y):return(x[0]+y[0],x[1]+y[1])
def cmul(x,y):return(x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def cconj(x):return(x[0],-x[1])
def cscale(x,s):return (s*x[0],s*x[1])
CZ=(F(0),F(0)); CO=(F(1),F(0))
def aadd(x,y):return(cadd(x[0],y[0]),cadd(x[1],y[1]))
def amul(x,y):return(cadd(cmul(x[0],y[0]),cscale(cmul(x[1],y[1]),F(3))),cadd(cmul(x[0],y[1]),cmul(x[1],y[0])))
def aconj(x):return(cconj(x[0]),cconj(x[1]))
AZ=(CZ,CZ); AO=(CO,CZ)
q=F(1,2)
# exact omega^k table, basis ((real, imag), (sqrt3 real, sqrt3 imag))
W=[AO,((q,F(0)),(F(0),q)),((-q,F(0)),(F(0),q)),
   ((F(-1),F(0)),CZ),((-q,F(0)),(F(0),-q)),((q,F(0)),(F(0),-q))]
for k in range(6):
    assert amul(W[k],W[1])==W[(k+1)%6]
    assert amul(W[k],aconj(W[k]))==AO

payload=json.loads(INPUT.read_text())
assert payload['dimension']==6
raw=payload['fiducial_components_95decimal']
z=[((F(a),F(b)),CZ) for a,b in raw]
N=sum(F(a)**2+F(b)**2 for a,b in raw)
assert N>0
# Rational sqrt3 interval, verified by integer inequalities; one unit wide.
D=10**110
m=math.isqrt(3*D*D)
assert m*m<3*D*D<(m+1)*(m+1)
lo_s=F(m,D); hi_s=F(m+1,D)
assert lo_s*lo_s<3<hi_s*hi_s
residuals=[]
for p in range(6):
    for v in range(6):
        if (p,v)==(0,0):continue
        C=AZ
        for j in range(6):
            C=aadd(C,amul(amul(aconj(z[(j+p)%6]),z[j]),W[(v*j)%6]))
        Cnorm=amul(C,aconj(C))
        assert Cnorm[0][1]==0 and Cnorm[1][1]==0
        a=Cnorm[0][0]/(N*N)-F(1,7)
        b=Cnorm[1][0]/(N*N)
        low=min(a+b*lo_s,a+b*hi_s)
        high=max(a+b*lo_s,a+b*hi_s)
        ub=max(abs(low),abs(high))
        assert low<=high
        assert ub<F(1,10**95), (p,v)
        residuals.append({'label':[p,v],'a':str(a),'b':str(b),
                          'certified_abs_upper':str(ub),
                          'zero_exactly':a==0 and b==0})
assert len(residuals)==35
# For (3,0), X^3 is a real selfadjoint permutation;
# all unnormalized z components in Q(i) and N in Q, hence its
# expectation is rational, and equality with |.|^2=1/7 is impossible.
r=sum(cmul(cconj(z[(j+3)%6][0]),z[j][0])[0] for j in range(6))/N
imag=sum(cmul(cconj(z[(j+3)%6][0]),z[j][0])[1] for j in range(6))/N
assert imag==0
assert 7*r*r!=1
assert any(e['label']==[3,0] and e['b']=='0' and F(e['a'])==r*r-F(1,7) for e in residuals)
assert not any(e['zero_exactly'] for e in residuals) # this particular rational root has no zero residual
# Exact overlap antipodal involution equivalence for every displacement label.
for item in residuals:
    p,v=item['label']; antip=[(-p)%6,(-v)%6]
    counterpart=next(x for x in residuals if x['label']==antip)
    assert item['a']==counterpart['a'] and item['b']==counterpart['b']
worst=max(residuals,key=lambda x:F(x['certified_abs_upper']))
manifest={
 'dimension':6,
 'input_file':str(INPUT.relative_to(ROOT)),
 'input_sha256':hashlib.sha256(INPUT.read_bytes()).hexdigest(),
 'field':'Q(sqrt(3)) exact coefficient arithmetic; rational bounds for sqrt(3)',
 'unnormalized_fiducial':'95-digit decimal strings interpreted exactly as Gaussian rationals',
 'normalization_squared_exact':str(N),
 'sqrt3_lower':str(lo_s),'sqrt3_upper':str(hi_s),
 'num_nonidentity_overlaps':35,
 'bound':'every nonidentity squared-overlap deviation is strictly smaller than 1/10^95',
 'worst_label':worst['label'],
 'worst_certified_rational_upper':worst['certified_abs_upper'],
 'quantitative_conclusion':'strict interval near-SIC only, not equality',
 'arithmetic_no_exact_sic_for_this_fiducial': True,
 'selfadjoint_shift_x3_expectation':str(r),
 'selfadjoint_shift_x3_sic_equality_fails':'7*r*r != 1 in Q',
 'weyl_tightness_and_gram_quadratic':'exact for every normalized fiducial by finite Weyl twirl',
 'overlap_error_coefficients':residuals
}
OUTPUT.parent.mkdir(exist_ok=True,parents=True)
OUTPUT.write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n')
text=(f"R6 exact d=6 interval verification: PASS\n"
      f"Input SHA256: {manifest['input_sha256']}\n"
      f"Nonidentity overlaps in Q(sqrt3): {len(residuals)}\n"
      f"sqrt3 rational bracket: ({lo_s}, {hi_s})\n"
      f"All 35 exact-rational bound checks: |e| < 10^-95 PASS\n"
      f"Worst displacement: {worst['label']}\n"
      f"Worst certified rational upper: {worst['certified_abs_upper']}\n"
      f"d=6 rational-field SIC obstruction: 7*r^2 != 1 PASS\n"
      f"CONCLUSION: CERTIFIED NEAR-SIC; EXACT SIC NOT PROVED FOR THESE RATIONAL COORDINATES.\n")
LOG.write_text(text)
print(text)
