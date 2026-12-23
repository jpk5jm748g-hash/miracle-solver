#!/usr/bin/env python3
"""Exact-rational interval certificates for a three-site Lindblad receiver.
No floating-point arithmetic is used for deciding the inequality.
Fixed rational time t=11/5, couplings J01=J12=1, gamma=1/10 or 3/4.
"""
from fractions import Fraction as F
from math import factorial,ceil
from decimal import Decimal,localcontext
import json
from pathlib import Path

BASE=Path(__file__).resolve().parents[1]
OUT=BASE/'results'
t=F(11,5)

def local_matrix(g):
    A=[ [0,0,0,-2,0,0], [0,0,0,2,-2,0], [0,0,0,0,2,0],
        [1,-1,0,-g,0,1], [0,1,-1,0,-g,-1], [0,0,0,-1,1,-g] ]
    return [[F(q) for q in row] for row in A]

def Mv(A,v):
    return [sum((a*b for a,b in zip(row,v)),F(0)) for row in A]

def rational_p2(g,order=95):
    A=[[t*a for a in row] for row in local_matrix(g)]
    z=max(sum(abs(A[i][j]) for i in range(6)) for j in range(6))
    upper_e=2**ceil(2*z)
    rem=F(upper_e)*z**(order+1)/factorial(order+1)
    v=[F(1),F(0),F(0),F(0),F(0),F(0)]
    summ=v[:]
    for k in range(1,order+1):
        v=[x/k for x in Mv(A,v)]
        summ=[a+b for a,b in zip(summ,v)]
    return (summ[2]-rem,summ[2]+rem),rem,z

def cos_interval(order=32):
    z=2*t*t
    val=sum((F(-1)**k*z**k/F(factorial(2*k)) for k in range(order+1)),F(0))
    rem=z**(order+1)/factorial(2*order+2)
    return (val-rem,val+rem),rem

def negexp_interval(g,order=45):
    z=g*t
    val=sum((F(-1)**k*z**k/F(factorial(k)) for k in range(order+1)),F(0))
    rem=z**(order+1)/factorial(order+1)
    return (val-rem,val+rem),rem

def dec_outward(x,lower=True):
    scale=10**12
    n=x.numerator*scale
    d=x.denominator
    k=(n//d) if lower else (-((-n)//d))
    return f"{k//scale}.{k%scale:012d}"

C,Crem=cos_interval()
# 3-site unitary end-to-end amplitude u=(cos(sqrt(2)t)-1)/2 <=0.
assert F(-1)<C[0]<C[1]<F(1)
coherence_power=((1-C[1])/2)**2,((1-C[0])/2)**2
results=[]
for gamma,expected in [(F(1,10),'positive'),(F(3,4),'zero')]:
    (plo,phi),r,z=rational_p2(gamma)
    (elo,ehi),er=negexp_interval(gamma)
    clo=elo*coherence_power[0]
    chi=ehi*coherence_power[1]
    slo=plo+clo
    shi=phi+chi
    assert 0<plo<phi<1 and 0<elo<ehi<1
    if expected=='positive': assert slo>1
    else: assert shi<1
    results.append({'gamma':str(gamma),'t':str(t), 'expected':expected,
      'certified':True, 'population_interval_decimals':[dec_outward(plo),dec_outward(phi,False)],
      'coherence_power_interval_decimals':[dec_outward(clo),dec_outward(chi,False)],
      'p_plus_c2_interval_decimals':[dec_outward(slo),dec_outward(shi,False)],
      'sign_margin_rational':str(slo-1 if expected=='positive' else 1-shi),
      'matrix_exp_taylor_remainder_rational':str(r),'matrix_1norm_rational':str(z),
      'population_interval_rational':[str(plo),str(phi)],
      'coherence_power_interval_rational':[str(clo),str(chi)]})

out={'method':'entirely exact Fraction arithmetic; provable Taylor tail bounds, not rounded interval arithmetic',
     't':'11/5','cos_remainder_rational':str(Crem), 'cases':results,
     'inequality':'Q>0 iff p+|c|^2>1 on the stated vacuum qubit receiver channel'}
(OUT/'r08_rational_certificates.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
text='R08 EXACT RATIONAL CERTIFICATION: PASS\n'
for case in results:
 text+=f"gamma={case['gamma']}: Q {case['expected']} ({case['p_plus_c2_interval_decimals'][0]} < p+|c|^2 < {case['p_plus_c2_interval_decimals'][1]})\n"
(OUT/'r08_rational_certificates.txt').write_text(text)
print(text)
