"""Independent replay of stored witnesses. Does not run optimizers or linear solvers."""
import json, math
from pathlib import Path
from mpmath import iv
from verify_r03 import cert,residual_certificate,D,Q,P,DEN,SCALE
iv.dps=70
r=json.loads(Path('r03_results.json').read_text()); w=json.loads(Path('r03_unambiguous_certificates.json').read_text())
assert w['denominator']==DEN and w['winning_N']==96
assert (D*Q**118).b<iv.mpf('.5') and iv.ln(2*D*Q**18).b<iv.mpf('.5')
assert set(map(int,w['rows']))|set(w['excluded'])==set(range(18,118))
assert set(map(int,w['rows'])).isdisjoint(w['excluded'])
for n in w['excluded']:assert (D*Q**n*iv.cos(P/(n+1))**(2*(n+1))).b<iv.mpf('.5')
low={}
for n,row in w['rows'].items():
 n=int(n);assert len(row['angles'])==n and all(type(v)==int for v in row['angles']);lb,c,*_=cert(n,row);assert lb>0;low[n]=c.a
assert len(w['upper']['angles'])==96
_,_,cost,S,A=cert(96,w['upper']);assert S.a>iv.mpf('.5')
assert min([iv.mpf(1)/(17*D)]+[v for k,v in low.items() if k!=96])>cost.b
assert (cost.b-low[96]).b<iv.mpf('2.025e-9')
print('PASS: all 95 interval witnesses at 70 digits, optimum count 96, objective interval',low[96],cost.b)
for row in r['maxwell']:
 k=row['K']; d=json.loads(Path(f'r03_maxwell_K{k}_dyadic.json').read_text());assert d['denominator']==SCALE
 coeff={tuple(v[:3]):[tuple(v[i:i+2]) for i in (3,5,7)] for v in d['coefficients']}
 assert len(coeff)==(2*k+1)**3 and all(max(map(abs,m))<=k for m in coeff)
 ss,num,den=residual_certificate(coeff); assert str(ss)==row['exact_residual_squared_numerator'] and num==row['continuum_error_upper_numerator'] and den==row['continuum_error_upper_denominator']
 nf=math.isqrt(sum(re*re+im*im for vec in coeff.values() for re,im in vec));rd=8*nf-num
 assert row['relative_error_upper_exact_fraction']==([num,rd] if rd>0 else None)
 if k==6:assert num*10**6<rd
 print('PASS: K=',k,'integer continuum error bound',num,'/',den)
# Exact finite-contrast example: t0=3/5,t1=5/13,z=63/65,kappa=1/24.
from fractions import Fraction as F
assert F(3,5)*F(5,13)+F(4,5)*F(12,13)==F(63,65)
assert (1-F(63,65))/(F(4,5)*F(12,13))==F(1,24)
print('PASS: finite contrast example, all replayed certificates')

from verify_r03 import robust_illustration
print("PASS: robust illustrative schedule",robust_illustration())
