"""Exact arithmetic checks of the new analytic bounds (not a DC-limit solver)."""
from fractions import Fraction as F
from math import factorial, prod
from pathlib import Path
import json
# Taylor coefficient normalized Gaussian moment: E X^(2m)/(2m)!.
for m in range(1,65):
 moment=prod(range(1,2*m,2));assert F(moment,factorial(2*m))==F(1,2**m*factorial(m))
 assert moment<=(2*m)**m
# Optimal truncation inequalities for s/lambda ratios, independent of volume.
ratios=[F(1,4),F(1,8),F(1,16),F(1,32)];results=[]
for a in ratios:
 m=int(1/(4*a*a));assert m>=1 and 2*m*a*a<=F(1,2)
 bound=prod(range(1,2*m,2))*a**(2*m);assert bound<=F(1,2**m)
 results.append({'s_over_lambda':str(a),'order':2*m-2,'bound_over_B':str(bound),'simpler_bound':str(F(1,2**m))})
# Explicit lead perturbation constants, for all B>=10 (q decreases with B).
q=F(1,4000); pair_per_rank=28*(q+q*q); cmin=F(43,100)-16*pair_per_rank;assert cmin>F(3,10)
# For q<=1/2, sqrt(1-q^2)>=1-q^2 and sqrt(1-q^2)>1/2.
assert 1-q*q>(F(1,2))**2
print('PASS: Gaussian moments, optimal truncation, finite-band contact positivity',float(cmin))
(Path(__file__).parent/'moments_v15.json').write_text(json.dumps({'checks':results,'finite_band_cmin_lower':str(cmin),'scope':'analytic constant checks; not numeric Kubo or real material measurements'},indent=2)+'\n')
