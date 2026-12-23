"""Exact finite variance identity check. Synthetic dimensionless data only."""
from fractions import Fraction as F
from itertools import product
import json

weights = [(F(a,4),F(b,4),F(4-a-b,4)) for a in range(5) for b in range(5-a)]
vals = tuple(range(-2,3))
cases = strict = 0
for w in weights:
    for f in product(vals, repeat=3):
        mean = sum(p*x for p,x in zip(w,f))
        defect = sum(p*x*x for p,x in zip(w,f))-mean*mean
        centered = sum(p*(x-mean)**2 for p,x in zip(w,f))
        pair = sum(w[i]*w[j]*(f[i]-f[j])**2 for i in range(3) for j in range(3))/2
        assert defect == centered == pair >= 0
        assert (defect == 0) == (len({x for p,x in zip(w,f) if p})==1)
        cases += 1
        strict += defect>0
print(json.dumps({'scope':'Synthetic rational probability weights, real scalar test values; no physical simulation','cases':cases,'strict_cases':strict,'result':'PASS'},indent=2))
