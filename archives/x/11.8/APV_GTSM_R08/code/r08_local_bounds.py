"""Exact scalar regression for finite response matching and covariance bounds."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
n=0; worst=F(0)
for A,B,d,d1,w,w1,t in product([F(-3),F(2)],[F(-1),F(1,2)],[F(-2),F(1)],[F(-1),F(3)],[F(-1),F(2)],[F(-2),F(1)],[F(-1,4),F(1,3)]):
    a,b=1/abs(A),abs(B); assert abs(t)*a*b<1
    val=(d+t*d1)*(w+t*w1)/(A+t*B)
    first=d*w/A+t*(d1*w/A+d*w1/A-d*B*w/A**2)
    err=abs(val-first)
    bound=t*t*(a*abs(d1*w1)+a*a*b*(abs(d1*w)+abs(d*w1)+abs(t*d1*w1))+a**3*b*b/(1-abs(t)*a*b)*(abs(d)+abs(t*d1))*(abs(w)+abs(t*w1)))
    assert err<=bound; n+=1
    if bound:worst=max(worst,err/bound)
# Rank-one covariance witnesses attain the bound for every signed sensitivity.
c=0
for a in product([F(-2),F(0),F(1)],repeat=4):
    sigma=[F(1,2),F(2,3),F(3,4),F(4,5)];v=[s*(1 if x>=0 else -1) for x,s in zip(a,sigma)]
    C=[[x*y for y in v] for x in v]
    assert all(C[i][i]==sigma[i]**2 for i in range(4))
    assert sum(a[i]*C[i][j]*a[j] for i in range(4) for j in range(4))==sum(abs(x)*s for x,s in zip(a,sigma))**2
    c+=1
out={'scalar_finite_matching_regressions':n,'max_error_bound_ratio_exact':str(worst),'covariance_rank_one_witness_regressions':c,'scope':'exact synthetic rational cases; no physical matching coefficients or measured covariance'}
print(json.dumps(out,indent=2)); (Path(__file__).resolve().parents[1]/'data/r08_local_bounds.json').write_text(json.dumps(out,indent=2)+'\n')
