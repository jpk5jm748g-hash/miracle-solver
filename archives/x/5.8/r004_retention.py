"""Exact rational uniformization of an illustrative two-state safe region.
No empirical kinetics or material-specific time units. Q rows lose mass to exit.
"""
from fractions import Fraction as F
from pathlib import Path
import json
P=Path(__file__).resolve().parent
Q=[[F(-3,10),F(1,5)],[F(1,10),F(-2,5)]] # exit rates 0.1 and 0.3
nu=F(2,5)
A=[[F(i==j)+Q[i][j]/nu for j in range(2)] for i in range(2)]
assert all(x>=0 for row in A for x in row) and all(sum(row)<=1 for row in A)

def certify(t,N=64):
    x=nu*t; w=F(1); total=F(0); fail=F(0); prob=[F(1),F(0)]; exp_series=F(1)
    for n in range(N+1):
        alive=sum(prob); assert 0<=alive<=1
        total+=w*alive; fail+=w*(1-alive)
        prob=[sum(prob[i]*A[i][j] for i in range(2)) for j in range(2)]
        if n<N:w=w*x/(n+1);exp_series+=w
    # exp(x) >= partial sum and <= partial sum plus geometric majorant on tail.
    ratio=x/(N+2);assert ratio<1
    exp_upper=exp_series+w*x/(N+1)/(1-ratio)
    exp_minus_lower=1/exp_upper
    lo=exp_minus_lower*total; hi=1-exp_minus_lower*fail
    assert 0<=lo<=hi<=1
    return dict(t=str(t),lower=str(lo),upper=str(hi),lower_float=float(lo),upper_float=float(hi),width=float(hi-lo))
rows=[certify(F(t)) for t in (1,5,10)]
for r in rows: print(r['t'], f"[{r['lower_float']:.10f}, {r['upper_float']:.10f}]",r['width'])
(P/'r004_retention.json').write_text(json.dumps(dict(Q=[[str(x) for x in r] for r in Q],nu=str(nu),N=64,initial=['1','0'],rows=rows),indent=2)+'\n')
