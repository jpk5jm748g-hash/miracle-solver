#!/usr/bin/env python3
"""Exact rational endpoint kernel comparison for first Gaussian resonance.
Scipy/numpy not needed. Rational trial constructed by integer power iteration.
"""
from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path
n=8000; q=1000; R=8; S=10**18
# exp(-r^2/4) endpoints: alternating Taylor at x/32 <= 1/2,
# then 32nd power of rigorous interval with directed fixed-point rounding.
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
def ew(i):
    x=F(i*i,128*q*q)
    term=F(1); a=term
    for j in range(1,20):
        term=-term*x/j; a+=term
    b=a+term*(-x)/20
    lo=floor(a*S); hi=ceil(b*S)
    for _ in range(5):
        lo=lo*lo//S; hi=(hi*hi+S-1)//S
    return lo,hi
w=[ew(i) for i in range(n+1)]
# K_ij = w_i*w_j*min(i,j)/(q^2 S^2), with endpoints i or i+1.
def action(v,weights,inds):
    suf=sum(a*b for a,b in zip(weights,v)); pre=0; ans=[]
    for a,i,b in zip(weights,inds,v):
        z=a*b; suf-=z; pre+=i*z
        ans.append(a*(pre+i*suf))
    return ans
D=q*q*S*S
def enclose(weights,inds):
    v=[max(1,i*w//10**5) for w,i in zip(weights,inds)]
    for _ in range(22):
        z=action(v,weights,inds); mx=max(z); v=[max(1,b*10**22//mx) for b in z]
    z=action(v,weights,inds)
    ratios=[F(a,D*b) for a,b in zip(z,v)]
    return min(ratios),max(ratios)
lo,_=enclose([w[i+1][0] for i in range(1,n)],list(range(1,n)))
_,hi=enclose([w[i][1] for i in range(0,n)],list(range(1,n+1)))
# tail HS norm squared <= 4 exp(-R^2/2)/R. e^-32< (3/8)^32 (e>8/3).
tail2=F(4,R)*F(3,8)**32; T=10**12; t=isqrt(ceil(tail2*T*T))+1; tail=F(t,T)
assert tail*tail>tail2
l=1/(hi+tail);u=1/lo
out={'grid':n,'R':R,'spacing':str(F(1,q)),'operator_norm_lower_exact':str(lo),'operator_norm_upper_exact':str(hi+tail),'critical_lambda_lower_exact':str(l),'critical_lambda_upper_exact':str(u),'lambda_lower_outward':str(F(floor(l*10**8),10**8)),'lambda_upper_outward':str(F(ceil(u*10**8),10**8)),'lambda_lower_numeric':float(l),'lambda_upper_numeric':float(u),'tail_upper':float(tail)}
print(json.dumps(out,indent=2));Path(__file__).resolve().parents[1].joinpath('verification/v5/resonance.json').write_text(json.dumps(out,indent=2)+'\n')
