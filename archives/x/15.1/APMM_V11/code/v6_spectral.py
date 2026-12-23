#!/usr/bin/env python3
"""Rank-one resolvent comparison; interval certificates using conservative V5 bounds."""
from mpmath import iv
from pathlib import Path
import json
iv.dps=40
I=iv.mpf
D=Path(__file__).resolve().parents[1]/'data'
# Bounds rounded outward from inherited V5 interval data. F lower is product overlap.
R=I('1.4011'); a=I('1.2'); L=I('-1.31211'); O=I('-.95786'); f=I('.92283')
Delta=O-L; base=2*L+1/R; S=iv.exp(-a*R)*(1+a*R+(a*R)**2/3)
# q(b) is lower bound for exact product ground mass in the product of balls.
rows=[]
for k in range(15,301):
    b=I(k)/20; d=b-R/2
    tail=2/(1+S)*iv.exp(-2*a*d)*(1+2*a*d+2*a*a*d*d)
    if tail.b>=1: continue
    p=(1-tail)**2; F=f*f
    if (p+F).a<=1: continue
    q=(iv.sqrt(F*p)-iv.sqrt((1-F)*(1-p)))**2
    rows.append((1/(2*b),I(q.a)))
def resolvent(d):
    z=Delta-d; assert z.a>0
    # Decreasing inverse; positive telescoping differences.
    bound=1/z
    for j,(v,q) in enumerate(rows):
        vn=rows[j+1][0] if j+1<len(rows) else I(0)
        bound-=q*(1/(z+vn)-1/(z+v))
    return Delta*bound
lo=0;hi=350000
while hi-lo>1:
    mid=(lo+hi)//2
    if resolvent(I(mid)/10**6).b<1:lo=mid
    else:hi=mid
shift=I(lo)/10**6; B=base+shift; criterion=resolvent(shift)
assert criterion.b<1 and B.a>I('-1.83310')
# Geometry extension by dilation, rigorous kinetic bound at any R using a trial upper.
# Reference upper from V5. K<= (2+sqrt(4+Eupper-1/R))^2, from hydrogen form bound.
U=I('-1.17355'); K=(2+iv.sqrt(4+U-1/R))**2
# A uniform bound for all R in [1.35,1.45], from algebraic extremal bounds.
lamlo=I('1.35')/R; lamhi=I('1.45')/R
# For lambda<1: E>=L_ref/lambda, E<=U/lambda+(lambda^-2-lambda^-1) K.
# For lambda>1: E<=U/lambda and T_R <= (2+sqrt(4+U/lambda-1/R'))^2.
# Uniform upper: split two cases; use conservative extrema.
upper1=U+(1/lamlo**2-1/lamlo)*K
upper2=U/lamhi
upper=max(upper1.b,upper2.b)
KR=(2+iv.sqrt(4+I(upper)-1/I('1.45')))**2
lower1=B/lamlo; lower2=B-(lamhi-1)*KR
lower=min(lower1.a,lower2.a)
# Kinetic identity via exact unitary dilation, not finite geometry interpolation.
out=dict(reference_R_bohr=str(R),comparison_base_Eh=str(base),comparison_gap_Eh=str(Delta),layers=len(rows),shift_Eh=str(shift),resolvent_criterion_upper=str(criterion.b),lower_Eh=str(B.a),upper_Eh=str(U),geometry_interval_bohr=['1.35','1.45'],uniform_lower_Eh=str(lower),uniform_upper_Eh=str(upper),reference_kinetic_upper_Eh=str(K.b),interval_K_upper_Eh=str(KR.b))
(D/'v6_spectral.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
