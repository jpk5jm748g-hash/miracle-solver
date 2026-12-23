#!/usr/bin/env python3
"""Interval relative-distance lower comparison and dilation trial upper over R interval.
Uses inherited V5 one-electron bounds and V3 exact-decimal Rayleigh trial.
"""
from mpmath import iv
from pathlib import Path
from math import factorial,comb
import json,csv
iv.dps=45;I=iv.mpf;D=Path(__file__).resolve().parents[1]/'data'
a=I('1.2');beta=2*a
# Radial density of difference of independent 1s Slater samples:
# in t=beta*r: e^-t(t^4+3t^3+3t^2)/48.
def gamma_tail(n,t):return iv.exp(-t)*sum(I(factorial(n))/factorial(j)*t**j for j in range(n+1))
def tail(t):return (gamma_tail(4,t)+3*gamma_tail(3,t)+3*gamma_tail(2,t))/48
# shifted distance tail for d>=R: integrate angular fraction between d-R and d+R.
def shifted_tail(d,R):
    lo=beta*(d-R);hi=beta*(d+R);c=beta*R;v=beta*d
    # fraction = (t^2+2ct+c^2-v^2)/(4ct)
    poly={}
    for i,z in [(4,1),(3,3),(2,3)]:
        for j,w in [(1,1),(0,2*c),(-1,c*c-v*v)]:poly[i+j]=poly.get(i+j,I(0))+z*w
    return tail(hi)+sum(w*(gamma_tail(i,lo)-gamma_tail(i,hi)) for i,w in poly.items())/(192*c)
def cert(R,L,O,f):
    R,L,O,f=map(I,(R,L,O,f));S=iv.exp(-a*R)*(1+a*R+(a*R)**2/3);Delta=O-L;B=2*L+1/R;rows=[];F=f*f
    for j in range(30,601):
        d=I(j)/20
        if d.a<=R.b:continue
        # Density upper chi^2 <= (chi_A^2+chi_B^2)/(1+S). Four products.
        t=2*(tail(beta*d)+shifted_tail(d,R))/(1+S)**2
        p=I(1)-t
        if p.a<=0 or (F+p).a<=1:continue
        p=I(p.a);q=(iv.sqrt(F*p)-iv.sqrt((1-F)*(1-p)))**2
        # use both inherited ball-tail and new relative-distance information
        z=d/2-R/2;tb=2*iv.exp(-2*a*z)*(1+2*a*z+2*a*a*z*z)/(1+S)
        if tb.b<1:
            pb=(1-tb)**2
            if (F+pb).a>1:
                qb=(iv.sqrt(F*pb)-iv.sqrt((1-F)*(1-pb)))**2
                q=max(q.a,qb.a)
        rows.append((1/d,I(I(q).a)))
    def test(d):
        z=Delta-d;out=1/z
        for j,(v,q) in enumerate(rows):
            vn=rows[j+1][0] if j+1<len(rows) else I(0);out-=q*(1/(z+vn)-1/(z+v))
        return Delta*out
    lo=0;hi=int(float(Delta.a)*1e6)-1
    while hi-lo>1:
        m=(lo+hi)//2
        if test(I(m)/10**6).b<1:lo=m
        else:hi=m
    d=I(lo)/10**6;res=test(d);assert res.b<1
    return dict(R=str(R),layers=len(rows),shift=str(d),criterion_upper=str(res.b),lower=str((B+d).a)),(B+d).a
# Outward-rounded inherited constants; note -1.293675 etc round downward.
params=[('1.35','-1.332366','-.941023','.919463'),('1.4011','-1.31211','-.95786','.92283'),('1.45','-1.293675','-.973371','.925484')]
rs=[];ls=[]
for p in params:
    o,l=cert(*p);rs.append(o);ls.append(I(l));print(o,flush=True)
# E scaled by R^2 is concave. Piecewise chord lower; variance of endpoints bounded by width^2/4.
low=[]
for j in (0,1):
    a0=I(params[j][0]);b0=I(params[j+1][0]);m=min(ls[j].a,ls[j+1].a);low.append((I(m)*(1+(b0-a0)**2/(4*a0*a0))).a)
# Evaluate exact inherited trial kinetic expectation independently (analytic Gaussian integrals).
from interval_ritz import prep,inv2,matadd,mv,dot
co=list(map(I,json.loads((D/'interval_ritz_results.json').read_text())['trial_coefficients_decimal']))
ps=[prep(row) for row in list(csv.reader((D/'ecg_basis.csv').open()))[1:33]]
def sk(A,b,C,d):
    Ai,ad=inv2(A);Ci,cd=inv2(C);Bi,bd=inv2(matadd(A,C));v=[x+y for x,y in zip(b,d)];m=mv(Bi,v)
    S=iv.sqrt(iv.sqrt((4*ad*4*cd)**3))/iv.sqrt(bd**3)*iv.exp(dot(v,m)-dot(b,mv(Ai,b))-dot(d,mv(Ci,d)))
    tr=sum(A[i][j]*C[j][k]*Bi[k][i] for i in range(2) for j in range(2) for k in range(2));K=3*tr+2*dot([x-y for x,y in zip(mv(A,m),b)],[x-y for x,y in zip(mv(C,m),d)])
    return S,S*K
num=I(0);den=I(0)
for i,(A,b) in enumerate(ps):
    for j in range(i+1):
        C,d=ps[j];s=I(0);k=I(0)
        for swap in (False,True):
            cc=[v[::-1] for v in C[::-1]] if swap else C;dd=d[::-1] if swap else d
            for sg in (1,-1):
                x,y=sk(A,b,cc,[sg*v for v in dd]);s+=x/4;k+=y/4
        w=co[i]*co[j]*(1 if i==j else 2);num+=w*k;den+=w*s
assert den.a>0;K=num/den;U=I('-1.17355');Rstar=I('1.4011');ups=[]
for R in (I('1.35'),I('1.45')):
    l=R/Rstar;ups.append((U/l+(1/l**2-1/l)*K).b)
# For x=1/l, the trial energy polynomial K*x^2+(E-K)*x is convex; max at endpoints.
upper=max(ups); lower=min(low)
out=dict(points=rs,trial_kinetic=str(K),uniform_lower=str(lower),uniform_upper=str(upper),mass_polarization_trial_upper_Eh=str((K/I('1836.15267343')).b))
(D/'v7_spectral.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2),flush=True)
