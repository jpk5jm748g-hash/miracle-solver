#!/usr/bin/env python3
"""Exact rational prolate supersolution certificates; outward interval pair bounds.
Design is separate, checked polynomial inequalities on entire compact intervals.
Atomic units, clamped H2, R as exact decimal. No numerical eigenvalue premise."""
from fractions import Fraction as F
from math import comb, factorial
import json
from pathlib import Path
import sympy as sp
from mpmath import iv
D=Path(__file__).resolve().parents[1]/'data';iv.dps=42;I=iv.mpf
z,t,y=sp.symbols('z t y'); rat=lambda v:sp.Rational(str(v))
def bern_max(expr,var,sub=128):
    poly=sp.Poly(expr,var); n=poly.degree(); co=[F(str(poly.nth(i))) for i in range(n+1)]; b=[sum(co[j]*F(comb(k,j),comb(n,j)) for j in range(k+1)) for k in range(n+1)]
    # exact midpoint de Casteljau subdivision, no float decisions
    segments=[b];count=1
    while count<sub:
        out=[]
        for a in segments:
            l=[a[0]];r=[a[-1]]
            while len(a)>1:
                a=[(a[j]+a[j+1])/2 for j in range(len(a)-1)];l.append(a[0]);r.append(a[-1])
            out.extend([l,r[::-1]])
        segments=out;count*=2
    return max(max(a) for a in segments),n

def cert(row):
    R,p=map(rat,[row['R'],row['p']]);l=row['l'];b=R/p-1
    W=sum(rat(c)*(2*t)**k for k,c in enumerate(row['radial']));v=-p+b*t+t*t*W
    num=sp.Poly(sp.expand((1-2*t)*(v*v-t*t*sp.diff(v,t))+2*t*(1-t)*v+2*R*t*(1-t)-p*p*(1-t)**2),t)
    assert num.nth(0)==num.nth(1)==0
    rad=sum(num.nth(k)*t**(k-2) for k in range(2,num.degree()+1)).subs(t,z/2)
    W=sum(rat(c)*y**k for k,c in enumerate(row['angular']))
    ang=(1-y)*((2*l+1)*W+2*y*sp.diff(W,y)+y*W*W)-2*(l+y*W)+p*p*y
    a,n=bern_max(rad,z);c,m=bern_max(ang,y);assert a+c<0,(row,a,c)
    E=F(str(-2*p*p/R**2));return E,dict(R=row['R'],parity=l,energy_exact=str(E),energy_lower_display=float(E),radial_degree=n,angular_degree=m,radial_upper_exact=str(a),angular_upper_exact=str(c),sum_upper=float(a+c),subintervals=128)

def iF(v):return I(v.numerator)/v.denominator

def slater(R,a,sg,L):
    x=a*R;S=iv.exp(-x)*(1+x+x*x/3);J=1/R-iv.exp(-2*x)*(a+1/R);K=a*iv.exp(-x)*(1+x)
    mu=-a*a/2+((a-1)*a-J+sg*(a-2)*K)/(1+sg*S)
    f=(-I('.5')-mu)/(-I('.5')-L);assert mu.b<I('-.5') and f.a>0 and f.b<1
    return S,mu,I(f.a)

def overlap(F0,p):
    if p.a<=0 or (F0+p).a<=1:return I(0)
    q=(iv.sqrt(F0*p)-iv.sqrt((1-F0)*(1-p)))**2
    return I(q.a)

def bound(R,L,O):
    a=I('1.2');b=I('.65');S,mu,f=slater(R,a,1,L);U,nu,g=slater(R,b,-1,O);beta=2*a
    # exact radial density difference of two iid normalized Slater 1s samples, as in V7.
    def G(n,t):return iv.exp(-t)*sum(I(factorial(n))/factorial(j)*t**j for j in range(n+1))
    def tail(t):return (G(4,t)+3*G(3,t)+3*G(2,t))/48
    def shifted(d):
        lo=beta*(d-R);hi=beta*(d+R);c=beta*R;v=beta*d;poly={}
        for i,w in [(4,1),(3,3),(2,3)]:
            for j,k in [(1,1),(0,2*c),(-1,c*c-v*v)]:poly[i+j]=poly.get(i+j,I(0))+w*k
        return tail(hi)+sum(w*(G(i,lo)-G(i,hi)) for i,w in poly.items())/(192*c)
    def single_tail(ex,S,sg,B):
        d=B-R/2;return 2*iv.exp(-2*ex*d)*(1+2*ex*d+2*ex*ex*d*d)/(1+sg*S)
    even=[];odd=[];F0=I((f*f).a);F1=I((f*g).a)
    for j in range(30,1001):
        d=I(j)/20
        if d.a<=R.b:continue
        te=2*(tail(beta*d)+shifted(d))/(1+S)**2
        pe=I((1-te).a)
        q=overlap(F0,pe) if pe.a>0 else I(0)
        te=single_tail(a,S,1,d/2);to=single_tail(b,U,-1,d/2)
        if te.b<1:
            pb=I(((1-te)**2).a);q=I(max(q.a,overlap(F0,pb).a))
        if q.a>0:even.append((1/d,q))
        if te.b<1 and to.b<1:
            po=I(((1-te)*(1-to)).a);qo=overlap(F1,po)
            if qo.a>0:odd.append((1/d,qo))
    # Entire symmetry sector comparison, including all continuum states.
    De=I(min((2*(O-L)).a,(-I('.5')-L).a));Do=I(min((-I('.5')-O).a,(-I('.5')-L).a))
    def resolve(rows,delta):
        def test(s):
            x=delta-s;v=1/x
            for j,(w,q) in enumerate(rows):
                wn=rows[j+1][0] if j+1<len(rows) else I(0);v-=q*(1/(x+wn)-1/(x+w))
            return delta*v
        lo=0;hi=int(float(delta.a)*1e6)-1
        while hi-lo>1:
            m=(lo+hi)//2
            if test(I(m)/10**6).b<1:lo=m
            else:hi=m
        s=I(lo)/10**6;assert test(s).b<1
        return s,test(s),len(rows)
    se,ce,ne=resolve(even,De);so,co,no=resolve(odd,Do)
    E=2*L+1/R+se;Odd=L+O+1/R+so
    return dict(R=str(R),L=str(L),O=str(O),even_trial_mean=str(mu),odd_trial_mean=str(nu),even_overlap_lower=str(f),odd_overlap_lower=str(g),even_complement_gap=str(De),odd_complement_gap=str(Do),even_shift=str(se),odd_shift=str(so),even_layers=ne,odd_layers=no,even_criterion_upper=str(ce.b),odd_criterion_upper=str(co.b),even_lower=str(E.a),odd_lower=str(Odd.a)),E,Odd

def main():
    design=json.loads((D/'v8_prolate_design.json').read_text());records=[];bounds=[];ls=[];os=[]
    for i in range(0,len(design),2):
        L,a=cert(design[i]);O,b=cert(design[i+1]);records.extend([a,b]);R=I(design[i]['R']);row,e,o=bound(R,I(iF(L).a),I(iF(O).a));bounds.append(row);ls.append(I(e.a));os.append(I(o.a));print(json.dumps(row),flush=True)
    # For each sector R^2 E(R) is concave (dilation, infimum of affine forms).
    Rs=[I(design[i]['R']) for i in range(0,len(design),2)]
    def uniform(v):return min((I(min(v[i].a,v[i+1].a))*(1+(Rs[i+1]-Rs[i])**2/(4*Rs[i]**2))).a for i in range(2))
    # Inherited V7 rigorously enclosed 32-Gaussian upper. Odd gap only if positive.
    gap=os[1]-I('-1.17355');even_gap=ls[1];out=dict(prolate=records,pair_bounds=bounds,uniform_even_lower=str(uniform(ls)),uniform_odd_lower=str(uniform(os)),central_odd_gap_lower=str(gap.a),scope='Fixed nuclei exact Coulomb form bounds; exact rational Bernstein polynomial signs; mpmath outward pair-layer estimates; prior V7 Gaussian trial upper.' )
    (D/'v8_spectral.json').write_text(json.dumps(out,indent=2));print('SUMMARY',out['uniform_even_lower'],out['uniform_odd_lower'],out['central_odd_gap_lower'],flush=True)
if __name__=='__main__':main()
