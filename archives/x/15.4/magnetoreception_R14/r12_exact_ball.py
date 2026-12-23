"""Rational certificate for finite circular filament winding geometry.
All interval endpoints are Fractions. Cauchy tail analytic; no float rounding in bound.
"""
from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path

def sqrt_interval(x,grid=10**22):
 n=isqrt((x.numerator*grid**2)//x.denominator)
 return F(n,grid),F(n+1,grid)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):
 q=[x*y for x in a for y in b];return min(q),max(q)
def div(a,b):
 assert b[0]>0
 return mul(a,(1/b[1],1/b[0]))
def exact(x):return (x,x)
def calc():
 radii=[F(1,4),F(7,25),F(31,100)];off=[F(2*j-9,2)*F(65,100000) for j in range(10)];sample=F(1,100);cr=F(3,20);t=(sample/cr)**2;tail=12*t**3*(5/(1-t)+t/(1-t)**2)
 rows=[];bounds=[]
 for r in radii:
  G=(F(0),F(0));num={2:(F(0),F(0)),4:(F(0),F(0))}
  for a in [r+u for u in off]:
   for z in [s*r/2+v for s in [-1,1] for v in off]:
    d2=a*a+z*z;dl,du=sqrt_interval(d2);assert dl>F(275,1000);assert (dl/(dl-cr))**3<12
    w=div(exact(a*a/d2),(dl,du));G=add(G,w);u=z*z/d2
    C={2:F(3,2)*(5*u-1),4:F(15,8)*(21*u*u-14*u+1)}
    for l in (2,4):num[l]=add(num[l],mul(w,exact(C[l]/d2**(l//2))))
  cc={l:div(num[l],G) for l in (2,4)};b=tail+sum(max(map(abs,cc[l]))*sample**l*F(l+4,2) for l in (2,4));bounds.append(b);rows.append({'radius_m':float(r),'coefficients':{str(l):[float(v) for v in cc[l]] for l in (2,4)},'relative_upper':float(b)})
 _,B=sqrt_interval(sum(x*x for x in bounds));nt=B*130000;assert nt<F(3123,1000)
 # Independent exact overall bound using rounded rational per-axis magnitudes.
 assert all(x<q for x,q in zip(bounds,[F(17349,10**9),F(12956,10**9),F(10394,10**9)]))
 # R7 exact certified lower magnitude for contrast; conservative rounded Lipschitz 0.252/uT.
 prior=json.load(open('r7_dual.json'));c=F(*prior['contrast_center_exact']);rad=F(*prior['contrast_radius_exact']);delta=-c-rad;L=F(252,1000);e=F(8,1000);lower=delta-2*L*e;assert lower>0
 out={'axes':rows,'relative_upper':float(B),'nT_at_130uT_upper':float(nt),'nT_upper_rounded':3.123,'exact_upper_fraction':[nt.numerator,nt.denominator],'R7_contrast_lower_magnitude':float(delta),'conservative_L_per_uT':float(L),'per_state_total_error_budget_nT':8,'guaranteed_proxy_contrast_lower':float(lower),'status':'rational arithmetic certificate for ideal finite-pack circular filaments and reduced spin proxy; hardware must meet 8 nT total field error'}
 Path('r12_exact_ball.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':calc()
