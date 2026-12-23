"""Rational field-uniformity certificate for the R12 circular-filament design.
R13 adds tight solid-harmonic directional-derivative and Gegenbauer tail bounds.
Nominal and pairwise mirrored dimensional errors are separately certified.
No actual lead, frame or magnetic material field is represented.
"""
from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path
S=10**25
Z=(F(0),F(0)); ONE=(F(1),F(1))
def rnd(a,b):return F(a.numerator*S//a.denominator,S),F(-((-b.numerator*S)//b.denominator),S)
def e(a):return F(a),F(a)
def add(a,b):return rnd(a[0]+b[0],a[1]+b[1])
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 v=[x*y for x in a for y in b];return rnd(min(v),max(v))
def div(a,b):
 assert b[0]>0;return mul(a,(1/b[1],1/b[0]))
def sq(a):
 v=[a[0]**2,a[1]**2];return rnd(0 if a[0]<=0<=a[1] else min(v),max(v))
def sqrt(a):
 assert a[0]>=0
 return F(isqrt((a[0].numerator*S*S)//a[0].denominator),S),F(isqrt((a[1].numerator*S*S)//a[1].denominator)+1,S)
def absmax(a):return max(abs(a[0]),abs(a[1]))
def powers(a,l):
 x=ONE
 for _ in range(l):x=mul(x,a)
 return x
# sum of even terms binom(2j+2,2) t^j, j>=3; exact closed form
# coefficient 2j^2+3j+1, shifted j=3+m: 2m^2+15m+28
# derivative bound for harmonic vector field is <=1 per normalized axial coefficient.
def tail(d,s=F(1,100)):
 t=(s/d)**2
 return t**3*(28/(1-t)+15*t/(1-t)**2+2*t*(1+t)/(1-t)**3)
off=[F(2*j-9,2)*F(65,100000) for j in range(10)]
radii=[F(1,4),F(7,25),F(31,100)]

def axis(r,spacing,eps=F(0),sym=True):
 # independent radial and axial center errors bounded by eps, mirror pairs exactly if sym.
 # symmetry is an explicit geometric acceptance condition, not a result of tolerancing.
 G=Z;num={l:Z for l in range(1,5)};dmin=F(100);rmax=F(0)
 for s in ([1] if sym else [-1,1]):
  for u in off:
   for v in off:
    a=(r+u-eps,r+u+eps); z=(s*spacing/2+v-eps,s*spacing/2+v+eps)
    a2=sq(a);z2=sq(z);d2=add(a2,z2);d=sqrt(d2);dmin=min(dmin,d[0]);w=div(a2,mul(d,d2));G=add(G,w)
    t=div(z,d);t2=sq(t)
    C={1:mul(e(3),t),2:mul(e(F(3,2)),sub(mul(e(5),t2),ONE)),3:mul(e(F(5,2)),mul(t,sub(mul(e(7),t2),e(3)))),4:mul(e(F(15,8)),add(sub(mul(e(21),sq(t2)),mul(e(14),t2)),ONE))}
    for l in num:
     if sym and l%2:continue
     num[l]=add(num[l],div(mul(w,C[l]),powers(d,l)))
 cc={l:div(v,G) for l,v in num.items()};s=F(1,100)
 if sym:
  b=tail(dmin,s)+sum(absmax(cc[l])*s**l for l in (2,4))
 else:
  # all terms l>=5: sum (l+1)(l+2)/2 q^l = q^5(21/(1-q)+6.5 q/(1-q)^2+.5 q(1+q)/(1-q)^3)
  q=s/dmin;b=q**5*(21/(1-q)+F(13,2)*q/(1-q)**2+F(1,2)*q*(1+q)/(1-q)**3)+sum(absmax(cc[l])*s**l for l in num)
 return cc,b,dmin

def tuned(r):
 # C2 of axial field has opposite signs at these spacing endpoints.
 # derivative of per-turn C2 numerator is positive on positive z in this range:
 # d/dz [a^2 (4z^2-a^2)/(a^2+z^2)^(7/2)] = 5 a^2 z (3a^2-4z^2)/(...)^(9/2).
 lo=r-F(1,1000);hi=r+F(1,1000)
 assert 3*(r+off[0])**2>4*(hi/2+off[-1])**2 and lo/2+off[0]>0
 assert axis(r,lo)[0][2][1]<0 and axis(r,hi)[0][2][0]>0
 for _ in range(22):
  m=(lo+hi)/2;c=axis(r,m)[0][2]
  if c[1]<0:lo=m
  elif c[0]>0:hi=m
  else:break
 # rounded design to 1 micrometre, cert not dependent on uniqueness computation precision
 sp=F(round((lo+hi)/2*10**6),10**6)
 return sp,(lo,hi)
def fr(x):return [x.numerator,x.denominator]
def report(name,ss,eps,sym):
 rows=[];bb=[]
 for r,s in zip(radii,ss):
  c,b,d=axis(r,s,eps,sym);bb.append(b);rows.append(dict(radius_m=float(r),spacing_m=float(s),coefficients={str(l):[float(v) for v in q] for l,q in c.items()},relative_upper=float(b),d_min=float(d),upper_exact=fr(b)))
 B=sqrt(e(sum(x*x for x in bb)))[1]*130000
 # separate conservative independent global rigid tilts <=0.1 degree: norm correction <=1/(1-3*0.002), using triangle bound.
 tilt=B/(1-F(6,1000))
 return dict(name=name,mirrored=sym,dimensional_error_um=float(eps*10**6),axes=rows,upper_nT=float(B),upper_exact=fr(B),with_global_tilt_0p1deg_nT=float(tilt))
if __name__=='__main__':
 sol=[tuned(r) for r in radii];ss=[a[0] for a in sol];rows=[report('R12 nominal',radii,F(0),True),report('tuned nominal',ss,F(0),True)]
 for eps in [1,5,10,25,50,100]:rows.append(report(f'tuned mirrored {eps} um',ss,F(eps,10**6),True))
 for eps in [1,5,10,25]:rows.append(report(f'tuned independent {eps} um',ss,F(eps,10**6),False))
 out={'spacing_roots_m':[[float(v) for v in br] for _,br in sol],'tuned_spacing_m':[float(s) for s in ss],'results':rows,'status':'exact rational outward rounded intervals; only circular filament centers, no actual leads or frame; tilt extension assumes all axes centered at common point'}
 Path('r13_field.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k!='results'},indent=2));print(*[(r['name'],r['upper_nT'],r['with_global_tilt_0p1deg_nT']) for r in rows],sep='\n')
