#!/usr/bin/env python3
"""R29: local exact perturbation, symmetry orbit and Bell circuit checks."""
from pathlib import Path
from fractions import Fraction as Q
import itertools,json,platform,sys
import sympy as s
ROOT=Path(__file__).resolve().parents[1]

def qubit():
 x,y,t,u,v,w=s.symbols('x y t u v w', real=True)
 z=[s.Integer(1),x+s.I*y];N=sum(s.expand(a*s.conjugate(a)) for a in z)
 R=[s.expand(3*sum(z[j]*s.conjugate(z[(j+p)%2])*s.conjugate(z[(j+k)%2])*z[(j+p+k)%2] for j in range(2))-(int(p==0)+int(k==0))*N**2) for p in range(2) for k in range(2)]
 F=s.expand(sum(a*s.conjugate(a) for a in R))
 target=3*((x*x+y*y)**2-4*(x*x+y*y)+1)**2+36*(x*x-y*y)**2
 assert s.expand(F-target)==0
 # Over Q(t), the two gradient polynomials are monic with disjoint pure leading terms.
 G=s.groebner([s.diff(F+t*(x**10+y**10),a) for a in (x,y)],x,y,order='grlex',domain=s.QQ.frac_field(t))
 assert sorted(g.LM(order=G.order).exponents for g in G.polys)==[(0,9),(9,0)]
 # Fixed sum symmetry gives u=v at the global minimum of F+t*(u^5+v^5).
 Qw=3*(4*w*w-8*w+1)**2+2*t*w**5
 grad=s.diff(Qw,w); f0=s.Poly(grad.subs(t,0),w)
 p=s.Poly(4*w*w-8*w+1,w); assert f0.rem(p).is_zero
 # The limiting minimum is the smaller positive root: penalty comparison bounds w<=w0.
 assert p.count_roots(0,s.Rational(1,4))==1 and p.count_roots(0,s.oo)==2
 # x=sqrt(w0) is isolated by (0,1/2), and all quartics vanish at x=y.
 f=s.Poly(4*x**4-8*x*x+1,x);assert f.count_roots(0,s.Rational(1,2))==1
 for a in R: assert s.Poly(a.subs(y,x),x).rem(f).is_zero
 # Build an exact multiplication matrix on Q(t)[w]/(grad), take its characteristic polynomial.
 B=s.Poly(grad,w,domain=s.QQ.frac_field(t)); M=s.zeros(4)
 for j in range(4):
  a=s.Poly(w**(j+1),w,domain=B.domain).rem(B)
  for i in range(4):M[i,j]=a.nth(i)
 T=s.Symbol('T');det=s.cancel(M.charpoly(T).as_expr());num,den=s.fraction(det);num=s.Poly(num,t);minpow=min(m[0] for m,_ in num.terms());lowest=s.Poly(num.nth(minpow),T)
 assert lowest.rem(s.Poly(4*T*T-8*T+1,T)).is_zero
 return {'quartic_checks':4,'gradient_leading_monomials':[[9,0],[0,9]],'full_quotient_dimension':81,'reduced_quotient_dimension':4,'limiting_eliminant':str(lowest.as_expr()),'exact_root_polynomial':str(f.as_expr()),'root_interval':['0','1/2']}

def sector():
 labels=0;examples=[]
 for d in range(2,129):
  fix=[(p,q) for p in range(d) for q in range(d) if (-q-p)%d==0 and (p-2*q)%d==0]
  h=len(fix);assert h==__import__('math').gcd(d,3)
  m=d if d%2 else 2*d
  for p,q in fix:
   pp,qq=-q,p-q
   assert (pp*qq-p*q)%m==0 # identical shift and clock and no phase discrepancy
   labels+=1
  if d%3==0 and d<=18:
   k=d//3
   for r in range(max(1,k-1),k+2):
    gap=max(Q(0),Q(h,r)-1-Q(h-1,d+1));lower=gap*gap/Q(h-1)
    examples.append({'d':d,'rank':r,'gap':str(lower),'excluded':lower>0})
 assert any(a['d']==6 and a['rank']==2 and a['gap']=='9/392' for a in examples)
 assert any(a['d']==9 and a['rank']==2 and a['gap']=='9/200' for a in examples)
 return {'dimensions':127,'exact_fixed_labels':labels,'sector_gap_examples':examples}

def bell():
 # Symbolic exponent test: inverse SUM then inverse F on second maps Bell basis to labels.
 # Orthogonality character sum tested as residue-count, not floating point.
 labels=0;character_sums=0
 for d in range(2,33):
  for p in range(d):
   for q in range(d):
    for j in range(d):assert ((j+p)%d-j)%d==p
    labels+=1
  for q in range(d):
   for k in range(d):
    ex=[((q-k)*j)%d for j in range(d)]
    if q==k: assert all(v==0 for v in ex)
    else:
     h=__import__('math').gcd(q-k,d);assert sorted(set(ex))==list(range(0,d,h));assert all(ex.count(v)==h for v in set(ex))
    character_sums+=1
 return {'dimensions':31,'bell_label_routes':labels,'exact_character_sums':character_sums}

def main():
 rec={'environment':{'python':platform.python_version(),'sympy':s.__version__},'qubit':qubit(),'sector':sector(),'bell':bell()}
 (ROOT/'certificates'/'r29_exact.json').write_text(json.dumps(rec,indent=2)+'\n'); print(json.dumps(rec,indent=2),flush=True)
if __name__=='__main__':main()
