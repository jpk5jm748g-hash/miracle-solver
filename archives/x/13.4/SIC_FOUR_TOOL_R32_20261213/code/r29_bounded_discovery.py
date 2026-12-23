#!/usr/bin/env python3
"""Exact finite coordinate search implementing the R29 perturbation theorem.
Dense reference implementation: grows as 9**(2*d-2); resource cap is intentional.
No floating point. A capped run is NOT a no-SIC decision.
"""
import argparse,itertools,json
import sympy as s
from sympy.polys.matrices import DomainMatrix

def system(d):
 n=2*d-2; x=s.symbols('x:'+str(n),real=True);t=s.Symbol('t',positive=True)
 z=[s.Integer(1)]+[x[2*j]+s.I*x[2*j+1] for j in range(d-1)]
 N=sum(s.expand(v*s.conjugate(v)) for v in z);R=[]
 for p in range(d):
  for k in range(d):
   a=s.expand((d+1)*sum(z[j]*s.conjugate(z[(j+p)%d])*s.conjugate(z[(j+k)%d])*z[(j+p+k)%d] for j in range(d))-(int(p==0)+int(k==0))*N**2)
   R.append(a)
 F=s.Poly(s.expand(sum(v*s.conjugate(v) for v in R)),*x,domain=s.ZZ)
 return x,t,F,R

def solve(d,cap=100):
 n=2*d-2;D=9**n
 if D>cap:raise SystemExit(f'RESOURCE CAP: quotient dimension {D} exceeds {cap}; no existence decision')
 x,t,F,R=system(d);K=s.QQ.frac_field(t);T=s.Symbol('T');gs=[s.diff(F.as_expr(),v)+10*t*v**9 for v in x]
 G=s.groebner(gs,*x,order='grlex',domain=K)
 mons=list(itertools.product(range(9),repeat=n));idx={m:i for i,m in enumerate(mons)}
 assert len(G.polys)==n and set(g.LM(order=G.order).exponents for g in G.polys)=={tuple(9 if i==j else 0 for i in range(n)) for j in range(n)}
 polys=[];roots=[]
 for j,v in enumerate(x):
  data={}
  for k,mo in enumerate(mons):
   a=s.prod(xi**e for xi,e in zip(x,mo))*v
   rem=s.Poly(G.reduce(a)[1],*x,domain=K)
   for exp,c in rem.rep.terms():data.setdefault(idx[exp],{})[k]=c
  # Exact arithmetic over Q(t), no dense symbolic expression determinant.
  M=DomainMatrix(data,(D,D),K)
  coeff=M.charpoly();det=s.Poly.from_list([K.to_sympy(c) for c in coeff],T)
  numerator=s.fraction(s.cancel(det.as_expr()))[0];pt=s.Poly(numerator,t);jmin=min(a[0] for a,_ in pt.terms())
  p=s.Poly(pt.nth(jmin),T,domain=s.QQ).sqf_part().clear_denoms()[1].primitive()[1]
  assert not p.is_zero and p.degree()<=D
  polys.append(p.as_expr());roots.append(p.real_roots(multiple=False,radicals=False))
  print(f'coordinate {j}: degree {p.degree()}, {len(roots[-1])} distinct real roots',flush=True)
 tested=0
 for tup in itertools.product(*roots):
  vv=[a[0] for a in tup];tested+=1
  K0=s.QQ.algebraic_field(*vv) if any(not a.is_Rational for a in vv) else s.QQ
  vals=[K0.from_sympy(a) for a in vv];res=K0.zero
  for mo,c in F.terms():
   a=K0.convert(c)
   for b,e in zip(vals,mo):a*=b**e
   res+=a
  if res==K0.zero:
   return {'dimension':d,'status':'EXACT WITNESS','quotient_dimension':D,'coordinate_eliminants':[str(p) for p in polys],'coordinates':[str(a) for a in vv],'candidates_checked':tested}
 return {'dimension':d,'status':'NO SIC','quotient_dimension':D,'coordinate_eliminants':[str(p) for p in polys],'candidates_checked':tested}
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('d',type=int,nargs='?',default=2);a.add_argument('--cap',type=int,default=100);arg=a.parse_args();assert arg.d>=2;print(json.dumps(solve(arg.d,arg.cap),indent=2))
