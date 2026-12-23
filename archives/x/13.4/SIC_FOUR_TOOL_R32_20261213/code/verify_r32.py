#!/usr/bin/env python3
"""R32: exact rational critical-value certificate and two-copy Zauner rank tests.
No floating-point sign or rank decision. No external solver run.
"""
import json, math, platform, time
from pathlib import Path
from sympy import symbols, Rational, Poly, QQ, ZZ, groebner, cyclotomic_poly, Matrix, sign
import sympy as s
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
ROOT=Path(__file__).resolve().parents[1]
x,y,Y=symbols('x y Y'); t=Rational(1,100); b=(1,2)
F=3*((x*x+y*y)**2-4*(x*x+y*y)+1)**2+36*(x*x-y*y)**2
f=F+t*(x**8+y**8)+t*t*(x+2*y)
# Positive stationary values of the normalized qubit polynomial are exactly 3/4 and 3.
# This follows from the Bloch-sphere support-size calculation in the manuscript.
beta=Rational(3,4); n=2; C=6*n*n+3*n+1
assert t<min(Rational(1,2*n+1),beta/C)
start=time.monotonic();G=groebner([s.diff(f,z) for z in (x,y)],x,y,domain=QQ,order='grevlex')
lm=[g.LM(order=G.order).exponents for g in G.polys]; mx=min(a for a,c in lm if c==0);my=min(c for a,c in lm if a==0)
mons=[(a,c) for a in range(mx) for c in range(my) if not any(a>=u and c>=v for u,v in lm)]
assert len(mons)==49
M=[[0]*len(mons) for _ in mons];fre=G.reduce(f)[1]
for j,(a,c) in enumerate(mons):
 rem=Poly(G.reduce(fre*x**a*y**c)[1],x,y,domain=QQ)
 for i,e in enumerate(mons):M[i][j]=rem.coeff_monomial(e)
D=DomainMatrix.from_Matrix(Matrix(M)).convert_to(QQ)
scale,Di=D.clear_denoms(convert=True);scale=int(scale.element) if hasattr(scale,'element') else int(scale)
cp=Di.charpoly();poly=Poly.from_list(cp,Y,domain=ZZ)
assert poly.degree()==49 and poly.gcd(poly.diff()).degree()==0
lo,hi=Rational(1,100000),Rational(1,20000)
assert hi<(n+1)*t
sg=[int(sign(poly.eval(scale*a))) for a in (lo,hi)]
assert sg==[-1,1]
# Nonzero sign change gives a real critical value in (lo,hi); squarefreeness implies a real point.
qubit={'t':str(t),'b':list(b),'normalized_positive_critical_gap':str(beta),'budget':str((n+1)*t),'quotient_dimension':len(mons),'basis_exponents':mons,'leading_monomials':lm,'integer_matrix_scale':str(scale),'integer_characteristic_coefficients':[str(c) for c in cp],'max_coefficient_bits':max(abs(int(c)).bit_length() for c in cp),'squarefree_over_Q':True,'real_root_bracket':[str(lo),str(hi)],'exact_endpoint_signs':sg,'runtime_seconds':time.monotonic()-start}
print('PASS full rational qubit critical algebra: 49, signs',sg,flush=True)
# Exact cyclotomic dimension counts, no floating point.
def setup(d):
 m=math.lcm(d,3);R,w=ring('w',QQ);f=R.from_expr(cyclotomic_poly(m,s.Symbol('w')))
 def red(p):return R(p).rem([f])
 def root(k):return red(w**(k%m))
 def cj(p):return red(sum(c*w**((-i)%m) for (i,),c in red(p).terms()))
 return m,R,w,red,root,cj
records=[];gauss_checks=0;phase_checks=0
for d in range(3,102,2):
 m,R,w,red,root,cj=setup(d);q=m//d;zeta=m//3
 def gauss(a):return red(sum(root(q*a*j*j) for j in range(d)))
 def counts(a):
  global gauss_checks
  g=gauss(a);assert red(g*cj(g))==d and red(g**4)==d*d
  jnum=red(g*gauss(-a));assert jnum==d
  trnum=red(g*gauss(3*a));assert red(trnum*cj(trnum))==d*d*math.gcd(3,d)
  arr=[]
  for k in range(3):
   p=red(d*d+root(-k*zeta)*trnum+root(-2*k*zeta)*cj(trnum));v=p.get((0,),QQ.zero)
   assert p==v and (v/(3*d)).denominator==1;arr.append(int(v/(3*d)))
  assert sum(arr)==d
  assert arr[0]%2==1 and arr[1]%2==arr[2]%2==0
  gauss_checks+=1;return arr,g
 A,g=counts(1);B,h=counts((d+1)//2);assert red(g*g-h*h)==0
 even=[(a+int(k==0))//2 for k,a in enumerate(A)];mrel=(d+1)//2;assert sum(even)==mrel
 cap=[sum(min(even[k],A[(2*l-k)%3]) for k in range(3)) for l in range(3)]
 if d>=5:assert all(c==mrel for c in cap)
 # Exact phase identity for coordinate transform of U tensor U.
 if d<=15:
  aa=(d+1)//2
  for c in range(d):
   for r in range(d):
    i,j=(c+r)%d,(c-r)%d
    for cp0 in range(d):
     for rp in range(d):
      ip,jp=(cp0+rp)%d,(cp0-rp)%d
      assert (aa*(i*i+j*j+2*i*ip+2*j*jp)-(c*c+r*r+2*c*cp0+2*r*rp))%d==0
      phase_checks+=1
 records.append({'d':d,'center_multiplicities':A,'original_multiplicities':B,'even_relative_multiplicities':even,'relaxation_ranks':cap})
print('PASS exact odd-dimensional Gauss traces',gauss_checks,'coordinate phase checks',phase_checks,flush=True)
# Explicit relaxed vectors via exact algebraic projector columns and denominator-free Gram-Schmidt.
# Output for d=5,7,9,11: arrays in Q(w), plus exact squared norms.  Each
# pair is normalized by its positive norm and the sum by sqrt(mrel).
explicit=[]
for d in [5,7,9,11]:
 m,R,w,red,root,cj=setup(d);q=m//d;zeta=m//3
 g=red(sum(root(q*j*j) for j in range(d)))
 V=[[red(g*root(q*(j*j+2*j*k))/d) for k in range(d)] for j in range(d)]
 def mm(A,B):return [[red(sum(A[i][k]*B[k][j] for k in range(d))) for j in range(d)] for i in range(d)]
 def mv(A,v):return [red(sum(A[i][j]*v[j] for j in range(d))) for i in range(d)]
 def inner(v,u):return red(sum(cj(a)*b for a,b in zip(v,u)))
 V2=mm(V,V);V3=mm(V,V2);assert all(V3[i][j]==int(i==j) for i in range(d) for j in range(d))
 def basis(k,even):
  P=[[red((int(i==j)+root(-k*zeta)*V[i][j]+root(-2*k*zeta)*V2[i][j])/3) for j in range(d)] for i in range(d)]
  out=[]
  for j in range((d+1)//2 if even else d):
   v=[red(P[i][j]+(P[i][(-j)%d] if even and j else 0)) for i in range(d)]
   for u in out:
    nu=inner(u,u);h=inner(u,v);v=[red(nu*a-h*b) for a,b in zip(v,u)]
   if not any(v):continue
   assert all(inner(u,v)==0 for u in out)
   assert all(red(a-root(k*zeta)*b)==0 for a,b in zip(mv(V,v),v))
   if even:assert all(v[j]==v[(-j)%d] for j in range(d))
   assert inner(v,v)!=0
   out.append(v)
  return out
 cb=[basis(k,False) for k in range(3)];rb=[basis(k,True) for k in range(3)]
 rec=next(r for r in records if r['d']==d)
 assert list(map(len,cb))==rec['center_multiplicities'] and list(map(len,rb))==rec['even_relative_multiplicities']
 def dump(v):return {'coordinates':[str(x.as_expr()) for x in v],'squared_norm':str(inner(v,v).as_expr())}
 explicit.append({'d':d,'root_order':m,'center_bases':[[dump(v) for v in group] for group in cb],'even_relative_bases':[[dump(v) for v in group] for group in rb],'construction':'For lambda=zeta3^l, pair relative group k, vector i, with center group (2*l-k)%3, vector i. Normalize each vector, sum tensor pairs and divide by sqrt((d+1)/2). This is NOT a single-copy SIC certificate.'})
 print('PASS exact relaxed-sector eigenbases d=',d,flush=True)
result={'environment':{'python':platform.python_version(),'sympy':s.__version__},'qubit':qubit,'gauss_trace_checks':gauss_checks,'phase_checks':phase_checks,'odd_sector_records':records,'explicit_relaxation_bases':explicit,'scope':'Exact rational d=2 decision using independently derived qubit positive-critical gap. Two-copy relaxed feasibility is not tensor-square feasibility. No new universal SIC, maximal-sector, complexity or external-solver claim.'}
(ROOT/'certificates/r32_exact.json').write_text(json.dumps(result,indent=2)+'\n')
print('PASS R32',flush=True)
