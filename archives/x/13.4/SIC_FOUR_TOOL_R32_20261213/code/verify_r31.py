#!/usr/bin/env python3
"""R31 exact finite tests; full qubit computation is modular specialization only."""
import json, platform, math
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.domains import ZZ, GF
from sympy.polys.matrices import DomainMatrix
ROOT=Path(__file__).resolve().parents[1]
x,y,t,Y=s.symbols('x y t Y')
F=3*((x*x+y*y)**2-4*(x*x+y*y)+1)**2+36*(x*x-y*y)**2
f=F+t*(x**8+y**8)+t*t*(x+2*y)
Gx,Gy=[s.Poly(s.diff(f.subs(t,1),z),x,y) for z in (x,y)]
hx=sum(c*x**a*y**b for (a,b),c in Gx.terms() if a+b==7)
hy=sum(c*x**a*y**b for (a,b),c in Gy.terms() if a+b==7)
res=s.resultant(hx.subs(y,1),hy.subs(y,1),x)
assert res!=0
rec=None
for p in [101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199,211,1009]:
 if int(res)%p==0 or (int(hx.subs({x:1,y:0}))%p==0 and int(hy.subs({x:1,y:0}))%p==0): continue
 G=s.groebner([Gx.as_expr(),Gy.as_expr()],x,y,modulus=p,order='grevlex')
 lm=[g.LM(order=G.order).exponents for g in G.polys]
 maxx=min(a for a,b in lm if b==0);maxy=min(b for a,b in lm if a==0)
 mons=[(a,b) for a in range(maxx) for b in range(maxy) if not any(a>=u and b>=v for u,v in lm)]
 assert len(mons)==49
 M=[[0]*49 for _ in range(49)]
 fre=s.Poly(G.reduce(f.subs(t,1))[1],x,y,modulus=p).as_expr()
 for j,(a,b) in enumerate(mons):
  rem=s.Poly(G.reduce(fre*x**a*y**b)[1],x,y,modulus=p)
  for i,e in enumerate(mons):M[i][j]=int(rem.coeff_monomial(e))%p
 D=DomainMatrix.from_Matrix(s.Matrix(M)).convert_to(GF(p))
 coeff=D.charpoly();poly=s.Poly.from_list([int(c) for c in coeff],Y,modulus=p)
 if poly.gcd(poly.diff()).degree()==0:
  rec={'prime':p,'t':1,'tilt':[1,2],'dimension':49,'homogeneous_resultant_nonzero_mod_p':True,'critical_value_characteristic_coefficients_mod_p':[int(c)%p for c in coeff],'squarefree':True,'leading_monomials':lm};break
assert rec
print('PASS full qubit modular quotient',rec['dimension'],'prime',rec['prime'],flush=True)
# Ordered-field univariate tests. Exact Sturm signs by lowest coefficient of t.
K=s.QQ.frac_field(t)
def sg(a):
 a=K.convert(a)
 if not a:return 0
 return 1 if min(a.numer.terms())[1]*min(a.denom.terms())[1]>0 else -1
def sturm_count(poly,cut):
 seq=[poly,poly.diff()]
 while not seq[-1].is_zero:
  r=-seq[-2].rem(seq[-1]);
  if r.is_zero: break
  seq.append(r)
 lo=[sg(a.LC())*(-1)**a.degree() for a in seq];hi=[sg(a.eval(cut)) for a in seq]
 def V(a):
  a=[v for v in a if v];return sum(i!=j for i,j in zip(a,a[1:]))
 return V(lo)-V(hi)
small=[]
for name,h,expected in [('real zeros',(x*x-1)**2,True),('positive minimum',(x*x-1)**2+1,False),('complex zeros only',(x*x+1)**2,False),('nonreduced zero',x**4,True)]:
 g=h+t*x**4+t*t*x;q=s.Poly(s.diff(g,x),x,domain=K)
 cp=s.Poly(s.resultant(q.as_expr(),Y-g,x),Y,domain=K).monic()
 assert cp.degree()==3 and cp.gcd(cp.diff()).degree()==0 and cp.eval(2*t)!=0
 count=sturm_count(cp,2*t);assert (count>0)==expected,(name,count)
 small.append({'case':name,'degree':3,'real_critical_values_below_2t':count,'decision':count>0,'polynomial':str(cp.as_expr())})
 print('PASS ordered-field',name,count,flush=True)
# Split-order-three permutation reduction and finite orbit tests.
checks=0;dims=[];A=((0,-1),(1,-1))
def mm(A,B,d):return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(2))%d for j in range(2)) for i in range(2))
for d in range(5,501,2):
 if d%3==0:continue
 roots=[a for a in range(d) if (a*a+a+1)%d==0]
 assert bool(roots)==all(p%3==1 for p in s.factorint(d))
 if not roots:continue
 dims.append(d)
 for a in roots:
  b=pow(a,-1,d);c=pow((a-b)%d,-1,d);M=((1,c),(-a,-b*c));diag=((a,0),(0,b))
  assert (M[0][0]*M[1][1]-M[0][1]*M[1][0])%d==1 and mm(A,M,d)==mm(M,diag,d) and math.gcd(a-1,d)==1
  seen={0};orbits=0
  for j in range(1,d):
   if j not in seen:
    orb={j,a*j%d,a*a*j%d};assert len(orb)==3 and not(seen&orb);seen.update(orb);orbits+=1
  assert len(seen)==d and orbits==(d-1)//3;checks+=1
R,u=ring('u',ZZ);poly=u**4+2*u**3+u*u+2*u+1;b=-u**3-2*u*u-u-2
v=[R.one,b,b,u,b,u,u];N=sum(z*z for z in v)
assert poly.evaluate(u,-2)>0 and poly.evaluate(u,-1)<0
for p in range(7):
 for k in range(7):
  assert (8*sum(v[j]*v[(j+p)%7]*v[(j+k)%7]*v[(j+p+k)%7] for j in range(7))-(int(p==0)+int(k==0))*N*N).rem([poly])==0
assert all(v[2*j%7]==v[j] for j in range(7))
print('PASS d=7 maximal sector, split roots',checks,flush=True)
# Existing cyclic d=8 exact vectors, eigenvalue 1 for V=-U_A/tr U_A.
R,q,u=ring('q,u',ZZ);rels=[q**8+1,u**4-4*u*u-1]
def red(a):return R(a).rem(rels)
def cj(a):return red(sum(c*q**((-i)%16)*u**j for (i,j),c in a.terms()))
s2=q**2+q**14;xi=q**9
M=[[red(q**((9*(j*j+2*j*k))%16)) for k in range(8)] for j in range(8)]
tr=red(sum(M[j][j] for j in range(8)));assert red(tr*cj(tr))==8
for h in range(4):
 B=q**(4*h)*u;w=[R.zero,R.zero,q**11*(1+B),q**11+B*q**3,s2*q**5,B*s2*q**13,-1+B*q**4,1+B*q**4];z=[R.zero]*8
 for r in range(2):
  for s0 in range(2):
   for j in range(2):
    a=s0+2*j;k=4*r+2*s0+j;z[a]+=w[k];z[a+4]+=(-1)**r*w[k]
 z=list(map(red,z));zb=list(map(cj,z));N=red(sum(a*b for a,b in zip(z,zb)));assert N==12*(1+u*u)
 for p in range(8):
  for k in range(8):
   assert red(9*sum(z[j]*zb[(j+p)%8]*zb[(j+k)%8]*z[(j+p+k)%8] for j in range(8))-(int(p==0)+int(k==0))*N*N)==0
 for j in range(8):assert red(sum(M[j][k]*z[k] for k in range(8))+tr*z[j])==0
print('PASS d=8 four exact smaller-sector witnesses',flush=True)
def mul(A,B):return [[red(sum(A[i][k]*B[k][j] for k in range(8))) for j in range(8)]for i in range(8)]
M2=mul(M,M);M3=mul(M2,M)
assert all(red(M3[i][j]+(tr**3 if i==j else 0))==0 for i in range(8) for j in range(8))
assert red(8*tr*tr-tr*tr+sum(M2[j][j] for j in range(8))-6*tr*tr)==0
out={'environment':{'python':platform.python_version(),'sympy':s.__version__},'full_qubit_modular_specialization':rec,'ordered_field_sturm':small,'split_moduli':dims,'split_root_checks':checks,'d7':{'quartics':49,'permutation_components':7,'max_sector_dimension':3,'a':2,'conjugating_matrix':[[1,3],[5,2]]},'d8':{'quartics':256,'eigenvector_components':32,'cube_matrix_entries':64,'sector_dimension':2,'max_sector_dimension':3,'count':4},'scope':'Finite regressions. No full-dimensional Q(t) qubit run, no all-d positivity or practical polynomial-time bound. No external solver run.'}
(ROOT/'certificates/r31_exact.json').write_text(json.dumps(out,indent=2)+'\n')
