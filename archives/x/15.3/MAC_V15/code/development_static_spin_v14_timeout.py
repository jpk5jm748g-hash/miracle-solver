import sympy as s,time
b=s.symbols('b',real=True)
j=s.Rational(1,2);m=-j
A=s.Matrix([[m/2,(j*(j+1)-m*(m+1))/4],[1,-(m+1)/2-b]])
B=s.Matrix([[-m/2,(j*(j+1)-m*(m-1))/4],[1,(m-1)/2+b]])
I=s.eye(2)
def lap(A,B):
    D=s.kronecker_product(A,I)-s.kronecker_product(I,B)
    M=s.eye(4)+s.I*D
    N=s.expand(M[1:,1:].det()); d=s.expand(M.det());
    return s.cancel(s.re(N*s.conjugate(d))/s.expand(d*s.conjugate(d)))
start=time.time();print(A,B,lap(A,A),lap(B,B),lap(A,B),time.time()-start)
from math import comb
terms=[]
for j2 in range(1,10,2):
 j=s.Rational(j2,2); idx=(9-j2)//2; mult=comb(9,idx)-(comb(9,idx-1) if idx else 0)
 for m2 in range(-j2,j2+1,2):
  m=s.Rational(m2,2)
  A=s.Matrix([[m/2,(j*(j+1)-m*(m+1))/4],[1,-(m+1)/2-b]])
  B=s.Matrix([[-m/2,(j*(j+1)-m*(m-1))/4],[1,(m-1)/2+b]])
  terms.append(mult*s.Rational(1,2048)*(lap(A,A)+lap(B,B)+2*lap(A,B)))
print('terms',len(terms),time.time()-start,flush=True)
Y=s.cancel(sum(terms));num,den=map(lambda t:s.Poly(t,b),s.fraction(Y));print('degrees',num.degree(),den.degree(),'Y0',Y.subs(b,0),'Y.6',Y.subs(b,s.Rational(3,5)).evalf(),time.time()-start,flush=True)
assert all(e[0]%2==0 for p in [num,den] for e,c in p.terms())
x=s.symbols('x');p,q=[s.Poly.from_dict({(e[0]//2,):c for e,c in p.terms()},x) for p in [num,den]]
# denominator positive by all coeff? or Bernstein
r=p.diff()*q-p*q.diff()
print('rdegree',r.degree(),'r sign at zero',s.sign(r.eval(0)), 'at 9/25',s.sign(r.eval(s.Rational(9,25))),flush=True)
from math import comb
def bern(poly,U):
 n=poly.degree();a=[poly.nth(i)*U**i for i in range(n+1)];return [sum(a[j]*s.Rational(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
for name,P in [('den',q),('derivative',r)]:
 bs=bern(P,s.Rational(9,25)); print(name, len(bs),{sign:sum(s.sign(v)==sign for v in bs) for sign in [-1,0,1]},time.time()-start,flush=True)
