import sympy as s,time, math
from math import comb
b=s.symbols('b',real=True);x=s.symbols('x');I=s.eye(2);start=time.time()
def lap(A,B):
 D=s.kronecker_product(A,I)-s.kronecker_product(I,B);M=s.eye(4)+s.I*D
 N=s.expand(M[1:,1:].det());d=s.expand(M.det());return s.cancel(s.re(N*s.conjugate(d))/s.expand(d*s.conjugate(d)))
def reflect(p):return s.Poly.from_dict({(e[0],):(-1)**e[0]*c for e,c in p.terms()},b,domain=s.ZZ)
def even(p):
 assert all(e[0]%2==0 for e,c in p.terms());return s.Poly.from_dict({(e[0]//2,):c for e,c in p.terms()},x,domain=s.ZZ)
p=s.Poly(0,x,domain=s.ZZ);q=s.Poly(1,x,domain=s.ZZ)
for j2 in range(1,10,2):
 j=s.Rational(j2,2);idx=(9-j2)//2;mult=comb(9,idx)-(comb(9,idx-1) if idx else 0)
 for m2 in range(1,j2+1,2):
  m=s.Rational(m2,2);A=s.Matrix([[m/2,(j*(j+1)-m*(m+1))/4],[1,-(m+1)/2-b]]);B=s.Matrix([[-m/2,(j*(j+1)-m*(m-1))/4],[1,(m-1)/2+b]])
  for f,w in [(lap(A,A),mult),(lap(B,B),mult),(lap(A,B),2*mult)]:
   a,d=map(lambda t:s.Poly(t,b,domain=s.ZZ),s.fraction(f));a2=reflect(a);d2=reflect(d);u=even(a*d2+a2*d)*w;v=even(d*d2)*2048
   p,q=p*v+u*q,q*v
 print('j',j2,'degrees',p.degree(),q.degree(),'secs',time.time()-start,flush=True)
print('Y0',s.Rational(p.eval(0),q.eval(0)), 'Y.6',float(p.eval(s.Rational(9,25))/q.eval(s.Rational(9,25))),flush=True)
r=p.diff()*q-p*q.diff();print('derdegree',r.degree(),'signs',s.sign(r.eval(0)),s.sign(r.eval(s.Rational(9,25))),flush=True)
# Bernstein transform on [0,U] using integer scaling for speed. b_i = sum a_j U^j C(i,j)/C(n,j)
# Multiply by common positive integer n! * 25^n for all, use ratio C(i,j)*j!*(n-j)! / n!.
def bern(P,U_num=9,U_den=25):
 n=P.degree();f=[int(P.nth(j))*U_num**j*U_den**(n-j)*math.factorial(j)*math.factorial(n-j) for j in range(n+1)]
 return [sum(f[j]*comb(i,j) for j in range(i+1)) for i in range(n+1)]
for name,P in [('den',q),('derivative',r)]:
 bs=bern(P);print(name,len(bs),sum(v<0 for v in bs),sum(v==0 for v in bs),sum(v>0 for v in bs),time.time()-start,flush=True)

# Exact certificate, with independent pre-existing numerical spin-spectrum samples.
from pathlib import Path
import json
root=Path(__file__).resolve().parents[1]
bsq=bern(q);bsr=bern(r)
assert all(v>0 for v in bsq) and all(v<0 for v in bsr)
assert s.Rational(p.eval(0),q.eval(0))==s.Rational(17623,28288)
record=json.loads((root/'results/digital_twin_v13.json').read_text())
A=0.002272
err=[]
for Iamperes,B,Ynum,*_ in record['spin_scan']:
 xval=s.Rational(str(B))/s.Rational('0.002272'); xval=xval*xval
 assert xval<=s.Rational(9,25)
 err.append(abs(float(p.eval(xval)/q.eval(xval))-Ynum))
assert max(err)<1e-12
out={'scope':'One-sided nine-equivalent-proton equal-rate static field model; k/|A|=1 only.', 'interval_b':['-3/5','3/5'],'degrees':[p.degree(),q.degree(),r.degree()], 'exact_maximum':'17623/28288','numerical_maximum':float(s.Rational(17623,28288)), 'denominator_Bernstein_positive':len(bsq),'derivative_Bernstein_negative':len(bsr), 'scaled_denominator_Bernstein_min':str(min(bsq)),'scaled_derivative_Bernstein_max':str(max(bsr)), 'independent_V13_spectral_sample_count':len(err),'max_abs_difference':max(err),'sympy_version':s.__version__,'polynomial_coefficients_ascending':{'P':[str(p.nth(i)) for i in range(p.degree()+1)],'Q':[str(q.nth(i)) for i in range(q.degree()+1)]},'Bernstein_common_scale':'n! * 25^n, with x in [0,9/25]'}
(root/'results/static_spin_exact_v14.json').write_text(json.dumps(out,indent=2)+'\n')
print('independent V13 spectrum samples',len(err),'max abs difference',max(err))
