"""Exact paired-Wiener transient certification. No external solver."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt, factorial
import json, time
import sympy as s
root=Path(__file__).resolve().parent
p=F(3141592653589793,10**15); dp=F(1,10**15); alpha=F(17,100); aold=F(18,100)
def ab(q,n):
    a=sum((-1)**j*F(1,(2*j+1)*q**(2*j+1)) for j in range(n)); b=a+(-1)**n*F(1,(2*n+1)*q**(2*n+1));return min(a,b),max(a,b)
a,b=ab(5,25);c,d=ab(239,8);assert p<16*a-4*d<16*b-4*c<p+dp
# Recheck the old shifted metric (including rational block) with exact Sylvester minors.
I=s.eye(6); R=s.Rational
p0=R(p.numerator,p.denominator)
def pd(M):return M==M.T and all(M[:i,:i].det()>0 for i in range(1,7))
old=json.loads((root/'results/v9_verification.json').read_text())
for rec in old['low_mode_certificate']:
    j=rec['j']; k=p0*j/8; cv=15*p0*k/16; de=k*k/10
    re=s.Matrix([[-de,k*k/2,R(1,2)],[-k*k/2-R(14,5),-de,-R(9,20)],[-R(14,5),0,-R(12,5)]]); im=s.diag(-cv,-cv,0)
    A=re.row_join(-im).col_join(im.row_join(re))+R(9,50)*I
    P=s.Matrix(rec['P_integer_numerators_1e9'])/10**9
    assert pd(P-R(26,25)*I) and pd(46*I-P) and pd(-A.T*P-P*A-R(1,1000)*I)
assert 2*46*120*dp<F(1,1000) and F(46,1)/F(26,25)<F(67,10)**2
# Direct physical paired variables (u_j, conjugate(u_-j), 2w_j).
Q=10**48; dt=F(1,50); terms=48; steps=4000
# All fixed-point products use a downward rounding <1/Q per entry.
def imul(A,B,div=1):
    Bt=list(zip(*B)); den=Q*div
    return [[sum(a*b for a,b in zip(row,col))//den for col in Bt] for row in A]
def inf(A):return max(sum(abs(z) for z in row) for row in A)
def make(j):
    k=p*j/8; cv=15*p*k/16; de=k*k/10; w=k*k/2+F(7,5)
    re=[[alpha-de,0,F(1,4)],[0,alpha-de,F(1,4)],[-F(14,5),-F(14,5),alpha-F(12,5)]]
    im=[[-cv-w,-F(7,5),-F(9,40)],[F(7,5),-cv+w,F(9,40)],[0,0,0]]
    return [[dt*x for x in re[i]+[-v for v in im[i]]] for i in range(3)]+[[dt*x for x in im[i]+re[i]] for i in range(3)]
# The step matrix Taylor polynomial uses rounded dt*B. For ||dt B||inf<=2,
# Taylor term error recursion e_i <= (2+6/Q)e_(i-1)/i + (6/Q)2^(i-1)/i! +6/Q.
# Bound the exact integer recurrence by rational numbers.
err=F(0); accum=F(0)
for i in range(1,terms+1):
    err=(2+F(6,Q))*err/i+F(6,Q)*F(2**(i-1),factorial(i))+F(6,Q);accum+=err
rem=F(2**(terms+1),factorial(terms+1))/(1-F(2,terms+2))
step_err=accum+rem
assert step_err<F(1,10**42)
# Rational and true paired semigroup bound 13.4 exp(-.01 t) from old metric.
# Realified infinity norm <=3 sqrt(2)*13.4 <60.
assert F(3)*F(3,2)*F(67,5)<61 # use 61 as conservative constant
# ||X_m||inf <=30 checked. Telescoping local defects, not an exponentially growing error recursion.
full_err=steps*61*(30*step_err+F(6,Q));assert full_err<F(1,10**33)
rows=[]
for j in range(1,15):
    B=make(j);assert max(sum(abs(x) for x in row) for row in B)<2
    Bq=[[int(x*Q) for x in row] for row in B]; term=[[Q*int(i==j) for j in range(6)] for i in range(6)];E=[r[:] for r in term]
    for i in range(1,terms+1):
        term=imul(term,Bq,i);E=[[a+b for a,b in zip(x,y)] for x,y in zip(E,term)]
    X=[[Q*int(i==j) for j in range(6)] for i in range(6)]; peak=0; at=0
    for m in range(steps+1):
        # From the first three columns recover paired complex columns. Rounded
        # real and imaginary parts may each err by full_err; add 6*full_err later.
        z=max(sum(isqrt(X[i][c]**2+X[i+3][c]**2)+1 for i in range(3)) for c in range(3))
        assert z<=F(28,5)*Q and inf(X)<=30*Q
        if z>peak:peak=z;at=m
        if m<steps:X=imul(E,X)
    rows.append({'mode':j,'grid_column_bound':peak/Q,'time_at_peak':at/50})
    print(j,peak/Q,flush=True)
# perturbation due to pi via original Euclidean norm, paired conversion costs 2.
# for all grid times 0..80, ignoring damping gives 2*80*(6.7)^2*120 dp.
pert=2*80*F(67,10)**2*120*dp
assert F(28,5)+6*full_err+pert<F(561,100)
# log norm for the true paired block <= .17+1.4+2.8 =4.37;
# exp(dt*mu) <=1/(1-dt*mu). For t>=80 use the old metric tail.
C=F(20,3);K=13
assert F(561,100)/(1-dt*F(437,100))<C
assert F(67,5)/(1+F(4,5)+F(4,5)**2/2+F(4,5)**3/6)<C
# zero block on the stable chart: P2 norm <11, difference of exponentials
# <= .4 t exp[-(1-alpha)t]. A conservative bound suffices.
assert (1+F(11)*F(2,5)/(1-alpha))<C
assert F(5,2)**2*(1+F(11,10)**2)<F(22,5)**2 # auxiliary, not used for bound
assert F(5,2)*(F(3,2)+F(14,5))<11
assert F(1,10)*(F(15,8)*F(157,50))**2-F(8911,3000)>alpha
assert F(2)+F(14,3)==C and F(1,5)>alpha
radius=alpha/(C*C*K);assert alpha/(C*K)<F(1,500)
res={'scope':'Exact rational/integer paired norm certificate, not sharp nonlinear basin.', 'C':str(C),'alpha':str(alpha),'K':K,'radius':str(radius),'radius_decimal':float(radius),'ratio_v13':float(radius/F(7,65000)), 'grid_points_per_mode':steps+1,'step_error_upper':float(step_err),'global_roundoff_upper':float(full_err),'pi_perturbation_upper':float(pert),'modes':rows}
(root/'results/v14_radius.json').write_text(json.dumps(res,indent=2)+'\n'); print(json.dumps(res,indent=2))
