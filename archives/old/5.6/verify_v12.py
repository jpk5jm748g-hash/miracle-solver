"""V12: exact integer certificate for transient norm; exact thermal algebra.
Ordinary local Python/SymPy computation only. No external solver or measurements.
"""
from pathlib import Path
from fractions import Fraction as F
import json, math, platform
import sympy as s
root=Path(__file__).resolve().parent
p=s.Rational(3141592653589793,10**15); dp=s.Rational(1,10**15)
def ab(q,n):
    a=sum((-1)**j*s.Rational(1,(2*j+1)*q**(2*j+1)) for j in range(n)); b=a+(-1)**n*s.Rational(1,(2*n+1)*q**(2*n+1)); return min(a,b),max(a,b)
a,b=ab(5,25);c,d=ab(239,8)
assert p<16*a-4*d<16*b-4*c<p+dp
I=s.eye(6); alpha=s.Rational(7,50); oldalpha=s.Rational(9,50)
def block(j):
    k=p*j/8;cv=15*p*k/16;de=k*k/10
    re=s.Matrix([[-de,k*k/2,s.Rational(1,2)],[-k*k/2-s.Rational(14,5),-de,-s.Rational(9,20)],[-s.Rational(14,5),0,-s.Rational(12,5)]])
    im=s.diag(-cv,-cv,0)
    return re.row_join(-im).col_join(im.row_join(re))
def pd(M):
    return M==M.T and all(M[:i,:i].det()>0 for i in range(1,M.rows+1))
old=json.loads((root/'results/v9_verification.json').read_text())
for rec in old['low_mode_certificate']:
    j=rec['j'];P=s.Matrix(rec['P_integer_numerators_1e9'])/10**9;A=block(j)+oldalpha*I
    assert pd(P-s.Rational(26,25)*I) and pd(46*I-P)
    assert pd(-A.T*P-P*A-s.Rational(1,1000)*I)
    if j>=2: assert pd(16*I-P)
assert 2*46*120*dp<s.Rational(1,1000)
assert 4*46/s.Rational(26,25)<s.Rational(67,5)**2
# j=1: exact rational Taylor approximation, then fixed-point matrix powers.
B=block(1)+alpha*I; dt=s.Rational(1,100)
def norminf(M): return max(sum(abs(M[i,j]) for j in range(M.cols)) for i in range(M.rows))
assert norminf(B)<7 and norminf(B.T)<7
# Exact step bound exp(.07) < 100/93 < 1.08.
N=32; poly=I; term=I
for i in range(1,N+1):
    term=term*B*dt/i;poly+=term
# Taylor remainder in induced infinity norm.
rem=(s.Rational(7,100)**(N+1)/s.factorial(N+1))/(1-s.Rational(7,100)/(N+2))
assert rem<s.Rational(1,10**72)
Q=10**80
# truncate toward zero, entry error <= 1/Q
step=[[int(poly[i,j]*Q) for j in range(6)] for i in range(6)]
X=[[Q*int(i==j) for j in range(6)] for i in range(6)]
def imul(A,B):
    return [[sum(A[i][k]*B[k][j] for k in range(6))//Q for j in range(6)] for i in range(6)]
maxsq=0; maxat=0; maxinf=0
for m in range(801):
    sq=sum(x*x for row in X for x in row); ni=max(sum(abs(x) for x in row) for row in X)
    if sq>maxsq: maxsq=sq;maxat=m
    maxinf=max(maxinf,ni)
    # 2*Frobenius(realification)^2 <= 9.1^2
    assert 2*sq*100 <= 91**2*Q**2
    assert ni<=10*Q
    if m<800:X=imul(X,step)
# Exact-vs-rounded powers: E_{m+1} <= (100/93) E_m + 10*(rem+6/Q)+6/Q.
err=F(0);per=10*(F(int(s.numer(rem)),int(s.denom(rem)))+F(6,Q))+F(6,Q)
for _ in range(800):err=F(100,93)*err+per
assert err<F(1,10**35)
# pi perturbation using V11 rational and true metric bound 6.7 in Euclidean 2-norm.
# max grid paired norm <=9.1 + 2 sqrt(6)*err + 2*8*6.7^2*120*dp <9.11.
assert s.Rational(91,10)+12*s.Rational(1,10**35)+16*s.Rational(67,10)**2*120*dp<s.Rational(911,100)
# interpolating using exact realified norm <= 7+120 dp < 7.1.
assert s.Rational(911,100)/(1-s.Rational(71,1000))<10
# after t=8: C_old exp(-.32) <10, using exp(.32)>1+.32+.32^2/2.
assert s.Rational(67,5)/(1+s.Rational(8,25)+s.Rational(8,25)**2/2)<10
assert s.Rational(1,10)*(s.Rational(15,8)*s.Rational(157,50))**2-s.Rational(8911,3000)>alpha
assert 2+s.Rational(14,3)<10 and 76<100 and s.Rational(1,5)>alpha
r=s.Rational(1,1000); K=25; C=10
beta=(1+r)/(1-5*r);F1=1+s.Rational(41,10)*beta;G1=1+beta
A1=F1*(s.Rational(21,5)+s.Rational(7,5)*r)+G1*s.Rational(7,5)
B1=F1*s.Rational(7,10)+G1*(s.Rational(14,5)+s.Rational(7,5)*r)
assert 0<B1<A1<K and alpha/(C*K)<r
radius=alpha/(C*C*K)
# Exact finite matrix conversion conservation, reverse conversion and no secular cross terms.
a=s.zeros(3);a[0,1]=1;a[1,2]=s.sqrt(2);Nop=s.diag(0,1,2);E=s.eye(3)
A=s.kronecker_product(a.T,a);Nt=s.kronecker_product(Nop,E)+s.kronecker_product(E,Nop)
assert Nt*A-A*Nt==s.zeros(9) and Nt*A.T-A.T*Nt==s.zeros(9)
# symbolic deformation-potential spectral density angular integration prefactor
hbar,omega,c,dm,rho,ell=s.symbols('hbar omega c dm rho ell',positive=True)
q=omega/c
# 2 pi/hbar^2 * 4 pi/(2 pi)^3 * q^2/c * Dm^2 hbar q/(2 rho c)
rate=s.simplify(2*s.pi/hbar**2*4*s.pi/(2*s.pi)**3*q**2/c*dm**2*hbar*q/(2*rho*c)*s.exp(-ell**2*q**2))
assert s.simplify(rate-dm**2*omega**3*s.exp(-ell**2*omega**2/c**2)/(2*s.pi*rho*hbar*c**5))==0
res={'scope':'Exact integer/rational transient-norm and algebraic checks; not an independent proof of stochastic theorems.', 'python':platform.python_version(),'sympy':s.__version__,'low_modes_rechecked':14,'time_grid_samples':801,'max_grid_paired_frobenius_bound':math.sqrt(2*maxsq/Q**2),'grid_max_at':maxat/100,'max_fixed_point_inf_norm':maxinf/Q,'power_error_upper_float':float(err),'alpha':str(alpha),'C':C,'K':K,'radius':str(radius),'radius_float':float(radius),'ratio_V11':float(radius/(s.Rational(9,224450))),'acoustic_rate':str(rate)}
(root/'results/v12_verification.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
