"""R02: local reproducible finite-rate optimal control and exact symbolic checks."""
import math, json, platform, sys
import numpy as np, scipy, sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq
from fractions import Fraction
from math import log, exp, sqrt, log1p

def logit(p): return log(p)-log1p(-p)
def h(p): return -p*log(p)-(1-p)*log1p(-p)
def D(p,q): return p*log(p/q)+(1-p)*log((1-p)/(1-q))
def optimize_up(p0,p1,b,t):
    assert 0<p0<p1<b<1
    tmin=log((b-p0)/(b-p1))
    assert t>tmin
    # cancellation-free formula for x=q-p
    def x(p,c):
        return min(b-p, (c*(1-2*p)+sqrt(c*c+4*c*p*(1-p)))/(2*(1+c)))
    def Q(fun): return quad(fun,p0,p1,epsabs=2e-11,epsrel=2e-11,limit=300)[0]
    def time(c): return Q(lambda p:1/x(p,c))
    lo,hi=1e-15,1.
    while time(hi)>t: hi*=2
    c=brentq(lambda c:time(c)-t,lo,hi,xtol=1e-14)
    sigma=Q(lambda p:logit(p+x(p,c))-logit(p))
    # check variational stationarity and cap conditions over dense grid
    residual=0.; violations=0.
    for p in np.linspace(p0,p1,1001):
        v=x(p,c); q=p+v; val=v*v/(q*(1-q))
        if q < b-1e-12: residual=max(residual,abs(val-c))
        else: violations=max(violations,val-c)
    assert residual<1e-10 and violations<1e-10
    assert sigma+1e-11>=4*(p1-p0)**2/t
    assert abs(time(c)-t)<1e-8
    return dict(c=c,t=t,tmin=tmin,sigma=sigma,time_residual=abs(time(c)-t),stationary_residual=residual,cap_violation=violations)

# Unit-gap symmetric benchmark: full charge and discharge have identical Sigma.
beta=log(4); A=.6
rows=[]
for t in [2,3,4,5,8,10,20,50,100]:
    r=optimize_up(.2,.8,.9,t); loss=r['sigma']/beta
    r.update(work_in=A+loss,work_out=A-loss,recovery=(A-loss)/(A+loss),net=-2*loss,power=(A-loss)/t)
    rows.append(r)
partial=[]
for t in [1,2,3,5,10,20,50]:
    r=optimize_up(.2,.5,.9,t); loss=r['sigma']/beta
    W=.3+(h(.5)-h(.8))/beta-loss
    r.update(work=W,Qminus=.3,Qplus=W-.3,apparent=W/.3)
    partial.append(r)
# Equal-exergy comparison, same reference, same Hamiltonian and q bounds.
peq=.45; bn=logit(1-peq); ph=.65; a=D(ph,peq)
pl=brentq(lambda p:D(p,peq)-a,.1,peq-1e-9,xtol=1e-15)
comp=[]
for t in [1,2,5,10,20]:
    neg=optimize_up(1-ph,1-peq,.9,t); pos=optimize_up(pl,peq,.9,t)
    comp.append(dict(t=t,neg_sigma=neg['sigma'],pos_sigma=pos['sigma'],neg_work=(a-neg['sigma'])/bn,pos_work=(a-pos['sigma'])/bn))
# exact symbolic local identities; no transcendental inequality inferred numerically.
p,q,c=sp.symbols('p q c',real=True)
L=(q-p)*(sp.log(q/(1-q))-sp.log(p/(1-p)))
assert sp.simplify(sp.diff(L,q,2)-(p+q-2*p*q)/(q*q*(1-q)**2))==0
assert sp.simplify((q-p)*sp.diff(L,q)-L-(q-p)**2/(q*(1-q)))==0
# exact population map detailed balance in rational parameters
r=Fraction(1,4); a0=Fraction(3,8); pe=r/(1+r)
assert (1-(1+r)*a0)*pe+r*a0==pe
# oscillator collision: exact rational Taylor enclosure for sin^2(theta*sqrt(n+1))
# cos(2 theta sqrt(n+1)) Taylor: x^2 rational, Lagrange remainder <= x^(2k+2)/(2k+2)!
# include through degree 2k+1 (odd terms zero); rigorous all real x.
def collision_interval(theta=Fraction(1,5),r=Fraction(1,4),M=24,k=16):
    lo=hi=Fraction(0)
    for n in range(M+1):
        x2=4*theta*theta*(n+1)
        csum=sum(((-1)**j*x2**j/Fraction(math.factorial(2*j)) for j in range(k+1)),Fraction(0))
        err=x2**(k+1)/math.factorial(2*k+2)
        l=max(Fraction(0),(1-csum-err)/2); u=min(Fraction(1),(1-csum+err)/2)
        w=(1-r)*r**n; lo+=w*l; hi+=w*u
    hi+=r**(M+1)
    return lo,hi
l,u=collision_interval(); cl=1-Fraction(5,4)*u; cu=1-Fraction(5,4)*l
# p_k <=1/2 iff c^k <=1/2. For these exact enclosures both bounds cross at same integer.
k=1
while cu**k>Fraction(1,2): k+=1
assert cl**(k-1)>Fraction(1,2) and cu**k<=Fraction(1,2)
# rigorous bounds using rational interval certificates, no float needed.
def floor_rat(x,scale=10**14): return x.numerator*scale//x.denominator
def ceil_rat(x,scale=10**14): return -floor_rat(-x,scale)
cert=dict(A_down_decimal_bounds=[floor_rat(l)/1e14,ceil_rat(u)/1e14],contraction_decimal_bounds=[floor_rat(cl)/1e14,ceil_rat(cu)/1e14],crossing_collisions=k,tail=str(Fraction(1,4)**25),rational_checks=True)
result=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,sympy=sp.__version__,platform=platform.platform()),full_cycle=rows,partial=partial,equal_exergy=dict(p_ref=peq,p_inverted=ph,p_positive=pl,A_over_gap=a/bn,rows=comp),collision=cert)
print(json.dumps(result,indent=2))
