"""Exact rational certificates for Agmon localization and hard-sphere Laplace bounds.
No floating-point operation participates in the interval acceptance tests.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
root=Path(__file__).resolve().parents[1]
# Machin identity and alternating rational arctan series.
def atan_bounds(q,n=18):
    s=sum(((-1)**k*F(1,(2*k+1)*q**(2*k+1)) for k in range(n)),F(0))
    v=s+(-1)**n*F(1,(2*n+1)*q**(2*n+1))
    return min(s,v),max(s,v)
x0,x1=atan_bounds(5);y0,y1=atan_bounds(239)
pi0,pi1=16*x0-4*y1,16*x1-4*y0
assert F('3.1415926535897932384')<pi0<pi1<F('3.1415926535897932385')
pi0,pi1=F('3.1415926535897932384'),F('3.1415926535897932385')
import sys
sys.set_int_max_str_digits(0)
def sqrt_bounds(x, Q=10**14):
    i=isqrt((x.numerator*Q*Q)//x.denominator)
    return F(i,Q),F(i+1,Q)
def exp_neg(x,n=160):
    assert 0<=x<n+2
    term=s=F(1)
    for j in range(1,n+1):term*=x/j;s+=term
    rem=term*x/(n+1)/(1-x/(n+2))
    return 1/(s+rem),1/s
R0=300; w=200; alpha=F(9,1000); delta=F('0.00017812'); lam=F('1.34027255')
# e^x>=x^2/2, x=R0^2/2
b=pi1*pi1/(2*R0*R0)+2*lam/F(R0*R0,2)**2
margin=delta-b-alpha**2
assert margin>0
A=1/(w*w*margin); S=2*R0+w; taper=100
ag=[]
for radius in [1400,1600,1800,2000]:
    exponent=2*alpha*(radius-taper-S)
    tail=A*exp_neg(exponent)[1]
    assert tail<1
    err=tail/(taper*taper*(1-tail))
    ag.append(dict(radius=radius,tail_upper=float(tail),eigenvalue_error_upper=float(err),exact_error=str(err)))
assert F(ag[-1]['exact_error'])<F('0.0000000000002')
# Wiener sausage expected volume for diffusion D, a=1, rho=1/20.
a=F(1);rho=F(1,20)
def sausage_bounds(D,t):
    lo,hi=sqrt_bounds(pi0*D*t)[0],sqrt_bounds(pi1*D*t)[1]
    return (4*pi0*a**3/3+8*a*a*lo+4*pi0*a*D*t,
            4*pi1*a**3/3+8*a*a*hi+4*pi1*a*D*t)
def surv_bounds(D,t):
    lo,hi=sausage_bounds(D,t)
    return exp_neg(rho*hi)[0],exp_neg(rho*lo)[1]
finite_mass=exp_neg(rho*4*pi1/3)[0],exp_neg(rho*4*pi0/3)[1]
records=[]
for t in [F(1,4),F(1,2),F(1)]:
    static=surv_bounds(F(1,2),t);mobile=(surv_bounds(F(1),t)[0],static[1])
    records.append(dict(t=float(t),static=[float(x) for x in static],mobile=[float(x) for x in mobile],static_exact=[str(x) for x in static],mobile_exact=[str(x) for x in mobile]))
# Monte Carlo controls: R=8, t=1/2, n=512, epsilon=3/10, D=1.
# outside mean hit count <= rho 8*pi*a*D*t*(1+a/(R-a))*exp(-(R-a)^2/(4Dt)).
R=8;t=F(1,2);n=512;eps=F(3,10);D=F(1)
outside=rho*8*pi1*a*D*t*(1+a/(R-a))*exp_neg(F((R-a)**2,4*D*t))[1]
bridge=rho*4*pi1*R**3/3*n*6*exp_neg(eps**2/(3*D*t/n))[1]
assert outside<F('1e-9') and bridge<F('2e-8')
out=dict(agmon={'delta':str(delta),'exterior_error_upper':str(b),'margin':str(margin),'weighted_tail_prefactor':float(A),'records':ag},hard_sphere={'a':1,'rho':0.05,'m':1,'M':1,'finite_energy_mass':[float(x) for x in finite_mass],'records':records},mc_errors={'outside_upper':float(outside),'bridge_upper':float(bridge),'outside_exact':str(outside),'bridge_exact':str(bridge)},status='PASS')
(root/'verification/v16/EXACT_BOUNDS.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'agmon':[{k:v for k,v in r.items() if k!='exact_error'} for r in ag],'hard_sphere_mass':out['hard_sphere']['finite_energy_mass'],'survival':[{k:v for k,v in r.items() if not k.endswith('_exact')} for r in records],'mc_errors':{k:v for k,v in out['mc_errors'].items() if not k.endswith('_exact')}},indent=2))
