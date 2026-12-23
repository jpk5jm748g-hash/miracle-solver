"""R3 local exact rational certificate and separate illustrative float calculations.
No external solver, no device measurements. Python standard library only."""
from fractions import Fraction as F
from math import factorial,isqrt,pi,sqrt,exp,log,log10
from decimal import Decimal,localcontext,ROUND_CEILING
from pathlib import Path
import json,sys

def up(x, digits=12):
    with localcontext() as c:
        c.prec=digits;c.rounding=ROUND_CEILING
        return str(Decimal(x.numerator)/Decimal(x.denominator))

def sqrt_up(x,digits=90):
    d=10**digits
    n=isqrt((x.numerator*d*d)//x.denominator)+1
    assert n*n*x.denominator>=x.numerator*d*d
    return F(n,d)

def step(v):
    # A = i times this real rational operator; all coefficient powers share i^j.
    zero=(F(0),)*4
    out={}
    for k in range(min(v)-1,max(v)+2):
        s,d,b,p=v.get(k,zero)
        sm,dm,*_=v.get(k-1,zero);sp,dp,*_=v.get(k+1,zero)
        out[k]=(k*p,-k*b,-k*(d+(sm+sp)/8),k*(2*s+(dm+dp)/8))
    return {k:z for k,z in out.items() if any(z)}

v={-1:(F(0),F(1,2),F(0),F(0)),1:(F(0),F(1,2),F(0),F(0))}
rows=[]
for j in range(1,42):
    v=step(v)
    if j-1 in (4,8,12,20,30,40):
        # energy Hessian bounded above by 9/4; normalized torus measure
        square=F(9,4)*sum(c*c for z in v.values() for c in z)
        T=F(1,10)
        bound=sqrt_up(square)*T**j/factorial(j)
        rows.append(dict(M=j-1,T=str(T),max_fourier_mode=max(abs(k) for k in v),bound_rational=str(bound),upper_decimal=up(bound)))
assert all(F(a['bound_rational'])>F(b['bound_rational']) for a,b in zip(rows,rows[1:]))
# Independent exact check of finite ensemble separation polynomial coefficients.
def mul(p,q):
    out=[F(0)]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):out[i+j]+=a*b
    return out
lagrange=[]
for N in (2,4,8,16,32):
    for k in range(1,N+1):
        p=[F(1)]
        for n in range(1,N+1):
            if n!=k:p=mul(p,[F(-n,k-n),F(1,k-n)])
        for n in range(1,N+1):assert sum(c*n**j for j,c in enumerate(p))==int(n==k)
    lagrange.append({'N':N,'exact_polynomial_selectors':N,'status':'PASS'})
# Closed damped bus sin^4 family, dimensionless example. Rates normalized to Omega.
def pulse(T,Omega=1.,km=1e-4,ko=1e-5,nbar=.01):
    a=km/2;w=2*pi/T;B=Omega**2+a*a
    I0=35*T/128;I1=5*T*w*w/32;I2=T*w**4/4;I3=5*T*w**6/8
    A2=(pi/2)*Omega/(B*I0-I1)
    D=km*A2*(B*I0+I1)/Omega**2
    var=(2*nbar+1)*D
    peak=sqrt(A2)*(w*w+1.5*a*w+B)/Omega
    slew_cost=A2*(I3+2*(a*a-Omega**2)*I2+B*B*I1)/Omega**2
    p=1-exp(-2*ko*T)
    # combined erasure and Gaussian dephasing; lower from balanced extreme eigenstates
    lower=1-(1-p)*(1+exp(-2*var))/2
    upper=p+(1-p)*min(1,var)
    assert 0<=lower<=upper<=1 and D>=km*pi/(2*Omega) and slew_cost>0
    return dict(T=T,amplitude=sqrt(A2),certified_formula_peak_upper_float=peak,phase=pi/2,bus_displacement_final=0,variance=var,RC_normalized_integral=slew_cost,half_diamond_lower_float=lower,half_diamond_upper_float=upper)
pulses=[pulse(T) for T in (12,20,30,50,100,200)]
g0hz=1e4;khz=6.6e9
tmin=sqrt(pi)/(2*pi*g0hz)
benchmark=dict(reported_g0_over_2pi_Hz=g0hz,reported_loaded_kappa_over_2pi_Hz=khz,hypothetical_equal_force_storage_model=True,T_min_seconds=tmin,log10_survival_upper=-2*(2*pi*khz)*tmin/log(10),kappa_over_g0_max_for_99pct_survival=-log(.99)/(2*sqrt(pi)))
result=dict(python=sys.version,method='exact rational PDE residual and polynomial selectors; separate float evaluations of analytic formulas',coupled_pde=rows,finite_ensemble=lagrange,synthetic_pulse=pulses,literature_anchored_screen=benchmark)
Path(__file__).with_name('verification_r3.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
