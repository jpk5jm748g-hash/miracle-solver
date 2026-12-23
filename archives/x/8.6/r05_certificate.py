"""Exact rational upper bounds; no full-wave discrete solve or fitted device rates."""
from fractions import Fraction as F
from math import factorial, isqrt
import json, platform
from pathlib import Path
D=Path(__file__).parent
pi_hi=F(22,7); pi_lo=F(3); e2_hi=F(8)
Re=F(5,4); Rt=F(1,4); a=F(1,20); delta=F(1,100)
rho=Rt+a; V=2*pi_hi**2*Rt*a*a
hbar=F('0.6582119569'); Ep=F('8.45'); E=F('0.8')
alpha=lambda tau:hbar*E/(F(tau)*Ep**2)
def sqrt_up(x, digits=80):
    scale=10**digits; q=(x.numerator*scale**2)//x.denominator
    return F(isqrt(q)+1,scale)
def upper(x,digits=50):
    s=10**digits; n=-((-x.numerator*s)//x.denominator)
    return f'{n//s}.{n%s:0{digits}d}'
def compact(x): return {'upper_decimal':upper(x),'float_display':float(x)}
# Cauchy annuli: strict lower bounds on complex distance, all in k0 units.
choices=[(F(3),F(1,2)),(F(7,2),F(9,20)),(F(15,4),F(3,8)),(F(39,10),F(3,10)),(F(4),F(6,25))]
certs=[]
for t,r in choices:
    assert 2*rho<Re*(t+1/t) # minimum of real squared distance at rho_max
    dmin=Re**2+rho**2-Re*rho*(t+1/t)
    dmax=Re**2+rho**2+a*a+Re*rho*(t+1/t)
    assert dmin>r*r and dmax<4
    # ||complex separation|| <= sqrt(rho^2+a^2)+Re*t < .31+Re*t
    assert rho*rho+a*a<F(31,100)**2
    dr=F(31,100)+Re*t
    M=e2_hi/(4*pi_lo*r)*(1+1/r+1/r**2+(1+3/r+3/r**2)*a*dr/r**2)
    certs.append((t,r,M))
rows=[]
for N in [8,16,24,32,48,64]:
    free=min(F(N),N*Re**N/F(factorial(N//2)**2))
    def best(tau):
        opts=[]
        for t,r,M in certs:
            B2=V*N*(2*M*t**(-N//2)/(1-t**(-N)))**2
            X=6*pi_hi*B2/alpha(tau)
            total=free+X+2*sqrt_up(free*X)
            opts.append((total,X,t,M,B2))
        total,X,t,M,B2=min(opts)
        return {'total':compact(total),'absorption':compact(X),'t':str(t),'M':compact(M),'incident_L2_squared':compact(B2)},total
    nominal,x=best(14); robust,y=best(17)
    assert x<=y
    rows.append({'N':N,'free_space_factorial_upper':compact(free),'nominal_tau_14fs':nominal,'uniform_tau_11_to_17fs':robust})
    if N==32: d32=y
# For any normalized collective vector the real incident kernel is bounded by M0.
d=Re-rho
M0=max(1+1/d+1/d**2,2/d+2/d**2)/(4*pi_lo*d)
Xmax=6*pi_hi*V*32*M0**2/alpha(17)
op=32+Xmax+2*sqrt_up(32*Xmax)
phase=F(1,10**6)
phase_upper=d32+op*phase**2+2*phase*sqrt_up(d32*op)
assert d32<F(1,10**9)
assert phase_upper<F(1,10**8)
result={'arithmetic':'exact Fraction inequalities; decimal upper endpoints rounded outward; float_display only for convenience','python':platform.python_version(),'geometry_k0_units':{'R_e':str(Re),'R_t':str(Rt),'a':str(a),'source_radius':str(delta),'torus_volume_upper':compact(V)},'alpha_nominal':str(alpha(14)),'alpha_min_tau_17':str(alpha(17)),'annuli':[{'t':str(t),'r_lower':str(r),'M_upper':compact(M)} for t,r,M in certs],'ring':rows,'N32_phase_robust':{'operator_norm_upper':compact(op),'max_phase_error_rad':str(phase),'rate_upper':compact(phase_upper)},'assertions':'PASS','scope':'nominal local Drude continuum, exact rotational geometry, radial compact source, fixed frequency; electromagnetic rates only; no material fit or microscopic rate certificate'}
(D/'r05_certificate.json').write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2))
