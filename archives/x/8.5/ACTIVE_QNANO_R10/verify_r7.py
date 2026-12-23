"""R7 exact rational certificates, independent of floating point witness search."""
import json
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from math import factorial
ROOT=Path(__file__).parent

def dec(x,upper=False):
    with localcontext() as c:
        c.prec=22; c.rounding=ROUND_CEILING if upper else ROUND_FLOOR
        return str(Decimal(x.numerator)/Decimal(x.denominator))
def interval(l,h):
    assert l<=h
    return [dec(l),dec(h,True)]
# Positive integer witness: q is normalized by sum, c by sqrt(sum squares).
w=json.loads((ROOT/'r7_witness.json').read_text());N,K=w['N'],w['K'];v=w['pump_weights'];p=w['q_weights'];assert len(v)==N and len(p)==K+1 and min(v)>0 and min(p)>=0
q=[F(a,sum(p)) for a in p]; n2=sum(a*a for a in v)
g=[F(sum(v[i]*v[i+d] for i in range(N-d)),n2) for d in range(K+1)]
Gq=[sum(q[j]*g[abs(i-j)] for j in range(K+1)) for i in range(K+1)]
value=sum(a*b for a,b in zip(q,Gq)); primal=2*min(Gq)-value
# A(q)=B(q)^T B(q), B is a weighted shift stack.
Bv=[sum(q[d]*v[i-d] for d in range(K+1) if 0<=i-d<N) for i in range(N+K)]
Av=[sum(q[d]*Bv[i+d] for d in range(K+1)) for i in range(N)]
dual=max(a/b for a,b in zip(Av,v)); lower=1-dual; upper=1-primal
assert 0<=lower<=upper<=1 and upper-lower<F(1,10**11)
# R6 packet optimum under independent survival exp(-lambda T).
# s=(a+x)/2; theta in (0,pi/2); condition cos^3(theta)=(lambda/s)*(sin^2(theta)*cos(theta)+theta*sin(theta)).
def trig(z,n=20):
    assert 0<=z<=F(3,2)
    s=sum(((-1)**j*z**(2*j+1)/factorial(2*j+1) for j in range(n)),F(0));c=sum(((-1)**j*z**(2*j)/factorial(2*j) for j in range(n)),F(0))
    return s,s+z**(2*n+1)/factorial(2*n+1),c,c+z**(2*n)/factorial(2*n)
def expneg(z,n=40):
    assert 0<=z<=1
    t=sum(((-z)**j/factorial(j) for j in range(n)),F(0));return t,t+z**n/factorial(n)
a,x,lam=F(1),F(100),F(1);s=(a+x)/2;r=lam/s
def sign(z):
    sl,sh,cl,ch=trig(z)
    low=cl**3-r*(sh**2*ch+z*sh);high=ch**3-r*(sl**2*cl+z*sl)
    return 1 if low>0 else -1 if high<0 else 0
l,h=F(0),F(3,2);assert sign(l)==1 and sign(h)==-1
for _ in range(60):
    m=(l+h)/2;sg=sign(m)
    if sg==1:l=m
    elif sg==-1:h=m
    else:break
sl,_,_,ch=trig(l);_,sh,cl,_=trig(h)
Tl=2*l*sl/(s*ch);Th=2*h*sh/(s*cl)
el,_=expneg(lam*Th);_,eh=expneg(lam*Tl)
fl=x*x/(4*s*s)*sl*sl*el;fh=x*x/(4*s*s)*sh*sh*eh
assert fh-fl<F(1,10**14)
# Local two-actuator closed-loop tuning, exact normalized example.
# Nominal M0=I in calibrated coordinates, ||I-M M0^-1||_inf<=1/20,
# disturbance <=1/1000, initial residual <=1, 6 iterations.
rho,d,r0=F(1,20),F(1,1000),F(1);n=6
err=rho**n*r0+d*(1-rho**n)/(1-rho)
# Cumulative update norm <= sum_{j=0}^{n-1}(rho^j*r0+d/(1-rho)).
voltage=(1-rho**n)/(1-rho)*r0+n*d/(1-rho)+n*d/(1+rho)
# passive interconnect with scalar two-port S=[[.1,.2],[.2,.3]], F=1/2.
# norm <= max row sum=1/2. perturb each block <=1/1000, fixed F.
r_loop=F(1,2);D=F(3,10);R=1/(1-r_loop*D);delta=F(1,1000);Rt=1/(1-r_loop*(D+delta)); B=C=F(1,5)
Se=F(1,10)+B*r_loop*R*C
bound=delta+delta*r_loop*Rt*(C+delta)+B*r_loop*(Rt*r_loop*delta*R)*(C+delta)+B*r_loop*R*delta
# Check all scalar block-box vertices; certificate also applies to operator-norm bounds.
from itertools import product
worst=F(0)
for sa,sb,sc,sd in product([-1,1],repeat=4):
    Ap=F(1,10)+sa*delta; Bp=B+sb*delta;Cp=C+sc*delta;Dp=D+sd*delta
    S=Ap+Bp*r_loop*Cp/(1-Dp*r_loop);worst=max(worst,abs(S-Se))
assert worst<=bound
# Synthetic QD--TFLN electrical/optical design budget at 930 nm, no measured data.
# 3 encounters, target total error .01; reserve .002 for each of four other blocks, .002 for 3 encounters.
# Rational conservative amplitude requirement m>=1-e/6; since 1-m^6<=6(1-m).
e=F(1,500);m=1-e/6;contrast=((1+m)/(1-m))**2
# exact scale for energy per photon at declared wavelength (SI constants exact).
hp=F(662607015,10**42);c0=299792458;wavelength=F(930,10**9);Eph=hp*c0/wavelength
# RC example two V=1V pulses C=20fF, R=50ohm, T=10ns; parabolic peak V, area 2VT/3;
# integral R C^2 dv/dt^2 = (16/3) R C^2 V^2/T per pulse.
Rr,Cc,T=F(50),F(20,10**15),F(10,10**9);W=2*F(16,3)*Rr*Cc**2/T
# optical two photons, optimistic ignoring other energy costs, rejected RC heat.
eta=2*Eph/(2*Eph+W)
result={'pump_103_10':{'error':interval(lower,upper),'interval_width_upper':dec(upper-lower,True),'trial_primal_lower':dec(primal),'dual_upper':dec(dual,True),'witness':'r7_witness.json'},'packet_with_survival':{'a':str(a),'x':str(x),'lambda':str(lam),'theta':interval(l,h),'T':interval(Tl,Th),'optimal_test_probability':interval(fl,fh)},'tuning':{'iterations':n,'residual_upper':dec(err,True),'cumulative_normalized_voltage_upper':dec(voltage,True),'scope':'fixed linear calibration with bounded measurement perturbation'},'network':{'nominal_S':str(Se),'uniform_perturbation_upper':dec(bound,True),'largest_vertex_deviation':dec(worst,True)},'engineering_example':{'wavelength_m':str(wavelength),'single_photon_energy_J':interval(Eph,Eph),'contrast_sufficient_balanced_stationary_three_encounter':str(contrast),'two_RC_pulses_heat_J':interval(W,W),'optimistic_energy_efficiency_upper_in_declared_two_pulse_cycle':dec(eta,True)},'scope':'exact rational bounds for named models, not measured chip data; float search used only to propose witness'}
print(json.dumps(result,indent=2))
