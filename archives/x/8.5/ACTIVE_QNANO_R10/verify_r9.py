#!/usr/bin/env python3
"""R9 exact rational design certificates; no hardware measurement or full-wave claim."""
from fractions import Fraction as F
from math import isqrt
import json

def sqrt_bounds(x, places=36):
    scale=10**places
    n=isqrt(x.numerator*scale**2//x.denominator)
    return F(n,scale), F(n+1,scale)
def dec(x,places=18,upper=False):
    scale=10**places; z=x.numerator*scale; d=x.denominator
    n=-((-z)//d) if upper else z//d
    return ('-' if n<0 else '')+str(abs(n)//scale)+'.'+str(abs(n)%scale).zfill(places)
def box(lo,hi,places=18): return [dec(lo,places),dec(hi,places,True)]
# R8 budget: 3 encounters, total 0.002. Erasure is not postselection.
e=F(1,1500); ml,mh=sqrt_bounds(1-e)
qlo,qhi=(1-mh)/2,(1-ml)/2
qold=e*e/4
# Combined port/fabrication optimum, hypothetical independent design box.
a=F(1); g2=F(4000000); gamma=F(1); b=a+4*g2/gamma
ell=F(99,100); u=F(101,100); Q=F(1,100000); c=1-2*Q
alpha=a/ell; beta=b/u
D=(1-c)**2*beta**2+8*(c+1)*alpha*beta
sl,sh=sqrt_bounds(D)
xl=((1-c)*beta+sl)/(2*(c+1)); xh=((1-c)*beta+sh)/(2*(c+1))
poly=lambda x:(c+1)*x*x+(c-1)*beta*x-2*alpha*beta
assert poly(xl)<=0<=poly(xh)
dark=lambda x:(c*x-alpha)/(x+alpha)
bright=lambda x:(beta-x)/(beta+x)
assert alpha/c<xl<=xh<beta
mlo,mhi=dark(xl),dark(xh)
elo,ehi=1-mhi*mhi,1-mlo*mlo
# Exact sharp threshold at target error 0.002 per scattering event.
target=F(1,500); tl,th=sqrt_bounds(1-target)
assert c>th
ratio=lambda m: (1+m)**2/((1-m)*(c-m))
reqlo,reqhi=ratio(tl)*u/ell,ratio(th)*u/ell
# A simple rounded nominal setting x=4000 with finite-pulse proof.
x=F(4000); xlo,xhi=ell*x,u*x; h=gamma/2
slo,shi=(a+xlo)/2,(a+xhi)/2
Dlo,Dhi=slo*h+g2,shi*h+g2
Bminus=(slo+h)**2-2*Dhi; Bplus=(shi+h)**2-2*Dlo
# D(y) = y^2+B*y+D0^2; exact lower bound over y>=0 and fabrication box
pmin=Dlo**2-min(0,Bminus)**2/4
assert pmin>0
Kmax=shi*Dhi+h*max(abs(Bminus),abs(Bplus))
Ld=xhi/slo**3
Lb=xhi/Dlo*(Kmax/pmin+h/(slo+h)**2)
# normalized compact sine pulse on [0,T]; Pi < 22/7
T=F(1); M2=F(22,7)**2/T**2
m0=min(dark(x),bright(x)); m=m0-max(Ld,Lb)*M2
assert 0<m<=m0<=1
error=1-m*m
assert 3*error<F(1,100)
# A necessary requirement for the *chosen* 0.002 per-encounter target.
# Convert dimensionless rate units only under explicit assumed a/(2pi)=100 MHz.
rate=F(100000000); lam=F(910,10**9); speed=F(299792458); optical=speed/lam
# g/(2pi)=sqrt(g^2)*rate; Q_i = omega/kappa_i
# square root of rate ratios for min dipole coupling at fixed gamma=a
min_g2_lo=(reqlo-1)*a*gamma/4; min_g2_hi=(reqhi-1)*a*gamma/4
gl,_=sqrt_bounds(min_g2_lo); _,gh=sqrt_bounds(min_g2_hi)
# T seconds = T/(2*pi*rate). Use 333/106 < pi < 22/7.
tsec_lo=T/(2*F(22,7)*rate); tsec_hi=T/(2*F(333,106)*rate)
# Independent reciprocal real slab: exact symbolic Fresnel formula at f=1,n=2,d=0.4.
# sin^2(8*pi/5)=(5+sqrt(5))/8. This is a public solver benchmark, not a chip.
rt5l,rt5h=sqrt_bounds(F(5)); sflo,sfhi=(5+rt5l)/8,(5+rt5h)/8
Tf=lambda sin2:1/(1+F(9,16)*sin2)
res={'scope':'Exact rational enclosures for stated reduced models and a generic dielectric slab reference; no fabricated chip data. All rate, tolerance and time inputs synthetic except exact c in SI.',
'port':{'old_q_sufficient':box(qold,qold,24),'erasure_q_exact_limit':box(qlo,qhi,24),'relaxation_factor':box(qlo/qold,qhi/qold,9)},
'robust_resonant':{'a':str(a),'gamma':str(gamma),'g_squared':str(g2),'b':str(b),'ell':str(ell),'u':str(u),'Q':str(Q),'optimal_nominal_x':box(xl,xh),'minimum_worst_half_diamond':box(elo,ehi),'required_b_over_a_for_target_0p002':box(reqlo,reqhi,9)},
'finite_pulse':{'nominal_x':str(x),'actual_x_interval':[str(xlo),str(xhi)],'T_normalized':str(T),'M2_upper':str(M2),'dark_dispersion_coefficient_upper':dec(Ld,24,True),'bright_dispersion_coefficient_upper':dec(Lb,24,True),'resonant_min_amplitude_lower':dec(m0,24),'filtered_amplitude_lower':dec(m,24),'per_encounter_error_upper':dec(error,24,True),'three_encounter_error_upper':dec(3*error,24,True),'remaining_error_budget_below_1_percent':dec(F(1,100)-3*error,24)},
'dimensional_example':{'wavelength_m':str(lam),'assumed_intrinsic_rate_over_2pi_Hz':str(rate),'intrinsic_Q':dec(optical/rate,6),'g_over_2pi_Hz':str(2000*rate),'nominal_external_rate_over_2pi_Hz':str(x*rate),'min_g_over_2pi_Hz_for_resonant_0p002':box(gl*rate,gh*rate,3),'T_seconds':box(tsec_lo,tsec_hi,22),'reported_Q_19000_loaded_linewidth_Hz_at_910nm':dec(optical/19000,3)},
'generic_slab_analytic_T':box(Tf(sfhi),Tf(sflo),24)}
print(json.dumps(res,indent=2))
