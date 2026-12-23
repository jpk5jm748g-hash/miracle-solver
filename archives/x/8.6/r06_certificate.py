"""Exact rational bounds for the R05 continuum bright mode at q=1, tau=11..17 fs.
Not a mesh convergence or residual certificate. Uses the R05 coercivity and angular port identities.
"""
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
import json
F=Q; pi_lo=F(3); pi_hi=F(22,7); N=32; a=F(1,20); rt=F(1,4); re=F(5,4); delta=F(1,100)
rmax=rt+a; dmin=re-rmax; dmax=re+rmax; Vlo=2*pi_lo**2*rt*a*a; Vhi=2*pi_hi**2*rt*a*a
alpha_min=F('0.6582119569')*F('0.8')/(17*F('8.45')**2); alpha_lo=F(43,100000); assert alpha_min>alpha_lo
hlo=1-delta**2/6
# upper bounds on |A|, |B|; |A|^2 is convex in r^-2 so endpoints suffice.
Ahi=F(11,10); Bhi=F(4)
assert max(1-1/r**2+1/r**4 for r in (dmin,dmax))<Ahi*Ahi
assert 1+3/dmin**2+9/dmin**4<Bhi*Bhi
Khi=(Ahi+Bhi*a/dmin)/(4*pi_lo*dmin)
Shi=F(3,40); assert N*Vhi*Khi*Khi<Shi*Shi
Pmax=Shi/alpha_lo
# w(t)=(3/4)(1-t^2). Orthogonal monic degree 4, P(t)=t^4-2t^2/3+1/21.
poly={4:F(1),2:-F(2,3),0:F(1,21)}
def mu(n):return F(3,(n+1)*(n+3)) if n%2==0 else F(0)
def mom(k):return sum(p*mu(j+k) for j,p in poly.items())
assert mom(0)==mom(2)==0
norm2=sum(p*v*mu(j+k) for j,p in poly.items() for k,v in poly.items())
assert norm2==F(64,24255)
B=F(25,64) # (Re/2)^2
integ=sum((-B)**k/F(factorial(k)**2)*sum((-1)**j*comb(k,j)*mom(2*j) for j in range(k+1)) for k in range(13))
error=2*B**13/F(factorial(13)**2)
assert integ>error
# Avoid square roots by verifying the claimed lower endpoint squared.
direct=F(102,10000); assert N*hlo*hlo*(integ-error)**2>direct*direct*norm2
# the tested angular moment annihilates spatial Taylor orders 0,1,2,3
C=F(14,100)*rmax**4/24; assert F(14,100)**2>F(3,2)*Vhi
rad_lo=(direct-C*Pmax)**2; assert direct>C*Pmax
Xhi=6*pi_hi*Shi**2/alpha_lo; assert Xhi<16**2
Tmax=F(484)
# positivity of imaginary axial incident field from weighted cos expansion
Slo2=N*Vlo*hlo*hlo*(1-dmax*dmax/5)**2/(6*pi_hi)**2
Dlo=6*pi_lo*alpha_lo*Slo2/16
beta_lo=rad_lo/Tmax; beta_hi=1-Dlo/Tmax
assert beta_lo>F(7,10**9) and beta_hi<1-F(2,10**10)
# Markov spectral floor for ideal full-sphere writing/readout windows (very conservative).
# Choose dimensionless times t=Gamma0*T, 1e6 each; survival >=1-exp(-Gamma_b*t).
# 1-e^-x >= x/(1+x), use x=rad_lo*1e6.
t=F(10**6); storage=F(1000); dmaxrate=F('3.884e-10')
cycle_lo=beta_lo**2*(rad_lo*t/(1+rad_lo*t))**2*(1-dmaxrate*storage)
res=dict(note=__doc__,alpha_min=float(alpha_min),S_norm_upper=float(Shi),P_norm_upper=float(Pmax),direct_projection_lower=float(direct),scattered_projection_upper=float(C*Pmax),bright_R_lower=float(rad_lo),bright_D_lower=float(Dlo),bright_total_upper=float(Tmax),beta_lower=float(beta_lo),one_minus_beta_upper_gap_lower=float(Dlo/Tmax),beta_upper=float(beta_hi),ideal_cycle_lower=float(cycle_lo),exact={k:str(v) for k,v in dict(R_lower=rad_lo,D_lower=Dlo,beta_lower=beta_lo,beta_upper=beta_hi,ideal_cycle_lower=cycle_lo).items()})
Path(__file__).with_name('r06_certificate.json').write_text(json.dumps(res,indent=2)); print(json.dumps(res,indent=2))
# All q in [0.95,1.05], all declared Drude relaxation times. Rational overestimates.
Qmax=F(21,20); Qmin=F(19,20); alpha_max=F('0.6582119569')*F('.8')/(11*F('8.45')**2)
assert alpha_max<F(7,10000) and alpha_lo*Qmin>F(4,10000)
kband=max(Qmax**2+Qmax/dmin+1/dmin**2,2*Qmax/dmin+2/dmin**2)/(4*pi_lo*dmin)
assert kband<F(1,2)
kder=(2*Qmax+Qmax**2*dmax)/(4*pi_lo*dmin)
assert N*Vhi*(delta/2+kder)**2<F(23,100)**2
assert N*Vhi/4<F(324,1000)**2
assert 2*Qmax*(F('.8')/F('8.45'))**2+F(7,10000)+Qmax*(2*rmax)**2+Qmax**2*(2*rmax)**3/3<F(1,2)
assert F(324,1000)/F(4,10000)<=810
assert (F(23,100)+F(1,2)*810)/F(4,10000)<1020000
assert Qmax**3<F(11,10)**2 and Qmax<F(11,10)**2
assert 6*pi_hi*F(7,10000)*Qmax<F(12,100)**2
assert F(11,10)*(6+F(14,100)*810)<132
assert F(12,100)*810<98
assert F(3,2)*F(11,10)*(6+F(14,100)*810)+F(11,10)*(8+F(42,1000)*810+F(14,100)*1020000)<158000
assert F(12,100)*810/(2*Qmin)+F(12,100)*1020000<123000
assert 2*(132+98)*(158000+123000)<200000000
# finite alternating Stark pulse, on-shell exchange only; remove common self-energy
Hv=sum(F(3,4)/r*(1+1/r+1/r**2) for l in range(1,N) for r in [F(5*min(l,N-l),32)])
Hs=3*pi_hi*Shi**2/alpha_lo
assert Hv+Hs<725
assert Hv+Hs+Tmax/2<967
pulse_err=F(967)*pi_hi/(2*10000)
amp_lo=1-dmaxrate*storage/2-2*pulse_err
assert amp_lo>0
finite_cycle_lo=beta_lo**2*(rad_lo*t/(1+rad_lo*t))**2*amp_lo**2
res.update(band={'q_min':float(Qmin),'q_max':float(Qmax),'P_norm_upper':810,'P_derivative_norm_upper':1020000,'G_derivative_norm_upper':200000000},finite_switch={'g_over_Gamma0':10000,'background_norm_over_Gamma0_upper':967,'pulse_error_upper':float(pulse_err),'amplitude_lower':float(amp_lo),'write_read_time_Gamma0':1000000,'storage_time_Gamma0':1000,'cycle_lower':float(finite_cycle_lo),'cycle_lower_exact':str(finite_cycle_lo)})
Path(__file__).with_name('r06_certificate.json').write_text(json.dumps(res,indent=2));print(json.dumps(res['band'],indent=2));print(json.dumps(res['finite_switch'],indent=2))
