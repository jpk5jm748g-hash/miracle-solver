#!/usr/bin/env python3
"""Exact arithmetic for embedded four-sector alternative; no material measurements."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json,sys

def sqrt_bounds(x,scale=10**30):
    n=isqrt(x.numerator*scale*scale//x.denominator);return F(n,scale),F(n+1,scale)
def atan_bounds(x,N):
    s=sum(((-1)**k*x**(2*k+1)/F(2*k+1) for k in range(N)),F(0));v=s+(-1)**N*x**(2*N+1)/F(2*N+1);return min(s,v),max(s,v)
a,b=atan_bounds(F(1,5),32);c,d=atan_bounds(F(1,239),12)
pl=F('3.141592653589793238462643383279');ph=F('3.141592653589793238462643383280');assert pl<16*a-4*d<16*b-4*c<ph
# support is wholly inside exact torus, port boxes outside both seams
assert F(13,80)**2+F(1,8)**2==F(269,6400)<F(1,4)
assert F(2,17)>F(1,16)
area=F(1,16);w=F(1,8);d=F(1,2);v=area*w
stress_per_alpha2=(d+2*w/3)/(2*area);C=stress_per_alpha2/2
assert (v,stress_per_alpha2,C)==(F(1,128),F(14,3),F(7,3))
alpha=1/(4*C); gamma=alpha/4-C*alpha**2/2; G=gamma/alpha
assert (alpha,gamma,G)==(F(3,28),F(3,224),F(1,8))
assert C*alpha==F(1,4)
beta=F(1,1000);eps=F(1,10**6)
D=((beta+beta/(1-beta))/G+beta)/(1-beta)
eta=1-2*D**2
lo,_=sqrt_bounds(eta)
eta_loss=(lo-2*eps/(G*(1-beta)*(1-eps)))**2
assert eta>F('0.9994202') and eta_loss>F('0.9993882')
# SI example, not measured. L=.01m, mu=1e9Pa, rho=1000kg/m3, c=1000m/s
wl,_=sqrt_bounds(2*alpha/ph**2);_,wh=sqrt_bounds(2*alpha/pl**2)
flo=100000*wl/(2*ph);fhi=100000*wh/(2*pl)
bl,_=sqrt_bounds(1+beta);_,bh=sqrt_bounds(1-beta)
band=flo*(bl-bh)
Pcoef=F(10**12)*gamma*wl/2
Pout=eta_loss*Pcoef*F(1,10**12)
assert flo>2345 and fhi<2346 and band>F('2.345') and Pout>F('0.000986')
Zlo=10**7*gamma/(100000*wh);Zhi=10**7*alpha/2/(100000*wl)
Mlo=F(1,1000)*pl**2/2;Mhi=F(1,1000)*ph**2/2
# Stronger two-rigid-coordinate even Ritz estimate.
q=F(1573,2378); assert q==F(1573,192)/(2*F(1573,192)-4)
Gstrong=(q-F(1,4))/2;gstrong=alpha*Gstrong
assert gstrong==F(5871,266336)
Ds=((beta+beta/(1-beta))/Gstrong+beta)/(1-beta);es=1-2*Ds**2
ls,_=sqrt_bounds(es);els=(ls-2*eps/(Gstrong*(1-beta)*(1-eps)))**2
Ps=F(10**12)*gstrong*wl/2;Pouts=els*Ps*F(1,10**12)
assert es>F('0.9997694') and els>F('0.9997499') and Pouts>F('0.0016236')
r={'scope':'Exact arithmetic for analytic embedded alternative; ideal leads/foundation and exact self-energy matching; not a physical measurement or the original doubled-cover geometry.','box_volume':str(v),'stress_squared_per_alpha_squared':str(stress_per_alpha2),'odd_compliance_coefficient':str(C),'alpha':str(alpha),'gamma_lower':str(gamma),'gamma_over_alpha_lower':str(G),'gamma_upper':str(alpha/2),'ground_spring_bounds':[str(alpha/4),str(5*alpha/8)],'beta':str(beta),'loss_budget':str(eps),'eta_lossless_exact':str(eta),'eta_lossless_display':float(eta),'eta_passive_lower':float(eta_loss),'nominal_SI':{'L_m':.01,'mu_Pa':1e9,'rho_kg_m3':1000,'omega_normalized_interval':[float(wl),float(wh)],'frequency_Hz_interval':[float(flo),float(fhi)],'bandwidth_Hz_lower':float(band),'terminal_mass_kg_interval':[float(Mlo),float(Mhi)],'lead_impedance_kg_per_s_interval':[float(Zlo),float(Zhi)],'center_incident_power_coefficient_W_per_m2_lower':float(Pcoef),'center_incident_amplitude_m':1e-6,'center_output_W_lower':float(Pout)}}
r['strong_rigid_Ritz']={'even_compliance_over_alpha_lower':str(q),'gamma_lower':str(gstrong),'G_lower':str(Gstrong),'lossless_floor':float(es),'passive_floor':float(els),'center_output_W_lower_at_1um':float(Pouts),'center_incident_power_coeff_W_per_m2_lower':float(Ps)}
p=Path(sys.argv[1]) if len(sys.argv)>1 else Path('results/r28_certificate.json');p.write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
