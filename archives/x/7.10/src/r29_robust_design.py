"""Rational robust match, conditional passive band and nominal SI stress budgets."""
from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path

def sq(x,den=10**30):
 n=isqrt(x.numerator*den*den//x.denominator);return F(n,den),F(n+1,den)
pl,ph=F('3.141592653589793238462643383279'),F('3.141592653589793238462643383280')
R=json.loads(Path('results/r29_polynomial_high_certificate.json').read_text());rows=R['rows']
P0,P1,M0,M1=map(F,['0.07268','0.10697','0.00111','0.01729'])
assert P0<=F(rows[0]['lower_exact'])<=F(rows[0]['upper_exact'])<=P1
assert M0<=F(rows[1]['lower_exact'])<=F(rows[1]['upper_exact'])<=M1
K=F('0.03505');Z=F('0.03574');alpha=F(3,28);beta=F(1,1000);eps=F(1,10**6)
assert M1<K<P0
def eta(P,M):
 a=P-K;b=K-M;return Z*Z*(a+b)**2/((a*a+Z*Z)*(b*b+Z*Z))
corners=[eta(P,M) for P in (P0,P1) for M in (M0,M1)];eta0=min(corners)
Xmax=max(P1-K,K-M0)
D=(alpha*(beta+beta/(1-beta))/Z+beta*Xmax/Z)/(1-beta)
Dloss=2*alpha*eps/(Z*(1-beta)*(1-eps))
amp=sq(eta0)[0]-2*D-Dloss
assert amp>0
etaband=amp**2
assert eta0>F('0.9135') and etaband>F('0.88')
# Physical normalization. Dimensionless beta band, center z0=delta=2alpha/pi^2.
z0lo,z0hi=2*alpha/ph**2,2*alpha/pl**2
wl,wh=sq(z0lo)[0],sq(z0hi)[1];Wlo=10**5*wl;Whi=10**5*wh
Zlo=10**7*Z/Whi;Zhi=10**7*Z/Wlo
ar=F(1,10**6);Ein=F(5,2)*10**9;rho=1000
clo,chi=sq(Ein/rho)
Alo,Ahi=Zlo/(rho*chi),Zhi/(rho*clo)
rlo,rhi=sq(Alo/ph)[0],sq(Ahi/pl)[1]
Pout=etaband*Zlo*Wlo**2*(1-beta)*ar**2/2
Ffactor=1+(eps/(1-eps))**2
Vmin=pl**2*F(1,10**6)
stress=sq(5*10**9*4*(10**7*alpha)*ar**2*Ffactor/Vmin)[1]
bodydisp=ar*sq(2*Ffactor/(1-beta))[1]
attach=2*ar*sq(Ffactor)[1];force=10**7*alpha*attach
rodstress=2*rho*chi*Whi*sq(1+beta)[1]*ar
assert Pout>F('0.0022') and stress<47000 and rodstress<47000 and force<F('2.15')
r={'scope':__doc__,'sigma_even_outer':[str(P0),str(P1)],'sigma_odd_outer':[str(M0),str(M1)],'K_fixed':str(K),'Z_center_radiation_fixed':str(Z),'center_eta_lower_exact':str(eta0),'center_eta_lower':float(eta0),'passive_band_eta_lower_exact':str(etaband),'passive_band_eta_lower':float(etaband),'beta':str(beta),'loss_relative_bound':str(eps),'nominal_SI':{'ground_spring_N_m':float(10**7*K),'lead_impedance_kg_s':[float(Zlo),float(Zhi)],'ideal_extensional_rod_radius_m':[float(rlo),float(rhi)],'rod_E_Pa':float(Ein),'center_frequency_Hz':[float(Wlo/(2*ph)),float(Whi/(2*pl))],'foundation_body_stiffness_N_m4_upper':float(2*rho*Whi**2),'port_mass_kg_interval':[float(pl**2/2000),float(ph**2/2000)],'band_output_W_lower':float(Pout),'body_RMS_Frobenius_stress_Pa_upper':float(stress),'body_RMS_displacement_m_upper':float(bodydisp),'each_port_RMS_mismatch_m_upper':float(attach),'each_port_resultant_force_N_upper':float(force),'ideal_rod_axial_stress_Pa_upper':float(rodstress)}}
Path('results/r29_robust_design.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
