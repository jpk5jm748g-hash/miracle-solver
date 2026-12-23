#!/usr/bin/env python3
"""Independent R03 symbolic identities and nominal arithmetic. No external solver."""
from pathlib import Path
import json, math, sys
import sympy as s
from scipy.constants import c, hbar, epsilon_0, h
P=Path(__file__).resolve().parent
A,B,r,U,V=s.symbols('A B r U V',positive=True)
f=A*r*(B-r)/(B*(r+1)*(A+r+1))
# For every feasible r, the scalar critically loaded device saturates the cut relaxation.
V0=B/r-1; U0=1+A/(1+B/(1+V0))
eta=4*A*B*U*V/(U*V+(1+B)*U+(1+A)*V+1+A+B)**2
assert s.factor(eta.subs({U:U0,V:V0},simultaneous=True)-f)==0
# AM-GM witness U*V=1+A+B and (1+B)*U=(1+A)*V.
# Verify algebra without square-root branch ambiguities, using positive variables.
x,y=s.symbols('x y',positive=True)
# numerical design values, exact rational equal budgets
al=be=900000
eta_star=al*be/(math.sqrt((1+al)*(1+be))+math.sqrt(1+al+be))**2
assert abs(eta_star-0.9970230163360464)<1e-14
# loss decomposition for scalar critically loaded witness
kappa_e=.641003e6*2*math.pi; kappa_o=64.170732e6*2*math.pi; kappa_p=kappa_o; g3=1e5*2*math.pi
# Damped quantum pump error (vacuum other inputs, finite signal photon support).
delta=2*g3*g3/(kappa_p*kappa_o)
L=json.loads((P/'results_r02.json').read_text())
passive=L['global_band_external_loading']['eta_lower']
forward_distance=math.sqrt(2*delta); reverse_distance=math.sqrt(8*delta)
Ff=1-(math.sqrt(1-passive)+forward_distance)**2
Fr=1-(math.sqrt(1-passive)+reverse_distance)**2
# Construct an exact reference T^3 resonance in a nondispersive optical model.
rho=3260.; ce=395e9; ep=1.55; eps=9.5*epsilon_0; cd=ce+ep**2/eps; vs=math.sqrt(cd/rho)
nu_m=5e9; Om=2*math.pi*nu_m; nu_s=c/1550e-9; W=nu_s/nu_m
Qguess=(c/(2.1*vs))**2/(2*W-1); Q=2*round((Qguess-1)/2)+1; m=(Q-1)//2
vl=vs*math.sqrt(Q*(2*W-1)); n=c/vl
q=Om/vs; k0=q/Q; kp=(2*math.pi*(nu_s-nu_m))/vl; ks=2*math.pi*nu_s/vl
ky=math.sqrt(kp**2-(m*k0)**2); Lx=2*math.pi/k0; Ly=2*math.pi/ky; Lz=1e-6; vol=Lx*Ly*Lz
assert abs(math.hypot((m+1)*k0,ky)/ks-1)<1e-14
mass=rho*vol/2; xz=math.sqrt(hbar/(2*mass*Om)); p=.1
bare_g3=n*n*p*math.sqrt((2*math.pi*nu_s)*(2*math.pi*(nu_s-nu_m)))*q*xz/4/(2*math.pi)
bare_ge=ep*q/(2*math.sqrt(eps*rho))/(2*math.pi); fcap=(150000/bare_ge)**2
assert 0<fcap<1 and 2*bare_ge<nu_m
# Exact dual rail success probability from pure loss then quantum-limited amplifier.
lam,n0=s.symbols('lam n0',nonnegative=True); G=1+n0
survive=lam/G**3; replace=2*(1-lam)*n0/G**3; success=survive+replace
assert s.simplify(success-(lam+2*(1-lam)*n0)/G**3)==0
assert s.simplify(success.subs(n0,0)-lam)==0
# Logical depolarizing channel Pauli weights: P_I=1-3epsilon/4, P_X,Y,Z=epsilon/4.
rail=[]
for direction in ('forward','reverse'):
    t=L['full_'+direction]['eta_lower']; noise=L['full_'+direction]['noise_upper']; ga=1+noise; lt=t/ga
    ppass=(lt+2*(1-lt)*noise)/ga**3; dep=2*(1-lt)*noise/(lt+2*(1-lt)*noise)
    weights=[1-3*dep/4]+[dep/4]*3
    H=-sum(w*math.log2(w) for w in weights if w>0)
    rail.append(dict(direction=direction,success=ppass,logical_depolarization=dep,conditional_entanglement_fidelity=weights[0],achievable_qubits_per_two_modes=max(0,2*ppass-1-ppass*H)))
# Exact rational certificates for conservative roundings (no floating log evaluation needed).
from fractions import Fraction as F
from math import isqrt
etaL=F(L['global_band_external_loading']['eta_lower_exact'])
d=2*F(100000)**2/F(64170732)**2  # all 2*pi cancel
assert d < F(485687,10**11)
def sqrt_up(x,scale=10**12):
    t=(x.numerator*scale*scale+x.denominator-1)//x.denominator
    return F(isqrt(t-1)+1 if t else 0,scale)
f_cert=1-(sqrt_up(1-etaL)+sqrt_up(2*d))**2
r_cert=1-(sqrt_up(1-etaL)+sqrt_up(8*d))**2
assert f_cert>F('0.99497543') and r_cert>F('0.99452387')
for row in rail:
    ref=L['full_'+row['direction']]; eta=F(ref['eta_lower_exact']); nr=F(ref['noise_upper_exact']); G=1+nr; lam=eta/G
    pp=(lam+2*(1-lam)*nr)/G**3; r=F(3,4)*2*(1-lam)*nr/(lam+2*(1-lam)*nr)
    # H4 <= r log2(3e/r), increasing at r<1. e<3, so use rbar and exact power of two.
    rbar=F('0.000001754') if row['direction']=='forward' else F('0.000002436')
    assert r<rbar; k=23 if row['direction']=='forward' else 22
    assert 9/rbar<2**k
    ci=2*pp-1-pp*k*rbar
    row.update(success_exact=str(pp),logical_entanglement_fidelity_exact=str(1-r),achievable_rate_rational_lower=float(ci),achievable_rate_rational_lower_exact=str(ci))
    assert ci>F('0.98872' if row['direction']=='forward' else '0.98803')
# Counting all pump photons in 100 us as possible leakage; mode-matched filtering may be much better.
photons=L['pump']['resonant_W']*1e-4/(h*(nu_s-nu_m)); extinction=10*math.log10(photons/1e-4)
report={'status':'analytic theorems with local symbolic checks; floating nominal evaluations, not device measurements', 'python':sys.version.split()[0], 'sympy':s.__version__, 'network':{'A':al,'B':be,'eta_star':eta_star,'passive_band_witness':passive,'gap':eta_star-passive},'pump_quantization_vacuum_N1':{'delta_forward':delta,'delta_forward_exact':str(d),'target_fidelity_forward_rational_lower_exact':str(f_cert),'target_fidelity_reverse_rational_lower_exact':str(r_cert),'delta_reverse':4*delta,'purified_distance_forward_upper':forward_distance,'purified_distance_reverse_upper':reverse_distance,'target_fidelity_forward_lower':Ff,'target_fidelity_reverse_lower':Fr},'periodic_reference':{'Q':Q,'m':m,'index_design':n,'sound_speed_m_per_s':vs,'Lx_m':Lx,'Ly_m':Ly,'Lz_m':Lz,'volume_m3':vol,'mass_kg':mass,'x_zpf_m':xz,'photoelastic_coefficient_assigned':p,'g3_Hz':bare_g3,'pump_photons_for_1p5MHz':(1.5e6/bare_g3)**2,'bare_Ge_Hz':bare_ge,'Ceff_over_Cp_for_150kHz':fcap,'signal_wavelength_m':1550e-9},'dual_rail':rail,'pump_filter':{'incident_photons_100us':photons,'extinction_dB_for_leak_1e-4':extinction}}
(P/'results_r03.json').write_text(json.dumps(report,indent=2)+'\n'); print(json.dumps(report,indent=2))
