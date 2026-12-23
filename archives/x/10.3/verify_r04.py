#!/usr/bin/env python3
"""R04: rational log/square-root enclosures and independent algebraic checks.
No specialized external solver or device simulation is claimed."""
from fractions import Fraction as F
from math import isqrt, sqrt, pi
from pathlib import Path
import json, sys, math
P=Path(__file__).resolve().parent
R2=json.loads((P/'results_r02.json').read_text()); R3=json.loads((P/'results_r03.json').read_text())
# Weighted resource optimum, verified by a polynomial identity (no CAS needed).
# For d0=a^2,d1=b^2, (d0*(1-t)+d1*t)-(a+b)^2*t*(1-t)=((a+b)*t-a)^2.
for a,b,t in [(F(2),F(3),F(2,5)),(F(7),F(11),F(1,3)),(F(1),F(1),F(1,2))]:
    assert a*a*(1-t)+b*b*t-(a+b)**2*t*(1-t)==((a+b)*t-a)**2
# Conservative rational arithmetic for finite-time protocol.
def sqrt_interval(x, scale=10**15):
    k=isqrt(x.numerator*scale**2//x.denominator); lo=F(k,scale)
    return lo, lo if lo*lo==x else F(k+1,scale)
eta=F(R2['global_band_external_loading']['eta_lower_exact']); T=F(1,500); wait=F(1,50); total=T+wait
spec=F(1,3)/(5000*T)**4
# exp(4*pi)>250000 via pi>3.14159 and positive series.
x=4*F('3.14159'); term=F(1); partial=term
for k in range(1,45): term=term*x/k; partial+=term
assert partial>250000
late=F(1,250000); etat=eta*(1-spec)-late
delta=2*F(100000)**2/F(64170732)**2
# Baths: internal microwave and mechanical only; all unused signal ports vacuum.
# pi<22/7, n <= 6.2e-6 (specified engineering cap).
thermal=3*total*2*F(22,7)*1100*F('0.0000062')
pulses={}
for name,mult in [('forward',1),('reverse',4)]:
    dist=sqrt_interval(1-etat)[1]+sqrt_interval(2*mult*delta)[1]
    fv=1-dist**2; ft=fv-thermal
    assert ft>F('0.99')
    pulses[name]={'vacuum_fidelity_lower':float(fv),'thermal_fidelity_lower':float(ft),'thermal_fidelity_lower_exact':str(ft)}
# Exact logarithm bounds via atanh series with binary range reduction.
def ln_unit(x,N=44):
    assert 1<=x<=2
    z=(x-1)/(x+1); z2=z*z; power=z; val=F(0)
    for k in range(N): val+=2*power/(2*k+1); power*=z2
    return val,val+2*power/((2*N+1)*(1-z2))
L2=ln_unit(F(2))
def log2_interval(x):
    assert x>0
    k=0
    while x<1: x*=2; k-=1
    while x>2: x/=2; k+=1
    l,u=ln_unit(x)
    return F(k)+l/L2[1],F(k)+u/L2[0]
def ent_bounds(x):
    if not x:return F(0),F(0)
    l,u=log2_interval(1+x); a,b=log2_interval(x)
    return (1+x)*l-x*b,(1+x)*u-x*a
def rounded_interval(lo,hi,scale=10**8):
    return [float(F((lo*scale).__floor__(),scale)),float(F((hi*scale).__ceil__(),scale))]
cap={}
for name in ['forward','reverse']:
    d=R2['full_'+name]; t=F(d['eta_lower_exact']); n=F(d['noise_upper_exact']); N=n/(1-t)
    assert 0<N<t/(1-t)
    gl,gu=ent_bounds(N); l,u=log2_interval(t/(1-t)); pl,pu=log2_interval(1-t); tl,tu=log2_interval(t)
    low=l-gu; high=-pl-N*tl-gl
    gap=-(1+N)*tl
    assert high-low<F('0.0073')
    cap[name]={'environment_occupation':float(N),'Q_enclosure':rounded_interval(low,high),'analytic_gap_upper':float(gap),'gap_upper_exact_rational_rounded':rounded_interval(F(0),gap)[1]}
# Nominal oblique torus, evaluated independently using SI values from R03.
r=R3['periodic_reference']; c=299792458.; hbar=6.62607015e-34/(2*pi); rho=3260.; n=r['index_design']; vs=r['sound_speed_m_per_s']; om=2*pi*5e9; ws=2*pi*c/1550e-9; wp=ws-om
q=om/vs; kp=wp*n/c; ks=ws*n/c; kx=((ks-kp)*(ks+kp)-q*q)/(2*q); ky=sqrt(kp*kp-kx*kx)
assert abs(ks-kp)<q<ks+kp and abs(math.hypot(kx+q,ky)/ks-1)<1e-14
area=(2*pi)**2/(q*ky); Lz=2e-7; vol=area*Lz; xz=sqrt(hbar/(rho*vol*om)); g=n*n*.1*sqrt(ws*wp)*q*xz/(8*pi)
Ltarget=Lz*(g/1e5)**2
assert g>1e5
# Physical pump power and optical internal-Q specification are independent of ideal geometry.
report={'python':sys.version.split()[0],'oblique_reference_nominal':{'q_rad_per_m':q,'pump_kx_rad_per_m':kx,'pump_ky_rad_per_m':ky,'cell_area_m2':area,'Lz_m':Lz,'volume_m3':vol,'mass_kg':rho*vol/2,'g3_Hz':g,'gain_over_R03':g/r['g3_Hz'],'pump_photons_for_1p5MHz':(1.5e6/g)**2,'Lz_for_100kHz_m':Ltarget,'scope':'assigned nondispersive periodic continuum, no finite chip or loss certification'},'finite_pulse':{'duration_s':float(T),'readout_s':float(total),'spectral_tail_upper':float(spec),'late_tail_upper':float(late),'passive_eta_lower':float(etat),'thermal_trace_distance_upper':float(thermal),'directions':pulses},'unconstrained_reference_capacity':cap,'weighted_budget_identity':'exact rational sample checks; general identity proved in manuscript'}
(P/'results_r04.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
