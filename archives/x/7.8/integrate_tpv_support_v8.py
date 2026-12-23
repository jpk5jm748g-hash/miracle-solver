#!/usr/bin/env python3
"""Couple the certified optical model to a separate hot-side reduced support.
All geometry box bounds use Fraction arithmetic; material/pressure assumptions
are stipulated, not experimental or full thermoelastic certification.
"""
from fractions import Fraction as F
from pathlib import Path
import json, math
import advance_v7 as v7
from advance_v8 import EP_L,EP_U,CP_L,CP_U
ROOT=Path(__file__).resolve().parent
cert=json.loads((ROOT/'tpv_v8_certificate.json').read_text()); rows=cert['designs'];win=next(r for r in rows if [r['plasma_eV'],r['damping_eV']]==cert['best_certified_lower_design'])
# Safe outward integer rounding of the already outward displayed optical enclosures.
Plo=F(math.floor(win['evaluated_power_W_m2'][0])); P20u=F(math.ceil(cert['global_discrete_max_net_power_W_m2'][1])); Qlo=F(math.floor(win['radiative_heat_W_m2'][0]));Qhi=F(math.ceil(win['radiative_heat_W_m2'][1])); V=F(str(win['evaluated_voltage_V']));jnr_lo=F(math.floor(win['nonradiative_current_A_m2'][0]));jnr_hi=F(math.ceil(win['nonradiative_current_A_m2'][1]));aux=F(500);etaC=F(7,10)
E=F('2e11');kap=F(3);dt=F(700);w=F('1e-7');alpha=F('3e-6');dc=F('1e-9');db=F('1e-9');dT=F('4e-9');lmin=F('2e-7');sigma=F('5e8');cap=F('.05');D=F('4e11')*F('1e-6')**3/(12*(1-F('.2')**2));p0=F(10000);patch=F('.3');aspect=800
th=dT/(alpha*dt)
def box(a,b):
    X=a/F(10**9);Y=b/F(10**9);La=aspect*X;Lb=aspect*Y;Pa=La+2*w;Pb=Lb+2*w
    pl=CP_L/Y**4+EP_L*patch**2/(2*Y**2)+p0;pu=CP_U/X**4+EP_U*patch**2/(2*X**2)+p0
    fl=pl*La**2;fu=pu*Lb**2;b0,_=v7.sqrt_bounds(v7.PI_L**2*E*w**4/(6*fu));_,b1=v7.sqrt_bounds(v7.PI_U**2*E*w**4/(6*fl))
    ll=min(4*E*w*w*dc/fu,b0,th);lu=min(4*E*w*w*dc/fl,b1,th)
    bl=pl*La**4/(36*D);bu=pu*Lb**4/(36*D);fa=(La/Pa)**2;fb=(Lb/Pb)**2;deru=4*CP_U/X**5+EP_U*patch**2/X**3
    return locals()
def fscale(x):
    f=(aspect*x/(aspect*x+200))**2;return f,f*(20/(x+14))**2

def candidate(x):
    b=box(x,x);l=F(int(b['ll']*10**9),10**9)
    comp=b['fu']*l/(4*E*w*w);buck=v7.PI_L**2*E*w**4/(12*l*l);contraction=b['deru']*(b['La']**4/(36*D)+l*b['La']**2/(4*E*w*w))
    if not (l>=lmin and b['bu']<=db and b['fu']/(4*w*w)<=sigma and 1-b['fa']<=cap and buck>=b['fu']/2 and comp<=dc and alpha*dt*l<=dT and contraction<1):return None
    f,s=fscale(x);P=s*(Plo+aux)-(f-s)*V*jnr_hi-aux;leak=4*w*w*kap*dt/(l*b['Pa']**2);Q=s*Qhi+leak;eta=P/Q
    return dict(x=x,nominal_gap_nm=x+7,maximum_gap_nm=x+14,plate_m=b['La'],pitch_m=b['Pa'],length_m=l,pressure_Pa=b['pu'],compression_m=comp,bending_m=b['bu'],thermal_drift_m=alpha*dt*l,buckling_safety=4*buck/b['fu'],contraction=contraction,stress_Pa=b['fu']/(4*w*w),power_lower_W_m2=P,heat_upper_W_m2=Q,leak_W_m2=leak,eff_lower=eta,exergy_eff_lower=eta/etaC,scale=s,active_fraction=f)

# For all P_rad20(V)>0, scale s(x) strictly decreases in this domain;
# area f increases and recombination loss is nonnegative. Thus max power at x=10 if feasible.
power=candidate(F(10));assert power and power['power_lower_W_m2']>0
f,s=fscale(F(10));Pup=s*(P20u+aux)-aux
competitor_upper=max(s*(F(math.ceil(r['power_W_m2'][1]))+aux)-aux for r in rows if r is not win)
assert power['power_lower_W_m2']>competitor_upper
# All-domain efficiency bound from P <= etaC Q_rad and a mandatory thermal bypass.
# Relax contraction when forming upper bounds, never when constructing lower witnesses.
N=3000;step=F(1,100);best=power;eu=F(0);ux=None
for i in range(N):
    a=F(10)+i*step;b=a+step;g=box(a,b)
    if g['bl']>db or g['lu']<lmin or g['fl']/(4*w*w)>sigma or 1-g['fb']>cap:continue
    _,sa=fscale(a);P=max(F(0),sa*(P20u+aux)-aux);leaklo=4*w*w*kap*dt/(g['lu']*g['Pb']**2)
    u=P/(P/etaC+leaklo)
    if u>eu:eu=u;ux=a
    c=candidate((a+b)/2)
    if c and c['eff_lower']>best['eff_lower']:best=c
assert eu>=best['eff_lower']>0
fmt=lambda x:{k:float(v) for k,v in x.items()}
out={'scope':'1000/300 K separate model-level TPV stack, same stipulated E/k/alpha supports but larger thermal drift budget; local QS optics only; pressure envelope stipulated; no full hot material, contact or real junction validation.','deltaT_K':700,'patch_V_max':.3,'pressure_imbalance_Pa':10000,'nominal_gap_uncertainty_nm':7,'voltage_witness_V':float(V),'net_power_global_interval_W_m2':[float(power['power_lower_W_m2']),float(Pup)],'net_power_global_exact':[str(power['power_lower_W_m2']),str(Pup)],'power_optimal_min_gap_nm':10,'emitter_discrete_winner_separated':True,'competitor_upper_W_m2':float(competitor_upper),'power_design':fmt(power),'max_efficiency_interval':[float(best['eff_lower']),float(eu)],'max_efficiency_exact':[str(best['eff_lower']),str(eu)],'max_exergy_efficiency_interval':[float(best['eff_lower']/etaC),float(eu/etaC)],'efficiency_witness':fmt(best),'eff_upper_cell_nm':float(ux),'boxes':N,'notes':'The efficiency upper bound is a thermodynamic relaxation, not a tight extremum; the lower witness uses the optical 20nm optimum voltage at the discrete winning emitter. Positive support heat leak penalizes conversion; it is not electrical output.'}
(ROOT/'tpv_support_v8.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
