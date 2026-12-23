"""Exact rational tests of clipped-constant energy and feasibility formulas."""
from fractions import Fraction as F
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
# dimensionless T=1 and slope S; c <= min(V,S/2), area c-c^2/S.
rows=[]
for S in range(1,9):
    for j in range(1,33):
        c=F(S*j,64); T=F(1); A=c*T-c*c/S
        E=c*c*T-4*c**3/(3*S)
        ramp=c/S; E_direct=2*S*S*ramp**3/3+c*c*(T-2*ramp)
        A_direct=S*ramp*ramp+c*(T-2*ramp)
        assert A==A_direct and E==E_direct and E>=A*A/T
        assert 2*ramp<=T
        rows.append(dict(S=S,c=str(c),A=str(A),integrated_energy=str(E)))
# Example in SI: area=1e-9 V s, T=100ns, slope=1e6 V/s, Vmax=.02 V.
T=F(1,10**7); S=F(10**6); A=F(1,10**9); V=F(1,50); R=F(50)
assert V<=S*T/2 and A<=V*T-V*V/S
# Bisection for smallest plateau height; energy monotone in c on [0,S*T/2].
lo=F(0);hi=V
for _ in range(80):
    m=(lo+hi)/2
    if m*T-m*m/S<A:lo=m
    else:hi=m
fun=lambda c: (c*c*T-4*c**3/(3*S))/R*10**12
out=dict(cases=len(rows),exact_checks=rows,example=dict(plateau_voltage_lower=str(lo),plateau_voltage_upper=str(hi),energy_pJ_lower=str(fun(lo)),energy_pJ_upper=str(fun(hi)),energy_pJ_decimal=float(fun(hi)),peak_voltage_V=float(hi),area_Vs=str(A),slope_V_per_s=int(S)),scope='Ideal resonant commuting X gate; slew and amplitude limits, not strict Fourier bandlimit or total wall-plug energy.')
(ROOT/'data/r06_energy_slew_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
print('256 exact checks; example energy (pJ):',float(fun(lo)),float(fun(hi)))
