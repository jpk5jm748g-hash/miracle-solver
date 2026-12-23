"""Analytical passive gate fault traces; synthetic RC and thermal constants only."""
from math import exp, expm1, log10
from pathlib import Path
import csv,json
P=Path(__file__).resolve().parent
V=2.; rg=99e6; cg=100e-12; G=21e-6; Cth=120e-9; Pother=1e-6+2*.01**2/(4*99900)
E=cg*V*V/2+30e-12*.01**2; upper=(Pother+V*V/(4*rg))/G+E/Cth
initial=(Pother+2e-10)/G; a=G/Cth
rows=[]; extrema=[]
def conv(a,k,t):
    if abs(a-k)<1e-10*max(a,k): return t*exp(-a*t)
    # Algebraically stable when one decay is very fast.
    if a>k: return exp(-k*t)*(-expm1(-(a-k)*t))/(a-k)
    return exp(-a*t)*(-expm1(-(k-a)*t))/(k-a)
for rf in (1.,100.,1e4,1e6,99e6,1e9,20e9):
    vf=V*rf/(rg+rf); d=V-vf; k=(1/rg+1/rf)/cg
    def sample(t):
        v=vf+d*exp(-k*t); p=v*v/rf
        th=initial*exp(-a*t)+(Pother+vf*vf/rf)/G*(-expm1(-a*t))+(2*vf*d*conv(a,k,t)+d*d*conv(a,2*k,t))/(rf*Cth)
        return v,p,th
    ts=[0.]+[10**(-12+j*12/600) for j in range(601)]
    mx=0.
    for t in ts:
        v,p,th=sample(t); mx=max(mx,th); assert th<=upper+1e-12
        rows.append([rf,t,v,p,th,upper])
    extrema.append({'fault_ohm':rf,'sampled_peak_K':mx,'analytic_uniform_bound_K':upper})
with (P/'thermal_trace.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['fault_ohm','t_s','gate_V','fault_W','lumped_rise_K','analytic_uniform_bound_K']);w.writerows(rows)
print(json.dumps({'status':'PASS synthetic analytic traces, not hardware or SPICE','cases':extrema,'rows':len(rows)},indent=2))
