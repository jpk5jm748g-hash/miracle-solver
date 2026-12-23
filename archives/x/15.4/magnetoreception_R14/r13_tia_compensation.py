"""Guarded TIA compensation: second-pole model, robust stability and crossover bound.
Preserves R13's initial low-phase-margin result. No vendor macro-model execution.
"""
from fractions import Fraction as F
import json,itertools,math,csv
import numpy as np
from pathlib import Path
# Add 150 pF nominal C0G at the summing node, included in total Cin 145..260 pF.
# Independent bounds on GBW and second pole are requirements on fitted amplifier models.
RF=(F(9900000),F(10100000));CF=(F(15105,10**15),F(16695,10**15));CI=(F(145,10**12),F(260,10**12));ft=(500000,3000000);f2=(500000,5000000)
# B=Rf Cf > tau2 ensures Routh cubic determinant positivity.
Bmin=RF[0]*CF[0];assert Bmin>F(1,3000000)
# At f=10k, |A| >= ft_min/f / sqrt(1+(f/f2min)^2) > 49;
# |NG| <= 1+Cin_max/Cf_min <19, so crossover is above 10 kHz.
assert 1+CI[1]/CF[0]<19
# Magnitude of loop decreases strictly with f (all three factors monotonic).
# f>=10k implies w B >9, so |NG| >= (1+Cin_min/Cf_max)*9/sqrt(82) > 9.6.
assert ((1+CI[0]/CF[1])*9)**2>F(96,10)**2*82
fmax=F(ft[1],1)/F(96,10);assert fmax==312500
# PM >= 90 - atan(0.625) - atan(1/9). Certify > 50 degrees via atan sum.
# tan(atan(5/8)+atan(1/9))=(5/8+1/9)/(1-5/72)=53/67<tan(40deg).
# Use alternating atan series exact bound: atan(x)<=x-x^3/3+x^5/5 for 0<x<1.
x=F(5,8);y=F(1,9);up=lambda q:q-q**3/3+q**5/5
# pi>3.14159; 40deg in radians=2*pi/9.
assert up(x)+up(y)<F(2,9)*F(314159,100000)
rows=[]
for R,Cf,Cin,g,p in itertools.product(RF,CF,CI,ft,f2):
 R,Cf,Cin=map(float,(R,Cf,Cin));w=2*np.pi*g;t=1/(2*np.pi*p);A=R*(Cf+Cin);B=R*Cf;poly=[t*A,A+t,1+w*B,w];pole=np.roots(poly);assert np.max(pole.real)<0
 f=np.logspace(2,7,10000);s=2j*np.pi*f;ol=w/(s*(1+s*t))*(1+s*B)/(1+s*A);ix=np.flatnonzero(abs(ol)<=1)[0];pm=180+np.angle(ol[ix],deg=True);rows.append(dict(Rf=R,Cf=Cf,Cin=Cin,GBW_Hz=g,second_pole_Hz=p,max_pole_real_s_1=float(max(pole.real)),phase_margin_grid_deg=float(pm),crossover_grid_Hz=float(f[ix])))
out=dict(cases=len(rows),compensation_C0G_nominal_pF=150,total_Cin_pF=[145,260],initial_grid_min_deg=json.load(open('r13_hardware.json'))['TIA']['min_grid_margin_deg'],new_grid_min_deg=min(a['phase_margin_grid_deg'] for a in rows),exact_model_phase_margin_lower_deg=50,crossover_upper_Hz=float(fmax),status='strict analytic 50-degree lower bound over declared two-pole model; real vendor parasitics not validated')
with open('r13_tia_compensated_corners.csv','w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
Path('r13_tia_compensation.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
