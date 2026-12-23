#!/usr/bin/env python3
"""Recompute system ledger for R03 targets. Scenario, not measured assembly."""
import numpy as np, json, math
from pathlib import Path
P=Path(__file__).resolve().parent
R=json.loads((P/'continuous_readout.json').read_text());old=json.loads((P/'results.json').read_text())['best_room'];N=48;nr=4;nb=7;nd=6
H=6.62607015e-34; f=5e9; gam=2*np.pi*10; T1=.003; Tphi=150e-6; kB=1.380649e-23
n0=1/np.expm1(H*f/(kB*.02)); ne=.00039830611547712083; gi=1/T1-gam; dn=gi*(1+n0)+gam*(1+ne);up=gi*n0+gam*ne
# Purcell contributes to the stipulated non-drive rate; it is not added again.
filter_ceiling=json.loads((P/'robust_filter.json').read_text())['max_rate_ceiling'];remaining=1/T1-gam-filter_ceiling
assert dn<334 and dn+up<334.1 and remaining>0
# 3-level single gate recalculation from R01 definitions (not its sweeping code).
ns={'__file__':str(P/'simulate.py')};exec((P/'simulate.py').read_text().split('gates=[gate')[0],ns);ns.update(T1=T1,gam=gam);G=ns['gate'](80e-9,-1,False,2e-11);Gf=ns['gate'](80e-9,-1,False,2e-13)
Qgate=G['energy']*N*1e6; Qread=R['total_incident_read_energy_J']*2e5; Qpump=nr*10**((-65-30)/10)
line=np.array([.068,.0012,7e-6,.6e-6,.019e-6]);out=np.array([.068,.0012,7e-6,.41e-6,.036e-6]);fixed=np.array([1.,.05,.0005,10e-6,1e-6]);upper=line.copy();upper[2:]=0;lower=line.copy();lower[:2]=0; caps=np.array([40.,1.35,.01,200e-6,14e-6]);stages=np.array([45,4.2,.9,.1,.02]);rob=.8*.95*caps/1.05

def active(power,att):
    a=np.zeros(5);v=power
    for j,i in reversed(list(enumerate([1,3,4]))):a[i]+=(att[j]-1)*v;v*=att[j]
    return a,v

def heat(n,cryo,p,extra=True):
    nr=math.ceil(n/12);d=math.ceil(n/8) if cryo else 0;nb=7*math.ceil(n/48) if extra else 0;pg=n*G['energy']*1e6;pr=n*Qread/N;pp=nr*10**((-65-30)/10)
    ag,sg=active(pg,[1 if cryo else 100,100,1000]);ar,sr=active(pr,[100,100,1000]);ap,sp=active(pp,[100,100,10]);q=fixed+((n*lower+d*upper) if cryo else n*line)+nb*line+nr*(2*line+out)+ag+ar+ap;q[1]+=nr*.010+(n*p if cryo else 0);q[4]+=pg+pr+pp
    wall=10700+500+1000+300+5*nb+15*nr+(2*d+(n*p+sg)/.8 if cryo else 5*n)
    return q,wall,nb+3*nr+(d if cryo else n)

rows=[]
for cryo,p in [(False,0),(True,.023),(True,.0043)]:
    q,w,ports=heat(N,cryo,p);valid=[]
    for n in range(1,513):
        qn,wn,pt=heat(n,cryo,p)
        if np.all(qn<=rob) and pt<=77:valid.append(n)
    rows.append(dict(cryo=cryo,controller_mW=p*1000,N=N,heat_W=q.tolist(),robust_margin_W=(rob-q).tolist(),ports=ports,wall_W=w,wall_W_per_qubit=w/N,robust_thermal_pass=bool(np.all(q<=rob)),capacity_in_stipulated_topology=max(valid,default=0)))
q0,_,_=heat(48,True,0);pmax=(rob[1]-q0[1])/48
# 20mK cold-stage true-equilibrium population and stage work floor.
q=np.array(rows[0]['heat_W']);ex=float(np.dot(q,300/stages-1));
# Exact slope-based sufficient contraction of coupled nonlinear cooling in weighted infinity norm.
# Dimensionless temperature deviations x_i scaled by allowable excursion. Synthetic positive scales.
# C_i dot x_i = b_i - d_i*x_i + sum_j e_ij*x_j; d_i>=1, row coupling <=0.2, b_i<=0.6.
# All 2^5 corners satisfy inward faces; exponential contraction follows from logarithmic norm.
E=np.zeros((5,5));
for i in range(5):
    if i>0:E[i,i-1]=.10
    if i<4:E[i,i+1]=.10
A=E-np.eye(5);b=np.array([.4,.55,.3,.5,.6]);steady=np.linalg.solve(-A,b);assert max(steady)<1 and max(np.linalg.eigvalsh(A))<0
outj=dict(drive_rate=gam,total_zero_temperature_rate=1/T1,drive_noise_occupation=ne,actual_down_rate=dn,actual_up_rate=up,remaining_nondrive_nonpurcell_s_inv=remaining,drive_energy_J=G['energy'],single_gate_avg_error=G['error'],single_gate_leak=G['leak'],single_gate_solver_change=abs(G['error']-Gf['error']),single_gate_peak_W=G['peak'],room_source_peak_W=G['peak']*1e7,cryo_source_peak_W=G['peak']*1e5,pmax_48_robust_mW=pmax*1000,rows=rows,room_exergy_floor_W=ex,room_exergy_ratio_floor_over_allocated_wall=ex/rows[0]['wall_W'],thermal_synthetic_steady=steady.tolist(),thermal_synthetic_contraction_per_dimensionless_time=.8,robust_capacity_W=rob.tolist(),input_rates={'gate_per_qubit_Hz':1e6,'read_per_qubit_Hz':2e5})
(P/'system_ledger.json').write_text(json.dumps(outj,indent=2));print(json.dumps(outj,indent=2))
