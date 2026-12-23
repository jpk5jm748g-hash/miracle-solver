#!/usr/bin/env python3
"""Equivalent ideal-transformer blueprint, passive frequency response and facility/protocol ledgers.
No fabricated transformer, CMOS PDK, cryogenic cooling curve, or full-wave solver is asserted.
"""
from pathlib import Path
import csv,json,math,glob
import numpy as np
from fractions import Fraction as F
P=Path(__file__).resolve().parent;R=50.;B=80e6;g=1.4;n=8;rows=list(csv.DictReader(open(P/'robust_filter.csv')));ls=R*g/(2*math.pi*B);cf=g/(R*2*math.pi*B);out=[]
for row in rows:
 f=float(row['fr_GHz'])*1e9;w=2*math.pi*f;cs=1/(w*w*ls);lf=1/(w*w*cf)
 out.append(dict(tone=int(row['tone']),fr_GHz=f/1e9,series_L_nH=ls/n**2*1e9,series_C_pF=cs*n**2*1e12,shunt_L_nH=lf*n**2*1e9,shunt_C_pF=cf/n**2*1e12,series_R_max_mohm=.1/n**2*1e3,shunt_G_max_nS=1e-5/n**2*1e9,series_Q_min=w*ls/.1,shunt_Q_min=w*cf/1e-5))
with open(P/'r09_scaled_components.csv','w') as f:w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
# Replace the two LC branches in the exact reference netlist by ideal lossless transformers.
# Primary voltage/current convention: v_p=n*v_s, i_p=i_load/n, VCVS current=-i_load.
lines=['* QCRYO R09 ideal transformer equivalence. Behavioral reference, not a physical transformer or executed SPICE.', '* Retains R08 common bus with dynamical harmonic qubit oscillators.']
orig=(P/'r08_common_bus.cir').read_text().splitlines()
for l in orig:
 if l.startswith(('Lf','Cf','Ls','Cs')):continue
 if l.startswith('.ac'):
  for row,z in zip(rows,out):
   j=z['tone'];f=z['fr_GHz']*1e9;w=2*math.pi*f
   lines.extend([f'Es{j} ss{j} 0 b{j} bus {1/n}',f'Fs{j} b{j} bus Es{j} {-1/n}',f'RsR{j} ss{j} ys{j} {.1/n**2:.16g}',f'LsR{j} ys{j} xs{j} {ls/n**2:.16g}',f'CsR{j} xs{j} 0 {n**2/(w*w*ls):.16g}',f'Ep{j} ps{j} 0 b{j} 0 {n}',f'Fp{j} b{j} 0 Ep{j} {-n}',f'LpR{j} ps{j} 0 {n**2/(w*w*cf):.16g}',f'CpR{j} ps{j} 0 {cf/n**2:.16g}',f'RpR{j} ps{j} 0 {n**2/1e-5:.16g}'])
 lines.append(l)
(P/'r09_scaled_bus.cir').write_text('\n'.join(lines)+'\n')
# Algebraic independent comparison of full bus input admittance and reflection.
# Each branch: shunt qubit oscillator, resonator capacitance & inductance, Cqr and Cp,
# shunt filter, series filter. Frequency values exactly at lossless poles avoided.
maxS=0.;maxY=0.;freq=np.linspace(4.900017,7.199983,23001)*1e9
for ff in freq:
 w=2*np.pi*ff;Y0=0j;Y1=0j
 for row in rows:
  f=float(row['fr_GHz'])*1e9;w0=2*np.pi*f;cc=float(row['Cqr_fF'])*1e-15;cp=float(row['Cport_fF'])*1e-15;cg=float(row['Cground_pF'])*1e-12;lr=1/((cg+cc+cp)*w0*w0);lq=float(row['Lq_harmonic_nH'])*1e-9;cq=86.819e-15-cc
  yq=1j*(w*cq-1/(w*lq));yr=1j*(w*cg-1/(w*lr))+1/(1/(1j*w*cc)+1/yq);Yb=1/(1/(1j*w*cp)+1/yr)
  cs=1/(w0*w0*ls);lf=1/(w0*w0*cf)
  # Include stipulated loss caps, both exactly impedance-transformed.
  z=.1+1j*(w*ls-1/(w*cs));y=1e-5+1j*(w*cf-1/(w*lf));zz=n*n*(.1/(n*n)+1j*(w*(ls/n**2)-1/(w*(cs*n**2))));yy=n*n*(1e-5/(n*n)+1j*(w*(cf/n**2)-1/(w*(lf*n**2))))
  Y0+=1/(z+1/(Yb+y));Y1+=1/(zz+1/(Yb+yy))
 S0=(1-R*Y0)/(1+R*Y0);S1=(1-R*Y1)/(1+R*Y1);maxS=max(maxS,abs(S0-S1));maxY=max(maxY,abs(Y0-Y1))
# Round accounting with both uniform total hazards and disjoint diagnostic local branch errors.
gate=F('.0000003946');tg=F('480e-9');tr=F('799.155e-9');t=tg+tr;N=48;dec=json.load(open(P/'r09_decoder.json'))['rows'];local=[json.load(open(f)) for f in sorted(glob.glob(str(P/'r09_qnd_t*_L12_J3_dt0.5_K5.json')))];assert len(local)==12
# local errors are diagnostics, not a bound. Use a separately specified 100/s OTHER loss to avoid double count.
pnom=4*sum(max(x['tail_end_branch_error']) for x in local);budget=[]
for x in dec:
 pg=F(x['assignment_upper_exact_fraction']);base=144*gate+pg+N*100*t+N*tg/F('.04');slack=F('.01')-base
 budget.append(dict(eta=x['eta'],base_uniform_error_upper=float(base),remaining_error_budget=float(slack),per_edge_spectator_error_if_all_slack=float(slack/144),per_edge_avg_spectator_Hz_if_all_slack=float(slack/144/(F('6.283185307179587')*F('80e-9'))),per_qubit_extra_readout_error_if_all_slack=float(slack/N),nominal_additional_local_sum=pnom,nominal_uniform_plus_local=float(base)+pnom))
wall=json.load(open(P/'r08_ledger.json'));thermal=json.load(open(P/'r06_budget.json'))['thermal'];ledger=[]
for x,y in zip(wall['rows'],thermal):
 cold_W=x['edge_cold_energy_if_all_margin_J']*144/wall['round_s'];ledger.append(dict(cryo=x['cryo'],controller_mW=x['controller_mW'],wall_W=x['wall_W'],round_energy_J=x['wall_W']*float(t),energy_per_attempted_CZ_J=x['wall_W']*float(t)/144,extra_4K_W=y['margin_4K_W'],extra_20mK_W=cold_W,edge_cold_J=cold_W*float(t)/144))
res=dict(round_s=float(t),rounds_per_s=float(1/t),max_S11_difference=maxS,max_admittance_difference_S=maxY,frequency_samples=len(freq),components=out,protocol=budget,facility=ledger,cryo_extra_wall_break_even_W=ledger[0]['wall_W']-ledger[2]['wall_W'],scope='Ideal transformer identity, floating nominal AC cross-check; no physical transformer, receiver membership, spectator, PDK, or cooling curve. Local low-cutoff branch sum diagnostic only.')
(P/'r09_system.json').write_text(json.dumps(res,indent=2));print(json.dumps({k:v for k,v in res.items() if k!='components'},indent=2),flush=True)
