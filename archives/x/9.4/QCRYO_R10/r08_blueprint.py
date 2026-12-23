#!/usr/bin/env python3
"""Nominal reference electrical netlists and stage ledger, not extracted layout."""
import json,csv,math
from pathlib import Path
P=Path(__file__).resolve().parent
rows=list(csv.DictReader(open(P/'robust_filter.csv'))); B=80e6;R=50.;g=1.4;Ls=R*g/(2*math.pi*B);Cf=g/(R*2*math.pi*B);Cc=86.819e-15
text=['* QCRYO R08: 12 parallel filtered readout cells, 50-ohm common bus','* Linear harmonic diagnostic only; no nonlinear Josephson or extracted parasitics.','Vsrc src 0 AC 1','Rport src bus 50']
for j,row in enumerate(rows,1):
 f=float(row['fr_GHz'])*1e9;w=2*math.pi*f;cp=float(row['Cport_fF'])*1e-15;cq=float(row['Cqr_fF'])*1e-15;cg=float(row['Cground_pF'])*1e-12;lr=1/((cg+cq+cp)*w*w);cs=1/(Ls*w*w);lf=1/(Cf*w*w)
 text += [f'Cq{j} q{j} 0 {Cc-cq:.12e}',f'Lq{j} q{j} 0 {float(row["Lq_harmonic_nH"])*1e-9:.12e}',f'Cqr{j} q{j} r{j} {cq:.12e}',f'Cr{j} r{j} 0 {cg:.12e}',f'Lr{j} r{j} 0 {lr:.12e}',f'Cp{j} r{j} b{j} {cp:.12e}',f'Lf{j} b{j} 0 {lf:.12e}',f'Cf{j} b{j} 0 {Cf:.12e}',f'Ls{j} b{j} x{j} {Ls:.12e}',f'Cs{j} x{j} bus {cs:.12e}']
text+=['.ac lin 30001 4.5G 12.5G','.end'];(P/'r08_common_bus.cir').write_text('\n'.join(text)+'\n')
# The harmonic numerical receiver uses prescribed state-dependent inductance and qubit capacitance loading,
# not the dynamical qubit oscillator. Provide that exact companion topology for one declared word.
text=['* QCRYO R08 nominal linear receiver, word all-zero, 12-cell common bus','* effective Cq load absorbed into Cr; no dynamical qubit oscillator.','Vsrc src 0 AC 1','Rport src bus 50']
for j,row in enumerate(rows,1):
 f=float(row['fr_GHz'])*1e9;w=2*math.pi*f;cp=float(row['Cport_fF'])*1e-15;cq=float(row['Cqr_fF'])*1e-15;cg=float(row['Cground_pF'])*1e-12+cq;lr=1/((cg+cp)*(2*math.pi*(f-1.4880952380952384e6))**2);cs=1/(Ls*w*w);lf=1/(Cf*w*w)
 text += [f'Cr{j} r{j} 0 {cg:.12e}',f'Lr{j} r{j} 0 {lr:.12e}',f'Cp{j} r{j} b{j} {cp:.12e}',f'Lf{j} b{j} 0 {lf:.12e}',f'Cf{j} b{j} 0 {Cf:.12e}',f'Ls{j} b{j} x{j} {Ls:.12e}',f'Cs{j} x{j} bus {cs:.12e}']
text+=['.ac lin 24001 5.8G 7.2G','.end'];(P/'r08_receiver_word0.cir').write_text('\n'.join(text)+'\n')
j=json.load(open(P/'r08_common_600.json'));b=json.load(open(P/'r06_budget.json'));T=(480+759.155)*1e-9;new=[]
for r in b['thermal']:
 wall=r['allocated_wall_J_per_round']/1.059155e-6;new.append(dict(cryo=r['cryo'],controller_mW=r['controller_mW'],wall_W=wall,energy_per_round_J=wall*T,energy_per_attempted_CZ_J=wall*T/144,edge_cold_energy_if_all_margin_J=r['per_edge_cold_J_if_no_other_new_load']/1.059155e-6*T))
(P/'r08_ledger.json').write_text(json.dumps(dict(round_s=T,rounds_per_s=1/T,probe_power_W=j['incident_energy_48_J']/T,rows=new,scope='Inherited facility power allocation retained, no new filter dissipation measured, no updated refrigeration map; nominal ratios only.'),indent=2))
