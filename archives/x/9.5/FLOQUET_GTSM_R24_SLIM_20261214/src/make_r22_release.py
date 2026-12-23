"""Generate recommended schedules, derived engineering budget and publication figures."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import json,csv,math
from pathlib import Path
import numpy as np
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, FancyArrowPatch
import verify_r22_device as v
P=v.ROOT;d=json.loads((P/'device/design_r22.json').read_text());N=d['N'];delta=.2;T=d['logical_period'];r=round(T/delta);dur=d['durations_us'];seq=v.layers(N,delta);period=sum(dur[x[0]] for x in seq);d['recommended_delta']=delta;d['recommended_period_us']=period;d['recommended_layers']=len(seq);(P/'device/design_r22.json').write_text(json.dumps(d,indent=2)+'\n')
# ideal gate and effective control table, times in us / rad/us
rows=[];q=['OPENQASM 3.0;','include "stdgates.inc";',f'qubit[{N}] q;','// Recommended one period. Ideal circuit only; calibrated effective pulse table separate.'];t=0
for l,(gate,sites,angle) in enumerate(seq):
 tau=dur[gate]
 for s in sites:
  ex=chi=det=drive=0.
  if gate=='Z':det=-angle/tau;q.append(f'rz({angle:.17g}) q[{s[0]}];')
  elif gate=='X':drive=angle/tau;q.append(f'rx({angle:.17g}) q[{s[0]}];')
  elif gate=='ZZ':chi=2*angle/tau;det=-angle/tau;q += [f'cx q[{s[0]}], q[{s[1]}];',f'rz({angle:.17g}) q[{s[1]}];',f'cx q[{s[0]}], q[{s[1]}];']
  else:ex=math.pi/(2*tau);chi=d['swap_chi_rad_per_us'];det=-ex;q.append(f'swap q[{s[0]}], q[{s[1]}];')
  rows.append([l,t,tau,gate,':'.join(map(str,s)),angle,drive,det,ex,chi])
 t+=tau
with (P/'device/schedule_r22.csv').open('w') as f:w=csv.writer(f);w.writerow(['layer','start_us','duration_us','gate','sites','logical_angle_rad','drive_rad_per_us','detuning_rad_per_us_each_site','exchange_rad_per_us','cross_kerr_rad_per_us']);w.writerows(rows)
(P/'device/floquet_r22.qasm').write_text('\n'.join(q)+'\n')
# 3-frequency mode full four windows, frame rotations on every step.
tr=[];t=0;lt=0;L=0
phase=lambda t:sum(a*np.sin(d['T3']['omega']*w*t) for a,w in zip(d['T3']['amplitudes'],d['T3']['frequencies']))
for step in range(8):
 old=phase(lt);lt+=delta;new=phase(lt);ss=tuple((i,) for i in range(N))
 for gate,sites,angle in [('Z',ss,-old)]+seq[:7]+[('Z',ss,new)]:
  for s in sites:tr.append([L,t,dur[gate],gate,':'.join(map(str,s)),angle,lt])
  t+=dur[gate];L+=1
with (P/'device/schedule_r22_T3.csv').open('w') as f:w=csv.writer(f);w.writerow(['layer','start_us','duration_us','gate','sites','angle_rad','logical_step_end']);w.writerows(tr)
e=1.602176634e-19;hp=6.62607015e-34;phi0=hp/(2*e);ec=hp*250e6;ej=hp*13.78125e9;p=d['readout']['assignment_error'];lam=1-2*p;shots=d['readout']['shots_per_basis'];Rz=d['J']/lam**2+d['h']/lam;Rx=d['g']/lam;error=(Rz+Rx)*np.sqrt(2*np.log(4/.05)/shots)
readouts=[]
for fr in d['readout']['resonator_GHz']:
 De=(d['carrier_GHz']-fr)*1000;alpha=d['anharmonicity_MHz'];gr=d['readout']['coupling_MHz'];readouts.append({'resonator_GHz':fr,'dispersive_shift_MHz_approx':gr**2*alpha/(De*(De+alpha))})
budget={'Csum_fF':e**2/(2*ec)*1e15,'EJ_over_h_GHz':13.78125,'Ic_nA':2*np.pi*ej/phi0*1e9,'EJ_over_EC':ej/ec,'T2_us_assumed':1/(1/(2*d['T1_us'])+1/d['Tphi_us']),'physical_period_us':period,'physical_4period_us':4*period,'logical_period':T,'step_layers':7,'period_layers':len(seq),'logical_gates_per_period':len(rows),'readout_95pct_energy_statistical_error_single_endpoint':error,'readout_95pct_energy_statistical_error_two_endpoint':2*(Rz+Rx)*np.sqrt(2*np.log(8/.05)/shots),'shots_per_basis':shots,'readout_approx':readouts,'residual_ZZ_only_frequency_budget_kHz_for_0p02_global_trace_norm':.02/(4*np.pi*N*4*period)*1000}
(P/'device/engineering_budget.json').write_text(json.dumps(budget,indent=2)+'\n')
# Blueprint figure
fig,ax=plt.subplots(figsize=(10,5.7));ax.set_xlim(0,10);ax.set_ylim(0,6);ax.axis('off');ax.set_aspect('equal')
ax.text(.15,5.75,'R22-B | Six-transmon Floquet controller',fontsize=17,weight='bold',color='#17334c')
ax.text(.15,5.43,'Effective circuit / pre-calibration design, not a fabrication mask',fontsize=9,color='#526576')
center=np.array([2.6,2.9]);R=1.43;pts=np.array([center+R*np.array([np.cos(np.pi/2-2*np.pi*i/6),np.sin(np.pi/2-2*np.pi*i/6)]) for i in range(6)])
for i in range(6):
 a,b=pts[i],pts[(i+1)%6];ax.plot([a[0],b[0]],[a[1],b[1]],lw=5,color='#487f9d' if i%2==0 else '#cc925b',zorder=1);m=(a+b)/2;ax.add_patch(FancyBboxPatch((m[0]-.18,m[1]-.12),.36,.24,boxstyle='round,pad=.025',fc='white',ec='#41596c',zorder=2));ax.text(m[0],m[1],f'C{i}',ha='center',va='center',fontsize=7,zorder=3)
for i,p0 in enumerate(pts):
 ax.add_patch(Circle(p0,.26,fc='#17334c',ec='white',lw=1.5,zorder=4));ax.text(*p0,f'Q{i}',ha='center',va='center',color='white',fontsize=9,zorder=5)
ax.text(2.6,2.92,'Z2 exchange\nE - O - E',ha='center',va='center',fontsize=11,weight='bold');ax.text(2.6,.76,'Six edge couplers: exchange + ZZ',ha='center',fontsize=9);ax.text(2.6,.46,'3 rungs: (0,3), (1,4), (2,5)',ha='center',fontsize=9)
boxes=[(5.35,4.3,4.25,.67,'FPGA / AWG clock','Periodic or 3-phase NCO'),(5.35,3.15,4.25,.72,'6 IQ + 6 Z + 6 edge modules','Calibrated exchange, cross-Kerr, detuning'),(5.35,1.95,4.25,.72,'Cryogenic readout chain','6 resonators, common feedline, ADC'),(5.35,.75,4.25,.72,'Energy / leakage estimator','X, Z, ZZ; assignment and shot budget')]
for x,y,w,h,tit,sub in boxes:
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.05',fc='#f1f5f8',ec='#a8b9c7'));ax.text(x+.15,y+h-.21,tit,weight='bold',fontsize=10,va='center');ax.text(x+.15,y+.17,sub,fontsize=8,va='center')
for a,b in [(4.3,3.87),(3.15,2.67),(1.95,1.47)]:ax.add_patch(FancyArrowPatch((7.48,a),(7.48,b),arrowstyle='-|>',mutation_scale=12,color='#41596c'))
ax.annotate('',xy=(4.14,3.1),xytext=(5.35,3.51),arrowprops=dict(arrowstyle='-|>',color='#41596c'));ax.annotate('',xy=(5.35,2.3),xytext=(4.13,2.6),arrowprops=dict(arrowstyle='-|>',color='#41596c'))
fig.savefig(P/'figures/r22_device_layout.pdf',bbox_inches='tight');plt.close(fig)
# simulation comparison
res=json.loads((P/'results/r22_device.json').read_text());base=json.loads((P/'results/r22_baseline.json').read_text());ext=json.loads((P/'results/r22_extended.json').read_text());fig,axs=plt.subplots(1,2,figsize=(10,4.0),layout='constrained')
for x,sty,lab in [(base,'o--','Baseline'),(res,'s-','Revival SWAP')]:
 a=sorted([r for r in x['runs'] if r['case']=='nominal'],key=lambda r:r['delta']);axs[0].plot([r['delta'] for r in a],[r['periods'][-1]['overlap_exact'] for r in a],sty,label=lab)
a=next(r for r in ext['runs'] if r['delta']==.4 and r['case']=='nominal');axs[0].plot(.4,a['periods'][-1]['overlap_exact'],'s',color='#c97928');axs[0].axhline(.9,color='gray',ls=':',label='Engineering target');axs[0].set(xlabel='Logical step delta',ylabel='Unconditional target overlap',title='Four periods: step trade-off',ylim=(.55,1.01));axs[0].legend(fontsize=8);axs[0].grid(alpha=.2)
a=ext['runs'][-1]['periods'];axs[1].plot([x['period'] for x in a],[x['overlap_exact'] for x in a],'o-',ms=3,label='Overlap');axs[1].axhline(.9,color='gray',ls=':');axs[1].set(xlabel='Period count',ylabel='Overlap',title='Selected delta = 0.2: 20 periods',ylim=(.75,1.01));axs[1].grid(alpha=.2);axs[1].legend(fontsize=8)
fig.savefig(P/'figures/r22_performance.pdf');plt.close(fig)
print('budget',budget)
