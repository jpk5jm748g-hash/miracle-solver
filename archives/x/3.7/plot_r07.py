import json,csv
from pathlib import Path
import numpy as np,matplotlib.pyplot as plt
p=Path(__file__).resolve().parent;r=json.loads((p/'refined_r07.json').read_text());b=r['baseline'];c=json.loads((p/'crosscheck_r07.json').read_text());th=json.loads((p/'thermal_r07.json').read_text());s=json.loads((p/'simulation_r07.json').read_text());rows=[];t=0
for stage in b['stages']:
    for z in stage.get('trajectory',[]): rows.append(dict(stage=stage['stage'],global_ns=t+z['t_ns'],**z))
    t+=stage['ns']
with (p/'waveform_r07.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
fig,ax=plt.subplots(2,2,figsize=(10,7.3),constrained_layout=True);colors=['#254f78','#bd6b34','#37795e'];a=ax[0,0];pre=[z for z in rows if z['global_ns']<=122.39];a.plot([z['global_ns'] for z in pre],[z['pS1'] for z in pre],label='Source',lw=2,color=colors[0]);a.plot([z['global_ns'] for z in pre],[z['pB1'] for z in pre],label='Battery',lw=2,color=colors[1]);a.set(xlabel='Time (ns)',ylabel='First-excited-state population',ylim=(-.03,1.03),title='(a) Optimized preparation and exchange');a.legend(frameon=False,loc='center right');a.grid(alpha=.2)
a=ax[0,1];times=np.cumsum([0]+[z['ns'] for z in b['stages']]);e=[b['initial']]+b['states'];a.plot(range(len(e)),[z['F_B_GHz'] for z in e],'o-',label='Battery',color=colors[1]);a.plot(range(len(e)),[z['F_joint_GHz'] for z in e],'s-',label='Joint',color=colors[0]);a.set_xticks(range(len(e)),['Initial','Invert','Tune','Exchange','Detune','Hold','Extract'],rotation=35,ha='right');a.set(ylabel='Excess free energy (h GHz)',title='(b) Stage-by-stage resource ledger');a.legend(frameon=False);a.grid(alpha=.2)
a=ax[1,0];ss=[z for z in s['sweep'] if z['gscale']==1 and z['T1_ns']==100000];a.plot([z['det_MHz'] for z in ss],[100*z['eta_transfer'] for z in ss],'o-',color=colors[0],label='Initial calibration');a.scatter([0],[100*b['eta_transfer']],marker='D',color=colors[2],label='Refined control');a.set(xlabel='Source detuning error (MHz)',ylabel='Battery transfer ratio (%)',title='(c) Sensitivity (sampled, not interval proof)');a.legend(frameon=False);a.grid(alpha=.2)
a=ax[1,1];bgt=r['power_budget'];labels=['Battery\nexergy','XY prepare\nline','Flux control\nline'];values=[bgt['battery_exergy_J'],bgt['matched_drive_line_energy_J'],bgt['matched_flux_line_energy_J']];a.bar(labels,values,color=[colors[2],colors[0],colors[1]]);a.set_yscale('log');a.set(ylabel='Energy per shot (J)',title='(d) Matched-line scenario: resource gap');a.grid(axis='y',alpha=.2)
fig.savefig(p/'simulation_summary_r07.pdf');plt.close(fig)
