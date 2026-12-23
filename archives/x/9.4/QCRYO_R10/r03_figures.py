#!/usr/bin/env python3
from pathlib import Path
import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent;F=P/'figures';plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
r=json.loads((P/'continuum_bounds.json').read_text());fig,ax=plt.subplots(figsize=(6.4,3.1))
for mode,off in [('even',-.08),('odd',.08)]:
 z=[x for x in r if x['mode']==mode];l=np.array([x['lambda_lower_fF'] for x in z]);u=np.array([x['lambda_upper_fF'] for x in z]);ax.errorbar(np.arange(len(z))+off,(l+u)/2,yerr=(u-l)/2,fmt='o',capsize=4,label=mode)
ax.set_xticks([0,1,2],['40','20','10']);ax.set_xlabel('Cell size (um)');ax.set_ylabel('Continuum eigenvalue enclosure (fF)');ax.legend();fig.tight_layout();fig.savefig(F/'r03_continuum.pdf');plt.close(fig)
r=json.loads((P/'robust_filter.json').read_text())['rows'];fig,ax=plt.subplots(figsize=(6.4,3.0));ax.plot([x['fr_GHz'] for x in r],[x['rate_ceiling_s_inv'] for x in r],'-o',label='Uniform conductance-rate ceiling');ax.plot([x['fr_GHz'] for x in r],[x['nominal_pole_decay_s_inv'] for x in r],'-s',label='Nominal harmonic pole (numeric)');ax.set_xlabel('Carrier frequency (GHz)');ax.set_ylabel('Rate (1/s)');ax.legend(fontsize=8);fig.tight_layout();fig.savefig(F/'r03_notches.pdf');plt.close(fig)
r=json.loads((P/'system_ledger.json').read_text());fig,ax=plt.subplots(figsize=(6.4,3.2));x=np.arange(5)
for i,z in enumerate(r['rows']):ax.bar(x+(i-1)*.24,np.array(z['heat_W'])/np.array(r['robust_capacity_W']),.23,label=['Room drive','23 mW cryo','4.3 mW XY-only'][i]);
ax.axhline(1,color='gray',ls='--');ax.set_xticks(x,['45 K','4.2 K','0.9 K','100 mK','20 mK']);ax.set_ylabel('Fraction of robust budget');ax.legend(fontsize=8);fig.tight_layout();fig.savefig(F/'r03_thermal.pdf');plt.close(fig)
