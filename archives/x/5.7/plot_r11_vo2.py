#!/usr/bin/env python3
"""Plot the externally produced public-data RMS summary, without reinterpreting it as conductivity."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
rows=list(csv.DictReader(open('results/r11_vo2_public_summary.csv')))
assert len(rows)==10
fig,axs=plt.subplots(1,2,figsize=(8,4),sharey=True)
for ax,pump in zip(axs,['400','800']):
    for r in rows:
        if r['pump_nm']!=pump: continue
        ts=[.2,1,10,100,1000]
        keys=['rms_0p2_ps','rms_1_ps','rms_10_ps','rms_100_ps','rms_1000_ps']
        ax.semilogx(ts,[float(r[k]) for k in keys],marker='o',ms=3,label=r['fluence_mJ_cm2'])
    ax.set_title(f'{pump} nm pump');ax.set_xlabel('Delay (ps)');ax.grid(True,alpha=.25);ax.legend(title=r'mJ/cm$^2$',fontsize=8)
axs[0].set_ylabel('RMS complex differential pseudodielectric response')
fig.tight_layout();fig.savefig('results/figure20_vo2_public_rms.png',dpi=200);plt.close(fig)
for r in rows:
    print(r['pump_nm'],r['fluence_mJ_cm2'],float(r['rms_1000_ps'])/float(r['rms_100_ps']))
