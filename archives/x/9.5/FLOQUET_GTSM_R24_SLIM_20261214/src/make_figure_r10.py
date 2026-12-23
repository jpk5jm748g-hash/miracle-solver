#!/usr/bin/env python3
"""Render the R10 computed/error-bound comparisons, no manual curve fitting."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent.parent
res=json.loads((P/'results'/'r10_verification.json').read_text())
r=next(r for r in res['cases'] if r['error_scale']==1.0)
x=[v['time'] for v in r['trace_at_grid']]
opts=[('logical_reference_trace_norm','logical_bound','Logical-reference trace norm','r10_channel_trace_bound.png'),('energy_density_change','local_energy_bound','Logical energy density change','r10_energy_local_bound.png')]
for data_key,bound_key,ylabel,out in opts:
    fig,ax=plt.subplots(figsize=(6.15,3.35))
    ax.plot(x,[v[data_key] for v in r['trace_at_grid']],label='Direct GKSL integration',linewidth=1.6)
    ax.plot(x,[v[bound_key] for v in r['trace_at_grid']],linestyle='--',label='Analytic upper bound',linewidth=1.6)
    ax.set(xlabel='Time (dimensionless)',ylabel=ylabel,xlim=(0,max(x)))
    ax.grid(True,alpha=.2)
    ax.legend(loc='upper left',fontsize=8,frameon=False)
    fig.tight_layout()
    fig.savefig(P/'figures'/out,dpi=180)
    plt.close(fig)
print('R10 figures written')
