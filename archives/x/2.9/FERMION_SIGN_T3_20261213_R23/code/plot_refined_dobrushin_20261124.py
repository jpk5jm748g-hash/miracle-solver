#!/usr/bin/env python3
import sys,csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_refined_dobrushin_20261124 import torus_matrix, certificate
base=Path(__file__).resolve().parent.parent
bet=.65; U=1.6; amp=np.linspace(0,7.5,100)
old=[];new=[];r_old=[]
for d in amp:
    K,T,pts,_=torus_matrix(disorder=float(d))
    c=certificate(K,T,pts,np.full(27,U),bet)
    old.append(c['old_alpha'] if c['old_certificate_applicable'] else np.nan)
    new.append(c['alpha_refined_geometric'])
    r_old.append(c['r_old'])
with open(base/'results'/'refined_disorder_scan_20261124.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(['disorder_amplitude','old_alpha_when_valid','new_alpha','old_r'])
    w.writerows(zip(amp,old,new,r_old))
fig,ax=plt.subplots(figsize=(8.0,4.5))
ax.plot(amp,new,label=r'Refined $\alpha_{3D}$ (hopping-only norm)',linewidth=2)
ax.plot(amp,old,label=r'Previous $\alpha$ (full Hamiltonian norm)',linewidth=2,linestyle='--')
ax.axhline(1,linestyle=':',linewidth=1,label='Contraction threshold = 1')
ax.axvline(6.5,linestyle=':',linewidth=1)
ax.scatter([6.5],[new[-1]],s=0)
ax.set(yscale='log',ylim=(.001,5),xlim=(0,7.5),xlabel='Mobile-fermion diagonal disorder amplitude',ylabel='Analytic Dobrushin bound')
ax.grid(True,which='major',alpha=.3)
ax.legend(frameon=False,loc='upper left',fontsize=9)
fig.tight_layout()
fig.savefig(base/'figures'/'refined_dobrushin_window_20261124.pdf',bbox_inches='tight')
fig.savefig(base/'figures'/'refined_dobrushin_window_20261124.png',dpi=150,bbox_inches='tight')
print('Saved refined disorder figure and CSV')
