#!/usr/bin/env python3
from pathlib import Path
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent.parent
f=root/'figures';f.mkdir(exist_ok=True)
t=.504;L=np.logspace(np.log10(4),np.log10(128),250)
plt.figure(figsize=(7.5,3.55));plt.loglog(L,8*t/L,lw=2.2,label='proved bound 8|t_x|/L_x')
plt.xlabel('linear size $L_x$ (unit cells)');plt.ylabel('bound on $|F_{swap}-F_{periodic}|/V$ (eV/cell)')
plt.title('Two-channel spin-degenerate seam perturbation: surface scaling')
plt.grid(True,which='both',alpha=.2);plt.legend();plt.tight_layout()
for ext in ['pdf','png']:plt.savefig(f/('r29_surface_bound.'+ext),dpi=210)
plt.close()
