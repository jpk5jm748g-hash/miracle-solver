#!/usr/bin/env python3
"""Figure 14: exact analytic sufficient bound versus ribbon thickness."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
a=np.linspace(0,0.06,400)
R=0.5;d=2.0; h=d-R-a
b=a/2
mu2=(a*a+b*b)/4
E=mu2*(24/(R*h**4)+(1+a/R)*102/h**5)
centerline_upper=-54/3125
upper=centerline_upper+E
fig,ax=plt.subplots(figsize=(6.5,3.7))
ax.plot(a,upper,label='Rigorous upper bound on $I_{AB}/(V_A V_B)$')
ax.axhline(0,linestyle='--',linewidth=1,label='Sign threshold')
ax.axvline(.03,linestyle=':',linewidth=1,label='Original ribbon $a=0.030$ $\\mu$m')
ax.fill_between(a,upper,0,where=upper<0,alpha=.12)
ax.set(xlabel='Major cross-section semiaxis $a$ ($\\mu$m); $b=a/2$',
       ylabel='Signed upper bound ($\\mu$m$^{-3}$)',
       title='R12 certified finite-thickness sign domain')
ax.grid(alpha=.18)
ax.legend(fontsize=7,loc='upper left')
fig.tight_layout()
out=ROOT/'figures/fig14_r12_finite_thickness.pdf'
fig.savefig(out)
plt.close(fig)
print(out)
