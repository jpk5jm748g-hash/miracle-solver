#!/usr/bin/env python3
"""Vector figures for V5 (plots depict exact analytical functions & labelled quadrature)."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_extension_v5 import crossover_H,scaled_resampling_defect
R=Path(__file__).resolve().parent.parent
F=R/'figures';F.mkdir(exist_ok=True)

lam=np.linspace(0,16,200)
h=np.array([crossover_H(v,degree=90) for v in lam])
fig,ax=plt.subplots(figsize=(7.0,4.15))
ax.plot(lam,h,lw=2,label=r'$H(\lambda)$: analytical crossover')
ax.axhline(crossover_H(0),ls=':',lw=1.4,label=r'$H(0)=4/\sqrt{2\pi}$')
ax.plot(lam,2*np.sqrt(2)/np.pi*np.sqrt(lam),ls='--',lw=1.25,
        label=r'large-$\lambda$ asymptote $(2\sqrt{2}/\pi)\sqrt{\lambda}$')
ax.set_xlabel(r'Gaussian memory scaling variable $\lambda$')
ax.set_ylabel(r'$H(\lambda)$')
ax.set_title('Exact Gaussian memory--monitoring crossover')
ax.legend(frameon=False,fontsize=9)
fig.tight_layout()
fig.savefig(F/'v5_exact_crossover.pdf')
plt.close(fig)

points=np.array([0.0,0.25,1.0,4.0,9.0])
sigmas=[16,32,64,128]
fig,ax=plt.subplots(figsize=(7.0,4.15))
for sigma in sigmas:
    y=[scaled_resampling_defect(float(sigma),float(v),degree=55)[0] for v in points]
    ax.plot(points,y,marker='o',ms=4.3,lw=1.25,label=rf'$\sigma={sigma}$ (quadrature)')
ax.plot(lam,h,lw=2.0,ls='--',label='rigorous $\\sigma\\to\\infty$ limit'.replace('\\\\','\\'))
ax.set_xlabel(r'$\lambda=\sigma^2(1-r)$')
ax.set_ylabel(r'$\sigma[1-\eta_\sigma(r)]$')
ax.set_title('Finite-strength approach to the proved crossover')
ax.legend(frameon=False,ncol=2,fontsize=8)
fig.tight_layout()
fig.savefig(F/'v5_finite_strength_handoff.pdf')
plt.close(fig)
print('V5 FIGURES PASS')
