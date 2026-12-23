#!/usr/bin/env python3
"""V9 Fig.: numerical finite Hermite quadrature, not certified tail bounds."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from verify_extension_v8 import integer_oracle,single_site_hermite,get_b
from verify_extension_v9 import discrete_variance,ou_variance

ROOT=Path(__file__).resolve().parent.parent
D,den,_=integer_oracle(2)
a=single_site_hermite(1,deg=31,n_quad=200)
b=get_b(D,den,a,cut=80)
V=float(b.sum())
T_vals=np.array([1,2,3,4,5,8,12,20,30,50,80,120,200,300])
fig,ax=plt.subplots(figsize=(7.5,4.3))
for lam in (0.,1.,10.,100.):
    target=ou_variance(b,lam)
    vals=[T*(discrete_variance(b,lam,int(T))-target) for T in T_vals]
    ax.plot(T_vals,vals,marker='o',markersize=3,label=r'$\lambda=%g$'%lam)
ax.axhline(.25,linestyle='--',color='black',label=r'Exact upper $1/4$')
ax.axhline(.25-V,linestyle=':',color='black',label=r'Lower formula (numerical $V$)')
ax.set_xscale('log')
ax.set_ylim(.25-V-.007,.257)
ax.set_xlabel('Number of monitored cycles $T$')
ax.set_ylabel(r'$T\,[\mathrm{Var}(A_T)-\mathrm{Var}(A_\lambda)]$')
ax.set_title('Finite-shot versus OU occupation variance (L=2, strength=1)')
ax.legend(ncol=3,fontsize=8)
ax.grid(alpha=.2)
fig.tight_layout()
(ROOT/'figures').mkdir(exist_ok=True)
fig.savefig(ROOT/'figures/v9_variance_envelope.pdf',bbox_inches='tight')
fig.savefig(ROOT/'figures/v9_variance_envelope.png',dpi=175,bbox_inches='tight')
plt.close(fig)
print('V9 figure created; Hermite/Gaussian approximation, not numerical proof')
