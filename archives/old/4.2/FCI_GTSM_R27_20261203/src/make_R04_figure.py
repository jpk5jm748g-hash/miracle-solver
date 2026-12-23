#!/usr/bin/env python3
"""Full-Fock-space spectral-flow diagnostic for the exact parity crossing theorem.

All precise spectral/crossing claims are from integer-only certificate
certify_R04_parity_flow.py, NOT from these floating-point curves.
"""
from pathlib import Path
import json, csv, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ed_fci import fock_hamiltonian
from certify_R04_parity_flow import STATES, INDEX, signed_translation_x

R=Path(__file__).resolve().parent.parent
fig_dir=R/'figures';fig_dir.mkdir(exist_ok=True)
res_dir=R/'results';res_dir.mkdir(exist_ok=True)
perm,sign=signed_translation_x()
T=np.zeros((66,66),complex)
for j,(p,s) in enumerate(zip(perm,sign)):T[p,j]=s

angles=np.linspace(0,np.pi,181)
values=np.empty((len(angles),6),float)
parity_counts=[]
residual_max=0.
for k,y in enumerate(angles):
    H=fock_hamiltonian(2,3,2,2,1,theta_y=float(y)).toarray()
    spec,V=np.linalg.eigh(H)
    values[k,:]=spec[:6]
    comm=np.max(np.abs(T@H-H@T))
    residual_max=max(residual_max,float(comm))
    P=V[:,:3]@V[:,:3].conj().T
    parity_counts.append(float(np.real(np.trace(P@(np.eye(66)+T)/2))))
assert residual_max<1e-12
l=2*np.arctan(3/16)
r=2*np.arctan(4/21)
fig,ax=plt.subplots(1,2,figsize=(9.4,3.55))
for i in range(5):
    ax[0].plot(angles,values[:,i],lw=1.05,label=f'$\\lambda_{{{i+1}}}$')
ax[0].axvspan(l,r,alpha=.15,color='grey')
ax[0].set_xlim(0,np.pi)
ax[0].set_xticks([0,np.pi/4,np.pi/2,3*np.pi/4,np.pi],['0','$\\pi/4$','$\\pi/2$','$3\\pi/4$','$\\pi$'])
ax[0].set_ylabel('Many-body energy (hopping units)')
ax[0].set_xlabel('$\\theta_y$ (rad)')
ax[0].set_title('Five lowest complete-Fock levels')
ax[0].legend(frameon=False,ncol=3,loc='upper left',fontsize=8)
ax[1].plot(angles,values[:,3]-values[:,2],lw=1.4,color='black')
ax[1].axvspan(l,r,alpha=.17,color='grey',label='exact rational bracket')
ax[1].axhline(0,color='grey',lw=.65)
ax[1].set_xlim(.24,.48)
ax[1].set_ylim(-.005,.072)
ax[1].set_xlabel('$\\theta_y$ (rad)')
ax[1].set_ylabel('$\\lambda_4-\\lambda_3$')
ax[1].set_title('Certified crossing interval (shaded)')
ax[1].legend(frameon=False,loc='upper right',fontsize=8)
fig.tight_layout()
fig.savefig(fig_dir/'Fig6_Parity_Protected_Flux_Crossing.pdf',bbox_inches='tight')
plt.close(fig)

with (res_dir/'R04_flux_flow.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['theta_y_rad']+[f'lambda_{j}' for j in range(1,7)]+['gap_3','rank3_plus_numerical'])
    for k,y in enumerate(angles):w.writerow([f'{y:.16g}']+[f'{t:.16g}' for t in values[k]]+[f'{values[k,3]-values[k,2]:.16g}',f'{parity_counts[k]:.16g}'])
with (res_dir/'R04_figure_audit.json').open('w') as f:
    json.dump({'points':len(angles),'shape':[2,3],'N':2,'boundary_only_zero_x_flux':True,
        'numerical_diagnostic_only':True,'max_commutator_entry':residual_max,
        'exact_bracket_as_strings':['2*atan(3/16)','2*atan(4/21)'],
        'numerically_displayed_min_gap':float(np.min(values[:,3]-values[:,2])),
        'note':'Numerical minima do not certify crossings. Exact integer parity certificates do.'},f,indent=2)
print('R04 plot and raw flow saved; max commutator',residual_max)
