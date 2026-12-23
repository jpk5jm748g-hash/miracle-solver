#!/usr/bin/env python3
"""Exact LF leakage/long-range phonon attraction tradeoff along 3D Gaussians.
The onsite static induced attraction is kept identical to R21, not freely retuned.
"""
import json,math,csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OMEGA=0.3
U0=0.086
V0=U0-2*0.32**2/OMEGA*0.9999999973196427
A=U0-V0
S_RT=(0.32/0.3)**2*(0.9999999973196427-4.4672628e-10)

def moments(sigma,N=128):
    r=np.minimum(np.arange(N),N-np.arange(N))
    w=np.exp(-r*r/(2*sigma*sigma))
    w=w/w.sum()
    W1=np.sum(w*w)
    C1=np.dot(w,np.roll(w,-1))
    return W1**3, C1/W1

def sample(sig):
    W2,relative=moments(sig)
    g=math.sqrt(A*OMEGA/(2*W2))
    s=A/(2*OMEGA)*(1-relative)
    return dict(sigma=sig,W2=W2,Cnearest_over_W2=relative,g_required_eV=g,
          onsite_induced_attraction_eV=A,excited_hop_amplitude=math.sqrt(-math.expm1(-2*s)),
          vacuum_overlap=math.exp(-s),offsite_attraction_l1_eV=A*(1/W2-1))

R=[sample(s) for s in (.15,.35,.5,.65,.85,1.,1.5,2.,3.,5.,7.5,10.)]
root=Path(__file__).resolve().parent.parent
(root/'results'/'r22_gaussian_tradeoff.json').write_text(json.dumps({'A_eV':A,'omega_eV':OMEGA,'rows':R},indent=2))
with open(root/'results'/'r22_gaussian_tradeoff.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=R[0].keys());w.writeheader();w.writerows(R)

fig,ax=plt.subplots(figsize=(7.5,4.3))
ax.plot([x['sigma'] for x in R],[x['excited_hop_amplitude'] for x in R],marker='o',label='Excited-phonon hopping norm')
ax.set(xlabel=r'Gaussian width $\sigma$ (lattice sites)',ylabel='Off-vacuum hopping amplitude',title='R22: local-phonon projection leakage versus Gaussian width')
ax.set_ylim(0,1.05)
ax.grid(alpha=.25)
fig.tight_layout();fig.savefig(root/'figures'/'r22_leakage_vs_sigma.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(7.5,4.3))
ax.plot([x['excited_hop_amplitude'] for x in R],[x['offsite_attraction_l1_eV'] for x in R],marker='o')
ax.set_yscale('symlog',linthresh=.01)
ax.set(xlabel='Off-vacuum hopping amplitude',ylabel='Induced off-site attraction mass (eV)',title='R22: less polaron leakage requires increasingly nonlocal induced attraction')
ax.grid(alpha=.25)
fig.tight_layout();fig.savefig(root/'figures'/'r22_leakage_offsite.pdf');plt.close(fig)
print('A',A,'S_R21',S_RT)
for row in R:print(f"{row['sigma']:5.2f} | W2 {row['W2']:.4e} | g={row['g_required_eV']:.4f} | leakage={row['excited_hop_amplitude']:.6f} | induced offsite={row['offsite_attraction_l1_eV']:.3g}")
for tolerance in (.5,.3,.1):
    threshold=A*(1-4.4672628e-10/.9999999973196427)/(-math.log(1-tolerance**2))
    print(f'required Omega for leakage <= {tolerance}: {threshold:.6f} eV, g={math.sqrt(A*threshold/(2*.9999999973196427)):.6f} eV')
