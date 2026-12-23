"""Illustrative exact finite-spin local dynamical response; no experimental data."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from qsi_core import Diamond
from certify_thermal_local_R27 import spin_bonds,matrices,moment_methods
ROOT=Path(__file__).resolve().parent
rng=np.random.default_rng(2706)
d=Diamond(3)
all_bonds=spin_bonds(d)
adj=[set() for _ in range(4*d.L**3)]
for i,j in all_bonds:adj[i].add(j);adj[j].add(i)
chosen=[0]
while len(chosen)<6:
    poss=sorted(set().union(*(adj[k] for k in chosen))-set(chosen))
    chosen.append(poss[len(chosen)%len(poss)])
idx={s:i for i,s in enumerate(chosen)}
edges=[(idx[i],idx[j]) for i,j in all_bonds if i in idx and j in idx]
J=np.array([.23+0.05j*(-1)**k for k in range(len(edges))])
H=matrices(6,edges,J,0.8,np.zeros(6))
fig,ax=plt.subplots(figsize=(7.8,4.2))
energies=np.linspace(-2.8,2.8,1200)
width=.065
for beta in (0.,.8,3.):
    _,_,_,vals,p,A,gap,weights=moment_methods(H,0,beta)
    y=np.zeros_like(energies)
    for e,w in zip(gap.flat,weights.flat):
        if w>1e-12:
            y+=w*np.exp(-.5*((energies-e)/width)**2)/(np.sqrt(2*np.pi)*width)
    ax.plot(energies,y,label=fr'$\beta={beta:g}$')
ax.set(xlabel='Energy transfer $E$ (illustrative coupling units)',ylabel='Local $S^{zz}(E)$ (Gaussian display smoothing)',title='QSI-27: finite-spin exact thermal spectral weights (6 sites)')
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(ROOT/'figures'/'thermal_local_R27_spectrum.png',dpi=180)
plt.close(fig)

fig,ax=plt.subplots(figsize=(7.8,4.2))
B=12*(.8/4+float(np.max(np.abs(J))))
C=36*float(np.max(np.abs(J)))**2/B**2
omegas=np.linspace(0,12*B,500)
# Discrete envelope: use the total-mass 1/4 below the first positive moment threshold.
opt=[]
for om in omegas:
    if om<=0: opt.append(.25);continue
    cand=[.25]
    for n in range(1,60):
        ln=(np.log(36)+2*np.log(abs(J).max())+(2*n-2)*np.log(B)+2*__import__('math').lgamma(n+1)-2*n*np.log(om))
        if ln<200: cand.append(np.exp(ln))
    opt.append(min(cand))
ax.semilogy(omegas/B,np.maximum(opt,1e-18),label='Certified all-moment optimized bound')
m=np.floor(omegas/(2*B)).astype(int)
env=np.where(omegas>=2*B,C*4.**(-m),.25)
ax.semilogy(omegas/B,env,label='Closed-form bound')
ax.set(xlabel=r'Threshold $\Omega/B$',ylabel=r'Upper bound on $S_{\rho,i}(|E|\geq\Omega)$',title='QSI-27: state-independent local thermal tail certificates')
ax.set_ylim(1e-9,1)
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(ROOT/'figures'/'thermal_local_R27_tail.png',dpi=180)
plt.close(fig)
print('Generated thermal R27 figures')
