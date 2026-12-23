#!/usr/bin/env python3
"""Reproduce energy traces in Fig. 1 from exact matrix identities."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.linalg import eigh
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify import make_model, twist_matrices, qp_matrices, random_state, expectation

m=make_model(3)
H=m['H']; M=m['M']; L=m['L']
psi0=random_state(m['dim'])
vals, vecs=eigh(H)
coe=vecs.conj().T@psi0
def psi_static(t):
    return vecs@(np.exp(-1j*vals*t)*coe)

def calc_energies(R, tmesh):
    vals=[]; rot=[]
    for t in tmesh:
        rt=R(t)
        psit=rt@psi_static(t)
        vals.append((expectation(psit,H)-expectation(psi0,H))/L)
        rot.append((expectation(psit,rt@H@rt.conj().T)-expectation(psi0,H))/L)
    return np.array(vals),np.array(rot)

omega=12.0
T,Rt,_=twist_matrices(m,omega,0.6)
tmesh=np.linspace(0,6*T,360)
lab,rot=calc_energies(Rt,tmesh)
w=np.array([11.,11*np.sqrt(2.),11*np.sqrt(3.)])
a=np.array([.7,.5,.3])
Rq,_=qp_matrices(m,w,a)
tmeshq=np.linspace(0,6*T,360)
labq,rotq=calc_energies(Rq,tmeshq)
bound=2*m['j']*np.sum(np.abs(a/w))
fig,axs=plt.subplots(2,1,figsize=(7.1,5.25),sharex=True)
axs[0].plot(tmesh/T,lab,label='Laboratory $H_0$ energy change')
axs[0].plot(tmesh/T,rot,'--',label='Dressed energy change')
axs[0].scatter(np.arange(7),np.zeros(7),s=17,zorder=4,label='Exact stroboscopic zeros')
axs[0].set(ylabel='$\\Delta E_0/L$',title='Periodic $\\mathbb{Z}_2$ holonomy')
axs[0].legend(frameon=False,fontsize=8)
axs[1].plot(tmeshq/T,labq,label='Laboratory $H_0$ energy change')
axs[1].plot(tmeshq/T,rotq,'--',label='Dressed energy change')
axs[1].text(.015,.05,f'All-time certified bound: $|\\Delta e_0| \\leq {bound:.3f}$ (off scale)',
            transform=axs[1].transAxes,fontsize=8,va='bottom',
            bbox=dict(facecolor='white',alpha=.82,edgecolor='none',pad=1.5))
axs[1].set(xlabel='Time / reference period $T=2\\pi/12$',ylabel='$\\Delta E_0/L$',title='Three-frequency $\\mathbb{T}^3$ drive')
axs[1].legend(frameon=False,fontsize=8,loc='upper right')
for ax in axs:
    ax.grid(alpha=.15)
fig.tight_layout(pad=1.1)
fig.savefig(Path(__file__).resolve().parents[1]/'figures'/'energy_traces.png',dpi=180)
print('created energy_traces.png')
