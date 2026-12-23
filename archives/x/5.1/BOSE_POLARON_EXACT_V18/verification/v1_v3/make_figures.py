"""Plots and independent Galerkin checks. Figures describe a one-boson
Gaussian benchmark (NOT a thermodynamic many-body gas)."""
import numpy as np
from scipy.linalg import eigh
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]
fig=root/'figures';fig.mkdir(exist_ok=True)
K=14;n=np.arange(-K,K+1)
energies=[];masses=[]
for g in [1,2,4]:
 A=np.diag(n*n)+g*np.exp(-.5*(n[:,None]-n[None,:])**2)
 es,vec=eigh(A)
 energies.append(3*es[0])
 if g==4:
  # RF response for initial relative zero-momentum state. Exact finite-matrix spectral weights.
  weights=np.abs(vec[K,:])**2
  ef=(es[:,None,None]+es[None,:,None]+es[None,None,:]).ravel()
  wf=(weights[:,None,None]*weights[None,:,None]*weights[None,None,:]).ravel()
  print('3D approximate projected RF sum:',wf.sum(),'first moment:',np.dot(wf,ef),
        'second central moment:',np.dot(wf,(ef-3*g)**2))
  idx=np.argsort(wf)[::-1]
  print('Largest 3D spectral lines:',[(round(ef[k],6),round(wf[k],6)) for k in idx[:10]])
  bins=np.linspace(0,35,900)
  width=.35
  curve=(np.exp(-.5*((bins[:,None]-ef[None,:])/width)**2)@wf)/(width*np.sqrt(2*np.pi))
  plt.figure(figsize=(7,3.5))
  plt.plot(bins,curve,lw=1.4)
  plt.xlabel(r'RF injection energy $\omega$ (model energy units)')
  plt.ylabel('Gaussian-broadened probability density')
  plt.title(r'Synthetic RF injection spectrum, $N=1$, $\gamma=4$')
  plt.xlim(0,30);plt.ylim(bottom=0);plt.grid(alpha=.2)
  plt.tight_layout();plt.savefig(fig/'rf_synthetic.pdf');plt.savefig(fig/'rf_synthetic.png',dpi=160);plt.close()
print('Independent N=1 three-dimensional energies',energies)
plt.figure(figsize=(7,3.5))
plt.plot([1,2,4],energies,'o-',label='nonperturbative 3D benchmark')
plt.plot([1,2,4],[3,6,12],'s--',label='uniform-state variational value')
plt.xlabel(r'Gaussian coupling $\gamma$')
plt.ylabel('Ground-state energy')
plt.title(r'Three-dimensional two-body benchmark ($N=1$)')
plt.grid(alpha=.2);plt.legend();plt.tight_layout()
plt.savefig(fig/'ground_energy.pdf');plt.savefig(fig/'ground_energy.png',dpi=160)
