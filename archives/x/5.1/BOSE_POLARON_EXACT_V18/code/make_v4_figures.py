#!/usr/bin/env python3
"""Reproducible non-certified display curves for certified V4 invariants.
Spectrum is exact finite-dimensional eigenvector decomposition up to IEEE
floating-point precision; Gaussian broadening is only plot resolution.
"""
import os,json
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
F=os.path.join(ROOT,'figures'); O=os.path.join(ROOT,'verification')
sdata=json.load(open(os.path.join(O,'SCATTERING_RATIONAL.json')))
lams=np.array([r['lambda'] for r in sdata],dtype=float)
lo=np.array([float(r['a_over_sigma_lower']) for r in sdata]);hi=np.array([float(r['a_over_sigma_upper']) for r in sdata])
fig,ax=plt.subplots(figsize=(5.6,3.4))
ax.fill_between(lams,lo,hi,alpha=.17,label='Rigorous finite-coupling bounds')
ax.plot(lams,lo,'o-',label='Lower enclosure')
ax.plot(lams,hi,'s-',label='Upper enclosure')
ax.plot(lams,np.sqrt(2*np.log(lams)),':',label=r'$\sqrt{2\log\lambda}$ asymptotic reference')
ax.set_xscale('log');ax.set_xlabel(r'Dimensionless repulsive coupling $\lambda$');ax.set_ylabel(r'Scattering length $a/\sigma$')
ax.legend(loc='upper left',fontsize=8);ax.grid(alpha=.25);fig.tight_layout()
fig.savefig(os.path.join(F,'v4_scattering_bounds.pdf'));plt.close(fig)
pts=[(a,b,c) for a in range(3) for b in range(3) for c in range(3)]; pos={p:i for i,p in enumerate(pts)}
def sh(p,a,s):
 z=list(p);z[a]=(z[a]+s)%3;return tuple(z)
def wnum(p):return 64//(4**sum(q!=0 for q in p))
nei=[];d0=[];dg=[]
for x in pts:
 for y in pts:
  neigh=[]
  for ax in range(3):
   for s in [-1,1]:
    neigh.extend([27*pos[sh(x,ax,s)]+pos[y],27*pos[x]+pos[sh(y,ax,s)],27*pos[sh(x,ax,-s)]+pos[sh(y,ax,-s)]])
  nei.append(neigh)
  base=18+3*(x==y)
  d0.append(base);dg.append(base+(wnum(x)+wnum(y))/6)
nei=np.array(nei);D=729
A=coo_matrix((-np.ones(nei.size),(np.repeat(np.arange(D),18),nei.ravel())),shape=(D,D)).toarray()
H0=A+np.diag(d0);Hg=A+np.diag(dg)
e0,v0=eigh(H0,subset_by_index=[0,0],check_finite=False)
eig,vg=eigh(Hg,check_finite=False)
initial=v0[:,0]; weights=(vg.T@initial)**2
energy=eig-e0[0]
assert abs(weights.sum()-1)<1e-11
raw=[float(np.dot(weights,energy**k)) for k in range(1,5)]
from math import comb
centered=[sum(comb(j,k)*(-raw[0])**(j-k)*(raw[k-1] if k else 1.) for k in range(j+1)) for j in range(1,5)]
assert abs(raw[0]-8/3)<1e-10
print('Full spectral decomposition: Z0=',weights[0], 'first centered moments',centered)
# Spectral total ~all weights on bounded energy range with Gaussian display resolution
xgrid=np.linspace(max(0,energy.min()-1),max(12,np.percentile(energy,90)),1500)
sigma=.25
line=np.zeros_like(xgrid)
for ww,ee in zip(weights,energy):
 if ww>1e-12:
  line+=ww/np.sqrt(2*np.pi)/sigma*np.exp(-.5*((xgrid-ee)/sigma)**2)
fig,ax=plt.subplots(figsize=(5.7,3.3))
ax.plot(xgrid,line,label=r'$\delta=0.25$ display convolution')
ax.axvline(energy[0],linestyle='--',label='Certified ground-line location')
ax.set_xlim(0,17)
ax.set_xlabel(r'Injection energy $\omega$ (lattice units)')
ax.set_ylabel('Normalized smoothed spectral density')
ax.legend(fontsize=8);ax.grid(alpha=.2);fig.tight_layout()
fig.savefig(os.path.join(F,'v4_lattice_rf_spectrum.pdf'));plt.close(fig)
with open(os.path.join(O,'INDEPENDENT_FULL_SPECTRAL_SUM.txt'),'w') as f:
 f.write(f'eigen_count {len(eig)}\n')
 f.write(f'weights_sum {weights.sum():.15f}\n')
 f.write(f'pole_weight_numeric {weights[0]:.15f}\n')
 f.write(f'Eshift_numeric {energy[0]:.15f}\n')
 f.write('raw moments '+repr(raw)+'\n')
 f.write('centered moments '+repr(centered)+'\n')
 f.write('Gaussian display resolution only, no intrinsic lifetime extracted.\n')
