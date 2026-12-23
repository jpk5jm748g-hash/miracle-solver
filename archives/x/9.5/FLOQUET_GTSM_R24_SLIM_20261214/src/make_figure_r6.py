#!/usr/bin/env python3
"""R6 two-panel independent laboratory/GKSL tests (all values dimensionless)."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from verify_r6 import (
    D,L,T,H,psi,V,h_noisy,eref,P,Gx,gammax,gammaz,rho0,rhs
)
from pathlib import Path
out=Path(__file__).resolve().parent.parent/'figures'/'r6_logical_protection.png'
ts=np.linspace(0,2*T,93)
sol=solve_ivp(lambda t,y:-1j*h_noisy(t)@y,(0.,2*T),psi,t_eval=ts,rtol=3e-11,atol=1e-12,method='DOP853')
assert sol.success
bare=[];dressed=[]
for t,ps in zip(ts,sol.y.T):
    v,_=V(t);q=v@H@v.conj().T
    bare.append(np.vdot(ps,H@ps).real/L)
    dressed.append(np.vdot(ps,q@ps).real/L)
bare=np.array(bare);dressed=np.array(dressed)
sol2=solve_ivp(rhs,(0.,2*T),rho0.ravel(),t_eval=ts,rtol=3e-10,atol=1e-11,method='DOP853')
assert sol2.success
rhos=sol2.y.T.reshape(len(ts),D,D)
zg=np.array([np.trace(P[0]@rho).real for rho in rhos]); xg=np.array([np.trace(Gx[1]@rho).real for rho in rhos])
z0=np.trace(P[0]@rho0).real;x0=np.trace(Gx[1]@rho0).real
fig,ax=plt.subplots(1,2,figsize=(10.6,3.6),constrained_layout=True)
ax[0].plot(ts/T,bare-eref/L,label=r'$\langle H_\ell\rangle-\langle H_\ell\rangle_0$')
ax[0].plot(ts/T,dressed-eref/L,label=r'$\langle Q(t)\rangle-\langle H_\ell\rangle_0$')
ax[0].axhline(0,color='gray',lw=.8,alpha=.5)
ax[0].set_xlabel('Time / driving period');ax[0].set_ylabel('Reference-energy density change')
ax[0].set_title('Noncommuting pathwise gauge noise');ax[0].legend(fontsize=7,loc='best')
ax[0].grid(alpha=.15)
ax[1].plot(ts/T,zg,label=r'$\langle Z_0^g\rangle$ (GKSL)')
ax[1].plot(ts/T,z0*np.exp(-2*gammax*ts),'--',label=r'$e^{-2\gamma_x t}\langle Z_0^g\rangle_0$')
ax[1].plot(ts/T,xg,label=r'$\langle X_1^g\rangle$ (GKSL)')
ax[1].plot(ts/T,x0*np.exp(-2*gammaz*ts),'--',label=r'$e^{-2\gamma_z t}\langle X_1^g\rangle_0$')
ax[1].set_xlabel('Time / driving period');ax[1].set_ylabel('Gauge polarization')
ax[1].set_title('Exact noncommuting-jump decay');ax[1].legend(fontsize=6.5,loc='best')
ax[1].grid(alpha=.15)
fig.savefig(out,dpi=180,bbox_inches='tight')
print({'figure':str(out),'dressed_max_abs_density_error':float(np.max(np.abs(dressed-eref/L))),
       'bare_density_oscillation_span':float(np.ptp(bare)),
       'markov_z_max_error':float(np.max(np.abs(zg-z0*np.exp(-2*gammax*ts))))})
