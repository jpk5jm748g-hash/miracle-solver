"""Plot exact moment-tail bounds, not a measured or simulated dynamic structure factor."""
import math
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
R=Path(__file__).resolve().parent
Jzz=1.;J=.16;L=6
z=math.sin(math.pi/(2*L))**2
mu0=.25
mu2=3*J*J*z
mu4=(4.5*Jzz*Jzz*J*J+24*J**4)*z+72*J**4*z*z
D=2*math.sin(math.pi/(2*L))
B=12*(abs(Jzz)/4+J)
energies=np.geomspace(2,1600,350)
second=np.minimum(mu0,mu2/energies**2)
fourth=np.minimum(second,mu4/energies**4)
all_bounds=[]
for omega in energies:
    # Large enough for all minimizing integers (the objective grows after n>omega/B).
    nmax=max(12,math.ceil(2*omega/B)+8)
    logs=[math.log(144)+3*math.log(4*n-3)+2*math.log(J*D)-2*math.log(B)
          +2*n*math.log(B/omega)+2*math.lgamma(n+1)
          for n in range(1,nmax+1)]
    all_bounds.append(math.exp(min(0.,min(logs))))
optimized=np.minimum(fourth,np.asarray(all_bounds))
fig,ax=plt.subplots(figsize=(8,4.8))
ax.loglog(energies,second,label=r'Exact $\mu_2$ / $\Omega^2$ envelope')
ax.loglog(energies,fourth,label=r'Exact $\mu_4$ / $\Omega^4$ envelope')
ax.loglog(energies,optimized,label='Optimized all-order certificate')
ax.set_xlabel(r'Energy threshold $\Omega$ (arbitrary units)')
ax.set_ylabel('Upper bound on two-sided spectral weight')
ax.set_title('QSI-26: rigorous tail envelopes, not a photon spectrum')
ax.set_ylim(1e-26,0.4)
ax.grid(alpha=.23,which='both');ax.legend(fontsize=8)
fig.tight_layout()
p=R/'figures'/'allmoments_R26_tail.png';fig.savefig(p,dpi=190);plt.close(fig)
print(p)
