#!/usr/bin/env python3
"""Illustrative plot of the exact-rational R13 majorant (not used as proof)."""
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from fractions import Fraction as F
p=Path(__file__).resolve().parents[1]
R=F(1,2);a=F(3,100);b=F(3,200);d=F(2)
h=d-R-a;mu2=(a*a+b*b)/4
geom_error=mu2*(24/(R*h**4)+(1+a/R)*102/h**5)
Ilo=F(248,4913)-geom_error
lead=float(Ilo*F(7,44))
gamma=float(F(5,24)/(F(141,100)**3))
va=float(F(5,1000));vb=float(F(1,1000))
chis=np.linspace(0,0.005,201)
vs=va*vb
s2=chis**2*vs*gamma**2
E=2*gamma*(chis*(7+2*chis)+s2*(4.5+2*chis))+chis*gamma**2*(va*(2+2*chis+2*s2)+vb*(5+4*chis+2*s2))
plt.figure(figsize=(6.1,3.7))
plt.plot(chis, np.full_like(chis,lead), label='Lower bound for first-order coefficient')
plt.plot(chis, E, label='Upper bound for all-orders remainder')
plt.plot(chis, lead-E, label='Certified signed margin')
plt.axhline(1/650, ls='--',lw=1,label='Theorem margin 1/650')
plt.xlabel('Upper bound on static dielectric contrast')
plt.ylabel(r'Normalized coefficient ($\mu$m$^{-3}$)')
plt.title('All-orders cubic-image torque-sign certificate')
plt.grid(alpha=0.23)
plt.legend(fontsize=7,loc='best')
plt.tight_layout()
plt.savefig(p/'figures/fig15_r13_schur_margin.pdf')
plt.savefig(p/'results/r13_margin.png',dpi=165)
print('Plot generated; exact proof is src/r13_allorders_periodic_sign.py')
