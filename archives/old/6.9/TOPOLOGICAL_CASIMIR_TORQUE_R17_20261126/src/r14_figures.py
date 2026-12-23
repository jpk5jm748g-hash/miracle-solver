#!/usr/bin/env python3
"""Produce reproducible R14 analytic-bound illustrations (not measurements)."""
from fractions import Fraction as F
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
root=Path(__file__).resolve().parents[1]
out=root/'figures'
out.mkdir(exist_ok=True)
G=539041543268/12490208085033
pilo=333/106;pihi=355/113;g=1.41
VAm=.00445;VBm=.000906
gamma=(49/20)/(4*pilo*g**3)
def margin(e):
    den=(1-e)**2-e*e*gamma*gamma*VAm*VBm
    U=((1-e)+e*gamma*VBm)/den
    V=((1-e)+e*gamma*VAm)/den
    E=e*U+e*gamma*VBm*V
    return (G/(2*pihi)-2*(99/70)*gamma*E)/(1+e/3)-e*gamma**2*VAm*U**2/(1-e)**2
xs=np.linspace(.0001,.035,600)
fig,ax=plt.subplots(figsize=(6.5,3.7))
ax.plot(xs,[margin(e) for e in xs],lw=1.8,label='Conservative all-orders sign margin')
ax.axhline(0,linestyle='--',linewidth=.8)
for x in [.005,.020,.032,.033]:
 ax.scatter([x],[margin(x)],s=23)
ax.set_xlabel('Independent material-contrast ceiling')
ax.set_ylabel('Certified lower bound (µm$^{-3}$)')
ax.set_title('R14: exact spherical depolarization improves the sign domain')
ax.legend(fontsize=8,frameon=False)
ax.grid(alpha=.2)
fig.tight_layout()
fig.savefig(out/'fig16_r14_uniform_allorders.pdf')
plt.close(fig)

D=2.59
Ls=np.linspace(180,650,500)
def bornmargin(L):
 c=(4*np.pi/3)/L**3
 e=1122*D**2/(L**5*(1-D/L)**5)
 return c*G-4*e/g**3-(c+e)**2
fig,ax=plt.subplots(figsize=(6.5,3.7))
ax.plot(Ls,[bornmargin(v)*1e9 for v in Ls],lw=1.8)
ax.axhline(0,linestyle='--',lw=.8)
ax.axvline(260,linestyle=':',lw=1.2,label='Certified: $L\\geq260$ µm')
ax.scatter([260],[bornmargin(260)*1e9],s=30)
ax.set_xlabel('Cubic period $L$ (µm)')
ax.set_ylabel('Born sign-enclosure margin (10$^{-9}$ µm$^{-6}$)')
ax.set_title('R14: explicit finite-period static-Born sign budget')
ax.grid(alpha=.2)
ax.legend(frameon=False,fontsize=8)
fig.tight_layout()
fig.savefig(out/'fig17_r14_finite_L_born.pdf')
plt.close(fig)
print('R14 ANALYTIC-BOUND FIGURES GENERATED')
