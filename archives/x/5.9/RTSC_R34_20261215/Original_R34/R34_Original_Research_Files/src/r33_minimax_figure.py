#!/usr/bin/env python3
"""Plot both physical model channels and exact global minimax on one flux half-cell."""
from pathlib import Path
import math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent.parent
sigma=.25;rho=.2;c=rho*rho/2
Aplus=max(2.50-.12,2.50*math.exp(-sigma*sigma/2))
Aminus=max(2.51-.12,2.51*math.exp(-sigma*sigma/2))
xmin=max(0,min(.5,.25+math.log(Aplus/Aminus)/c))
x=np.linspace(0,.5,501)
yplus=Aplus*np.exp(-c*x*x)
yminus=Aminus*np.exp(-c*(.5-x)**2)
env=np.maximum(yplus,yminus)
amin=max(Aplus*math.exp(-c*xmin*xmin),Aminus*math.exp(-c*(.5-xmin)**2))
fig,ax=plt.subplots(figsize=(7.2,3.7))
ax.plot(x,yplus,'--',label=r'periodic sector $A_+e^{-cx^2}$',lw=1.4)
ax.plot(x,yminus,'--',label=r'antiperiodic sector $A_-e^{-c(1/2-x)^2}$',lw=1.4)
ax.plot(x,env,lw=2.5,label=r'exact $A(\phi)$')
ax.scatter([xmin],[amin],marker='o',zorder=10)
ax.annotate(r'$A_{\min}$ at $\phi_*$',(xmin,amin),xytext=(xmin+.045,amin+.0018),arrowprops={'arrowstyle':'->'},fontsize=10)
ax.set(xlabel=r'flux $\phi=\Phi/\Phi_0$',ylabel='reduced pairing amplitude',title='Exact interlaced-sector minimax for the R33 toy inputs')
ax.grid(alpha=.25);ax.legend(fontsize=9,loc='lower right')
fig.tight_layout();fig.savefig(p/'figures/r33_flux_minimax.pdf')
print('R33 figure',p/'figures/r33_flux_minimax.pdf', 'minimum',xmin,amin)
