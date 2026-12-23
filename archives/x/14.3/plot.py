from solver import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import AutoMinorLocator
# Reproduce curves directly rather than depending on external outputs.
Ts=np.linspace(65,300,900); c=ring(100)[3]
fig,ax=plt.subplots(figsize=(6.5,3.6),layout='constrained')
ax.plot(Ts, [net(float(t)) for t in Ts],label='Adaptive ring',lw=2)
ax.plot(Ts, [net(float(t),c) for t in Ts],label='Fixed coupling at 100 K',lw=1.6)
ax.plot(Ts, [Pin*(-math.expm1(-(active(float(t))+b)*L))*optical(float(t))-heat(float(t)) for t in Ts],label='Single pass',lw=1.6)
ax.axhline(0,color='0.35',lw=.8); ax.set(xlabel='Crystal temperature (K)',ylabel='Net cooling power (W)',xlim=(65,300)); ax.grid(alpha=.2);ax.legend(frameon=False,loc='lower right',fontsize=8)
fig.savefig('cooling_curves.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.5,3.6),layout='constrained')
Ts=np.linspace(65,120,400)
# replicate saturation model independently in a function without executing verify.py
xsec=1e-24; tau=.001; beam=25e-6; qe=1.602176634e-19
def snet(T):
    p=active(T)/a0
    def losses(P):
        s=(1+p)*xsec*P*tau/(beam*Ep*qe); r=active(T)/(1+s); D=-math.expm1(-(r+b)*L); w=(1-D)*m
        return D,w,r
    lo,hi=0,Pin/(-math.expm1(-b*L)+math.exp(-b*L)*m)*1.01
    for _ in range(70):
        P=(lo+hi)/2; D,w,r=losses(P)
        if P*(D+w)>Pin:hi=P
        else:lo=P
    P=(lo+hi)/2;D,w,r=losses(P)
    return P*D*(eta*Ef/Ep*r/(r+b)-1)-heat(T)
ax.plot(Ts,[net(float(t)) for t in Ts],label='Weak excitation',lw=2)
ax.plot(Ts,[snet(float(t)) for t in Ts],label='Lumped saturation',lw=2)
ax.axhline(0,color='0.35',lw=.8);ax.axvline(76.56403,color='0.4',ls=':',lw=.9);ax.axvline(85.00281,color='0.4',ls=':',lw=.9);ax.set(xlabel='Crystal temperature (K)',ylabel='Net cooling power (W)',xlim=(65,120));ax.grid(alpha=.2);ax.legend(frameon=False,fontsize=9)
fig.savefig('saturation.pdf');plt.close(fig)
