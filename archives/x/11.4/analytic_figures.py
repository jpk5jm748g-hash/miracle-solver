"""Plot explicit analytic formulas; no independent external solve."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).parent
plt.rcParams.update({'font.size':10,'axes.grid':True,'grid.alpha':.2,'figure.dpi':150})
t=np.linspace(0,4*np.pi,1201); r=.4; D=r*r-2j*r*np.exp(1j*t)
lam=np.sqrt(abs(D))*np.exp(.5j*np.unwrap(np.angle(D)))
fig,ax=plt.subplots(figsize=(6.2,3.1),layout='constrained')
ax.plot(t/np.pi,lam.real,label=r'Re $\lambda_++2i$');ax.plot(t/np.pi,-lam.real,'--',label=r'Re $\lambda_-+2i$');ax.plot(t/np.pi,lam.imag,label=r'Im $\lambda_++2i$');ax.plot(t/np.pi,-lam.imag,'--',label=r'Im $\lambda_-+2i$');ax.axvline(2,color='0.5',ls=':');ax.set(xlabel=r'Loop angle / $\pi$',ylabel='Normalized eigenvalue');ax.legend(ncol=2,fontsize=8);fig.savefig(p/'monodromy.pdf');plt.close(fig)
g=1+np.geomspace(1e-5,2,300);K=g*g/(g*g-1)
fig,ax=plt.subplots(figsize=(6.2,3.1),layout='constrained');ax.loglog(g-1,K,label=r'$K=g^2/(g^2-1)$');ax.loglog(g-1,1/(2*(g-1)),'--',label='Near-EP asymptote');ax.set(xlabel=r'$g/\gamma-1$',ylabel='Petermann factor');ax.legend();fig.savefig(p/'petermann.pdf');plt.close(fig)
# schematic of ideal ring network (not lithography)
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle
fig,ax=plt.subplots(figsize=(6.2,3.1),layout='constrained');ax.set_aspect('equal');ax.axis('off');ax.set_xlim(-2.5,2.5);ax.set_ylim(-1.6,1.6)
for x,label,loss in [(-1.1,'Ring 1',r'$a_1=0.12$'),(1.1,'Ring 2',r'$a_2=0.04$')]:
    ax.add_patch(Circle((x,0),.93,fill=False,lw=2,color='#175d78'));ax.text(x,0.2,label,ha='center',weight='bold');ax.text(x,-.1,loss,ha='center');ax.add_patch(Rectangle((x-.28,.86),.56,.14,color='#b76334'));ax.text(x,1.2,'Matched loss',ha='center',fontsize=9)
ax.add_patch(Rectangle((-.22,-.31),.44,.62,fc='#b1b8ba',ec='black'));ax.text(0,-.51,'Coupler $U$',ha='center',fontsize=9);ax.text(0,-1.35,'Equal round-trip delay; independently tunable differential phase',ha='center',fontsize=9);fig.savefig(p/'ring_design.pdf');plt.close(fig)
