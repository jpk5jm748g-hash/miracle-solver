import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':160})
b=np.linspace(-6,6,601); p=1/(1+np.exp(b)); s=-p*np.log(p)-(1-p)*np.log1p(-p)
fig,ax=plt.subplots(figsize=(6.2,3.0),layout='constrained'); ax.plot(b,p,label=r'$U/\epsilon$'); ax.plot(b,s,label=r'$S/k_B$'); ax.plot(b,b*b*p*(1-p),label=r'$C/k_B$'); ax.axvline(0,color='0.45',lw=.8,ls='--'); ax.set(xlabel=r'Dimensionless inverse temperature $\beta\epsilon$',ylabel='Dimensionless value'); ax.legend(frameon=False,ncol=3,loc='upper center'); fig.savefig('spin_thermodynamics.pdf'); plt.close(fig)
x=np.linspace(.2,.8,401); ss=-x*np.log(x)-(1-x)*np.log1p(-x); f=x-ss/np.log(4); w=f[-1]-f; qminus=.8-x; qplus=w-qminus
fig,ax=plt.subplots(figsize=(6.2,3.0),layout='constrained'); ax.plot(x,w,label=r'$W_{\rm rev}/\epsilon$'); ax.plot(x,qminus,label=r'$Q_-/\epsilon$'); ax.plot(x,qplus,label=r'$Q_0/\epsilon$'); ax.axvline(.5,color='0.45',lw=.8,ls='--'); ax.set(xlabel='Final excited-state probability',ylabel='Energy per spin / gap'); ax.legend(frameon=False); fig.savefig('discharge.pdf'); plt.close(fig)
