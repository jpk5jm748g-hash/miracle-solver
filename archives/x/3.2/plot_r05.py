import numpy as np, matplotlib.pyplot as plt
from scipy.special import expit
from verify_r05 import model,opt
ph,pc=expit(-.5),expit(-2); x0,y0,_,_=opt(1,1,.2)
xs=np.linspace(.15,np.pi/2,130);ys=np.linspace(.1,5.5,140); X,Y=np.meshgrid(xs,ys); P=(ph-pc)/((X+Y+.2)*(1/np.sin(X)**2+2/np.expm1(Y)))
fig,ax=plt.subplots(figsize=(8,3.4),layout='constrained');c=ax.contourf(X,Y,P,levels=21,cmap='viridis');ax.plot(x0,y0,'*',ms=13,mec='white',mfc='#e4a74b',label='Unique maximum');ax.set(xlabel='Exchange phase $x$',ylabel='Thermalization action $y$');ax.legend(loc='upper left');fig.colorbar(c,ax=ax,label='Gross power ($E_0$ per time unit)');fig.savefig('power_r05.pdf');plt.close(fig)
