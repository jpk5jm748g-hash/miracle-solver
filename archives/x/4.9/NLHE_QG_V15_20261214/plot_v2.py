from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).parent
N=np.array([32,64,128,256,512,1024])
lo=np.array([8.268517485160639e-7,8.599435177578745e-7,8.767438516434403e-7,8.851531294410254e-7,8.89339475769426e-7,8.914362196865451e-7])
hi=np.array([9.61179235555574e-7,9.271606894678419e-7,9.103540698850136e-7,9.019567294131202e-7,8.97740844049528e-7,8.956368571216298e-7])
fig,ax=plt.subplots(figsize=(6,3.5))
ax.fill_between(N,lo*1e7,hi*1e7,alpha=.25,label='Certified 2D inclusion')
ax.plot(N,lo*1e7,'o-',linewidth=1,label='Rational lower bound')
ax.plot(N,hi*1e7,'o-',linewidth=1,label='Rational upper bound')
ax.set_xscale('log',base=2)
ax.set_xticks([32,64,128,256,512,1024],labels=['32','64','128','256','512','1024'])
ax.set_xlabel('2D rational cells per axis')
ax.set_ylabel(r'$D_{yz}\times10^{7}$')
ax.grid(alpha=.2);ax.legend(fontsize=8)
fig.tight_layout();fig.savefig(P/'fig_coarea_enclosure.png',dpi=210);plt.close(fig)

r1=1.;r2=2.;ell=np.log(2);delta=.30
x=np.linspace(-2.05,2.05,301);y=x
X,Y=np.meshgrid(x,y);R=np.hypot(X,Y);theta=np.arctan2(Y,X)
R_safe=np.where(R>0,R,1.0)
profile=delta/(2*ell)*(1-(R**2+(r1*r2/R_safe)**2)/(r1*r1+r2*r2))*np.cos(2*theta)
mask=(R<=r1)|(R>=r2)
profile=np.ma.masked_where(mask,profile)
fig,ax=plt.subplots(figsize=(5.2,4.25))
sc=ax.pcolormesh(X,Y,profile,cmap='coolwarm',shading='nearest',vmin=-.06,vmax=.06)
for rad in (r1,r2):ax.add_patch(plt.Circle((0,0),rad,fill=False,color='black',linewidth=.7))
ax.set_aspect('equal');ax.set_xlabel(r'$x/R_1$');ax.set_ylabel(r'$y/R_1$')
fig.colorbar(sc,ax=ax,label=r'$\delta u_1/V$')
fig.tight_layout();fig.savefig(P/'fig_anisotropic_correction.png',dpi=210);plt.close(fig)
print('wrote new figures')
