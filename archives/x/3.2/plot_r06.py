import numpy as np
import matplotlib.pyplot as plt
import json
from verify_r06 import measures,choose_e
r=json.load(open('results_r06.json')); b=r['benchmark']
x=np.linspace(.4,np.pi/2,150);y=np.linspace(.5,6,155);X,Y=np.meshgrid(x,y)
from verify_r06 import DELTA,B0,setup,AUX,EERR
E,k,T0=setup(EERR);s=np.sin(X)**2;a=np.exp(-Y);d=DELTA*(1-a)/(1-a+2*a*s);bb=B0-DELTA*(DELTA-d)/(1+a);P=(s*(d-E*k*bb)-AUX)/(X+Y+T0)
fig,ax=plt.subplots(figsize=(7.1,4.6));levels=np.linspace(0,.036,13);ct=ax.contourf(X,Y,P,levels=levels,cmap='viridis',extend='min');fig.colorbar(ct,ax=ax,label='Net power ($E_0$/time unit)');ax.plot(b['x'],b['y'],'o',ms=7,mfc='white',mec='#16344d',label='Unique certified maximum');c=r['precision_frontier_numerical'][1]['result'];ax.plot(c['x'],c['y'],'^',ms=7,mfc='#f1bf62',mec='#16344d',label='Precision target 16 (different error)');ax.set(xlabel='Exchange phase $x$',ylabel='Thermal action $y$');ax.legend(loc='upper left',fontsize=8);ax.set_title('Fixed detector error $e=0.01$; finite reset time and cost');fig.tight_layout();fig.savefig('power_r06.pdf');plt.close(fig)
