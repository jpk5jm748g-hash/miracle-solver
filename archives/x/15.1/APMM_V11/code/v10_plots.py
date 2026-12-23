from pathlib import Path
import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,Rectangle
P=Path(__file__).resolve().parents[1];D=np.load(P/'data/v10_field.npz');x=D['x_mm'];z=D['z_mm'];rf=D['rf'];dc=D['dc'];h=x[1];j=json.loads((P/'data/v10_system.json').read_text());gate=np.load(P/'data/v10_gate.npz');
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':160})
def save(fig,n):
    fig.savefig(P/'figures'/f'v10_{n}.pdf',bbox_inches='tight');fig.savefig(P/'design'/f'{n}.png',dpi=180,bbox_inches='tight');plt.close(fig)
# full RF/DC slices via mirror symmetry.
def mirror2(A):return np.concatenate([A[:0:-1,:],A],axis=0)
xx=np.r_[-x[:0:-1],x];zz=np.r_[-z[:0:-1],z]
fig,ax=plt.subplots(1,2,figsize=(9,3.4),layout='constrained')
a=mirror2(rf[:,:,0]);a=np.concatenate([a[:,:0:-1],a],axis=1)
cs=ax[0].contourf(xx,xx,100*a.T,levels=np.linspace(-50,50,25),cmap='coolwarm');fig.colorbar(cs,ax=ax[0],label='RF amplitude (V)');ax[0].set(xlim=(-3,3),ylim=(-3,3),xlabel='x (mm)',ylabel='y (mm)',title='RF cross section, z = 0');ax[0].set_aspect('equal')
b=mirror2(dc[:,0,:]);b=np.concatenate([b[:,:0:-1],b],axis=1);cs=ax[1].contourf(zz,xx,5*b,levels=np.linspace(0,5,21),cmap='viridis');fig.colorbar(cs,ax=ax[1],label='DC potential (V)');ax[1].set(xlim=(-5,5),ylim=(-3,3),xlabel='z (mm)',ylabel='x (mm)',title='DC axial slice, y = 0');ax[1].set_aspect('equal')
save(fig,'field')
fig,ax=plt.subplots(figsize=(6.9,3.2),layout='constrained');z=gate['z_mm'];l=gate['left'];r=gate['right'];
for a,b in [(5,5),(0,5),(5,-2)]:ax.plot(z,a*l+b*r,label=f'Left {a} V / right {b} V')
ax.set(xlim=(-7,7),xlabel='Axial position (mm)',ylabel='On-axis potential (V)',title='Independent axial-gate basis');ax.axhline(0,color='0.6',lw=.6);ax.legend(frameon=False,fontsize=8);save(fig,'gate')
# Rate model independently evaluated at dense times, imported from numerical generator without rerunning trajectories.
from scipy.linalg import expm
p=j['rate_params'];G=np.zeros((5,5))
for a,b,k in [(0,1,p['k']*p['n_h2']),(0,4,p['loss_a']),(1,2,p['cool']*p['para']),(1,3,p['cool']*(1-p['para'])),(1,4,p['loss_b']),(3,2,p['spin_wp']),(2,3,p['spin_pw']),(2,4,p['loss_g']),(3,4,p['loss_g'])]:G[b,a]+=k;G[a,a]-=k
t=np.geomspace(.0001,2,400);v=np.array([expm(G*s)[:,0] for s in t]);fig,ax=plt.subplots(figsize=(7,3.2),layout='constrained');ax.semilogx(t*1e3,v[:,2],label='Target para state');ax.semilogx(t*1e3,v[:,1:4].sum(axis=1),label='All H3+');ax.semilogx(t*1e3,v[:,4],label='Loss');ax.axvline(j['rate_optimal_time_s']*1e3,ls='--',color='0.4',label='Throughput optimum');ax.axvline(j['max_yield_time_s']*1e3,ls=':',color='0.4',label='Target probability optimum');ax.set(xlabel='Hold time (ms)',ylabel='Probability',ylim=(0,1.03),title='Illustrative uncalibrated five-state kinetics');ax.legend(loc='lower right',fontsize=8,frameon=False);save(fig,'kinetics')
