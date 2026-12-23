#!/usr/bin/env python3
import sys, json, math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from casimir_torque_numeric import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import cm

plt.rcParams.update({'font.family':'DejaVu Serif','font.size':10,'axes.linewidth':0.8,'figure.dpi':150,
                     'savefig.dpi':230,'pdf.fonttype':42,'ps.fonttype':42})
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
root=out.parent
with open(root/'results/verification.json') as f: verification=json.load(f)

# Illustration (schematic) of embedded Mobius middle surface and uniaxial director
s=np.linspace(0,2*np.pi,220)
u=np.linspace(-.16,.16,26)
S,U=np.meshgrid(s,u)
rad=.65+U*np.cos(S/2)
X=rad*np.cos(S);Y=rad*np.sin(S);Z=U*np.sin(S/2)
fig=plt.figure(figsize=(7.2,4.7))
ax=fig.add_subplot(111,projection='3d',computed_zorder=False)
face=cm.cividis((np.sin(S/2)+1)/2)
ax.plot_surface(X,Y,Z,facecolors=face,rstride=1,cstride=2,alpha=.85,linewidth=0,shade=False)
ss=np.linspace(0,2*np.pi,350)
ax.plot(.65*np.cos(ss),.65*np.sin(ss),np.zeros_like(ss),color='black',lw=1.15)
ax.scatter([1.65],[0],[0],s=110,c='black',marker='o',label='uniaxial dipole probe')
ax.plot([0,1.65],[0,0],[0,0],ls=':',c='black',lw=0.8)
ax.text(1.68,0,-.07,'B',fontsize=11)
ax.text(.5,0,.15,'A',fontsize=11)
ax.set(xlim=(-.95,1.90),ylim=(-1.2,1.2),zlim=(-.45,.45),xlabel=r'$x$',ylabel=r'$y$',zlabel=r'$z$')
ax.set_box_aspect([2.85,2.4,1.05]);ax.view_init(elev=25,azim=-62)
ax.set_title('Möbius mid-surface embedded in an orientable solid-torus neighborhood',pad=7)
ax.grid(False)
fig.text(.5,.02,'Schematic; cross-section and probe size exaggerated, not to scale',ha='center',fontsize=8)
fig.subplots_adjust(left=0.02,right=0.98,top=.94,bottom=.1)
fig.savefig(out/'fig1_geometry.pdf');fig.savefig(out/'fig1_geometry.png');plt.close(fig)

# Torque angular response in point dipole and 3D ribbon - point probe model at d=2 um
th=np.linspace(-90,90,721)
theta=np.deg2rad(th)
row=verification['angular'][0]
A=row['torque_sin2_Nm'];B=row['torque_cos2_Nm'];D=row['dipole_tau0_Nm']
pointbase=D*(.5*np.sin(2*theta)+np.cos(2*theta))
fig,ax=plt.subplots(figsize=(7.2,4.35))
ax.plot(th,(A*np.sin(2*theta)+B*np.cos(2*theta))*1e34,linewidth=2,label=r'Solid-torus ribbon, $m=+1$')
ax.plot(th,(A*np.sin(2*theta)-B*np.cos(2*theta))*1e34,linewidth=1.7,linestyle='--',label=r'Solid-torus ribbon, $m=-1$')
ax.plot(th,pointbase*1e34,linewidth=1.4,linestyle=':',label=r'Point-polarizability limit, $m=+1$')
ax.axhline(0,color='.55',lw=.6)
ax.set(xlabel=r'Probe axis angle $\theta$ (degrees)',ylabel=r'Casimir torque $\tau$ ($10^{-34}$ N m)',
       title=r'Handedness reversal and geometric corrections ($d=2\ \mu$m, $T=300$ K)')
ax.legend(fontsize=8,loc='best');ax.grid(alpha=.2)
fig.tight_layout();fig.savefig(out/'fig2_angular_torque.pdf');fig.savefig(out/'fig2_angular_torque.png');plt.close(fig)

# distance laws: physical dispersive toy Lorentz and classical comparison
Dvals=np.linspace(1.5,10,100)
fig,ax=plt.subplots(figsize=(7.1,4.5))
for temp,ls in [(0.,'-'),(77.,'--'),(300.,'-.'),(600.,':')]:
    y=[dipole_born_thermal(float(d)*1e-6,temp)[0] for d in Dvals]
    ax.loglog(Dvals,y,lw=1.7,ls=ls,label=f'Point dipole, {temp:.0f} K')
g=verification['angular']
ax.scatter([v['d_um'] for v in g],[v['torque_cos2_Nm'] for v in g],s=38,marker='o',label='3D ribbon, 300 K')
ax.set(xlabel=r'Centre separation $d$ ($\mu$m)',ylabel=r'$|\tau(0)|$ (N m)',title='Retardation, finite-temperature and geometric corrections')
ax.legend(fontsize=8);ax.grid(alpha=.2,which='both');fig.tight_layout()
fig.savefig(out/'fig3_distance_temperature.pdf');fig.savefig(out/'fig3_distance_temperature.png');plt.close(fig)

# microscope energy and torque angular work cycle
fig,ax=plt.subplots(figsize=(7.1,4.15))
pref=row['free_energy_pref'];syy=row['Syy_m_minus3'];szz=row['Szz_m_minus3'];syz=row['Syz_m_minus3']
ang=np.linspace(0,360,1000)
t=np.deg2rad(ang)
F=-pref*(syy*np.cos(t)**2+szz*np.sin(t)**2+2*syz*np.sin(t)*np.cos(t))
ax.plot(ang,(F-F[0])*1e34,lw=1.9)
ax.axhline(0,lw=.7,color='.5')
ax.set(xlabel=r'Angle $\theta$ (degrees)',ylabel=r'$\mathcal{F}(\theta)-\mathcal{F}(0)$ ($10^{-34}$ J)',
       title='Periodic equilibrium free energy: no extractable work over a closed cycle')
ax.set_xlim(0,360);ax.set_xticks([0,90,180,270,360]);ax.grid(alpha=.2)
fig.tight_layout();fig.savefig(out/'fig4_free_energy_cycle.pdf');fig.savefig(out/'fig4_free_energy_cycle.png');plt.close(fig)
print('Generated 4 figures in',out)
