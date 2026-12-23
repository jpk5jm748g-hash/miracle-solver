import numpy as np, json, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, FancyArrowPatch
from pathlib import Path
B=Path(__file__).resolve().parents[1]; D=B/'data'; F=B/'figures'; F.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':10,'figure.dpi':150,'axes.spines.top':False,'axes.spines.right':False,'font.family':'DejaVu Sans','axes.grid':True,'grid.alpha':.22})
def save(fig,name):
 fig.tight_layout();fig.savefig(F/(name+'.pdf'),bbox_inches='tight');plt.close(fig)
a=np.loadtxt(D/'transmission.csv',delimiter=',',skiprows=1);fig,ax=plt.subplots(figsize=(6.5,3.0));
for j in [0,2,3,4]: ax.plot(a[:,0],a[:,j+1],label=f'{j/10:.1f} V');
ax.set(xlabel='Longitudinal energy (eV)',ylabel='Transmission',xlim=(0,.42),ylim=(0,1.04));ax.legend(ncol=4,loc='upper right');save(fig,'transmission')
a=np.loadtxt(D/'iv.csv',delimiter=',',skiprows=1);b=np.loadtxt(D/'iv_sp.csv',delimiter=',',skiprows=1);c=np.loadtxt(D/'sp_refinement.csv',delimiter=',',skiprows=1);fig,ax=plt.subplots(figsize=(6.5,3.2));ax.plot(a[:,0],a[:,3]*1e6,label='Fixed potential, 0.05 nm');ax.plot(b[:,0],b[:,1]*1e6,label='Self-consistent, 0.10 nm');ax.plot(c[:,0],c[:,2]*1e6,'o',ms=4,label='SP refinement, 0.05 nm');ax.axvline(.22,color='.4',ls=':');ax.set(xlabel='Intrinsic voltage (V)',ylabel='Current (µA)',xlim=(0,.65));ax.legend();save(fig,'iv')
a=np.loadtxt(D/'sp_profile.csv',delimiter=',',skiprows=1);fig,ax=plt.subplots(figsize=(6.5,3));ax.plot(a[:,0],a[:,1],label='Electrostatic potential');ax.set(xlabel='Position (nm)',ylabel='Potential (V)');ax2=ax.twinx();ax2.plot(a[:,0],a[:,2]/1e24,color='#bf5b17',label='Electron density');ax2.set_ylabel('Density ($10^{24}$ m$^{-3}$)',color='#bf5b17');ax2.grid(False);save(fig,'profile')
r=json.load(open(D/'oscillator.json'));a=np.loadtxt(D/'oscillator_trace.csv',delimiter=',',skiprows=1);fig,ax=plt.subplots(figsize=(6.5,3.1));m=a[:,0]<17;ax.plot(a[m,0],a[m,1],label='External node');ax.plot(a[m,0],a[m,2],label='Intrinsic diode',ls='--');ax.set(xlabel='Time (ps)',ylabel='Voltage (V)');ax.legend();save(fig,'oscillation')
fig,ax=plt.subplots(figsize=(6.5,3.1));names=['Matched port','Passive RF loss','Series resistor','Transport heat'];vals=1e3*np.array([r['port_mW'],r['passive_mW'],r['series_mW'],r['transport_mW']]);ax.barh(names,vals,color=['#187d89','#73849b','#73849b','#73849b']);ax.invert_yaxis();ax.set_xlabel('Cycle-averaged power (µW)');ax.set_xlim(0,65)
for i,v in enumerate(vals):ax.text(v+.7,i,f'{v:.3f}',va='center')
save(fig,'ledger')
a=np.loadtxt(D/'em_fields.csv',delimiter=',',skiprows=1);fig,ax=plt.subplots(figsize=(6.5,3));ax.plot(a[:,0],a[:,1],label='Ring standing wave');ax.plot(a[:,3],a[:,4],label='Outgoing port, Re(V)');ax.plot(a[:,3],np.hypot(a[:,4],a[:,5]),ls=':',label='Outgoing port, |V|');ax.set(xlabel='Unfolded propagation distance (µm)',ylabel='Normalized voltage phasor');ax.legend(loc='best');save(fig,'em_fields')
a=np.genfromtxt(D/'design_sweep.csv',delimiter=',',names=True);fig,ax=plt.subplots(figsize=(6.5,3));sc=ax.scatter(a['frequency_THz']*1e3,a['port_mW']*1e3,c=a['efficiency']*100,cmap='viridis',s=45,edgecolors='none');fig.colorbar(sc,ax=ax,label='Port efficiency (%)');ax.set(xlabel='Oscillation frequency (GHz)',ylabel='Matched-port output (µW)');save(fig,'sweep')
# Conceptual device blueprint. No mask-release status.
fig,ax=plt.subplots(figsize=(7.1,4.6));ax.set(xlim=(0,14),ylim=(0,9));ax.axis('off');
ax.text(.15,8.65,'A  |  Vertical RTD stack (active layers to scale in thickness)',weight='bold',fontsize=11)
colors=['#c8d7e6','#bc6e50','#76aab5','#bc6e50','#c8d7e6'];ys=[5.1,5.9,6.2,7.2,7.5];hs=[.8,.3,1,.3,.8];labels=['Emitter contact / spacer (TBD)','AlAs-like barrier, 1.5 nm','InGaAs-like well, 5.0 nm','AlAs-like barrier, 1.5 nm','Collector contact / spacer (TBD)'];
for y,h,col,lab in zip(ys,hs,colors,labels):
 ax.add_patch(Rectangle((.5,y),4,h,facecolor=col,edgecolor='#30465c'));ax.text(4.7,y+h/2,lab,va='center',fontsize=9)
ax.text(.5,4.65,'Mesa: 0.70 × 0.70 µm; contact layers not specified',fontsize=9)
ax.plot([.15,13.8],[4.3,4.3],color='.75');ax.text(.15,3.95,'B  |  RF lumped network and alternative TEM ring',weight='bold',fontsize=11)
# RF diagram: node chain and parallel elements depicted as labelled blocks
ax.add_patch(Rectangle((.4,2.35),2.1,.68,fill=False,ec='#30465c'));ax.text(1.45,2.69,'DC + bias L',ha='center',va='center',fontsize=9);ax.plot([2.5,3.2],[2.69,2.69],color='#30465c');ax.scatter([3.2],[2.69],s=15,color='#30465c');ax.add_patch(Rectangle((3.6,2.35),1.3,.68,fill=False,ec='#30465c'));ax.text(4.25,2.69,'5 Ω',ha='center',va='center');ax.plot([3.2,3.6],[2.69,2.69],color='#30465c');ax.plot([4.9,5.5],[2.69,2.69],color='#30465c');ax.add_patch(Rectangle((5.5,2.35),2.1,.68,fill=False,ec='#30465c'));ax.text(6.55,2.69,'RTD || 6.78 fF',ha='center',va='center',fontsize=9);ax.plot([3.2,3.2],[2.69,1.55],color='#30465c');ax.add_patch(Rectangle((2.15,.65),2.1,.9,fill=False,ec='#30465c'));ax.text(3.2,1.1,'Cp + matched\nport + loss',ha='center',va='center',fontsize=9);ax.text(.4,.27,'L = 47.80 pH; Cp = 1.7 fF; port = 250 Ω',fontsize=9)
ax.add_patch(Circle((10.6,2.15),1.28,fill=False,ec='#187d89',lw=5));ax.add_patch(Circle((10.6,2.15),.98,fill=False,ec='#187d89',lw=1));ax.plot([9.32,8.6],[2.15,2.15],color='#30465c',lw=2);ax.text(10.6,2.15,'TEM ring\n630 µm',ha='center',va='center',fontsize=9);ax.text(10.6,.45,'108 Ω; idealized, not a mask',ha='center',fontsize=8);save(fig,'blueprint')
