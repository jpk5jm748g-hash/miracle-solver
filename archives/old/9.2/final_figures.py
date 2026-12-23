import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,FancyBboxPatch,Circle
import numpy as np,json,csv
D=json.load(open('design.json'));q=json.load(open('verified_cat_results.json'));ci=json.load(open('ci_results.json'));ss=json.load(open('extended_snapshot_results.json'));sp=json.load(open('spin_results.json'));wave=list(csv.DictReader(open('awg_samples.csv')));plt.rcParams.update({'font.size':9,'pdf.fonttype':42})
# Revised reference wiring specification, not fabrication CAD.
f=plt.figure(figsize=(8.0,10.5));gs=f.add_gridspec(3,1,height_ratios=[1.1,1.7,.8],hspace=.52)
a=f.add_subplot(gs[0]);a.set_title('A  |  Active tile drive and RF readout specification',loc='left',weight='bold');a.set_xlim(0,10);a.set_ylim(0,4);a.axis('off')
def box(ax,x,y,w,h,txt,fc='#e6eef2'):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.04',fc=fc,ec='#385365'));ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=8)
def arr(ax,x,y,X,Y):ax.annotate('',(X,Y),(x,y),arrowprops={'arrowstyle':'->','color':'#385365','lw':1.1})
box(a,.05,2.6,2.35,.85,'Fast AWG / 12 bit\n10 GS/s, 0.2 V span');box(a,2.65,2.6,2.15,.85,'50 ohm / 2 pF\nRC low-pass');box(a,5.05,2.6,2.25,.85,'Barrier B12\n25 to 55.01 mV');box(a,7.55,2.6,2.4,.85,'DC P1 / P2\n120 mV reference');arr(a,2.4,3.025,2.65,3.025);arr(a,4.8,3.025,5.05,3.025);arr(a,7.55,3.025,7.3,3.025)
box(a,.05,.65,2.35,.9,'Gaussian EDSR*\n5 MHz peak Rabi');box(a,2.65,.65,2.15,.9,'Spin-to-charge*\n3 nA target contrast');box(a,5.05,.65,2.25,.9,'RF resonator*\n254.85 MHz, Q=25');box(a,7.55,.65,2.4,.9,'ADC / controller*\n10 us integration');arr(a,2.4,1.1,2.65,1.1);arr(a,4.8,1.1,5.05,1.1);arr(a,7.3,1.1,7.55,1.1);arr(a,6.175,2.6,3.725,1.55)
a.text(.05,.15,'* Functional specification; actual microwave, sensor, amplifier and interconnect not extracted.',fontsize=8)
a=f.add_subplot(gs[1]);a.set_title('B  |  Verified-cat correction: dedicated abstract coupling graph',loc='left',weight='bold');a.axis('off');a.set_xlim(-.5,10.5);a.set_ylim(-.5,5.8)
# 5 shared data nodes. Four dedicated cat blocks: 5 ancillas per block, 25 sites total.
for j in range(5):
 x=1.1+1.9*j;a.add_patch(Circle((x,5.05),.22,fc='#247c87',ec='#1b5260'));a.text(x,5.05,f'D{j+1}',ha='center',va='center',fontsize=8,color='white')
from verify_qec import ST
for k,s in enumerate(ST):
 y=3.95-k*1.15;active=[(j,c) for j,c in enumerate(s) if c!='I'];a.text(-.15,y,f'S{k+1}',weight='bold',va='center');a.text(.48,y-.32,s,fontsize=7)
 xs=[1.1+1.9*j for j,c in active]
 for idx,(x,(j,c)) in enumerate(zip(xs,active)):
  a.add_patch(Rectangle((x-.23,y-.2),.46,.4,fc='#e6c77e',ec='#8b6331'));a.text(x,y,f'C{idx+1}',ha='center',va='center',fontsize=7);a.text(x,y+.3,f'D{j+1}:{c}',ha='center',fontsize=7,color='#365762')
  if idx: a.plot([xs[0],x],[y-.24,y-.24],lw=.8,color='#c97737',alpha=.8)
  a.plot([x,9.75],[y+.22,y+.22],lw=.65,color='#748aa0',alpha=.65)
 a.add_patch(Circle((9.75,y),.2,fc='#d8e4ec',ec='#496478'));a.text(9.75,y,'V',ha='center',va='center',fontsize=8)
a.text(.1,-.38,'Orange: cat preparation star. Gray: verification edges. Data links identified above each cat site.',fontsize=7.6)
a=f.add_subplot(gs[2]);a.set_title('C  |  Resource and layout requirements',loc='left',weight='bold');a.axis('off');a.text(0,.85,'25 dedicated sites = 5 data + 4 × (4 cat + 1 verifier)',weight='bold',transform=a.transAxes);a.text(0,.61,'44 required direct couplers; four full syndrome rounds; reject and retry a failed cat.',transform=a.transAxes);a.text(0,.36,'The graph is a netlist requirement, not a planar gate layout. Crossings and long-range\nconnections require a new physical routing/coupler design.',transform=a.transAxes);a.text(0,.08,'Full edge list: coupler_graph.csv',transform=a.transAxes,fontsize=8,color='#46515a')
f.suptitle('GTSM V30  /  Revised design after numerical and fault audit',fontsize=14,weight='bold',y=.985);f.savefig('FINAL_BLUEPRINT.pdf',bbox_inches='tight');f.savefig('FINAL_BLUEPRINT.svg',bbox_inches='tight');plt.close(f)
# Quantitative diagnostics
f,ax=plt.subplots(2,2,figsize=(8,6));ci45=[r for r in ci if r.get('grid_nm')==2];ax[0,0].plot([r['n_orbitals'] for r in ci45],[1000*r['exchange_meV'] for r in ci45],marker='o');ax[0,0].axhline(0,color='k',lw=.7);ax[0,0].set(xlabel='Spatial orbitals',ylabel='Exchange (micro-eV)',title='CI truncation changes exchange sign');ax[0,0].set_yscale('symlog',linthresh=.1)
t=np.array([float(r['start_ns']) for r in wave]);v=np.array([float(r['electrode_start_V']) for r in wave]);c=np.array([float(r['command_V']) for r in wave]);ax[0,1].step(t,c*1000,where='post',label='AWG held command');ax[0,1].plot(t,v*1000,label='Electrode samples');ax[0,1].legend(fontsize=8);ax[0,1].set(xlabel='Time (ns)',ylabel='Voltage (mV)',title='Revised 7.9 ns waveform')
ax[1,0].semilogy([r['substeps'] for r in ss['results'][:2]],[1-r['avg_fidelity'] for r in ss['results'][:2]],'o-',label='10 states/bias');ax[1,0].scatter([128],[1-ss['results'][-1]['avg_fidelity']],label='16 states/bias');ax[1,0].set(xlabel='Substeps per 0.1 ns sample',ylabel='1 - average fidelity',title='Reduced CI numerical convergence');ax[1,0].legend(fontsize=8)
ax[1,1].semilogy([r['detuning_MHz'] for r in sp['results']],[max(r['transition_probability'],1e-15) for r in sp['results']],'o-');ax[1,1].set(xlabel='Detuning (MHz)',ylabel='Transition probability',title='Gaussian spin-drive selectivity');f.tight_layout();f.savefig('FINAL_SIMULATION.pdf');plt.close(f)
