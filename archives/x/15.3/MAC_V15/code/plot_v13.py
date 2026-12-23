from pathlib import Path
import json,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1];r=json.loads((R/'results/digital_twin_v13.json').read_text());a=np.load(R/'results/field_maps_v13.npz');f=np.load(R/'results/curved_flow_v13.npz');plt.rcParams.update({'font.size':9});fig,axs=plt.subplots(2,2,figsize=(7.2,5.7),layout='constrained');ax=axs[0,0];sc=ax.scatter(a['coil_dx']*1e3,a['coil_z']*1e3,c=np.hypot(a['coil_Br_T_A'],a['coil_Bz_T_A'])*1e3,s=3);ax.set(xlabel='Radial offset (mm)',ylabel='Axial offset (mm)',title='Field at 1 A (sampled lumen)');ax.set_aspect('equal');fig.colorbar(sc,ax=ax,label='mT');ax=axs[0,1];ax.plot(np.arange(len(a['acoustic_p']))/len(a['acoustic_p']),abs(a['acoustic_p'])/np.sqrt(2));ax.set(xlabel='Ring turn',ylabel='RMS pressure (Pa)',title='Linear acoustic phasor');ax=axs[1,0];x=np.array(r['transport_reference'][-1]['trace']);ax.plot(x[:,0],x[:,1:5],label=['Parent','Vulnerable','Recovered','Loss']);ax.set_ylim(-.02,1.02);ax.legend(fontsize=7);ax.set(xlabel='Time (s)',ylabel='Parent-equivalent fraction',title='Synthetic chemistry ledger');ax=axs[1,1]
for q in r['control']:
 if q['fault'] in ['none','flow_loss','stuck_feedback']:
  x=np.array(q['trace']);ax.plot(x[:,0],x[:,1],label=q['fault'])
ax.set_ylim(-.05,2.1);q=r['control'][-1];ax.scatter([q['trip_s']],[q['peak_current_A']],marker='x',color='black',label='Tracked fault peak');ax.legend(fontsize=7);ax.set(xlabel='Time (s)',ylabel='Current (A)',title='Modeled current & inhibit');fig.savefig(R/'figures/digital_twin_v13.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(5.2,4.1),layout='constrained');x=f['x_normalized']*1.5;v=f['axial_velocity_m_s'];xx,zz=np.meshgrid(x,x,indexing='ij');masked=np.ma.masked_where(xx**2+zz**2>=1.5**2,v*1e3);cs=ax.contourf(xx,zz,masked,30);fig.colorbar(cs,ax=ax,label='Axial velocity (mm/s)');ax.set_aspect('equal');ax.set(xlabel='Radial offset (mm)',ylabel='Axial offset (mm)',title='Curved toroidal Stokes cross section');fig.savefig(R/'figures/curved_flow_v13.pdf');plt.close(fig)
