import json,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
j=json.load(open('r07_coupled.json'));rows=[r for r in j['rows'] if r['shape'][0]==6];x=[r['alpha'] for r in rows];t=[r['nonlocal_result']['mean_K'] for r in rows]
fig,ax=plt.subplots(figsize=(6.3,3.4));ax.plot(x,t,'o-',label='108-cell nonlocal model');ax.plot([1],[j['rows'][0]['nonlocal_result']['mean_K']],'s',mfc='none',ms=10,label='864-cell check');ax.axhline(78.256607,color='gray',ls='--',label='Unloaded geometry bound');ax.set(xscale='log',xlabel=r'Fluorescence absorption coefficient (m$^{-1}$)',ylabel='Equilibrium temperature (K)');ax.grid(alpha=.25);ax.legend(fontsize=8);fig.tight_layout();fig.savefig('r07_equilibria.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.3,3.5));stats=j['cascades'];more=json.load(open('r07_more.json'));stats=[r for r in stats if not (r['alpha']==1 and r['T_K']==80)]+[more]
for t in [80,100]:
 s=sorted([r for r in stats if r['T_K']==t],key=lambda r:r['alpha']);v=np.array([r['net_W_CP95'] for r in s])*1000;y=v.mean(1);ax.errorbar([r['alpha'] for r in s],y,yerr=(v[:,1]-v[:,0])/2,fmt='o-',capsize=4,label=f'{t} K, 95% per-case CP')
ax.axhline(0,color='black',lw=.7);ax.set(xscale='log',xlabel=r'Fluorescence absorption coefficient (m$^{-1}$)',ylabel='Net cooling (mW)');ax.grid(alpha=.25);ax.legend(fontsize=8);fig.tight_layout();fig.savefig('r07_cascade.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.3,3.5));vv=[r for r in json.load(open('r07_vector.json')) if r['N']==256 and r['waist_m']>.001];x=np.arange(len(vv));bt=np.zeros(len(vv));
for key,lbl in [('slab_absorption_W','Slab absorption'),('backward_dump_W','Backward dump'),('warm_mirror_W','Mirror loss'),('coupler_reflection_W','Coupler reflection')]:
 val=np.array([r[key] for r in vv]);ax.bar(x,val,bottom=bt,label=lbl);bt+=val
ax.set_xticks(x,['Inherited pump','Slab resonance','Slab antiresonance']);ax.set_ylabel('Incident optical power partition (W)');ax.legend(fontsize=8,loc='upper center',bbox_to_anchor=(.5,1.17),ncol=2);fig.tight_layout();fig.savefig('r07_vector_ledger.pdf');plt.close(fig)
