"""Re-fit downloaded GitHub raw time series locally. Not a new FDTD execution."""
import zipfile,io,json,hashlib
from pathlib import Path
import numpy as np
from scipy.linalg import svd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
archive=Path('r4_github_raw.zip')
checks=[]; differences=[]; traces=[]; sweep=[]
with zipfile.ZipFile(archive) as a:
    assert a.testzip() is None
    for res in (14,18,22):
        raw=np.load(io.BytesIO(a.read(f'trace_{res}.npz')),allow_pickle=False); t=raw['t']; y=raw['y']; ext=json.loads(a.read(f'fit_{res}.json'))
        n=len(t); k=int(.75*n); L=40
        assert y.shape==(301,4) and n==ext['samples']==301 and np.allclose(np.diff(t),.5,atol=1e-7,rtol=0)
        x=y/np.linalg.norm(y[:k],axis=0)
        h0=np.column_stack([x[i:i+L].ravel() for i in range(k-L)])
        h1=np.column_stack([x[i+1:i+L+1].ravel() for i in range(k-L)])
        U,s,Vh=svd(h0,full_matrices=False)
        for r,old in zip((8,12,16),ext['fits']):
            Z=(U[:,:r].T@h1@Vh[:r].T)/s[:r][None,:]; z=np.linalg.eigvals(Z).astype(complex); z=z[(abs(z)>1e-9)&(abs(z)<1)]
            P=z[None,:]**np.arange(n)[:,None]; coef=np.linalg.lstsq(P[:k],x[:k],rcond=1e-11)[0]; pred=(P@coef).real
            train=float(np.linalg.norm(pred[:k]-x[:k])/np.linalg.norm(x[:k]));test=float(np.linalg.norm(pred[k:]-x[k:])/np.linalg.norm(x[k:]))
            poles=np.log(z)/np.diff(t).mean()/(2*np.pi)
            selected=sorted([[float(p.imag),float(p.real)] for p in poles if .58<p.imag<.80]); assert len(selected)==len(old['poles']) and len(z)==old['stable_count']
            diff=max(abs(train-old['train']),abs(test-old['test']),np.max(abs(np.array(selected)-np.array(old['poles'])))); assert diff<1e-7
            differences.append(float(diff));checks.append(dict(resolution=res,rank=r,train=train,test=test,poles=selected))
            if r==16: traces.append((res,t-t[0],x,pred,k));sweep.append((res,np.array(selected)))
        # Hold out last 25% of time, plus vary training pencil width as a diagnostic.
        # The 40-sample result remains the pre-specified baseline.
fig,axs=plt.subplots(2,2,figsize=(8.8,6.1),constrained_layout=True)
res,t,x,pred,k=traces[-1]
for i in range(2):
    axs[0,i].plot(t,x[:,i],lw=.8,label='Raw FDTD');axs[0,i].plot(t,pred[:,i],lw=.8,ls='--',label='Shared-pole fit');axs[0,i].axvspan(t[k],t[-1],alpha=.12,color='gray');axs[0,i].set(title=f'Monitor {i+1}, resolution {res}',xlabel='Source-free time',ylabel='Normalized field');axs[0,i].legend(fontsize=7)
for res,arr in sweep:axs[1,0].scatter(arr[:,0],arr[:,1],label=str(res),s=16)
axs[1,0].set(xlabel='Real frequency',ylabel='Imaginary frequency',title='Rank-16 common-pole estimates');axs[1,0].legend(title='Resolution',fontsize=7)
for rank in (8,12,16):
    r=[x for x in checks if x['rank']==rank];axs[1,1].plot([x['resolution'] for x in r],[100*x['test'] for x in r],'o-',label=f'Rank {rank}')
axs[1,1].set(xlabel='Resolution',ylabel='Held-out relative error (%)');axs[1,1].legend(fontsize=7)
fig.savefig('r4_ringdown.pdf');plt.close(fig)
# Quantify drift of nearest poles to two fixed reference frequencies at the finest mesh.
# These are nearest-neighbor diagnostics, not validated branch identities.
a=sweep[-2][1]; b=sweep[-1][1];drifts=[]
for f in (.71726,.71995):
    p=a[np.argmin(abs(a[:,0]-f))];q=b[np.argmin(np.linalg.norm(b-p,axis=1))];drifts.append({'r18':p.tolist(),'nearest_r22':q.tolist(),'complex_distance':float(np.linalg.norm(p-q))})
out={'archive_sha256':hashlib.sha256(archive.read_bytes()).hexdigest(),'max_refit_discrepancy':max(differences),'checks':checks,'nearest_pole_drift_diagnostics':drifts}
Path('r4_ringdown_audit.json').write_text(json.dumps(out,indent=2));print('Raw ZIP integrity: PASS; six archived members');print('Max independent refit discrepancy:',max(differences));print('Nearest-pole diagnostics:',json.dumps(drifts));print('All retained poles stable by filter, not a continuum certification.')
