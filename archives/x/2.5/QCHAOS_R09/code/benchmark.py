"""Finite-dimensional reproducibility calculation; no external hardware or interval arithmetic."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
import json, csv, itertools, platform
from pathlib import Path
from scipy.linalg import eigh, eigvalsh
import scipy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
I=np.eye(2); X=np.array([[0,1],[1,0]]); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1.,-1.])

def embed(p,j,n):
    a=np.array([[1.]])
    for k in range(n): a=np.kron(a,p if k==j else I)
    return a

def reduced(A,keep,n):
    omit=[j for j in range(n) if j not in keep]; order=keep+omit
    b=2**len(keep); c=2**len(omit)
    return np.trace(A.reshape([2]*(2*n)).transpose(order+[j+n for j in order]).reshape(b,c,b,c),axis1=1,axis2=3)/c

def weights_all(A,n):
    w=np.array([np.linalg.norm(reduced(A,[j for j in range(n) if s>>j&1],n),'fro')**2/2**s.bit_count() for s in range(2**n)])
    p=w.copy()
    for j in range(n):
        for s in range(2**n):
            if s>>j&1: p[s]-=p[s^(1<<j)]
    return w,p

def ratios(e):
    gaps=np.diff(e); den=np.maximum(gaps[1:],gaps[:-1]); valid=den>1e-11
    return float(np.mean(np.minimum(gaps[1:],gaps[:-1])[valid]/den[valid])),int(np.sum(~valid)),int(np.sum(gaps<1e-11))

def sff(e,times): return np.abs(np.exp(-1j*np.outer(times,e)).sum(axis=1))**2/len(e)**2

rows=[]; snapshots=[]; diagnostics=[]; sffrows=[]; rng=np.random.default_rng(20261128)
times=np.linspace(0,4,33)
for n,kind,case in [(6,'ring','mixed'),(8,'ring','mixed'),(8,'ring','integrable'),(8,'ring','disordered'),(8,'cube','mixed')]:
    d=2**n; ops=[[embed(p,j,n) for j in range(n)] for p in [X,Y,Z]]
    edges=[(j,(j+1)%n) for j in range(n)] if kind=='ring' else sorted({tuple(sorted((j,j^(1<<k)))) for j in range(n) for k in range(3)})
    hz=np.array([.31+.07*j for j in range(n)]) if case=='mixed' else np.zeros(n) if case=='integrable' else rng.uniform(-5,5,n)
    H=sum(ops[2][i]@ops[2][j] for i,j in edges)+.9*sum(ops[0])+sum(hz[j]*ops[2][j] for j in range(n))
    e,V=eigh(H); ratio,undef,deg=ratios(e); label=f'{kind}-{n}-{case}'
    diag=dict(model=label,n=n,fields=hz.tolist(),edges=edges,gap_ratio=ratio,undefined_ratios=undef,near_zero_gaps=deg,eigen_residual=float(np.linalg.norm(H@V-V*e,'fro')/np.linalg.norm(H,'fro')),orthogonality=float(np.linalg.norm(V.T.conj()@V-np.eye(d),'fro')/np.sqrt(d)),max_otoc_residual=0.,max_unitarity=0.,max_probability_residual=0.,min_support_probability=0.,max_recovery_violation=0.,max_twirl_residual=0.)
    for t,k in zip(np.linspace(0,30,121),sff(e,np.linspace(0,30,121))): sffrows.append(dict(model=label,time=float(t),sff=float(k)))
    for t in times:
        U=(V*np.exp(-1j*t*e))@V.T.conj(); A=[U@p[0]@U.T.conj() for p in ops]; a=A[2]
        keep=list(range(n//2)); w=[]; ds=[]
        for aa in A:
            b=reduced(aa,keep,n); w.append(float(np.linalg.norm(b,'fro')**2/len(b))); ds.append(float(np.sum(np.abs(eigvalsh(b)))/len(b)))
        diag['max_recovery_violation']=max(diag['max_recovery_violation'],max([max(ww-dd,dd-np.sqrt(max(0,ww)),0) for ww,dd in zip(w,ds)]))
        csites=[]
        for j in range(n):
            cc=[]
            for p in [q[j] for q in ops]:
                c=float(np.linalg.norm(a@p-p@a,'fro')**2/d); f=float(np.trace(a@p@a@p).real/d)
                diag['max_otoc_residual']=max(diag['max_otoc_residual'],abs(c-2*(1-f))); cc.append(c)
            csites.append(sum(cc)/8)
        diag['max_unitarity']=max(diag['max_unitarity'],float(np.linalg.norm(U.T.conj()@U-np.eye(d),'fro')/np.sqrt(d)))
        if t in (0.,1.25,2.,4.):
            allw,p=weights_all(a,n); marg=[sum(p[s] for s in range(2**n) if s>>j&1) for j in range(n)]
            diag['max_probability_residual']=max(diag['max_probability_residual'],abs(sum(p)-1));diag['min_support_probability']=min(diag['min_support_probability'],float(p.min()));diag['max_twirl_residual']=max(diag['max_twirl_residual'],float(np.max(np.abs(np.array(marg)-csites))))
            snapshots.extend(dict(model=label,time=float(t),mask=s,contained_weight=float(allw[s]),exact_support_weight=float(p[s])) for s in range(2**n))
            if t==1.25: diag['snapshot']=dict(weights=w,trace_distances=ds,reverse_decoder_Fe=(1+sum(w))/4,sff=float(sff(e,[t])[0]),otoc=float(np.linalg.norm(a@ops[0][-1]-ops[0][-1]@a,'fro')**2/d))
        rows.append(dict(model=label,time=float(t),weight_X=w[0],weight_Y=w[1],weight_Z=w[2],trace_X=ds[0],trace_Y=ds[1],trace_Z=ds[2],reverse_Fe=(1+sum(w))/4,upper_Fe=(1+sum(np.sqrt(np.maximum(0,w))))/4,mean_size=sum(csites),**{f'p{j}':v for j,v in enumerate(csites)}))
    diagnostics.append(diag)

def savecsv(name,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r)); f=open(ROOT/'data'/name,'w'); writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader();writer.writerows(rows);f.close()
savecsv('dynamics.csv',rows);savecsv('support.csv',snapshots);savecsv('spectral.csv',sffrows)
# independent Gaussian reference ensembles; no unfolding for gap ratios, central 80% only
ens=[]; et=np.linspace(0,100,201)
for name in ['GOE','GUE','Poisson']:
    vals=[]; amp=[]
    for _ in range(64):
        if name=='Poisson': e=np.sort(rng.uniform(-2,2,64))
        else:
            a=rng.normal(size=(64,64)); a=a if name=='GOE' else (a+1j*rng.normal(size=a.shape))/np.sqrt(2)
            h=(a+a.conj().T)/np.sqrt(128);e=eigvalsh(h)
        vals.append(ratios(e[6:-6])[0]);amp.append(np.exp(-1j*np.outer(et,e)).mean(axis=1))
    amp=np.array(amp); k=(np.abs(amp)**2).mean(axis=0); kc=k-np.abs(amp.mean(axis=0))**2
    ens.append(dict(ensemble=name,mean_ratio=float(np.mean(vals)),standard_error=float(np.std(vals,ddof=1)/8),samples=64,dimension=64))
    savecsv(f'{name}_sff.csv',[dict(time=float(t),sff=float(a),connected=float(b)) for t,a,b in zip(et,k,kc)])
result=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,seed=20261128,models=diagnostics,ensembles=ens)
(ROOT/'data'/'results.json').write_text(json.dumps(result,indent=2))
for x in diagnostics:
    assert x['max_otoc_residual']<1e-10 and x['max_twirl_residual']<1e-10 and x['max_recovery_violation']<1e-10 and x['min_support_probability']>-1e-10 and x['max_probability_residual']<1e-10 and x['eigen_residual']<1e-10
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
for key,ylab,name in [('mean_size','Mean Pauli support size','growth'),('reverse_Fe','Entanglement fidelity','recovery')]:
    fig,ax=plt.subplots(figsize=(6.7,3.3))
    for model in diagnostics:
        rr=[r for r in rows if r['model']==model['model']];ax.plot([r['time'] for r in rr],[r[key] for r in rr],label=model['model'])
    ax.set(xlabel='Time (J t / hbar)',ylabel=ylab);ax.legend(fontsize=7,ncol=2);fig.tight_layout();fig.savefig(ROOT/'figures'/f'{name}.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.7,3.3))
for name in ['GOE','GUE','Poisson']:
    rr=np.genfromtxt(ROOT/'data'/f'{name}_sff.csv',delimiter=',',names=True);ax.plot(rr['time'],64*rr['connected'],label=name)
ax.set(xlabel='Time (inverse matrix energy units)',ylabel='64 x connected SFF');ax.legend();fig.tight_layout();fig.savefig(ROOT/'figures'/'sff.pdf');plt.close(fig)
print(json.dumps({'models':diagnostics,'ensembles':ens},indent=2))
