"""Fit public Fig. 11 loss-derived contrast and Fig. 3 Ramsey contrast.
Descriptive independent-errors WLS; no inferred shot-level covariance or exact pole.
"""
import numpy as np,pandas as pd,io,zipfile,hashlib,json
from scipy.optimize import least_squares
from pathlib import Path
root=Path(__file__).resolve().parents[1];path=root/'data/CAM.116754_PublicDataSummary.zip';z=zipfile.ZipFile(path);assert z.testzip() is None
assert hashlib.sha256(path.read_bytes()).hexdigest()=='967194400f055412d2826c03ede1f22099c9b4dbdb576eed730b066199cc9362'
loss=[];ramsey=[]
for lid,sid,dens in [(1,11,21.62),(2,3,10.90),(3,10,4.85)]:
 n=next(n for n in z.namelist() if n.startswith(f'PublicDataSummary/Fig11/LossSet{lid}_dens_') and n.endswith('.txt'));r=pd.read_csv(io.BytesIO(z.read(n)),sep='\t').to_numpy(float);loss.append((dens,r))
 n=next(n for n in z.namelist() if n.startswith('PublicDataSummary/Data/Interferometry/CoherenceCurve_') and f'Curve_S{sid}_' in n);r=pd.read_csv(io.BytesIO(z.read(n)),sep='\t').apply(pd.to_numeric,errors='coerce').to_numpy(float)[:,1:4];ramsey.append((dens,r))
def joint(rows,tmax):
 selected=[(i,d[(d[:,0]>1)&(d[:,0]<=tmax)&(d[:,2]>0)]) for i,(_,d) in enumerate(rows)];N=sum(len(d) for _,d in selected)
 def fun(x):return np.concatenate([(x[i]*np.exp(-x[-1]*d[:,0])-d[:,1])/d[:,2] for i,d in selected])
 fit=least_squares(fun,[1.,1.,1.,.3],bounds=([0,0,0,0],[3,3,3,5]),xtol=1e-13,ftol=1e-13,gtol=1e-13)
 cov=np.linalg.inv(fit.jac.T@fit.jac);chi=float(fun(fit.x)@fun(fit.x));dof=N-4;se=float(np.sqrt(cov[-1,-1])*np.sqrt(max(1,chi/dof)))
 return dict(t_max=tmax,points=N,amplitudes=fit.x[:-1].tolist(),decay=float(fit.x[-1]),scaled_se=se,chi2_dof=chi/dof)
result=[]
for tmax in [4.,5.38,5.60615,20.]:
 l=joint(loss,tmax);r=joint(ramsey,tmax);a=l['decay'];b=r['decay'];sa=l['scaled_se'];sb=r['scaled_se'];ratio=b/a
 result.append(dict(tmax=tmax,loss=l,ramsey=r,ratio=ratio,ratio_se=float(ratio*np.hypot(sa/a,sb/b)),difference=b-a,difference_se=float(np.hypot(sa,sb))))
# Exact all-atom bound for a normalized characteristic function, conditional
# on the data being samples of that function; use contrast-only differences.
# Find time subsets with all pairwise differences in the measured microsecond grid.
# For demonstration, use observed total contrast, not a loss-corrected intrinsic pole.
from itertools import combinations
atoms=[]
for sid in [3,10,11]:
 n=next(n for n in z.namelist() if n.startswith('PublicDataSummary/Data/Interferometry/CoherenceCurve_') and f'Curve_S{sid}_' in n);d=pd.read_csv(io.BytesIO(z.read(n)),sep='\t').apply(pd.to_numeric,errors='coerce').to_numpy(float)
 vals={int(round(row[0])):min(1,max(0,row[2]+3*row[3])) for row in d if np.isfinite(row[0]+row[2]+row[3])};times=sorted(k for k in vals if k>0)
 best=(1,[0]);
 def dfs(chosen,rest):
  global best
  if len(chosen)>1:
   k=len(chosen);b=(k+2*sum(vals[t-s] for s,t in combinations(chosen,2)))/k**2
   if b<best[0]:best=(b,chosen)
  for i,t in enumerate(rest):dfs(chosen+[t],[s for s in rest[i+1:] if s-t in vals])
 dfs([0],times);atoms.append(dict(series=sid,bound=best[0],times_us=best[1],envelope='observed total contrast + 3 reported standard errors; not an intrinsic loss-free spectral-pole bound'))
# simple descriptive plot
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(6.1,3.6)); colors=['#3b6da8','#cb6c26','#239078'];main=result[1]
for i,((dens,l),(_,r)) in enumerate(zip(loss,ramsey)):
 ax.errorbar(l[:,0],l[:,1],yerr=l[:,2],fmt='o',ms=3,alpha=.65,color=colors[i],label=f'Loss estimate, n={dens:.2f}')
 sel=r[:,0]<=6;ax.errorbar(r[sel,0],r[sel,1],yerr=r[sel,2],fmt='s',mfc='none',ms=3,color=colors[i],alpha=.8)
 t=np.linspace(1,5.38,150);ax.plot(t,main['loss']['amplitudes'][i]*np.exp(-main['loss']['decay']*t),color=colors[i],lw=1.1);ax.plot(t,main['ramsey']['amplitudes'][i]*np.exp(-main['ramsey']['decay']*t),color=colors[i],ls='--',lw=1.1)
ax.set(xlabel=r'Scaled time $t/t_n$',ylabel='Contrast',xlim=(0,6),ylim=(0,1.12));ax.legend(fontsize=7,loc='upper right');ax.text(.02,.06,'Open squares: Ramsey; dashed: Ramsey fits',transform=ax.transAxes,fontsize=8);fig.tight_layout();fig.savefig(root/'figures/v11_loss.pdf');plt.close(fig)
out=dict(source='10.17863/CAM.116754',loss_definition='Fig.11 loss-derived coherence, not survival probability',fits=result,conditional_contrast_atom_bounds=atoms)
(root/'verification/v11/LOSS_ANALYSIS.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
