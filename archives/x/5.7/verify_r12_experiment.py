#!/usr/bin/env python3
"""Use recorded public GitHub outputs, not synthetic measurements.
Angle-sign convention is tested, not assumed. The fit is a numerical internal
consistency diagnostic, not a certified material dielectric inversion.
"""
import csv,json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
O=Path('results'); m=np.loadtxt(O/'r12_paired_2ev.csv',delimiter=',',skiprows=1)
with (O/'r12_vo2_thresholds.csv').open() as f: recs=list(csv.DictReader(f))
assert len(recs)==10 and all(None not in x for x in recs)
for r in recs:
    assert (float(r['minimum_delta_pseudo1'])< -1.95)==(int(r['nominal_below_count'])>0)
    if r['entry_linear_ps']:
        assert float(r['entry_lo_ps'])<=float(r['entry_linear_ps'])<=float(r['entry_hi_ps'])
    if r['exit_linear_ps']:
        assert float(r['exit_lo_ps'])<=float(r['exit_linear_ps'])<=float(r['exit_hi_ps'])
theta=np.deg2rad(65);s2=np.sin(theta)**2;t2=np.tan(theta)**2
fit=[]
for wave in [400,800]:
    a=m[m[:,0]==wave];dp,dd=a[:,3],a[:,4];obs=a[:,5]+1j*a[:,6]
    for sign in [1,-1]:
        def P(x,y):
            r=np.tan(np.deg2rad(x))*np.exp(1j*sign*np.deg2rad(y))
            return s2*(1+t2*((1-r)/(1+r))**2)
        def residual(z,mask):
            q=(P(z[0]+dp,z[1]+dd)-P(*z)-obs)[mask]
            return np.r_[q.real,q.imag]
        def solve(mask):
            sols=[]
            for p in [15,25,35,45,55,70]:
                for d in np.arange(-150,211,30):
                    r=least_squares(lambda z:residual(z,mask),[p,d],bounds=([max(-dp)+.0001,-360],[89.99,360]),max_nfev=200)
                    sols.append(r)
            return min(sols,key=lambda x:np.linalg.norm(x.fun))
        allmask=np.ones(len(a),bool); train=np.arange(len(a))%2==0
        r=solve(allmask);cv=solve(train);z=r.x
        pred=P(z[0]+dp,z[1]+dd)-P(*z);baseline=P(*z)
        fit.append(dict(wavelength_nm=wave,sign=sign,psi0_deg=float(z[0]),delta0_deg_mod360=float(z[1]%360),pseudo0=[baseline.real,baseline.imag],residual_l2=float(np.linalg.norm(r.fun)),complex_rms=float(np.sqrt(np.mean(abs(pred-obs)**2))),max_complex_error=float(max(abs(pred-obs))),jacobian_singular_values=np.linalg.svd(r.jac,compute_uv=False).tolist(),holdout_l2=float(np.linalg.norm(residual(cv.x,~train))),holdout_count=int(sum(~train)),scope='local multistart numerical fit, no certified global inversion'))
    assert fit[-1]['residual_l2']<.001 and fit[-1]['jacobian_singular_values'][-1]>.1
# Plot reported public sample thresholds; connect tested fluences only as visual guides.
fig,ax=plt.subplots(figsize=(7.8,4.6))
for w in (400,800):
    rs=[r for r in recs if int(r['wavelength_nm'])==w]
    ax.plot([float(r['fluence_mJcm2']) for r in rs],[float(r['minimum_delta_pseudo1']) for r in rs],'-o',label=f'{w} nm')
ax.axhline(-1.95,ls='--',color='0.25',label='Published optical threshold')
ax.axhspan(-2.05,-1.85,alpha=.10,color='gray',label='Sensitivity range (not uncertainty)')
ax.set(xlabel='Incident pump fluence (mJ/cm$^2$)',ylabel='Minimum sampled $\\Delta\\langle\\epsilon_1\\rangle$ at 2 eV')
ax.grid(alpha=.18);ax.legend();fig.tight_layout();fig.savefig(O/'figure21_vo2_threshold.png',dpi=170);plt.close(fig)
(O/'r12_ellipsometry_fit.json').write_text(json.dumps(fit,indent=2)+'\n');print(json.dumps(fit,indent=2))
