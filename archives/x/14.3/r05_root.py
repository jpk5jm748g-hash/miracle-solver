"""Numerical isothermal multimode equilibria and frozen-field thermal cross-check."""
import json, math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
import r05_solver as s
import r03_solver as r

def solve(N):
    state=None; samples=[]
    def fun(T):
        nonlocal state
        q,E,g,dx=s.cavity(N,T,initial=state);state=E;samples.append(q);return q['net_W']
    # Numerical sign bracket, not interval-certified temperature root.
    root=brentq(fun,76,80,xtol=2e-5);q,E,g,dx=s.cavity(N,root,initial=state)
    # Freeze optical field; solve 3D ray/heat model with exactly the same pixel averages.
    x=(np.arange(N)-N//2+.5)*dx;ii=np.where(abs(x)<s.A/2)[0];n=len(ii);p=q['circulation_W'];f=abs(E[np.ix_(ii,ii)])**2/p;area=np.full(f.shape,dx*dx)
    assert abs(n*dx-s.A)<1e-12
    old=r.shape;r.shape=lambda a,w,n,mode='cell':(f,area)
    try:field,T3=r.three_d(s.A,s.W,p,n,n//2,root)
    finally:r.shape=old
    # pack() reports hypothetical mode-projected input, NOT the multimode input.
    # Do not import that projection ledger into frozen-field results.
    thermal={k:field[k] for k in ['N','Nz','Tmean_K','Tmin_K','Tmax_K','heat_W','res_max_cell_W','res_sum_W','iterations','active_W','background_W','optical_lift_W']}
    # Extra heat budget to warm-load return for full numerical field.
    budget=q['net_W'];total=q['active_W']*(1+r.GOPT)+q['clip_W']+q['mirror_W']+q['reflected_W'];q['return_energy_W']=total
    print('root',N,root,'frozen thermal',thermal['Tmean_K'],flush=True)
    return dict(root_K=root,samples=samples,at_root=q,frozen_thermal=thermal,scope='isothermal root and frozen-field spatial heat check; not a self-consistent nonisothermal multimode certificate')
if __name__=='__main__':
    rows=[]
    for n in [96,160]:
        rows.append(solve(n));Path('r05_roots.json').write_text(json.dumps(rows,indent=2)+'\n')
