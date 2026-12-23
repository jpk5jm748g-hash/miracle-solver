#!/usr/bin/env python3
"""Dressed multilevel excitation blocks: local numerical spectral diagnostics, not driven QND rates."""
import numpy as np,csv,json
from pathlib import Path
from scipy.linalg import eigh_tridiagonal
P=Path(__file__).resolve().parent;rows=list(csv.DictReader(open(P/'robust_filter.csv')));EC=.22311025;EJ=15.34756270
n=np.arange(-32,33);E,U=eigh_tridiagonal(4*EC*n*n,np.full(len(n)-1,-EJ/2));E-=E[0];mat=np.abs(U.T@(n[:,None]*U));ratio=np.array([mat[j,j+1]/mat[0,1] for j in range(7)])
allrows=[];out=[]
for q in rows:
 fr=float(q['fr_GHz']);g=float(q['g_MHz'])/1000;levels=8
 def block(N,L):
  j=np.arange(min(L,N+1));diag=E[j]-j*fr;off=g*ratio[j[:-1]]*np.sqrt(N-j[:-1]);ev,V=eigh_tridiagonal(diag,off);return j,ev[::-1],V[:,::-1]
 for a in [0,1]:
  for photons in range(0,34):
   N=photons+a;j,ev,V=block(N,levels);j2,ev2,V2=block(N+1,levels);p=V[:,a]**2;mean=float((N-j)@p);shift=ev2[a]-ev[a];j3,ev3,V3=block(N,6);j4,ev4,V4=block(N+1,6)
   allrows.append(dict(tone=int(q['tone']),state=a,bare_photons=photons,mean_dressed_photons=mean,nonbare_weight=1-float(p[a]),cavity_shift_MHz=1000*shift,level_cutoff_shift_change_MHz=1000*abs(shift-(ev4[a]-ev3[a]))))
for r in rows:
 i=int(r['tone']);a=[x for x in allrows if x['tone']==i and x['bare_photons']==8];b=[x for x in allrows if x['tone']==i and x['bare_photons']==0];out.append(dict(tone=i,fr_GHz=float(r['fr_GHz']),ground_nonbare_at8=a[0]['nonbare_weight'],excited_nonbare_at8=a[1]['nonbare_weight'],ground_shift_at8_MHz=a[0]['cavity_shift_MHz'],excited_shift_at8_MHz=a[1]['cavity_shift_MHz'],chi_half_difference_0_MHz=(b[1]['cavity_shift_MHz']-b[0]['cavity_shift_MHz'])/2,chi_half_difference_8_MHz=(a[1]['cavity_shift_MHz']-a[0]['cavity_shift_MHz'])/2,mean_photons_ground_at8=a[0]['mean_dressed_photons'],mean_photons_excited_at8=a[1]['mean_dressed_photons']))
with open(P/'r06_dressed.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=allrows[0]);w.writeheader();w.writerows(allrows)
res=dict(rows=out,transmon_transition_GHz=E[:8].tolist(),charge_ratios=ratio.tolist(),max_6_to_8_level_shift_change_MHz_through_8=max(x['level_cutoff_shift_change_MHz'] for x in allrows if x['bare_photons']<=8),scope='Nearest-neighbor RWA, static dressed eigenstates. No driven transition, non-RWA, offset or measurement dynamics certified.')
(P/'r06_dressed.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
