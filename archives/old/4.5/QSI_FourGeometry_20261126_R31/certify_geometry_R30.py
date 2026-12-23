"""Bare charge string, odd-cochain Smith factors and independent Maxwell Green function."""
from pathlib import Path
import itertools, json
import numpy as np
from qsi_core import Diamond
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

rows=[]
for L in (2,3,4,5,8):
    d=Diamond(L); s=d.uniform_ice(plus=(0,2)); lookup={(r,a):i for i,(_,_,r,a,_) in enumerate(d.edges)}
    # A_r -> B_r -> A_(r+1) and repeat
    path=[]
    for j in range(L): path.extend([lookup[((j,0,0),0)],lookup[(((j+1)%L,0,0),1)]])
    for k in range(1,2*L):
        st=s^sum(1<<i for i in path[:k]); q=[(1 if t<d.Nc else -1)*(sum(st>>e&1 for e in block)-2) for t,block in enumerate(d.tetra)]
        assert sorted(v for v in q if v)==[-1,1] and d.charge_energy_units(st)==1
    rows.append({'L':L,'proper_segments_checked':2*L-1})
co=[]
for k in range(3):
    a=list(itertools.combinations(range(3),k)); b=list(itertools.combinations(range(3),k+1)); D=Matrix([[(-2 if 0 not in v and tuple(sorted((0,)+v))==w else 0) for v in a] for w in b]); S=smith_normal_form(D,domain=ZZ); factors=[abs(int(S[i,i])) for i in range(min(S.shape)) if S[i,i]!=0]; assert factors==[2]*[1,2,1][k]; co.append({'degree':k,'nonzero_smith_factors':factors})
maxw=[]
for L in (8,16,32,64):
    k=2*np.pi*np.arange(L)/L; den=4*(np.sin(k[:,None,None]/2)**2+np.sin(k[None,:,None]/2)**2+np.sin(k[None,None,:]/2)**2); den[0,0,0]=np.inf; G=np.fft.ifftn(1/den).real; x=np.arange(L//2+1); y=G[0,0,0]-G[x,0,0]; assert y.min()>-1e-14; maxw.append({'L':L,'G0':float(G[0,0,0]),'pair_energy':y.tolist()})
Path('data/geometry_R30_certificate.json').write_text(json.dumps({'charge_strings':rows,'odd_cochain':co,'maxwell_comparison':maxw},indent=2)+'\n')
fig,ax=plt.subplots(figsize=(6.6,3.7))
for r in maxw: ax.plot(range(len(r['pair_energy'])),r['pair_energy'],label=f"L={r['L']}")
ax.set_xlabel('Separation along cubic axis (lattice units)');ax.set_ylabel('Static pair energy / $U_M$');ax.set_title('Independent noncompact Maxwell comparison');ax.legend();fig.tight_layout();fig.savefig('figures/core_R30_maxwell.png',dpi=200);plt.close(fig)
print('PASS:',sum(r['proper_segments_checked'] for r in rows),'bare segments, 3 Smith matrices, 4 Maxwell grids')
