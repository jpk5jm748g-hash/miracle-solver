#!/usr/bin/env python3
"""Vectorized computation of 128 signed starts in the unchanged R13 graph.
Floating proposals only; r19_global_certify.py independently verifies values.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import itertools,json
from pathlib import Path
import numpy as np
import r12_verify as r
N,E,D=r.N,r.E,r.D;ne=r.n_elec
bonds=r.make_bonds(False); inv=np.linalg.inv(r.Lem); a0=inv@r.LM_rhs;Kinv=np.linalg.inv(r.Kpo)
# Constant onsite, v, d derivatives; one cosine/sine pair per microscopic bond.
H0,dv,_,dd,_=r.h_and_partials(np.zeros(N),np.zeros(E),np.zeros(N),[])
Bv=np.array(dv).reshape(N,-1);Bd=np.array(dd).reshape(N,-1)
C=[];S=[];P=[]
for i,j,T,p in bonds:
    orb=0 if abs(T[0,0].real+r.t_wire)<1e-10 else 1
    I=slice(4*i+2*orb,4*i+2*orb+2);Q=slice(4*j+2*orb,4*j+2*orb+2)
    mats=[]
    for z in [1,1j]:
        h=np.zeros((ne,ne),complex);h[I,Q]=z*T;h[Q,I]=(z*T).conj().T
        H=np.zeros((D,D),complex);H[:ne,:ne]=h;H[ne:,ne:]=-h.conj();mats.append(H.ravel())
    C.append(mats[0]);S.append(mats[1]);P.append(p)
C,S,P=np.array(C),np.array(S),np.array(P)
def evaluate(x):
    v=x[:,:N];a=x[:,N:N+E];d=x[:,N+E:]
    ph=-.5*a@P.T;co=np.cos(ph);si=np.sin(ph)
    H=(H0.ravel()[None,:]+v@Bv+d@Bd+co@C+si@S).reshape(-1,D,D)
    w,Q=np.linalg.eigh(H);th=((Q*np.tanh(w)[:,None,:])@Q.conj().transpose(0,2,1)).reshape(-1,D*D)
    gv=2-.25*(th@Bv.conj().T).real;gd=-.25*(th@Bd.conj().T).real
    ga=-.25*((-si)*(th@C.conj().T).real+co*(th@S.conj().T).real)@(-.5*P)
    y=np.column_stack([r.v_gate+(gv-2)@r.Kpo.T,(r.LM_rhs-ga)@inv.T,-1.4*gd])
    om=-np.logaddexp(w,-w).sum(axis=1)/4+.5*np.trace(H[:,:ne,:ne],axis1=1,axis2=2).real
    z=v-r.v_gate
    f=om-.5*np.einsum('bi,ij,bj->b',z,Kinv,z)-2*v.sum(axis=1)+.5*np.einsum('bi,ij,bj->b',a,r.Lem,a)-a@r.LM_rhs+(d*d).sum(axis=1)/2.8
    return y,f
sign=np.array([[1.,*s] for s in itertools.product((1.,-1.),repeat=N-1)])
x=np.column_stack([np.tile(r.v_gate,(128,1)),np.tile(a0,(128,1)),1.08*sign]); n=len(x)
for it in range(250):
    y,f=evaluate(x);err=np.max(abs(y-x))
    if err<1e-11:break
    x=.8*y+.2*x
assert err<1e-9
rows=[]
for k in range(n):
    row=dict(start=''.join('+' if s>0 else '-' for s in sign[k]),end=''.join('+' if s>0 else '-' for s in x[k,N+E:]),energy=float(f[k]),residual=float(np.max(abs(y[k]-x[k]))),iterations=it+1,min_abs_d=float(min(abs(x[k,N+E:]))),center=[round(float(a),12) for a in x[k]])
    assert row['start']==row['end'] and row['min_abs_d']>.9
    rows.append(row)
rows.sort(key=lambda r:r['energy'])
out=dict(scope='128 signed fixed-point starts, numerical proposals for global certificate',unique_endpoint_signs=len(set(r['end'] for r in rows)),max_residual=max(r['residual'] for r in rows),best=rows[0],next=rows[1],numerical_energy_margin=rows[1]['energy']-rows[0]['energy'],rows=rows)
Path(__file__).with_name('r19_branches_results.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS vectorized 128 signed proposals; margin',out['numerical_energy_margin'],'max residual',out['max_residual'])
