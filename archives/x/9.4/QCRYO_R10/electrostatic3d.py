#!/usr/bin/env python3
"""3D homogeneous-dielectric electrostatic finite-difference demonstrator, not full-wave extraction."""
import numpy as np,json
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from pathlib import Path
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent; eps=8.8541878128e-12*6
# Grounded rectangular box; two thin pads, all dimensions in micrometers.
def solve(h):
    X,Y,Z=np.meshgrid(np.arange(0,801,h),np.arange(0,641,h),np.arange(0,401,h),indexing='ij'); shape=X.shape
    pad1=(Z==200)&(X>=160)&(X<=320)&(Y>=200)&(Y<=440);pad2=(Z==200)&(X>=480)&(X<=640)&(Y>=200)&(Y<=440)
    ground=(X==0)|(X==800)|(Y==0)|(Y==640)|(Z==0)|(Z==400); unk=~(pad1|pad2|ground); idx=np.full(shape,-1,int);idx[unk]=np.arange(unk.sum()); positions=np.argwhere(unk);n=len(positions); rows=[np.arange(n)];cols=[np.arange(n)];vals=[np.full(n,6.)];B=np.zeros((n,2))
    for ax in range(3):
        for d in [-1,1]:
            q=positions.copy();q[:,ax]+=d; qq=tuple(q.T); j=idx[qq]; ok=j>=0;rows.append(np.arange(n)[ok]);cols.append(j[ok]);vals.append(np.full(ok.sum(),-1.)); B[:,0]+=pad1[qq];B[:,1]+=pad2[qq]
    A=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(n,n)).tocsc();v=spsolve(A,B);V=np.zeros(shape+(2,));V[unk]=v;V[pad1,0]=1;V[pad2,1]=1
    C=np.zeros((2,2)); energy=np.zeros(2)
    for i,mask in enumerate([pad1,pad2]):
        p=np.argwhere(mask)
        for ax in range(3):
            for d in [-1,1]:
                q=p.copy();q[:,ax]+=d;C[i]+=eps*h*1e-6*np.sum(V[tuple(p.T)]-V[tuple(q.T)],axis=0)
    for ax in range(3):energy+=.5*eps*h*1e-6*np.sum(np.diff(V,axis=ax)**2,axis=(0,1,2))
    res=dict(h_um=h,unknowns=int(n),C_fF=(C*1e15).tolist(),reciprocity_fF=float(abs(C[0,1]-C[1,0])*1e15),equation_residual=float(np.max(abs(A@v-B))),energy_relative_residual=float(np.max(abs(2*energy-np.diag(C))/np.diag(C))),lambda_min_fF=float(np.linalg.eigvalsh(C)[0]*1e15))
    return res,V
r1,_=solve(40);r2,V=solve(20);r2['relative_matrix_mesh_change']=float(np.linalg.norm(np.array(r2['C_fF'])-np.array(r1['C_fF']))/np.linalg.norm(r2['C_fF'])); assert r2['lambda_min_fF']>0 and r2['equation_residual']<1e-10 and r2['energy_relative_residual']<1e-10
(P/'electrostatic3d.json').write_text(json.dumps([r1,r2],indent=2));print(r1,r2)
plt.figure(figsize=(6.3,3.1));plt.imshow(V[:,:,10,0].T,origin='lower',extent=[0,800,0,640],vmin=0,vmax=1,aspect='equal');plt.colorbar(label='Potential (V)');plt.xlabel('x (um)');plt.ylabel('y (um)');plt.title('Mid-plane of 3D Laplace solution, pad 1 at 1 V');plt.tight_layout();plt.savefig(P/'figures'/'r02_electrostatic.pdf');plt.close()
