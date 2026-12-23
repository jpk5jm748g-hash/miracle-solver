#!/usr/bin/env python3
"""Polyhedral P1 diagnostic, never a smooth-continuum certificate."""
import argparse,json,time
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from r12_finite_seam import assemble

def run(meshes,kappas):
    rows=[]
    for nphi,npsi in meshes:
        K,M,Sp,Sm,B,F,meta,coords=assemble(nphi,npsi)
        n=K.shape[0]; f=F.shape[0]; nh=n-f
        rr=np.arange(n); cc=np.r_[np.arange(nh),np.arange(f)]; vals=np.r_[np.ones(nh),-np.ones(f)]
        T=coo_matrix((vals,(rr,cc)),shape=(n,nh)).tocsr()
        assert np.max(np.abs((B@T).data),initial=0)==0
        cases=[]
        for k in kappas+[None]:
            if k is None: A=(T.T@K@T).tocsr(); mass=(T.T@M@T).tocsr()
            else: A=K+k*Sm; mass=M
            v,U=eigsh(A,k=10,M=mass,sigma=-1e-4,which='LM',tol=1e-9,v0=np.random.default_rng(28).normal(size=A.shape[0]))
            order=np.argsort(v); v=v[order]; U=U[:,order]
            residual=np.linalg.norm(A@U-(mass@U)*v[None,:],axis=0)
            cases.append({'kappa':k if k is not None else 'hard','eigenvalues':v.tolist(),'gap_6_7':float(v[6]-v[5]),'euclidean_residual_max':float(max(residual)), 'M_orthogonality_defect':float(np.linalg.norm(U.T@(mass@U)-np.eye(10),ord=2))})
        rows.append({'mesh':meta,'cases':cases})
        print('mesh',nphi,npsi,n,'min sampled gap',min(c['gap_6_7'] for c in cases), 'hard gap',cases[-1]['gap_6_7'],flush=True)
    return {'scope':'Floating-point polyhedral P1 only. No continuum lower bound; mesh and stress errors not certified. Null kappa encoded hard.','meshes':rows}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--meshes',default='24x10,48x16,72x24');p.add_argument('--points',type=int,default=13);p.add_argument('--out',default='results/r28_fem.json');a=p.parse_args()
    out=run([tuple(map(int,s.split('x'))) for s in a.meshes.split(',')],list(np.logspace(-5,3,a.points)));Path(a.out).write_text(json.dumps(out,indent=2)+'\n')
