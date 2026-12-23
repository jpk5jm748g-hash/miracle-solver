#!/usr/bin/env python3
"""Floating P1 calibration on a polyhedral torus, with clipped box integrals.
Not an exact smooth-domain error certificate. Reference physical z is mesh y.
"""
import argparse,itertools,json
from pathlib import Path
import numpy as np
from scipy.spatial import ConvexHull,QhullError
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from r12_finite_seam import assemble,geometry
TRIPLES=list(itertools.combinations(range(10),3))

def clipped_integrals(x,lo,hi):
    # N_i(x) >= 0 plus the six rectangular halfspaces.
    inv=np.linalg.inv(np.column_stack([np.ones(4),x]))
    AA=np.vstack([-inv[1:,:].T,np.eye(3),-np.eye(3)])
    bb=np.r_[inv[0,:],hi,-lo]
    vertices=[]
    for tri in TRIPLES:
        ids=list(tri);a=AA[ids]
        if abs(np.linalg.det(a))<1e-11:continue
        p=np.linalg.solve(a,bb[ids])
        if np.max(AA@p-bb)<=2e-10 and all(np.linalg.norm(p-q)>1e-9 for q in vertices):vertices.append(p)
    if len(vertices)<4:return 0.,np.zeros(4),np.zeros((4,4))
    vertices=np.array(vertices)
    try:hull=ConvexHull(vertices)
    except QhullError:return 0.,np.zeros(4),np.zeros((4,4))
    center=vertices.mean(axis=0);vol=0.;B=np.zeros(4);M=np.zeros((4,4))
    for tri in hull.simplices:
        tet=np.vstack([center,vertices[tri]]);v=abs(np.linalg.det(tet[1:]-tet[0]))/6
        N=np.column_stack([np.ones(4),tet])@inv;Nsum=N.sum(axis=0)
        B+=v*Nsum/4;M+=v*(np.outer(Nsum,Nsum)+N.T@N)/20;vol+=v
    return vol,B,M

def solve(nphi,npsi):
    K,M,Sp,Sm,Bs,F,meta,xyz=assemble(nphi,npsi);_,tri,n,_=geometry(nphi,npsi)
    alpha=3/28;v=1/128;delta=2*alpha/np.pi**2;dof=K.shape[0];f=3*n;nh=dof-f
    T=coo_matrix((np.ones(dof),(np.arange(dof),np.r_[np.arange(nh),np.arange(f)])),shape=(dof,nh)).tocsr()
    box=[(np.array([15/8,1/4,-1/8]),np.array([17/8,3/8,1/8])),(np.array([15/8,-3/8,-1/8]),np.array([17/8,-1/4,1/8]))]
    rr=[];cc=[];dd=[];B=np.zeros((dof,2));volume=np.zeros(2)
    for j in range(nphi):
      for t in tri:
        a,b,c=sorted(t)
        for tet in [(a,b,c,c+n),(a,b,b+n,c+n),(a,a+n,b+n,c+n)]:
          ids=np.array([j*n+i for i in tet]);x=xyz[ids];mn=x.min(axis=0);mx=x.max(axis=0)
          for p,(lo,hi) in enumerate(box):
            if np.any(mn>=hi) or np.any(mx<=lo):continue
            V,load,mm=clipped_integrals(x,lo,hi);volume[p]+=V
            ds=3*ids+1;B[ds,p]+=alpha/v*load
            rr.extend(np.repeat(ds,4));cc.extend(np.tile(ds,4));dd.extend((alpha/v*mm).ravel())
    L=coo_matrix((dd,(rr,cc)),shape=(dof,dof)).tocsr();A=(T.T@(K+delta*M+L)@T).tocsc();fB=T.T@B;U=splu(A).solve(fB);Sigma=fB.T@U
    p=np.array([1.,1.])/np.sqrt(2);m=np.array([1.,-1.])/np.sqrt(2)
    sigp=float(p@Sigma@p);sigm=float(m@Sigma@m);s=(sigp+sigm)/2;gamma=(sigp-sigm)/2
    report={'mesh':meta,'periodic_dof':nh,'box_volumes':volume.tolist(),'volume_target':v,'self_energy_matrix':Sigma.tolist(),'sigma_even':sigp,'sigma_odd':sigm,'s':s,'gamma':gamma,'symmetry_diag_defect':float(abs(Sigma[0,0]-Sigma[1,1])),'residual_euclidean_max':float(np.max(np.linalg.norm(A@U-fB,axis=0))),'nominal_SI_s_N_per_m':s*1e7,'nominal_SI_Z_kg_s':gamma*1e7/(1e5*np.sqrt(delta))}
    print('port',nphi,npsi,'vol',volume,'s',s,'gamma',gamma,flush=True);return report
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--meshes',default='48x16,72x24,96x32');p.add_argument('--out',default='results/r28_ports.json');a=p.parse_args();r=[solve(*map(int,s.split('x'))) for s in a.meshes.split(',')];Path(a.out).write_text(json.dumps({'scope':__doc__,'rows':r},indent=2)+'\n')
