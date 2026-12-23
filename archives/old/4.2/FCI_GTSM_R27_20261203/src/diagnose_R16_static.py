#!/usr/bin/env python3
"""Full-Fock numerical cross-check of the R16 static variance identity.
Diagnostics only; the theorem and exact gap certificate do not use these values.
"""
from pathlib import Path
import json,itertools
import numpy as np
from scipy.sparse import coo_matrix
from scipy.linalg import eigh
from certify_R16_momentum_blocks import exact_h2,make_orbits,ST,D,Lx,Ly,N
ROOT=Path(__file__).resolve().parent.parent

def exact_float_basis(orbs,kx,ky):
    rows=[];cols=[];vals=[];d=0
    for orb in orbs:
        v={}
        for x,y,j,sg in orb:
            p=(-4*kx*x-3*ky*y+(6 if sg<0 else 0))%12
            if j in v and v[j]!=p:break
            v[j]=p
        else:
            for j,p in v.items():
                rows.append(j);cols.append(d);vals.append(np.exp(2j*np.pi*p/12)/np.sqrt(len(v)))
            d+=1
    return coo_matrix((vals,(rows,cols)),shape=(D,d)).tocsr()

def main():
    A,B=exact_h2(); H=(A+1j*B)/2; orbs=make_orbits(A,B)
    ks=[(0,2),(1,0),(2,0)]; vv=[]; ee=[]
    for k in ks:
        V=exact_float_basis(orbs,*k)
        b=(V.conj().T@H@V).toarray()
        e,w=eigh(b,subset_by_index=[0,0],driver='evr')
        ee.append(e[0]);vv.append(V@w[:,0])
    X=np.column_stack(vv); E=np.array(ee)
    assert np.linalg.norm(X.conj().T@X-np.eye(3))<1e-10
    residual=np.linalg.norm(H@X-X*E,axis=0)
    assert max(residual)<1e-9
    a=np.array([s&1 for s in ST],float)
    avg=np.trace(X.conj().T@(a[:,None]*X))/3
    defect=X.conj().T@(a[:,None]*X)-avg*np.eye(3)
    hs2=float(np.linalg.norm(defect,'fro')**2/3)
    deltas=sorted({((p[0]-q[0])%Lx,(p[1]-q[1])%Ly) for p,q in itertools.product(ks,repeat=2)})
    occ=np.array([[(s>>(2*r))&1 for r in range(Lx*Ly)] for s in ST],float)
    modes=[]
    for kx,ky in deltas:
        z=np.array([np.exp(-2j*np.pi*(kx*(r%Lx)/Lx+ky*(r//Lx)/Ly)) for r in range(Lx*Ly)])
        c=occ@z/(Lx*Ly)
        if (kx,ky)==(0,0):c-=avg
        CX=c[:,None]*X; CXadj=c.conj()[:,None]*X
        comp=X.conj().T@CX
        v=float(np.linalg.norm(CX,'fro')**2/3)
        w=float(np.linalg.norm(comp,'fro')**2/3)
        leakage=float(np.linalg.norm(CX-X@comp,'fro')**2/3)
        fsum=float((np.vdot(CX,H@CX).real+np.vdot(CXadj,H@CXadj).real-np.sum((np.abs(CX)**2+np.abs(CXadj)**2)*E)).real/3)
        assert abs(v-w-leakage)<1e-12
        assert fsum>=.26*leakage-1e-10
        modes.append({'momentum':[kx,ky],'static_variance':v,'compressed_variance':w,'leakage':leakage,'double_commutator':fsum})
    assert abs(hs2-sum(m['compressed_variance'] for m in modes))<1e-10
    data={'status':'PASS','scope':'numeric diagnostics only, zero twist 3x4 N4 actual lowest-three space',
          'energies':ee,'residuals':residual.tolist(),'modes':modes,'HS_squared_over_rank':hs2,
          'static_sum':sum(m['static_variance'] for m in modes),'static_leakage_sum':sum(m['leakage'] for m in modes),
          'local_density_compression_defect_operator_norm':float(np.linalg.norm(defect,2))}
    (ROOT/'results/R16_static_diagnostics.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps(data,indent=2))
if __name__=='__main__':main()
