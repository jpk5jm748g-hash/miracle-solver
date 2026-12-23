#!/usr/bin/env python3
"""Conforming Q1 potential / equilibrated RT0 flux energy enclosures for R02 box.
Integer arithmetic certifies trial energies; floating solves only generate trials.
SI material value is stipulated decimal, not measured permittivity.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import cg
from fractions import Fraction as F
from pathlib import Path
import json
P=Path(__file__).resolve().parent
S=10**7
EPS=F('8.8541878128e-12')*6

def pad_vertex(X,Y,Z):
    return ((Z==200)&(X>=160)&(X<=320)&(Y>=200)&(Y<=440), (Z==200)&(X>=480)&(X<=640)&(Y>=200)&(Y<=440))

def trial(h,sign):
    dims=np.array([800,640,400])//h; nx,ny,nz=dims
    X,Y,Z=np.meshgrid(*[np.arange(n+1)*h for n in dims],indexing='ij'); p1,p2=pad_vertex(X,Y,Z)
    b=(X==0)|(X==800)|(Y==0)|(Y==640)|(Z==0)|(Z==400)|p1|p2
    v0=p1.astype(float)+sign*p2.astype(float)
    coords=np.argwhere(~b); idx=np.full(b.shape,-1);idx[~b]=np.arange(len(coords)); n=len(coords)
    r=[np.arange(n)];c=[np.arange(n)];a=[np.full(n,6.)];rhs=np.zeros(n)
    for ax in range(3):
        for d in [-1,1]:
            q=coords.copy();q[:,ax]+=d;q=tuple(q.T);j=idx[q];ok=j>=0;r.append(np.arange(n)[ok]);c.append(j[ok]);a.append(-np.ones(ok.sum()));rhs+=v0[q]
    A=coo_matrix((np.concatenate(a),(np.concatenate(r),np.concatenate(c))),shape=(n,n)).tocsr(); sol,info=cg(A,rhs,rtol=1e-10,atol=0);assert info==0
    v0[~b]=sol; v=np.rint(v0*S).astype(np.int64)
    # Exact energy of trilinear interpolation: each derivative is bilinear on unit square.
    M=np.kron([[2,1],[1,2]],[[2,1],[1,2]])
    en=0
    for ax in range(3):
        d=np.moveaxis(np.diff(v,axis=ax),ax,0); D=[d[:,:-1,:-1],d[:,:-1,1:],d[:,1:,:-1],d[:,1:,1:]]
        en+=sum(int(M[i,j])*sum(map(int,(D[i]*D[j]).ravel())) for i in range(4) for j in range(4))
    upper=F(en,36*S*S)
    # Cell-centered finite volume trial, pad faces internal Dirichlet surfaces.
    ids=np.arange(np.prod(dims)).reshape(tuple(dims)); cells=np.indices(tuple(dims)); x,y,z=(cells+.5)*h
    padxy=((x>=160)&(x<=320)&(y>=200)&(y<=440)); padxy2=((x>=480)&(x<=640)&(y>=200)&(y<=440)); pvalue=padxy.astype(float)+sign*padxy2.astype(float); pm=padxy|padxy2
    n=ids.size; diag=np.zeros(tuple(dims));rhs=np.zeros(tuple(dims));r=[];c=[];a=[]; masks={}
    for ax in range(3):
        for d in [-1,1]:
            wall=(cells[ax]==(0 if d==-1 else dims[ax]-1)); pad=(pm & (z==(200-d*h/2))) if ax==2 else np.zeros_like(wall)
            fixed=wall|pad; masks[ax,d]=(fixed,pad)
            diag+=1+fixed;rhs+=2*pad*pvalue
            ok=~fixed; nbr=np.roll(ids,-d,axis=ax);r.append(ids[ok]);c.append(nbr[ok]);a.append(-np.ones(ok.sum()))
    r.append(ids.ravel());c.append(ids.ravel());a.append(diag.ravel()); A=coo_matrix((np.concatenate(a),(np.concatenate(r),np.concatenate(c))),shape=(n,n)).tocsr(); sol,info=cg(A,rhs.ravel(),rtol=1e-10,atol=0);assert info==0
    u=sol.reshape(tuple(dims)); lo=[];hi=[]
    for ax in range(3):
        for d,store in [(-1,lo),(1,hi)]:
            fixed,pad=masks[ax,d]; q=d*(np.roll(u,-d,axis=ax)-u);q[fixed]=d*2*(pad*pvalue-u)[fixed]; store.append(np.rint(q*S).astype(np.int64))
    # Shared internal faces agree exactly (the same rounded signed difference).
    for ax in range(3):
        ok=~masks[ax,1][0];assert np.all(hi[ax][ok]==np.roll(lo[ax],-1,axis=ax)[ok])
    div=sum(hi[a]-lo[a] for a in range(3)); corr=np.flip(np.cumsum(np.flip(div,axis=0),axis=0),axis=0);lo[0]+=corr;hi[0][:-1]+=corr[1:];assert np.all(sum(hi[a]-lo[a] for a in range(3))==0)
    for ax in range(3):
        ok=~masks[ax,1][0];assert np.all(hi[ax][ok]==np.roll(lo[ax],-1,axis=ax)[ok])
    boundary=0
    for d,faces in [(-1,lo),(1,hi)]:
        mask=masks[2,d][1];boundary+=sum(map(int,(d*faces[2][mask]*pvalue[mask]).astype(np.int64)))
    norm=sum(sum(map(int,(lo[a]**2+lo[a]*hi[a]+hi[a]**2).ravel())) for a in range(3))
    lower=F(2*boundary,S)-F(norm,3*S*S)
    fac=EPS*F(h,10**6)*10**15/2 # energy integral is 2 eigenvalue / (eps*h)
    low=fac*lower;up=fac*upper;assert 0<low<=up
    return {'h_um':h,'mode':'even' if sign==1 else 'odd','cells':int(n),'lambda_lower_fF':float(low),'lambda_upper_fF':float(up),'lower_exact':str(low),'upper_exact':str(up),'max_integer_flux_correction':int(np.max(abs(corr))),'divergence_residual_integer':0}
if __name__=='__main__':
    rows=[trial(h,s) for h in [40,20,10] for s in [1,-1]]
    (P/'continuum_bounds.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))
