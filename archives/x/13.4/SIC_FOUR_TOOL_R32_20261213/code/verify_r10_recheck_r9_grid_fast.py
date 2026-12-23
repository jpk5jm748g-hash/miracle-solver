#!/usr/bin/env python3
"""Independent exact full-grid replay of R9 d=4 N=2/4 using batched int64.
Exactness: all entries and matrix products remain safely below 2^63.
"""
import hashlib,json
import numpy as np
from pathlib import Path
root=Path(__file__).resolve().parents[1]
reps=[(0,1),(1,0),(1,1),(1,2),(1,3),(2,1)]
selfs=[(0,2),(2,0),(2,2)]
I=np.array([[1,0],[0,1],[-1,0],[0,-1]],dtype=np.int64)
U={}
for p in range(4):
 for q in range(4):
  if (p,q)==(0,0):continue
  a=np.zeros((4,4,2),dtype=np.int64)
  for j in range(4):a[(j+p)%4,j]=I[(q*j)%4]
  U[(p,q)]=a

def addterm(A,coeff,g):
    Ur=U[g][:,:,0];Ui=U[g][:,:,1]
    A[:,:,:,0] += coeff[:,0,None,None]*Ur - coeff[:,1,None,None]*Ui
    A[:,:,:,1] += coeff[:,0,None,None]*Ui + coeff[:,1,None,None]*Ur

def mult(a,b):
    return np.stack([a[...,0]*b[...,0]-a[...,1]*b[...,1],a[...,0]*b[...,1]+a[...,1]*b[...,0]],axis=-1)

expected={2:(512,120,64,'4c522cf81252053e51a5ed2abac416d3f8125f55de2d369867af742c71fc045a'),
          4:(32768,216,256,'8cdcb94599a1d41c857aac87c30e4a19d326af9ac671c2c866c7a4434f295358')}
results=[]
for N in [2,4]:
    size=8*N**6
    A=np.zeros((size,4,4,2),dtype=np.int64)
    idx=np.arange(size,dtype=np.int64)
    roots=I[(np.arange(N,dtype=np.int64)*(4//N))%4]
    for g in reps:
        digit=idx%N;idx//=N
        v=roots[digit]
        addterm(A,v,g)
        neg=tuple(-x%4 for x in g)
        vneg=mult(np.broadcast_to(I[(g[0]*g[1])%4],v.shape),v*np.array([1,-1],dtype=np.int64))
        addterm(A,vneg,neg)
    for g in selfs:
        sign=idx%2;idx//=2
        v=np.stack([1-2*sign,np.zeros(size,dtype=np.int64)],axis=1)
        addterm(A,v,g)
    assert np.max(np.abs(idx))==0
    ar,ai=A[...,0],A[...,1]
    assert np.all(ar==ar.transpose(0,2,1))
    assert np.all(ai==-ai.transpose(0,2,1))
    assert np.all(np.trace(ar,axis1=1,axis2=2)==0)
    sqr=ar@ar-ai@ai
    sqi=ar@ai+ai@ar
    assert np.all(np.trace(sqr,axis1=1,axis2=2)==60)
    assert np.all(np.trace(sqi,axis1=1,axis2=2)==0)
    cubes=np.trace(sqr@ar-sqi@ai,axis1=1,axis2=2)
    imag=np.trace(sqr@ai+sqi@ar,axis1=1,axis2=2)
    assert np.all(imag==0)
    scores=list(map(int,cubes.tolist()))
    h=hashlib.sha256(','.join(map(str,scores)).encode()).hexdigest()
    answer=(size,int(np.max(cubes)),int(np.count_nonzero(cubes==np.max(cubes))),h)
    assert answer==expected[N],(N,answer,expected[N])
    results.append({'N':N,'grid':size,'max':answer[1],'maximizers':answer[2],'ordered_scores_sha256':h})
out=root/'certificates'/'r10_r9_full_grid_recheck.json'
out.write_text(json.dumps({'status':'PASS','arithmetic':'vectorized int64 exact','results':results},indent=2)+'\n')
print('R9 full-grid independent exact replay: PASS')
for row in results: print(row)
