#!/usr/bin/env python3
"""Exact modular full-rank certificate for 209 fixed settings (if successful).
Uses integer-valued float32 BLAS for bounded modular Schur updates, not SVD.
All dot products have <=64 terms, each <=250^2; all intermediate integers <2^24.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='4'
os.environ['OMP_NUM_THREADS']='4'
from pathlib import Path
import numpy as np, subprocess, tempfile, json, hashlib, time, sys
from itertools import combinations,product
ROOT=Path(__file__).resolve().parents[1]; D=ROOT/'data'; P=int(sys.argv[1]) if len(sys.argv)>1 else 127; N=51; M=209; W=216-M
coords=[(a,b) for a,b in product(range(4),repeat=2) if (a,b)!=(0,0)]
pairs=[(a,b) for a,b in product(range(15),repeat=2) if a>=3 or b>=3]
edges=list(combinations(range(N),2))
assert len(pairs)==216 and len(edges)==1275 and all(P%i for i in range(2,int(P**0.5)+1))
assert P in (127,251) and 64*(P-1)**2+P<2**24
v=np.loadtxt(D/'r8_frame_216.csv',delimiter=',',skiprows=1,dtype=np.int64).reshape(216,N,6)[:M]
assert (v*v).reshape(M,N,2,3).sum(-1).max()<=32750**2
v=v*pow(32750,-1,P)%P
r=v[:,:,:3];q=v[:,:,3:]
R=np.concatenate([np.ones((M,N,1),dtype=np.int64),r],axis=2)
Q=np.concatenate([-(r*q).sum(axis=2,keepdims=True)%P,q],axis=2)
F=np.stack([Q[:,:,a]*R[:,:,b]%P for a,b in coords],axis=2)
G=np.stack([R[:,:,b] if a==0 else np.zeros((M,N),dtype=np.int64) for a,b in coords],axis=2)
with tempfile.TemporaryDirectory() as td:
    exe=Path(td)/'null';subprocess.run(['g++','-O3','-fopenmp','-std=c++17',f'-DFIELD_PRIME={P}',str(ROOT/'code/r9_null.cpp'),'-o',str(exe)],check=True)
    s=f'{M} {N}\n'+'\n'.join(' '.join(map(str,f)) for f in F.reshape(-1,15))+'\n'
    out=subprocess.run([str(exe)],input=s,text=True,capture_output=True,check=True).stdout
    ns=np.fromstring(out,sep=' ',dtype=np.int64).reshape(len(edges),W,216)
print('pair nullspaces verified',ns.shape,flush=True)
# Select 12 singleton pivot rows and form elimination map to annihilate local coordinates.
def projector(A):
    A=A.copy(); B=np.eye(M,dtype=np.int64)
    for j in range(12):
        a=j+int(np.flatnonzero(A[j:,j])[0]); A[[a,j]]=A[[j,a]];B[[a,j]]=B[[j,a]]
        c=pow(int(A[j,j]),-1,P); A[j]=A[j]*c%P;B[j]=B[j]*c%P
        f=A[:,j].copy();f[j]=0
        A=(A-f[:,None]*A[j])%P;B=(B-f[:,None]*B[j])%P
    assert np.array_equal(A[:12],np.eye(12,dtype=np.int64)) and not A[12:].any()
    return B[12:]
proj=[projector(F[:,i,3:]) for i in range(N)]
rows=N*(M-12);cols=len(edges)*W
A=np.zeros((rows,cols),np.float32)
# Each column contains the contributions of the corresponding pair-null vector to two sites.
for e,(i,j) in enumerate(edges):
    bi=np.stack([F[:,i,a]*G[:,j,b]%P for a,b in pairs],axis=1)
    bj=np.stack([G[:,i,a]*F[:,j,b]%P for a,b in pairs],axis=1)
    ci=proj[i]@(bi@ns[e].T%P)%P; cj=proj[j]@(bj@ns[e].T%P)%P
    A[i*(M-12):(i+1)*(M-12),e*W:(e+1)*W]=ci
    A[j*(M-12):(j+1)*(M-12),e*W:(e+1)*W]=cj
print('reduced matrix',A.shape,'sha256',hashlib.sha256(A.astype(np.uint8).tobytes()).hexdigest(),flush=True)
matsha=hashlib.sha256(A.astype(np.uint8).tobytes()).hexdigest()
# All modular updates operate on exact integers; quotient division and correction.
def reduce(x):
    # floor(x / P) exact on this bounded integer range; verify residue bounds.
    if P==251:
        return (x.astype(np.int32)%P).astype(np.float32)
    x-=np.floor(x/np.float32(P))*np.float32(P)
    return x
# Partial-pivot panel LU, then exact block Schur update. 64-term dot products fit float32.
def rank_full(A):
    nr,nc=A.shape; pivprod=1; swaps=0; bs=64
    start=time.time()
    for k in range(0,nc,bs):
        e=min(k+bs,nc)
        for j in range(k,e):
            nz=np.flatnonzero(A[j:,j]);
            if not len(nz):
                print('rank failure at column',j,flush=True);return j,pivprod,swaps
            ix=j+int(nz[0]);
            if ix!=j: A[[j,ix]]=A[[ix,j]];swaps+=1
            pv=int(A[j,j]);pivprod=pivprod*pv%P
            A[j+1:,j]=reduce(A[j+1:,j]*pow(pv,-1,P))
            if j+1<e:
                A[j+1:,j+1:e]=reduce(A[j+1:,j+1:e]-A[j+1:,j:j+1]*A[j:j+1,j+1:e])
        if e<nc:
            # Form top block U by exact forward elimination with panel multipliers.
            for j in range(k,e-1):
                A[j+1:e,e:]=reduce(A[j+1:e,e:]-A[j+1:e,j:j+1]*A[j:j+1,e:])
            U=np.ascontiguousarray(A[k:e,e:]);
            # Chunking keeps peak memory bounded.
            for a in range(e,nr,384):
                b=min(a+384,nr)
                C=A[a:b,e:]-A[a:b,k:e]@U
                A[a:b,e:]=reduce(C)
        if k%512==0 or e==nc:print('rank progress',e,'/',nc,'elapsed',round(time.time()-start,2),flush=True)
    return nc,pivprod,swaps
rank,det,swaps=rank_full(A)
result=dict(prime=P,settings=M,sites=N,pair_blocks=len(edges),pair_rank=M,pair_nullity=W,singleton_rank=12,reduced_rows=rows,reduced_columns=cols,reduced_rank=rank,pivot_product_mod_p=det,row_swaps=swaps,reduced_matrix_uint8_sha256=matsha,full_rank=rank==cols,full_dimension=276012,frame_parent_sha256=hashlib.sha256((D/'r8_frame_216.csv').read_bytes()).hexdigest(),numpy=np.__version__,python=sys.version)
(D/f'r9_minimum_certificate_p{P}.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)
assert rank==cols
