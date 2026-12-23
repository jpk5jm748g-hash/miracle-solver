#!/usr/bin/env python3
"""Exact modular rank and independent rational reconstruction, R8. No external solver.
PTM local coordinate order (a,b) lexicographic excluding (0,0).
"""
import csv, json, sys, subprocess, tempfile, os, math, hashlib
from pathlib import Path
from fractions import Fraction as F
from itertools import product,combinations
import numpy as np
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data';P=32749;DEN=P+1;M=216;N=51
assert all(P%d for d in range(2,math.isqrt(P)+1))
coords=[(a,b) for a,b in product(range(4),repeat=2) if (a,b)!=(0,0)]
assert coords[:3]==[(0,1),(0,2),(0,3)]
pairs=[(u,v) for u,v in product(range(15),repeat=2) if u>=3 or v>=3]
assert len(pairs)==216
# Deterministic construction via seeded generator; exact rank is checked independently.
# Store full integer numerators so the certificate does not depend on RNG version.
def features(v):
    r=v[:,:,:3]%P;q=v[:,:,3:]%P
    rr=np.concatenate([np.ones((M,N,1),dtype=np.int64),r],axis=2)
    qq=np.concatenate([-(r*q).sum(axis=2,keepdims=True)%P,q],axis=2)
    return np.stack([(qq[:,:,a]*rr[:,:,b])%P for a,b in coords],axis=2)
framepath=D/'r8_frame_216.csv'
with tempfile.TemporaryDirectory() as tmp:
    exe=Path(tmp)/'rank';subprocess.run(['g++','-O3','-std=c++17','-fopenmp',str(ROOT/'code/r8_rank.cpp'),'-o',str(exe)],check=True)
    if framepath.exists():
        src=np.loadtxt(framepath,delimiter=',',skiprows=1,dtype=np.int64); candidates=[(None,src.reshape(M,N,6))]
    else:
        candidates=((seed,np.random.default_rng(seed).integers(-(P//2),P//2+1,size=(M,N,6),dtype=np.int64)) for seed in range(20261203,20261213))
    for seed,v in candidates:
        assert (v*v).reshape(M,N,2,3).sum(axis=-1).max()<=DEN**2
        feat=features(v)
        text=f'{M} {N}\n'+'\n'.join(' '.join(map(str,row)) for row in feat.reshape(-1,15))+'\n'
        run=subprocess.run([str(exe)],input=text,text=True,capture_output=True,check=True,env={**os.environ,'OMP_NUM_THREADS':'4'})
        rows=[tuple(map(int,s.split(','))) for s in run.stdout.splitlines()]
        bad=[x for x in rows if x[2]!=(12 if x[1]==-1 else 216)]
        print('seed',seed,'rank failures',len(bad),flush=True)
        if not bad:break
    else:raise RuntimeError('No full-rank frame found')
    assert len(rows)==1275+51 and len(set((i,j) for i,j,_,_ in rows))==len(rows) and not bad
    assert all(d>0 for i,j,r,d in rows)
    if seed is not None:
        np.savetxt(framepath,v.reshape(M,-1),fmt='%d',delimiter=',',header=','.join(f'{a}{i+1}_{b}' for i in range(N) for a in ('r','q') for b in 'xyz'),comments='')
    with (D/'r8_rank_certificate.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['site_i_0based','site_j_0based_minus1_single','rank_mod_32749','pivot_minor_product_mod_32749']);w.writerows(rows)
# Verify rational reconstruction of actual centered maps on a three-site example.
# Product features f annihilate identity; integer local features from +/- Pauli states and readouts.
import sympy as sp
rows18=[];local=[]
for p,q,sgn in product(range(1,4),range(1,4),(-1,1)):
    r=[1]+[sgn if b==p else 0 for b in range(1,4)];w=[-r[q]]+[int(a==q) for a in range(1,4)]
    rows18.append([w[a]*r[b] for a,b in coords]);local.append((p,q,sgn))
F18=sp.Matrix(rows18);inds=list(F18.T.rref()[1]);assert len(inds)==15
F15=F18[inds,:];inv=F15.inv();assert F15*inv==sp.eye(15)
assert all(sum(abs(x) for x in inv.row(i))<=2 for i in range(15))
# Exact pair contraction and inversion for arbitrary centered 2-local HP/TA matrices.
rng=np.random.default_rng(20261203);Ntest=3
S={i:sp.Matrix([0]*3+list(map(int,rng.integers(-5,6,12)))) for i in range(Ntest)}
B={}
for i,j in combinations(range(Ntest),2):
    z=sp.Matrix(15,15,[int(x) for x in rng.integers(-5,6,225)]);z[:3,:3]=sp.zeros(3);B[i,j]=z
# Full 3-site PTM to cross-check exact observable functionals and spectator cancellation.
I=sp.eye(4)
def mat1(a):
    z=sp.zeros(4)
    for x,(i,j) in zip(a,coords):z[i,j]=x
    return z
def emb2(b,i,j):
    ret=sp.zeros(64)
    for u,(a,c) in enumerate(coords):
        for w,(d,e) in enumerate(coords):
            if not b[u,w]:continue
            mats=[I,I,I];m1=sp.zeros(4);m1[a,c]=1;m2=sp.zeros(4);m2[d,e]=1;mats[i]=m1;mats[j]=m2
            ret+=b[u,w]*sp.kronecker_product(*mats)
    return ret
L=sp.zeros(64)
for i in range(3):
    mats=[I,I,I];mats[i]=mat1(S[i]);L+=sp.kronecker_product(*mats)
for (i,j),b in B.items():L+=emb2(b,i,j)
assert L[0,:]==sp.zeros(1,64)
Ln=np.array(L,dtype=np.int64);idxs=[local[i] for i in inds]
def vectors(s):
    p,q,sgn=s;r=np.array([1]+[sgn if a==p else 0 for a in range(1,4)],dtype=np.int64);w=np.array([-r[q]]+[int(a==q) for a in range(1,4)],dtype=np.int64);return r,w
# For each pair vary its 15x15 basis while fixing remaining spectator arbitrarily.
for (i,j),b in B.items():
    mat=[]
    for u,w in product(range(15),repeat=2):
        cfg=[idxs[0]]*3;cfg[i]=idxs[u];cfg[j]=idxs[w];rs,qs=zip(*(vectors(c) for c in cfg));qs=list(qs);qs[3-i-j]=np.array([1,0,0,0],dtype=np.int64)
        x=np.kron(np.kron(rs[0],rs[1]),rs[2]);y=np.kron(np.kron(qs[0],qs[1]),qs[2]);mat.append(int(y@Ln@x))
    C=sp.Matrix(15,15,mat);assert inv*C*inv.T==b
# Single centered derivative after subtraction of known pair maps; same 15 frame.
for i in range(3):
    remain=L.copy()
    for (a,b),z in B.items():remain-=emb2(z,a,b)
    vals=[]
    for cfg in idxs:
        r,w=vectors(cfg);rs=[np.array([1,0,0,0])]*3;qs=[np.array([1,0,0,0])]*3;rs[i]=r;qs[i]=w
        vals.append(int(np.kron(np.kron(qs[0],qs[1]),qs[2])@np.array(remain,dtype=np.int64)@np.kron(np.kron(rs[0],rs[1]),rs[2])))
    assert inv*sp.Matrix(vals)==S[i]
# Polynomial exactness and endpoint Markov weight identity: verify rational nodes for small degrees,
# and symbolic Chebyshev derivative at endpoint independently of irrational node arithmetic.
x=sp.symbols('x');checks=0
for m in range(1,21):
    assert sp.diff(sp.chebyshevt(m,x),x).subs(x,1)==m*m
    # equispaced rational nodes cross-check general Lagrange derivative construction
    ts=[sp.Rational(j,m) for j in range(m+1)]
    ws=[sp.diff(sp.prod((x-ts[k])/(ts[j]-ts[k]) for k in range(m+1) if k!=j),x).subs(x,0) for j in range(m+1)]
    for k in range(m+1):assert sum(w*t**k for w,t in zip(ws,ts))==int(k==1);checks+=1
# exact bias example for s=2,k=2, ||A||=4, T=1/4, m=16, J=1.
m=16;bias=F(2*m*m,1)*4*4*(m+2)*F(1,4)**(m+1)
assert bias<F(1,100000)
res={'status':'PASS','python':sys.version,'numpy':np.__version__,'sympy':sp.__version__,'prime':P,'denominator':DEN,'fixed_settings':M,'sites':N,'seed_generated':20261203 if seed is None else seed,'pair_rank_checks':1275,'single_rank_checks':51,'all_pairs_rank':216,'all_singles_rank':12,'lower':209,'upper':216,'reduction_vs_93312':432,'minimum_unknown':True,'frame_sha256':hashlib.sha256(framepath.read_bytes()).hexdigest(),'synthetic_exact_pair_coordinates':3*216,'synthetic_single_coordinates':3*12,'pauli_basis_settings':[list(local[i]) for i in inds],'pauli_inverse_max_row_l1':str(max(sum(abs(x) for x in inv.row(i)) for i in range(15))),'pauli_basis_determinant':str(F15.det()),'polynomial_exactness_checks':checks,'chebyshev_endpoint_checks':20,'bias_example':str(bias),'bias_example_float':float(bias),'evidence':'local exact modular/integer/rational computation; no raw reacquisition; no hardware calibration'}
(D/'r8_certificate.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
