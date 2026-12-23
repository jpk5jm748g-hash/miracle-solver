#!/usr/bin/env python3
"""R9 exact finite checks (not a proof of the universal theorems).

- Symbolic consistency of the unconditional second-order bound.
- Exhaustive d=4 Hermitian Weyl phase grids at N=2 and N=4.
- All arithmetic used in pass/fail decisions is integer or symbolic algebraic.
- Algebraic witness/decision theorem is proved in LaTeX, not run as CAD.
"""
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
import sympy as sp

ROOT=Path(__file__).resolve().parents[1]
d=sp.symbols('d',positive=True,integer=True)
M=sp.sqrt(d*(d*d-1))
D=d**3*(d+1)**sp.Rational(3,2)
k=(d-1)/d
assert sp.simplify(M**3/D-k**sp.Rational(3,2))==0
assert sp.simplify(sp.Rational(9,2)*M**3/D-sp.Rational(9,2)*k**sp.Rational(3,2))==0

D4=4
one=(1,0)
I=((1,0),(0,1),(-1,0),(0,-1))
def multiply(z,w):
    return z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0]
def conjugate(z): return z[0],-z[1]
labels=[(p,q) for p in range(4) for q in range(4) if (p,q)!=(0,0)]
reps=[]; self_inverse=[]; seen=set()
for g in labels:
    if g in seen: continue
    neg=tuple(-v%4 for v in g)
    if neg==g:
        self_inverse.append(g)
        seen.add(g)
    else:
        reps.append(g)
        seen.update((g,neg))
assert len(reps)==6 and len(self_inverse)==3

# Precompute the integer-real/imaginary Weyl operator matrices.
U={}
for p,q in labels:
    arr=np.zeros((4,4,2),dtype=np.int64)
    for j in range(4):
        arr[(j+p)%4,j,:]=I[q*j%4]
    U[p,q]=arr

# Every operation in the full enumeration is on bounded int64 values,
# and each matrix entry is bounded by 15 in absolute value.
# Cubic traces here have absolute value <= 4*(4*15**3) < 2**63.
results=[]
for N in (2,4):
    roots=[I[(4*k//N)%4] for k in range(N)]
    size=(2**len(self_inverse))*(N**len(reps))
    max_score=None; max_count=0; witness=None; scores=[]
    for start in range(0,size,2048):
        end=min(size,start+2048)
        batch=end-start
        A=np.zeros((batch,4,4,2),dtype=np.int64)
        for local,index in enumerate(range(start,end)):
            t=index
            ks=[]
            for _ in reps:
                ks.append(t%N)
                t//=N
            signs=[]
            for _ in self_inverse:
                signs.append(t%2)
                t//=2
            assert t==0
            u={}
            for g,j in zip(reps,ks):
                v=roots[j]
                u[g]=v
                neg=tuple(-x%4 for x in g)
                u[neg]=multiply(I[g[0]*g[1]%4],conjugate(v))
            for g,s in zip(self_inverse,signs):
                u[g]=(1-2*s,0)
            assert len(u)==15
            for g,v in u.items():
                neg=tuple(-x%4 for x in g)
                assert u[neg]==multiply(I[g[0]*g[1]%4],conjugate(v))
                assert multiply(v,conjugate(v))==one
                re,im=v
                Ur,Ui=U[g][:,:,0],U[g][:,:,1]
                A[local,:,:,0]+=re*Ur-im*Ui
                A[local,:,:,1]+=re*Ui+im*Ur
        ar,ai=A[:,:,:,0],A[:,:,:,1]
        assert np.all(np.transpose(ar,(0,2,1))==ar)
        assert np.all(np.transpose(ai,(0,2,1))==-ai)
        assert np.all(np.trace(ar,axis1=1,axis2=2)==0)
        assert np.all(np.trace(ai,axis1=1,axis2=2)==0)
        sqr=np.matmul(ar,ar)-np.matmul(ai,ai)
        sqi=np.matmul(ar,ai)+np.matmul(ai,ar)
        assert np.all(np.trace(sqr,axis1=1,axis2=2)==60)
        assert np.all(np.trace(sqi,axis1=1,axis2=2)==0)
        trr=np.trace(np.matmul(sqr,ar)-np.matmul(sqi,ai),axis1=1,axis2=2)
        tri=np.trace(np.matmul(sqr,ai)+np.matmul(sqi,ar),axis1=1,axis2=2)
        assert np.all(tri==0)
        for j,val in enumerate(trr.tolist()):
            val=int(val)
            scores.append(val)
            if max_score is None or val>max_score:
                max_score,max_count,witness=val,1,start+j
            elif val==max_score:
                max_count+=1
    assert len(scores)==size
    assert max_score=={2:120,4:216}[N]
    assert max_score**2<120**2*5  # compare to sharp 120 sqrt(5) exactly
    result={
        'd':4,'N':N,'phase_grid_cardinality':size,
        'representative_labels':reps,
        'self_inverse_labels':self_inverse,
        'max_Tr_A_cubed':max_score,
        'maximizer_count':max_count,
        'witness_index':witness,
        'min_Delta_exact':f'(120*sqrt(5)-{max_score})/(320*sqrt(5))',
        'ordered_trace_cubes_SHA256':hashlib.sha256(','.join(map(str,scores)).encode()).hexdigest(),
        'exactness':'integer-only exhaustive 4x4 Gaussian integer matrices'
    }
    results.append(result)

# Exact polynomial constraints at the Hesse fiducial; no floating point.
ω=(-1+sp.I*sp.sqrt(3))/2
X=sp.zeros(3)
for j in range(3): X[(j+1)%3,j]=1
Z=sp.diag(1,ω,ω**2)
ψ=sp.Matrix([0,1,-1])/sp.sqrt(2)
assert sp.simplify((ψ.conjugate().T*ψ)[0]-1)==0
for p in range(3):
    for q in range(3):
        if (p,q)==(0,0):continue
        z=sp.simplify((ψ.conjugate().T*X**p*Z**q*ψ)[0])
        assert sp.simplify(z*sp.conjugate(z)-sp.Rational(1,4))==0

record={
    'version':'R9', 'status':'PASS',
    'all_d_analytic_theorems':'proof in Main.tex and Supplementary.tex (not inferred from finite tests)',
    'unconditional_grid_error_bound':'(9/2)*((d-1)/d)^(3/2)*(pi/N)^2',
    'algebraic_CAD_witness_theorem':'analytic standard real-closed-field argument; generic CAD not executed',
    'd4_exact_phase_grids':results,
    'd3_hesse_exact_quartics':'PASS',
    'universal_SIC_existence':'NOT CLOSED',
}
output=ROOT/'certificates/r9_exact.json'
output.write_text(json.dumps(record,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({'status':'PASS','d4_grids':results,'d3_quartics':'PASS'},indent=2))
