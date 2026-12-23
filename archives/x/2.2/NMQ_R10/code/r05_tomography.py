#!/usr/bin/env python3
"""Two-turn arbitrary qubit comb: exact affine frame and synthetic Pauli tomography.
Integer numerators certify positivity and causality of the reconstructed Choi state.
"""
import numpy as np, json, csv, itertools, math, sys
from fractions import Fraction as Q
from pathlib import Path
root=Path(__file__).resolve().parents[1]
I=np.eye(2,dtype=np.int64); X=np.array([[0,1],[1,0]]); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1,-1]); P=[I,X,Y,Z]
# Tensor order B1,A1,B2,A2. First output is zero, A1 goes to B2 after real rotation,
# A2 is ignored. Mix with 3/4 maximally depolarizing two-turn process.
v=np.array([3,4,-4,3],dtype=np.int64)
num=4*np.kron(np.kron(np.diag([1,0]),np.outer(v,v)),I)+75*np.eye(16,dtype=np.int64); den=1600
assert np.trace(num)==den

def tr_b2(A):return np.trace(A.reshape(4,2,2,4,2,2),axis1=1,axis2=4).reshape(8,8)
def tr_a2(A):return np.trace(A.reshape(4,2,4,2),axis1=1,axis2=3)
def causal(A,n):
 R=tr_b2(A);C=tr_a2(R)
 assert np.array_equal(2*R,np.kron(C,I)); B=np.trace(C.reshape(2,2,2,2),axis1=0,axis2=2)
 assert np.array_equal(2*B,n*I)
causal(num,den)
# Pauli free affine coordinates: B2 nonidentity, or B2=A2=I and B1 nonidentity.
words=list(itertools.product(range(4),repeat=4));free=[w for w in words if w[2]!=0 or (w[2]==w[3]==0 and w[0]!=0)]
assert len(free)==204
mats={w:np.kron(np.kron(np.kron(P[w[0]],P[w[1]]),P[w[2]]),P[w[3]]) for w in words}
# Integer Pauli frame orthogonality (all complex entries are exact small Gaussian integers).
flat=np.array([m.ravel() for m in mats.values()]);assert np.array_equal(flat.conj()@flat.T,16*np.eye(256))
truth={w:round(np.trace(m@num).real) for w,m in mats.items()};assert all(truth[w]==0 for w in words if w not in free and w!=(0,0,0,0))
shots=200000; rng=np.random.default_rng(20261130); counts={w:int(rng.binomial(shots,(1+truth[w]/den)/2)) for w in free}
# Estimate rho = [n I + sum (2 count - n) P]/(16 n).
raw=shots*np.eye(16,dtype=complex)+sum((2*counts[w]-shots)*mats[w] for w in free)
re,im=np.rint(raw.real).astype(np.int64),np.rint(raw.imag).astype(np.int64); assert np.array_equal(raw,re+1j*im)
assert np.array_equal(re,re.T) and np.array_equal(im,-im.T); estden=16*shots
assert np.trace(re)==estden; causal(re,estden);causal(im,0)

errs=[Q(2*counts[w]-shots,shots)-Q(truth[w],den) for w in free]
sumsq=sum(e*e for e in errs); assert sumsq/16 < Q(75,1600)**2 # exact PSD via known PSD baseline plus HS perturbation
# Independent strict PSD witness with fraction-free exact complex leading minors.
import sympy as sp
M=sp.Matrix([[int(re[i,j])+sp.I*int(im[i,j]) for j in range(16)] for i in range(16)])
mins=[M[:k,:k].det(method="domain-ge") for k in range(1,17)]
assert all(v.is_positive for v in mins)
empirical_bound=4*math.sqrt(float(sumsq)); delta=.01
eta=math.sqrt(2*math.log(2*len(free)/delta)/shots); confidence_bound=4*math.sqrt(len(free))*eta
# Independent future product prepare-and-measure predictions (no new samples).
# Four informationally complete qubit projectors, preparation transposed on input.
states=[(I+Z)/2,(I-Z)/2,(I+X)/2,(I+Y)/2]
true=num/den; est=raw/estden
pred=[]
for a,b,c,d in itertools.product(range(4),repeat=4):
 T=np.kron(np.kron(np.kron(states[a],states[b].T),states[c]),states[d].T)
 p=float(4*np.trace(T@true).real);p2=float(4*np.trace(T@est).real)
 assert -1e-12<=p<=1+1e-12 and -1e-12<=p2<=1+1e-12
 pred.append([a,b,c,d,p,p2,abs(p-p2)])
with (root/'data/r05_tomography_counts.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['pauli_B1_A1_B2_A2','shots','plus_count','true_mean','estimated_mean']);w.writerows([[''.join('IXYZ'[j] for j in k),shots,counts[k],str(Q(truth[k],den)),str(Q(2*counts[k]-shots,shots))] for k in free])
with (root/'data/r05_tomography_predictions.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['B1_effect','A1_state','B2_effect','A2_state','true','predicted','absolute_error']);w.writerows(pred)
summ={'seed':20261130,'numpy':np.__version__,'python':sys.version,'slots':2,'affine_dimension':len(free),'shots_per_setting':shots,'aggregate_synthetic_shots':shots*len(free),'estimated_choi_denominator':estden,'estimated_choi_real_numerator':re.tolist(),'estimated_choi_imag_numerator':im.tolist(),'leading_principal_minors_numerator':[str(v) for v in mins],'minimum_baseline_eigenvalue':str(Q(75,1600)),'exact_hs_error_squared':str(sumsq/16),'true_choi_denominator':den,'true_choi_numerator':num.tolist(),'causal_residual_exact':0,'squared_coefficient_error_exact':str(sumsq),'observed_all_tester_error_upper':empirical_bound,'confidence_99_percent_all_tester_upper':confidence_bound,'max_product_prediction_error':max(p[-1] for p in pred),'product_tests':len(pred)}
(root/'data/r05_tomography_certificate.json').write_text(json.dumps(summ,indent=2)+'\n');print(json.dumps({k:v for k,v in summ.items() if not isinstance(v,list)}))
