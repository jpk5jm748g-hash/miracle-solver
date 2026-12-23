#!/usr/bin/env python3
"""A posteriori inverse certificates for R8's rational 216-setting design.
Binary64 candidates are not trusted. Bounds use a forward-error ledger and
exact integer/rational arithmetic for the final Neumann certificate.
Assumes standard IEEE binary64, correctly rounded basic ops and conventional
BLAS accumulation (no reduced precision). Includes a conservative factor two
on computed nonnegative sums, with fewer than 217 terms.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import numpy as np, math, csv, json, sys
from itertools import product,combinations
from fractions import Fraction as Q
root=Path(__file__).resolve().parents[1]; D=root/'data'; den=32750; M=216; N=51
assert np.finfo(np.float64).nmant==52
v=np.loadtxt(D/'r8_frame_216.csv',delimiter=',',skiprows=1,dtype=np.int64).reshape(M,N,6)
r,q=v[:,:,:3],v[:,:,3:]; assert (v*v).reshape(M,N,2,3).sum(-1).max()<=den**2
coords=[(a,b) for a,b in product(range(4),repeat=2) if (a,b)!=(0,0)]
pairs=[(a,b) for a,b in product(range(15),repeat=2) if a>=3 or b>=3]
# Exact local feature numerators; denominator den**3 and numerators fit binary64 exactly.
num=np.stack([-(r*q).sum(-1)*r[:,:,b-1] if a==0 else q[:,:,a-1]*den**2 if b==0 else q[:,:,a-1]*r[:,:,b-1]*den for a,b in coords],axis=2)
assert np.abs(num).max()<=2**53 and den**3<=2**53
f=num.astype(np.float64)/float(den**3)
ix,jx=np.array(pairs).T
# Exact upper of norm and residual via rounding to a conservative integer/dyadic bound.
# The entrywise rounded input error is <2^-49 (two divisions and one multiplication),
# conventional dot error is <2^-44 sum |B_ik||Ahat_kj|; |Ahat|<= 2.
# Subtraction I adds <2^-51(1+2*Bnorm) entrywise. Use a single loose 2^-42*(1+Bnorm)
# per residual entry, covering all those contributions, including underflow here
# (nonzero input and inverses are ordinary binary64; absolute underflow <=2^-1022).
# Summation of nonnegative magnitudes is bounded by twice the computed sum.
def certify(A,B):
    assert np.isfinite(A).all() and np.isfinite(B).all() and np.max(np.abs(A))<=2
    assert A.shape[0]<=216 and A.shape[1]<=216
    b=math.ceil(2*float(np.abs(B).sum(axis=1).max()))
    R=np.eye(A.shape[1])-B@A
    # 2*computed row norm plus 2^-42*(1+b) per entry; dyadic upward rounding.
    eta=Q(math.ceil(2*float(np.abs(R).sum(axis=1).max())*2**32)+1,2**32)+Q(A.shape[1]*(1+b),2**42)
    assert eta<1, (b,float(eta))
    # ||A_left||_inf <= b/(1-eta), because (BA)^-1 B is an exact left inverse.
    ub=math.ceil(Q(b)/(1-eta))
    return b,eta,ub
rows=[]
for i,j in combinations(range(N),2):
    A=f[:,i,ix]*f[:,j,jx]; B=np.linalg.inv(A)
    b,e,u=certify(A,B);rows.append((i,j,b,str(e),u))
for i in range(N):
    A=f[:,i,3:]; B=np.linalg.solve(A.T@A,A.T)
    b,e,u=certify(A,B);rows.append((i,-1,b,str(e),u))
with (D/'r9_stability_bounds.csv').open('w') as g:
    w=csv.writer(g);w.writerow(['i','j_minus1_single','candidate_norm_upper','residual_upper_fraction','left_inverse_norm_upper']);w.writerows(rows)
pr=[x for x in rows if x[1]>=0];sr=[x for x in rows if x[1]==-1]
result={'pair_count':len(pr),'singleton_count':len(sr),'max_pair_inverse_norm_upper':max(x[-1] for x in pr),'max_singleton_left_inverse_norm_upper':max(x[-1] for x in sr),'max_certified_residual':str(max(Q(x[3]) for x in rows)),'worst_pair':max(pr,key=lambda x:x[-1])[:2],'numpy':np.__version__,'python':sys.version,'method':'IEEE binary64 forward-error bounds and rational Neumann residual; no approximate singular-value claim'}
(D/'r9_stability_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)
