"""Independent full int64 power verification of the archived dyadic certificate."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import numpy as np, json, time
root=Path(__file__).resolve().parents[1];data=root/'data'; start=time.time()
raw=np.load(data/'r09_raw.npz'); A=raw['t6_A'].astype(np.int64); n=len(A); d=64; scale=2**32
# Independently reconstruct matrix signs from bit strings and parity.
pairs=raw['t6_pairs']; ref=np.empty_like(A)
def flips(x):return (int(x)^(((int(x)<<1)&63)|(int(x)>>5))).bit_count()
for i,(a,b) in enumerate(pairs):
    for j,(c,e) in enumerate(pairs):
        exponent=(int(a)^int(c)).bit_count()-(int(b)^int(e)).bit_count()-flips(c)+flips(e)
        assert exponent%2==0
        ref[i,j]=1 if exponent%4==0 else -1
assert np.array_equal(A,ref)
B=np.eye(n,dtype=np.int64)*scale
for k in range(10):
    assert n*int(np.max(np.abs(B)))+d//2<2**63
    B=(B@A+d//2)//d
assert np.array_equal(B,raw['t6_rounded_power'])
n2=sum(int(x)**2 for x in B.flat); q=isqrt(n2); q+=q*q!=n2
err=F(10*n,2*scale); delta=(F(q,scale)+err)**2-15
assert delta<F(1,4)
print('Exact independent int64 multiplication PASS; dimension',n,'powers',10,'upper',float(delta),'seconds',time.time()-start)
(data/'r09_integer_crosscheck.json').write_text(json.dumps(dict(dimension=n,powers=10,all_entries_equal=True,delta_upper=str(delta),delta_decimal=float(delta),seconds=time.time()-start),indent=2))
