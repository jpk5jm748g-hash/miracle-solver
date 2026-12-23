#!/usr/bin/env python3
"""Separated energy packets: exact Gram calculation for the original isolated chain.
H_x=2h_x and I_x=2j_x.  Each row is integer arithmetic; no solver.
"""
from itertools import product
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
import csv,json,math,platform
ROOT=Path(__file__).resolve().parent
H={-1:1,0:7,1:1}; I={0:8}
DIRS=((-1,0),(1,-1),(0,1))

def tent(L,n):return max(0,L-abs(n-2*L))
def c(L,d):
    d=abs(d)
    assert L>=6 and d<=4
    return (2*L**3+L)//3-L*d*d+(d**3-d)//2

def corr(L,u,v):return 2*c(L,u)*c(L,v)
def norm_kernel(L,kernels,d=None):
    total=0
    for a,b,e in product(*[list(k) for k in kernels]):
        u,v=b-a,e-b
        q=corr(L,u,v)
        if d is not None:q=2*q-corr(L,u+d[0],v+d[1])-corr(L,u-d[0],v-d[1])
        total+=kernels[0][a]*kernels[1][b]*kernels[2][e]*q
    return total

def record(L):
    # Direct finite autocorrelation sums verify the closed form for every needed lag.
    for d in range(5):
        assert c(L,d)==sum(tent(L,n)*tent(L,n+d) for n in range(L,3*L+1))
    n=norm_kernel(L,(H,H,H))
    channels=[]
    for i,d in enumerate(DIRS):
        ks=[H,H,H];ks[i]=I;channels.append(norm_kernel(L,ks,d))
    a=sum(channels);q=F(a,n)
    # Closed polynomial identities, derived separately with the Gram formula.
    assert n==6*(108*L**6-36*L**4+24*L**3+45*L**2-32*L+6)
    assert a==288*(3*L-1)*(8*L**3-3*L+3)
    assert n>0 and a>0 and q*L*L<F(12)
    return {'L':L,'norm_squared':n,'generator_norm_squared':a,'channel_norms_squared':channels,'ratio_squared_exact':str(q),'ratio':math.sqrt(float(q)),'L_times_ratio':L*math.sqrt(float(q))}

def main():
    rows=[record(L) for L in (6,8,12,16,24,32,64,128,256,512,1024)]
    with (ROOT/'soft_modes_r10.csv').open('w',newline='') as f:
        fields=[k for k in rows[0] if k!='channel_norms_squared'];w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows([{k:r[k] for k in fields} for r in rows])
    (ROOT/'soft_modes_r10.json').write_text(json.dumps({'status':'PASS','python':platform.python_version(),'records':rows},indent=2)+'\n')
    for r in rows:print(r['L'],r['ratio_squared_exact'],r['ratio'],r['L_times_ratio'])
if __name__=='__main__':main()
