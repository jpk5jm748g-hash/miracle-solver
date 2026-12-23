#!/usr/bin/env python3
"""Section 14.7, Theorem 30 (p. 14281): the compact stationary subsolution certificate of
QUENCH_R13/code/r07_nucleus.py, unchanged except for a finer temperature step h and a scan of
every admissible peak p in a window.  Same model, same constants, same exact rational arithmetic.
usage: nucleus_fine.py DEN SHARD NSHARD PEAK_LO_K PEAK_HI_K"""
import sys,json,time
from fractions import Fraction as Q
from math import isqrt
B=Q(979,15); C=40; K=Q(1,50); I=1000; R=Q(3,20000); Ec=Q(1,10000)
def elo(T):
    a=max(Q(0),80*(90-T)); lo,hi=0,150000000
    if not a:return Q(3,20)
    while hi-lo>1:
        j=(lo+hi)//2; E=Q(j,10**9); rem=I-E/R
        if rem>=0 and a**20*E/Ec<=rem**20:lo=j
        else:hi=j
    return Q(lo,10**9)
def root_lo(x,n=10**9):
    z=x*n*n; return Q(isqrt(z.numerator//z.denominator),n)
den,k,ns=map(int,sys.argv[1:4]); plo,phi=Q(sys.argv[4]),Q(sys.argv[5])
h=Q(1,den); N=int(phi/h)+1; f=[]; H=[Q(0)]; t0=time.time()
for j in range(N):
    f.append(I*elo(B+j*h)-3*(j+1)*h); H.append(H[-1]+h*f[-1])
best=None; hmax=H[0]; cand=0
for p in range(1,N+1):
    hp=H[p]; valid=hp>0 and hp>hmax and f[p-1]>0; hmax=max(hmax,hp)
    if not valid or p*h<plo or p*h>phi: continue
    cand+=1
    if cand%ns!=k: continue
    S=Q(0); M=Q(0)
    for j in range(p):
        d=root_lo(hp-H[j])+root_lo(hp-H[j+1]); assert d>0
        dx=h/5/d; dx=Q((dx*10**10).__ceil__(),10**10)
        S+=dx; M+=(j+1)*h*dx
    if S>=1: continue
    b=C*M
    if best is None or b<best[0]: best=(b,p,S)
r=dict(den=den,shard=k,candidates_in_window=cand,seconds=round(time.time()-t0))
if best: r.update(upper_exact_J=str(best[0]),upper_J=float(best[0]),peak_K=float(B+best[1]*h),peak_excess_K=float(best[1]*h),support_upper_m=float(best[2]))
print('NUCLEUS',json.dumps(r),flush=True)
