#!/usr/bin/env python3
"""Exact arithmetic design certificates and executable reference components.
Not a laboratory RNG. No synthetic records are private entropy evidence.
"""
from fractions import Fraction as F
from math import isqrt, ceil
from itertools import product
import json, sys, platform, hashlib
from pathlib import Path

N=10**10; SMOOTH=40; PASS=40; HASH=40; EXT=20_000_000
ETA=F(99,100); VIS=F(98,100); RT2=F(1414213562373095,10**15)
assert RT2**2<2
WH=(4+2*RT2*VIS*ETA**2+2*(1-ETA)**2)/8

def ln_unit(z,m=20):
    assert 1<=z<=2
    t=(z-1)/(z+1)
    lo=2*sum((t**(2*k+1)/F(2*k+1) for k in range(m)),F(0))
    return lo,lo+2*t**(2*m+1)/(F(2*m+1)*(1-t*t))
LN2=ln_unit(F(2)); LU=F(693148,10**6); assert LN2[1]<LU<F(7,10)

def log2_bounds(x):
    assert x>=1
    k=0
    while x>=2: x/=2; k+=1
    l,u=ln_unit(x)
    return k+l/LN2[1],k+u/LN2[0]

def h_upper(p):
    return p*log2_bounds(1/p)[1]+(1-p)*log2_bounds(1/(1-p))[1]

def witness(s0,m=16):
    z=s0*s0/4-1
    b=sum((z**k/F(2*k*(2*k-1)) for k in range(1,m+1)),F(0))/LU
    a=s0/2*sum((z**(k-1)/F(2*(2*k-1)) for k in range(1,m+1)),F(0))/LU
    assert a>0 and b+a*(2-s0)<=0
    return a,b

def honest_exponent(j,g):
    p=g*WH; gap=p-F(j,N)
    return N*gap*gap/(2*p) if gap>=0 else F(-1)

def largest_threshold(g):
    lo=0; hi=int(N*g*WH)+1
    assert honest_exponent(lo,g)>=56
    while hi-lo>1:
        mid=(lo+hi)//2
        if honest_exponent(mid,g)>=56:lo=mid
        else:hi=mid
    assert honest_exponent(lo,g)>=56 and honest_exponent(lo+1,g)<56
    return lo

def setting_budget(g):
    p=g+F(1,2000); assert p< F(1,2)
    H=h_upper(p)+2*p
    # N+1 < 2^34, fixed dyadic CDF rounding on test-count <= floor(N*p).
    L=ceil(N*H)+34+128
    assert 2*N*(p-g)**2==5000 and N+1<2**34
    return L

def candidate(g,j,s0,L):
    a,b=witness(s0)
    S=8*F(j,N)/g-4
    # Shift all three coefficients by half the win coefficient.
    grad=ceil(4*a/g)
    penalty=2*(4+grad)*13*isqrt(N)
    k=N*(b+a*(S-s0))-penalty
    K=k.numerator//k.denominator
    # Fixed 1024-bit reserve covers the cited extractor's entropy overhead.
    m=max(0,K-1024)
    if m>=2**34: raise AssertionError('extractor parameter ceiling')
    net=m-L-EXT
    return (net,m,K,penalty,j,g,s0,L,S,grad)

def optimize():
    best=None; count=0
    for i in range(1,201):
        g=F(i,2000); j=largest_threshold(g); L=setting_budget(g)
        for t in range(260,276):
            q=candidate(g,j,F(t,100),L);count+=1
            if best is None or q>best:best=q
    net,m,K,penalty,j,g,s0,L,S,grad=best
    assert net>874_627_872 and m>0
    # Lemma 39: output <2^34, input <2^35, epsilon 2^-40.
    assert 2*(1+35+2*34+80)<512
    assert 4*(34+40)+6<1024 and 70*512**2<EXT
    a,b=witness(s0)
    return dict(candidates=count,net_bits=net,output_bits=m,entropy_floor=K,penalty=penalty,
                wins=j,gamma=str(g),s0=str(s0),settings_seed=L,extractor_seed=EXT,
                threshold_S=str(S),threshold_S_decimal=float(S),gradient_ceiling=grad,
                honest_chernoff_exponent=float(honest_exponent(j,g)),slope_decimal=float(a),intercept_at_s0_decimal=float(b),
                honest_abort_upper='2^-80',sampler_TV_upper='2^-127',soundness_upper='2^-37')

# Exact polynomial convolution over GF(2) by Kronecker substitution.
# Python bigint is a reference implementation, not a constant-time production kernel.
def toeplitz_fast(bits,seed,ell):
    m=len(bits)
    if m<1 or ell<1 or len(seed)!=m+ell-1 or any(x not in (0,1) for x in (*bits,*seed)):
        raise ValueError('invalid hash input')
    b=m.bit_length(); mask=(1<<b)-1
    x=sum(v<<(b*i) for i,v in enumerate(bits))
    y=sum(v<<(b*i) for i,v in enumerate(seed))
    z=x*y
    return tuple(((z>>(b*(m-1+i)))&mask)&1 for i in range(ell))

def toeplitz_naive(bits,seed,ell):
    m=len(bits)
    return tuple(sum(bits[j]*seed[i-j+m-1] for j in range(m))%2 for i in range(ell))

def decode_full(seed,L,n,g):
    """Exact full-support dyadic interval sampler, not truncated R02 scheduler.
    Boundaries rounded DOWN, hence use (seed+1)/2^L with right-closed intervals.
    At each split compare integer rational endpoints; O(n) rational operations.
    Reference small-block implementation: huge denominators for large n.
    """
    if not 0<=seed<2**L or n<1 or not 0<g<1:raise ValueError('invalid sampler')
    u=F(seed+1,2**L); a=F(0); width=F(1); seq=[]
    weights=[1-g]+[g/4]*4
    for _ in range(n):
        for j,p in enumerate(weights):
            edge=a+width*p
            if u<=edge:
                seq.append(j);width*=p;break
            a=edge
        else:raise AssertionError('out of interval')
    return tuple(seq)

def decode_truncated(seed,L,n,g,cap):
    """Exact dyadic CDF decoder for schedule conditioned on <=cap tests.
    Dynamic programming in integer arithmetic, O(n*cap) states.
    Right-closed convention gives floor-CDF bin counts. Small blocks only.
    """
    if not 0<=seed<2**L or not 0<=cap<=n or not 0<g<1:
        raise ValueError('invalid truncated sampler')
    a=4*(g.denominator-g.numerator); b=g.numerator
    M=[[1]*(cap+1)]
    for r in range(1,n+1):
        prev=M[-1]; M.append([a*prev[k]+(4*b*prev[k-1] if k else 0) for k in range(cap+1)])
    q=F((seed+1)*M[n][cap],2**L); seq=[]; k=cap
    for r in range(n,0,-1):
        for symbol in range(5):
            w=a if symbol==0 else b
            mass=w*M[r-1][k-(symbol!=0)] if k>=int(symbol!=0) else 0
            if q<=mass:
                seq.append(symbol); q/=w; k-=int(symbol!=0); break
            q-=mass
        else: raise AssertionError('rank out of range')
    return tuple(seq)

def verify_records(records,n,j):
    """Private trusted record structural validation only; no causal/seed authentication.
    Input tuples (id, T, x, y, a, b). No clicks already mapped under precommitment.
    """
    if n<1 or not 0<=j<=n:raise ValueError('invalid protocol')
    wins=0; raw=[]; count=0
    for row in records:
        if len(row)!=6:raise ValueError('bad record')
        i,t,x,y,a,b=row
        if i!=count or count>=n or any(type(z) is not int or z not in (0,1) for z in (t,x,y,a,b)) or (not t and (x or y)):
            raise ValueError('bad id, binary value, or setting')
        wins+=int(t and (a^b)==x*y); raw.extend([a,b]); count+=1
    if count!=n:raise ValueError('missing trial')
    return wins>=j,tuple(raw)

def tests():
    cases=0
    for m in range(1,5):
        for l in range(1,4):
            for x in product((0,1),repeat=m):
                for s in product((0,1),repeat=m+l-1):
                    assert toeplitz_fast(x,s,l)==toeplitz_naive(x,s,l);cases+=1
    # Exact enumeration: compare all dyadic assignments to rounded CDF counts.
    from collections import Counter
    n,L,g=3,10,F(1,4); got=Counter(decode_full(u,L,n,g) for u in range(2**L))
    a=F(0); weights=[1-g]+[g/4]*4
    for seq in product(range(5),repeat=n):
        p=F(1)
        for q in seq:p*=weights[q]
        b=a+p; assert got[seq]==int(b*2**L)-int(a*2**L);a=b
    assert a==1
    cap=1; good=[seq for seq in product(range(5),repeat=n) if sum(x!=0 for x in seq)<=cap]
    got=Counter(decode_truncated(u,L,n,g,cap) for u in range(2**L))
    weights_int=[12,1,1,1,1]; import math
    mass=[math.prod(weights_int[x] for x in seq) for seq in good]
    total=sum(mass); a=0
    for seq,w in zip(good,mass):
        b=a+w; assert got[seq]==b*2**L//total-a*2**L//total;a=b
    assert set(got)<=set(good) and sum(got.values())==2**L
    rows=[(0,0,0,0,0,1),(1,1,1,1,0,1),(2,1,0,1,1,1)]
    assert verify_records(rows,3,2)==(True,(0,1,0,1,1,1))
    for bad in [rows[:-1],rows+[rows[-1]],[rows[1],rows[0],rows[2]],[(0,0,1,0,0,1),*rows[1:]]]:
        try:verify_records(bad,3,2)
        except ValueError:pass
        else:raise AssertionError('bad transcript accepted')
    # Ring optimum for kappa_e/kappa_i = 2, proxy e^2/(e+i)^3.
    for k in range(1,1001):
        r=F(k,100)
        assert F(4,27)-r*r/(1+r)**3==(r-2)**2*(4*r+1)/(27*(1+r)**3)>=0
    return dict(toeplitz_cases=cases,sampler_seeds=2**L,sampler_support=5**n,truncated_sampler_seeds=2**L,truncated_support=len(good),invalid_record_cases=4,ring_grid=1000)

if __name__=='__main__':
    result={'design':optimize(),'tests':tests(),'python':sys.version,'platform':platform.platform(),'scope':'Exact local arithmetic and finite reference tests; no actual Bell events or production extraction.'}
    print(json.dumps(result,indent=2));Path(__file__).with_name('verification_r02.json').write_text(json.dumps(result,indent=2)+'\n')
