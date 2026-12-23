#!/usr/bin/env python3
"""Exact R03 reference components; deterministic test fixtures are NOT secret entropy."""
from fractions import Fraction as F
from math import ceil, comb
from itertools import product
from collections import Counter
from pathlib import Path
import json, hashlib, sys, time, platform
import verify_r02 as r2
N=10**10; RAW=2*N; K=6263155617; M=6263154593; G=F(27,2000); P=192; Q=512; B=192

def gf_mul(a,b,f):
    d=f.bit_length()-1; out=0
    while b:
        if b&1:out^=a
        b>>=1;a<<=1
        if a>>d:a^=f
    return out

def mod(a,b):
    while a and a.bit_length()>=b.bit_length():a^=b<<(a.bit_length()-b.bit_length())
    return a

def gcd(a,b):
    while b:a,b=b,mod(a,b)
    return a

def irreducible(f):
    n=f.bit_length()-1
    if n<1 or not f&1:return False
    div=[];m=n;p=2
    while p*p<=m:
        if m%p==0:
            div.append(p)
            while m%p==0:m//=p
        p+=1
    if m>1:div.append(m)
    checkpoints={n//p for p in div};v=2
    for j in range(1,n+1):
        v=gf_mul(v,v,f)
        if j in checkpoints and gcd(v^2,f)!=1:return False
    return v==2

F9=(1<<9)|(1<<4)|1
F192=(1<<192)|(1<<7)|(1<<2)|(1<<1)|1

def groups(m,q):
    if m<1 or q<2 or q&(q-1):raise ValueError('invalid design')
    out=[];rem=m
    while rem:
        opts=[];d=0
        while True:
            c=min(q**(d+1),rem,1+rem//(2**d));opts.append((c,-d))
            if q**(d+1)>=rem:break
            d+=1
        c,nd=max(opts);d=-nd
        assert 2**d*(c-1)<=rem and c<=q**(d+1)
        out.append((c,d));rem-=c
    return out

def graph(i,q,d,f):
    if not 0<=i<q**(d+1):raise ValueError('index')
    co=[]
    for _ in range(d+1):co.append(i%q);i//=q
    for x in range(q):
        y=0
        for c in reversed(co):y=gf_mul(y,x,f)^c
        yield q*x+y

def onebit(raw,seed,b,f):
    if len(seed)<2*b or f.bit_length()!=b+1:raise ValueError('seed/field')
    def pack(v):return sum(x<<i for i,x in enumerate(v))
    a=pack(seed[:b]);h=pack(seed[b:2*b]);z=0
    for j in range(((len(raw)+b-1)//b-1)*b,-1,-b):z=gf_mul(z,a,f)^pack(raw[j:j+b])
    return (z&h).bit_count()&1

def poly_trim(a):
    while a and a[-1]==0:a.pop()
    return a

def poly_mul(a,b,f):
    if not a or not b:return []
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]^=gf_mul(x,y,f)
    return poly_trim(c)

def poly_rem_monic(a,b,f):
    if not b or b[-1]!=1:raise ValueError('divisor must be monic')
    r=poly_trim(list(a))
    while len(r)>=len(b):
        v=r[-1];j=len(r)-len(b)
        for k,x in enumerate(b):r[j+k]^=gf_mul(v,x,f)
        poly_trim(r)
    return r

def multipoint_reference(poly,points,f):
    # Schoolbook exact reference; not a fast multiplication backend.
    if not points:return []
    def tree(z):
        if len(z)==1:return ([z[0],1],None,None)
        a=tree(z[:len(z)//2]);b=tree(z[len(z)//2:]);return (poly_mul(a[0],b[0],f),a,b)
    def evaluate(t,r):
        p,a,b=t;r=poly_rem_monic(r,p,f)
        if a is None:return [r[0] if r else 0]
        return evaluate(a,r)+evaluate(b,r)
    return evaluate(tree(points),poly)

def extract(raw,seed,m,q=Q,b=B,fd=F9,fc=F192):
    if q<2*b or not raw or len(seed)!=len(groups(m,q))*q*q:raise ValueError('invalid length')
    if any(x not in (0,1) for x in raw) or any(x not in (0,1) for x in seed):raise ValueError('nonbit')
    for k,(size,degree) in enumerate(groups(m,q)):
        for j in range(size):
            local=[seed[k*q*q+pos] for pos in graph(j,q,degree,fd)]
            yield onebit(raw,local,b,fc)

def schedule(bits,n,g,precision):
    """Finite-state arithmetic decoder; raises on seed exhaustion. 0=generation, 1..4=tests."""
    if not 0<g<1 or n<1 or precision<4:raise ValueError('invalid protocol')
    src=iter(bits);q=1<<precision;half=q//2;quarter=q//4;used=0
    def bit():
        nonlocal used
        try:z=next(src)
        except StopIteration:raise ValueError('setting seed exhausted') from None
        if z not in (0,1):raise ValueError('not a bit')
        used+=1;return z
    lo=0;hi=q;v=0
    for _ in range(precision):v=2*v+bit()
    den=4*g.denominator;a=4*(g.denominator-g.numerator);b=g.numerator
    cum=[0,a,a+b,a+2*b,a+3*b,den]
    for _ in range(n):
        w=hi-lo;assert w>quarter and lo<=v<hi
        edges=[lo+w*c//den for c in cum]
        if any(x>=y for x,y in zip(edges,edges[1:])):raise ValueError('precision too low')
        j=next(j for j in range(5) if edges[j]<=v<edges[j+1]);lo,hi=edges[j:j+2]
        while True:
            if hi<=half:offset=0
            elif lo>=half:offset=half
            elif lo>=quarter and hi<=3*quarter:offset=quarter
            else:break
            lo=2*(lo-offset);hi=2*(hi-offset);v=2*(v-offset)+bit()
        yield j,used

def ledger():
    p=G+F(1,50000);ce=(1-p)*r2.log2_bounds(1/(1-G))[1]+p*r2.log2_bounds(4/G)[1]
    L=P+ceil(N*ce)+2;gg=groups(M,Q);D=len(gg)*Q*Q
    assert sum(x for x,d in gg)==M and len(gg)==52 and D==13631488
    assert 2**35>RAW and 2**33>M and RAW*F(1,2**B)<F(1,2**157)
    assert F(2,2**148)+F(1,2**157)<F(1,2**146) and K-M>=148
    assert 10*N*F(1,2**P)<F(1,2**155)
    assert F(4,2**P)/(G/4)<F(1,2**180) and 3*N<2**180
    exponent=N*(p-G)**2/(2*p);assert exponent>147 and r2.LN2[1]<F(7,10)
    assert M-L-D==4945970369
    return dict(n=N,raw_bits=RAW,entropy=K,output=M,settings_seed=L,extractor_seed=D,net=M-L-D,design_groups=gg,tail_exponent=float(exponent),scheduler_TV='less than 2^-149',onebit_error='less than 2^-74',extractor_error='less than 2^-41')

def bits_fixture(n,label):
    x=hashlib.shake_256(label).digest((n+7)//8)
    return tuple((x[i//8]>>(i%8))&1 for i in range(n))

def causal_guard(distance_mm,herald_latest,a_setting_earliest,b_setting_earliest,a_output_latest,b_output_latest,clock_margin_ns):
    """All times integer ns, separation lower bound mm. Conservative c<300 mm/ns.
    Clock margin must bound remaining time differences; earliest setting and latest output
    include their own uncertainties. No authentication or in-device communication proof."""
    if min(distance_mm,clock_margin_ns)<0 or herald_latest+clock_margin_ns>=min(a_setting_earliest,b_setting_earliest):return False
    if a_output_latest<a_setting_earliest or b_output_latest<b_setting_earliest:return False
    return distance_mm>300*max(0,b_output_latest-a_setting_earliest+clock_margin_ns,a_output_latest-b_setting_earliest+clock_margin_ns)

def tests():
    assert irreducible(F9) and irreducible(F192),'field polynomial not irreducible'
    f=11;assert irreducible(f);dtests=0
    for m in (1,8,9,31,100,513):
        prev=[]
        for k,(sz,d) in enumerate(groups(m,8)):
            for j in range(sz):
                s={k*64+i for i in graph(j,8,d,f)};assert len(s)==8
                assert sum(2**len(s&t) for t in prev)<=m
                prev.append(s);dtests+=1
    # Product/remainder tree versus independent Horner evaluation; repeated points included.
    points=[0,1,2,3,3,7,0,6,4,5]*4; poly=[7,0,2,1,6,5,3,2,0,7,4,1,5]
    expected=[]
    for u in points:
        z=0
        for v in reversed(poly):z=gf_mul(z,u,f)^v
        expected.append(z)
    assert multipoint_reference(poly,points,f)==expected
    f4=7;assert irreducible(f4);coll=0
    for raw in product((0,1),repeat=4):
        if not any(raw):continue
        hits=sum(onebit(raw,s,2,f4)==0 for s in product((0,1),repeat=4))
        assert F(hits,16)<=F(1,2)*(1+F(1,4));coll+=1
    g=F(1,3);n=2;precision=8;L=16;counts=Counter()
    for seed in range(1<<L):
        out=tuple(j for j,_ in schedule(((seed>>i)&1 for i in range(L-1,-1,-1)),n,g,precision));counts[out]+=1
    w=[1-g]+[g/4]*4
    tv=sum(abs(F(counts[z],1<<L)-w[z[0]]*w[z[1]]) for z in product(range(5),repeat=2))/2
    assert tv<=F(10*n,2**precision)
    raw=bits_fixture(4096,b'raw-R03');other=bits_fixture(4096,b'other-R03');m=128
    seed=bits_fixture(len(groups(m,Q))*Q*Q,b'seed-R03')
    t0=time.perf_counter();a=tuple(extract(raw,seed,m));elapsed=time.perf_counter()-t0
    b=tuple(extract(other,seed,m));c=tuple(extract(tuple(x^y for x,y in zip(raw,other)),seed,m));assert c==tuple(x^y for x,y in zip(a,b))
    ntest=100_000;sb=bits_fixture(30000,b'settings-R03');t0=time.perf_counter();ct=Counter();last=0
    for j,last in schedule(sb,ntest,G,P):ct[j]+=1
    stime=time.perf_counter()-t0;assert sum(ct.values())==ntest and last<=len(sb)
    rows=[(23,3,4,23),(33,11,5,30),(22,10,6,24),(4,20,21,6)]
    corr=[F(a+d-b-c,a+b+c+d) for a,b,c,d in rows];S=sum(corr[:3])-corr[3]
    wins=sum(a+d for a,b,c,d in rows[:3])+rows[3][1]+rows[3][2];n=sum(map(sum,rows));assert(wins,n)==(196,245)
    pval=sum(F(comb(n,j)*3**j,4**n) for j in range(wins,n+1));assert F(38,1000)<pval<F(40,1000)
    smax=2+F(83,100)*F(1,100);assert smax<F('2.710221688888889')
    gap=F(113234991,N)-G*(4+smax)/8; fail_exp=2*N*gap**2; assert gap>0 and fail_exp>28060
    assert K-M-149==875
    # Scope: numerical timing checks of reported interval endpoints, not hardware authentication.
    assert causal_guard(300000,0,30,32,40,41,10)
    assert not causal_guard(300000,0,30,32,40,1100,10)
    assert not causal_guard(300000,29,30,32,40,41,10)
    return dict(field_moduli=[hex(F9),hex(F192)],weak_design_sets_checked=dtests,onebit_collision_differences=coll,scheduler_exhaustive_seeds=1<<L,scheduler_small_tv=str(tv),reference_extractor_bits=m,reference_extractor_sha256=hashlib.sha256(bytes(a)).hexdigest(),reference_extractor_seconds=elapsed,streaming_test_rounds=ntest,streaming_test_seed_used=last,streaming_test_counts=dict(ct),streaming_test_seconds=stime,public_aggregate=dict(source='Gill 2023 Table A1, Hensen 2015 data',counts=rows,S=str(S),S_decimal=float(S),wins=wins,n=n,ideal_local_binomial_tail=float(pval),scope='published aggregate; no chronological raw records; not secret randomness'),unheralded_S_upper=str(smax),unheralded_accept_exp_lower=28060,causal_guard_cases=3,multipoint_values_checked=len(points),postmeasurement_leakage_reserve=875)

if __name__=='__main__':
    result=dict(ledger=ledger(),tests=tests(),python=sys.version,platform=platform.platform(),scope='Exact arithmetic/reference fixtures only; no new Bell measurements or production run.')
    print(json.dumps(result,indent=2));Path(__file__).with_name('verification_r03.json').write_text(json.dumps(result,indent=2)+'\n')
