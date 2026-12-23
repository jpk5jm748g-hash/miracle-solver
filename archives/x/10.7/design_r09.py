#!/usr/bin/env python3
"""Exact score loss coding and finite-size block-length grid. No measured entropy."""
from fractions import Fraction as F
from math import ceil,isqrt
from functools import lru_cache
import json
from pathlib import Path
from verify_r02 import witness,log2_bounds
ROOT=Path(__file__).resolve().parent
@lru_cache(None)
def settings_terms(g):
    p=g+F(1,2000)
    return p,(1-p)*log2_bounds(1/(1-g))[1]+p*log2_bounds(4/g)[1]

def limits(n,g,H):
    w=(4+H)/8; p=g*w; l=g*(1-w)
    # exact integer searches, with conservative exponent 56 (56>80 ln 2)
    lo,hi=0,int(n*p)+1
    def low(j): return n*(p-F(j,n))**2/(2*p) if F(j,n)<=p else -1
    while hi-lo>1:
        j=(lo+hi)//2
        if low(j)>=56:lo=j
        else:hi=j
    assert low(lo)>=56>low(lo+1)
    a,b=int(n*l),n
    def up(j):return n*(F(j,n)-l)**2/(2*F(j,n)) if F(j,n)>l else -1
    while b-a>1:
        j=(a+b)//2
        if up(j)>=56:b=j
        else:a=j
    assert up(b)>=56>up(b-1)
    pc,C=settings_terms(g);t=int(n*pc)
    assert n*(F(t,n)-g)**2/(2*F(t,n))>147
    assert b<=t
    L=192+ceil(n*C)+2
    # Header is exact loss count, then Rice codes for gaps before each loss.
    widths=[(b.bit_length()+(t-b)//(1<<r)+(r+1)*b,r) for r in range(17)]
    width,r=min(widths)
    assert width<t
    return lo,b,t,L,width,r

SLO=F(280312934,10**8)
SLOPES=[(F(j,100),*witness(F(j,100))) for j in range(240,283)]
def optimize(n,B,H):
    best=None;count=0
    # same inherited eps_s=p*=2^-42 (13) as R08, ceil(sqrt(n)).
    root=isqrt(n);root+=root*root<n
    for i in range(20,161):
        g=F(i,2000);j,l,t,L,width,r=limits(n,g,H);S=8*F(j,n)/g-4
        for s0,a,b in SLOPES:
            K=2*(4+ceil(4*a/g))*13*root;k=(n*(b+a*(S-s0))-K).__floor__();m=k-1024
            net=B*(m-L)-(n+width-1)
            cand=(net,m,k,g,s0,j,L,K,S,t,l,width,r)
            if best is None or cand>best:best=cand
            count+=1
    net,m,k,g,s0,j,L,K,S,t,l,width,r=best
    assert m>0 and m<n+width
    return dict(n=n,blocks=B,target=str(H),candidates=count,net=net,output_bits=m,entropy_floor=k,gamma=str(g),s0=str(s0),wins=j,settings_seed_bits=L,penalty=K,threshold_S=str(S),test_cap=t,loss_cap=l,rice_r=r,code_bits=width,raw_bits=n+width,common_seed_bits=n+width-1,gross=B*m,net_per_round=float(F(net,n*B)))

def inherited(n,B,g,H,m,L):
    j,l,t,_,width,r=limits(n,g,H)
    return dict(n=n,blocks=B,gamma=str(g),wins_recomputed=j,test_cap=t,loss_cap=l,rice_r=r,code_bits=width,raw_bits=n+width,common_seed_bits=n+width-1,output_bits=m,settings_seed_bits=L,gross=B*m,net=B*(m-L)-(n+width-1))

def main():
    fixed=inherited(10**8,32,F(93,2000),SLO,49_797_671,36_751_983)
    # Large R08 inherited test cap was 135,200,000 (not the grid cap n*(g+.0005)).
    # Reuse its tighter cap and existing settings seed; use same loss cap proof.
    large=inherited(10**10,8,F(27,2000),F(271689859,10**8),6_263_154_593,1_303_552_736)
    large['test_cap']=135_200_000
    l=large['loss_cap'];t=large['test_cap'];width,r=min((l.bit_length()+(t-l)//(1<<r)+(r+1)*l,r) for r in range(17))
    large.update(code_bits=width,rice_r=r,raw_bits=10**10+width,common_seed_bits=10**10+width-1,net=large['gross']-8*large['settings_seed_bits']-(10**10+width-1))
    # Large previous honest S=2.716898596...; recomputed loss cap uses a lower rational target.
    # No score threshold is changed for either inherited design.
    grid=[]
    for n in (10**8,2*10**8,4*10**8,8*10**8,16*10**8):
        d=optimize(n,3_200_000_000//n,SLO);grid.append(d);print(json.dumps(d),flush=True)
    robust=optimize(10**8,32,F(14,5))
    base=32*(2*F(1,2**42)+F(1,2**63))+64*F(1,2**149)
    # At most one arbitrary lane failure corrected; pairwise fault bound and common-mode bound.
    bad=3*F(1,2**42)+F(1,2**39)
    assert bad<F(1,2**38) and base+2*bad<F(1,2**35)
    # Conservative sufficient test count at 95% for zero observed failure: -ln(.05)<3.
    # Necessary lower bound from -ln(1-p)<=p/(1-p), -ln(.05)> 2.99.
    p=F(1,2**37)
    report=dict(fixed_r08=fixed,large_r08_arithmetic=large,block_grid=grid,best_grid=max(grid,key=lambda z:z['net']),robust=robust,fault_budget={'base':str(base),'bad_bound':str(bad),'total_bound':str(base+2*bad),'zero_failure_95_sufficient_sessions':ceil(3/p),'zero_failure_95_necessary_sessions_gt':int(F(299,100)*(1-p)/p)},scope='Exact grid and arithmetic only. All rates depend on inherited honest-model CHSH bounds. No actual quantum data or hardware fault probabilities certified.')
    (ROOT/'design_r09.json').write_text(json.dumps(report,indent=2)+'\n');print('REPORT',json.dumps(report),flush=True)
if __name__=='__main__':main()
