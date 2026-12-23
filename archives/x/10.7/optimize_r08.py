#!/usr/bin/env python3
"""Exact compressed design grid, nominal and robust optical target."""
from design_r07 import N,B,witness,budget,F,ceil,isqrt
from pathlib import Path
import json

def opt(H):
    W=(4+H)/8;best=None;count=0
    slopes=[(F(j,100),*witness(F(j,100))) for j in range(240,283)]
    for i in range(20,161):
        g=F(i,2000);p=g*W;lo=0;hi=int(N*p)+1
        def exponent(j):return N*(p-F(j,N))**2/(2*p) if F(j,N)<=p else -1
        while hi-lo>1:
            j=(lo+hi)//2
            if exponent(j)>=56:lo=j
            else:hi=j
        assert exponent(lo)>=56>exponent(lo+1)
        L,t=budget(g);S=8*F(lo,N)/g-4;cap=int(N*(g+F(1,2000)))
        for s0,a,b in slopes:
            K=2*(4+ceil(4*a/g))*13*isqrt(N);k=(N*(b+a*(S-s0))-K).__floor__();m=k-1024;obj=B*(m-L)-(N+cap-1)
            cand=(obj,m,k,g,s0,lo,L,K,S,cap);count+=1
            if best is None or cand>best:best=cand
    net,m,k,g,s0,j,L,K,S,cap=best
    assert m>0 and net>0 and count==6063
    return dict(honest_S_target=str(H),candidates=count,net=net,output_bits_per_block=m,entropy_floor=k,gamma=str(g),s0=str(s0),wins=j,settings_seed_bits=L,penalty=K,threshold_S=str(S),test_cap=cap,common_seed_bits=N+cap-1)

if __name__=='__main__':
    nominal=opt(F(280312934,100000000));robust=opt(F(14,5))
    assert nominal['net']==312762017 and robust['net']==300459329
    # Independently lower-bound robust visibility using additional Gaussian attenuation.
    x=F(2,5);z=F(3,50);h=F(99,100);q=(h*x)**2*(z-z**3/6)**4/2
    lo=F(1414213562373095,10**15);hi=lo+F(1,10**15);eta=F(999,1000)**2;v=F(999,1000)*F(998,1000);d=F(1,10**9);var=F(1,625)
    sh=(q*2*lo*v*eta**2*(1-var/2)-(1-q)*d*2*hi)/(q+(1-q)*d)
    assert sh>F(14,5)
    report=dict(nominal=nominal,robust=robust,extra_gaussian_variance=str(var),robust_honest_S_lower_exact=str(sh),robust_honest_S_lower=float(sh),scope='Exact optimization on two specified finite grids; nominal extracted in dense benchmark, robust alternative arithmetic only.')
    Path(__file__).with_name('optimization_r08.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
