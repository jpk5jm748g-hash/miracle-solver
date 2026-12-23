#!/usr/bin/env python3
"""R01 reproducible arithmetic and quantum-model tests. No raw experimental data.
Exact rational certificate is independent of floating-point diagnostic calculations.
Not a production RNG or a source of private random bits.
"""
from fractions import Fraction as F
from math import ceil, isqrt, sqrt, log2, exp, erf
from itertools import product
import json, pathlib

def ceil_sqrt(n):
    i=isqrt(n)
    return i+(i*i<n)

def affine():
    s0=F(27,10); r=F(17,40); p0=(1+r)/2; u=1-p0
    a=F(10,7)*(1+u+u*u)*s0/(8*r)
    b=F(10,7)*(u+u*u/2+u**3/3)
    assert r*r>=2-s0*s0/4 and b+a*(2-s0)<=0
    # e^(7/10)>2 from the first four Taylor terms; ln 2<7/10.
    assert 1+F(7,10)+F(7,10)**2/2+F(7,10)**3/6>2
    return a,b,s0

def certificate(n, gamma, w, smooth_bits=40, pass_bits=40, hash_bits=40, leak=0):
    """Precommitted threshold; accept iff wins >= ceil(n*gamma*w).
    Bounds valid under manuscript's EAT and independent extractor seed assumptions.
    All lower bounds are computed with exact integer/rational arithmetic.
    """
    gamma=F(gamma); w=F(w)
    if not isinstance(n,int) or n<=0 or not 0<gamma<=1 or not F(3,4)<w<=F(1) or min(smooth_bits,pass_bits,hash_bits)<1 or leak<0:
        raise ValueError('Invalid parameters')
    a,b,s0=affine()
    wins=ceil(n*gamma*w)
    f=b+a*(8*F(wins,n)/gamma-4-s0)
    slope=8*a/gamma
    K=2*(4+ceil(slope))*ceil_sqrt(1+2*(smooth_bits+pass_bits))*ceil_sqrt(n)
    k=n*f-K-leak
    k_floor=k.numerator//k.denominator
    return {'n':n,'gamma':str(gamma),'w_threshold':str(w),'wins_threshold':wins,
            'a':str(a),'b':str(b),'f':str(f),'slope':str(slope),'eat_penalty_bits':K,
            'min_entropy_floor_bits':max(0,k_floor),'output_bits':max(0,k_floor-2*hash_bits),
            'soundness_upper':str(F(1,2**pass_bits)+F(2,2**smooth_bits)+F(1,2**hash_bits)),
            'abort_if_no_output':k_floor<=2*hash_bits,'leak_bits':leak}

def toeplitz_hash(bits,seed,ell):
    """Reference O(m*ell) implementation; public seed must be independent uniform."""
    m=len(bits)
    if len(seed)!=m+ell-1 or ell<1 or any(b not in (0,1) for b in list(bits)+list(seed)):
        raise ValueError('Invalid bits/seed')
    return tuple(sum(seed[i-j+m-1]*bits[j] for j in range(m))%2 for i in range(ell))

def exact_tests():
    assert {a0*(b0+b1)+a1*(b0-b1) for a0,a1,b0,b1 in product((-1,1),repeat=4)}=={-2,2}
    for m in range(1,6):
        for ell in range(1,4):
            for d in product((0,1),repeat=m):
                if not any(d): continue
                collisions=sum(not any(toeplitz_hash(d,s,ell)) for s in product((0,1),repeat=m+ell-1))
                assert collisions==2**(m-1)
    c=certificate(10**10,F(1,40),F(167,200)); assert c['output_bits']==3194629117
    # Rational enclosure sqrt(2)>1414213562373095/10^15; exact strict check.
    rtlo=F(1414213562373095,10**15); assert rtlo*rtlo<2
    eta=F(99,100); v=F(98,100); Sl=2*rtlo*eta**2*v+2*(1-eta)**2
    wlo=(Sl+4)/8; gap=F(1,40)*wlo-F(c['wins_threshold'],c['n'])
    assert gap>0
    exponent=2*c['n']*gap*gap
    assert exponent>265
    c['honest_S_lower_rational']=str(Sl)
    c['honest_abort_bound_2_to_minus']=exponent.numerator//exponent.denominator
    return c

def short_seed_ledger():
    """Exact bounds for theoretical fixed-seed Trevisan alternative (not implementation)."""
    n=10**10; p=F(13,500); gamma=F(1,40)
    assert (1/p)**3 < 2**16  # log2(1/p)<16/3
    assert p*(F(16,3)+F(3,2)+2)<F(23,100) # ln 2>2/3
    assert n+1 < 2**34
    assert 2*n*(p-gamma)**2 == 20000
    L=23*n//100+128; assert L-(23*n//100+34)==94
    raw=2*n; out=3194628000; d=20_000_000
    k=certificate(n,gamma,F(167,200))['min_entropy_floor_bits']
    assert raw<2**35 and out<2**32
    assert out+4*(32+40)+6<k
    assert 2*(1+35+2*32+2*40)<512
    assert 66*512**2<d
    net=out-L-d; assert net==874627872
    return {'output_bits':out,'settings_seed_bits':L,'extractor_seed_cap_bits':d,
            'net_on_pass_bits':net,'setting_distribution_TV_upper':'2^-93',
            'abort_weighted_soundness_upper':'2^-37','implementation':'explicit theorem and exact resource ledger; no production Trevisan or billion-bit scheduler implementation'}

def quantum_diagnostics():
    import numpy as np
    Z=np.diag([1.,-1.]); X=np.array([[0.,1.],[1.,0.]])
    psi=np.array([1.,0.,0.,1.])/sqrt(2)
    C=np.kron(Z,(Z+X)/sqrt(2)+(Z-X)/sqrt(2))+np.kron(X,(Z+X)/sqrt(2)-(Z-X)/sqrt(2))
    S=float(psi@C@psi); assert abs(S-2*sqrt(2))<1e-12
    assert abs(max(np.linalg.eigvalsh(C))-2*sqrt(2))<1e-12
    # Construct exact-curve witnesses at 101 partial entanglement parameters.
    maxres=0.
    for theta in np.linspace(0,np.pi/4,101):
        t=np.sin(2*theta); p=np.array([np.cos(theta),0.,0.,np.sin(theta)])
        B0=(Z+t*X)/sqrt(1+t*t); B1=(Z-t*X)/sqrt(1+t*t)
        s=float(p@(np.kron(Z,B0+B1)+np.kron(X,B0-B1))@p)
        bias=float(p@np.kron(Z,np.eye(2))@p)
        maxres=max(maxres,abs(s*s/4+bias*bias-2))
    assert maxres<1e-12
    a,b,s0=map(float,affine()); grid=np.linspace(2,2*sqrt(2),10001)
    exact=-np.log2((1+np.sqrt(np.maximum(0,2-grid**2/4)))/2)
    mingap=float(min(exact-(b+a*(grid-s0)))); assert mingap>0
    eta=.99; v=.98; sh=2*sqrt(2)*eta*eta*v+2*(1-eta)**2
    h=lambda g:-g*log2(g)-(1-g)*log2(1-g)
    c=certificate(10**10,F(1,40),F(167,200))
    # Exhaustive finite design grid; exact certified output, approximate expected seed rate.
    candidates=[]
    for j in range(1,201):
        g=F(j,2000); t=certificate(10**10,g,F(167,200))
        expected=h(float(g))+2*float(g)
        candidates.append((t['output_bits']/t['n']-expected,str(g),t['output_bits'],expected))
    return {'ideal_CHSH':S,'max_witness_identity_residual':maxres,'min_grid_affine_gap':mingap,
            'honest_CHSH':sh,'honest_win':(sh+4)/8,'expected_setting_bits_per_round':h(.025)+.05,
            'expected_net_rate_public_seed':c['output_bits']/c['n']-h(.025)-.05,
            'finite_grid_best_diagnostic':max(candidates),
            'symmetric_detection_threshold_v1':2/(1+sqrt(2)),
            'gaussian_example_unclipped_bin_max':erf(.1/(2*sqrt(2)))}

if __name__=='__main__':
    out={'exact':exact_tests(),'floating_diagnostics':quantum_diagnostics(),'short_seed_theoretical':short_seed_ledger(),
         'scope':'Analytic model, no laboratory data; floating diagnostics not security proofs.'}
    p=pathlib.Path(__file__).with_name('verification.json')
    p.write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
