"""Exact rational finite-horizon certificates; rates in inverse microseconds.
No physical calibration or external quantum chemistry is claimed.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from pathlib import Path
import json, math, random, sys, platform
ROOT=Path(__file__).resolve().parents[1]

def exneg(x):
    # Alternating bounds on exp(-x/m), then take integer powers.
    m=max(1,math.ceil(x)); z=x/m; s=F(1); term=F(1)
    for n in range(1,82):
        term *= -z/n; s+=term
        if n==80: hi=s
        if n==81: lo=s
    return lo**m,hi**m

def transition(r):
    d,c,e,a,l=r; lam=max(d+c+e,a+l)
    if not lam: return lam,[[F(i==j) for j in range(4)] for i in range(4)]
    return lam,[[1-(d+c+e)/lam,e/lam,d/lam,c/lam], [a/lam,1-(a+l)/lam,F(0),l/lam],[F(0),F(0),F(1),F(0)],[F(0),F(0),F(0),F(1)]]

def exact_yield(r,t,initial=0,N=160):
    lam,P=transition(r);x=lam*t
    assert x < N+1
    w=F(1); v=[F(i==initial) for i in range(4)]; acc=v[2]
    for n in range(1,N+1):
        v=[sum(v[i]*P[i][j] for i in range(4)) for j in range(4)]
        w*=x/n; acc+=w*v[2]
    elo,ehi=exneg(x)
    # Remaining Poisson series bounded by geometric series.
    tail=w*x/(N+1)/(1-x/(N+2))
    return elo*acc,min(F(1),ehi*(acc+tail))

def dec(x, rounding=ROUND_CEILING):
    with localcontext() as ctx:
        ctx.prec=45; ctx.rounding=rounding
        return str(Decimal(x.numerator)/Decimal(x.denominator))

lo=(F(1,2),F(1,10),F(2,5),F(1,4),F(83,100))
hi=(F(1),F(1,20),F(1,5),F(1,2),F(14,100))
rows=[]
for t in map(F,['0.1','1','4','10']):
    L=exact_yield(lo,t);U=exact_yield(hi,t)
    rows.append(dict(time_us=str(t),lower=[dec(L[0],ROUND_FLOOR),dec(L[1],ROUND_CEILING)],upper=[dec(U[0],ROUND_FLOOR),dec(U[1],ROUND_CEILING)],max_width=dec(max(L[1]-L[0],U[1]-U[0]))))
# Independent floating-point matrix exponentials against exact enclosures to tolerance.
import numpy as np, scipy
from scipy.linalg import expm
maxdiff=0.
for t in map(F,['0.1','1','4','10']):
    for rates in [lo,hi]:
        lam,P=transition(rates);Q=float(lam)*(np.array(P,float)-np.eye(4))
        yy=expm(float(t)*Q)[0,2]; exact=exact_yield(rates,t)
        err=abs(yy-float((exact[0]+exact[1])/2)); maxdiff=max(maxdiff,err);assert err<3e-14
# Exact discrete comparison regression; the theorem is continuous, proved in text.
rng=random.Random(2911); dt=F(1,20)
def step(r,v):
    d,c,e,a,l=r; C,B,Y,L=v
    assert dt*max(d+c+e,a+l)<=1
    return [C+dt*(d*(Y-C)+c*(L-C)+e*(B-C)),B+dt*(a*(C-B)+l*(L-B)),Y,L]
vlow=[F(0),F(0),F(1),F(0)]; vhigh=vlow.copy(); verified=0
for n in range(100):
    nl=step(lo,vlow); nh=step(hi,vhigh)
    assert 0<=vlow[1]<=vlow[0]<=1 and 0<=vhigh[1]<=vhigh[0]<=1
    for _ in range(16):
        r=tuple(min(x,y)+abs(x-y)*F(rng.randrange(101),100) for x,y in zip(lo,hi))
        assert all(x<=y for x,y in zip(nl,step(r,vlow)))
        assert all(x<=y for x,y in zip(step(r,vhigh),nh));verified+=1
    vlow,vhigh=nl,nh
# Baseline optical recycling: all numbers central reported values, under V6 oxygen ledger.
photon=6.62607015e-34*299792458/(313e-9)*6.02214076e23/1000
result=dict(provenance='Constructed independent rate box, not calibrated to chemical data. Exact Fractions for certificates; displayed decimals rounded.',corner_rates_per_us=dict(lower=list(map(str,lo)),upper=list(map(str,hi))),finite_time=rows,scipy_expm_max_abs_difference=maxdiff,exact_discrete_comparisons=verified,baseline=dict(central_target_selectivity_ceiling=str(F(9,71)),reported_box_ceiling=str(F(16,75)),photon_kJ_per_mol=photon,central_absorbed_kJ_per_mol_target_min=photon/.09),environment=dict(python=sys.version,platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__))
print(json.dumps(result,indent=2)); (ROOT/'results/finite_horizon_v9.json').write_text(json.dumps(result,indent=2)+'\n')
