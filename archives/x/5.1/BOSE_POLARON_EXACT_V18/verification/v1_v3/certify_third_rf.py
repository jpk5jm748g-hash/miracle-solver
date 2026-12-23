"""Exact-rational outer enclosures of third centered RF spectral moments.
Scope: N=1, 3D separable Gaussian ridge benchmark of the V1 manuscript.
This computation is not a thermodynamic-limit/QMC certificate.
Only Python stdlib Fraction is required for the formal certificate.
"""
from fractions import Fraction as Q
import json, sys
from certify_energy import CACHE, D

q=Q(3,8)
J=13

def bounds():
    alo=ahi=Q(0)
    for j in range(1,J+1):
        lj,hj=CACHE[j]
        for k in range(1,J+1):
            lk,hk=CACHE[k]
            lp,hp=CACHE.get(j+k,(0,1))
            alo += Q(lj*lk*lp,D**3)
            ahi += Q(hj*hk*hp,D**3)
    # Terms j>J or k>J: exp(-(j^2+jk+k^2)) <= exp(-j^2)exp(-k^2)
    ahi += 2*(q**((J+1)**2))/(1-q**(J+1))*(q/(1-q))
    blo=bhi=Q(0)
    for n in range(1,J+1):
        ln,hn=CACHE[n]
        blo += n*n*Q(ln*ln,D**2)
        bhi += n*n*Q(hn*hn,D**2)
    # For n>=14, n^2<=2^n and exp(-n^2) <= q^(14*n).
    tailratio=2*q**(J+1)
    assert tailratio<1
    bhi += tailratio**(J+1)/(1-tailratio)
    return alo,ahi,blo,bhi

def outward(v,upper=False,digits=12):
    scale=10**digits
    x=v*scale
    n=(-(-x.numerator//x.denominator)) if upper else x.numerator//x.denominator
    return f'{n//scale}.{n%scale:0{digits}d}'

def certify(gam):
    alo,ahi,blo,bhi=bounds()
    low=18*gam**3*alo+6*gam**2*blo
    high=18*gam**3*ahi+6*gam**2*bhi
    assert low<=high
    return {'gamma':gam,'kappa3_lower':outward(low),'kappa3_upper':outward(high,True),
            'formula':'18*g^3*sum_{j,k>=1} exp[-(j^2+j*k+k^2)] + 6*g^2*sum_{n>=1} n^2 exp[-n^2]',
            'finite_sum_cutoff':J}

if __name__=='__main__':
    data=[certify(gam) for gam in (1,2,4)]
    print(json.dumps(data,indent=2))
    if len(sys.argv)>1:
        with open(sys.argv[1],'w') as f: json.dump({'results':data,'note':'Exact Fraction bounds; 12-decimal outward rounding; standard library'},f,indent=2)
