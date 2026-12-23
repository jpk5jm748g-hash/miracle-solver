"""Exact torus spectral moments and binomial square-root enclosure."""
from r006_ifc import ART,parse,ROOT
from fractions import Fraction as F
from math import lcm,isqrt
import numpy as np,json

def moments(co,M,degree):
    y={r:-c/M for r,c in co.items()}
    y[(0,0,0)]=y[(0,0,0)]+np.eye(6,dtype=int)
    den=lcm(*(F(x).denominator for c in y.values() for x in c.flat))
    y={r:np.array([int(x*den) for x in c.flat],dtype=object).reshape(6,6) for r,c in y.items()}
    a=np.eye(6,dtype=object).reshape(1,1,1,6,6)
    m=[F(6)]
    for p in range(1,(degree+1)//2+1):
        n=2*p+1; b=np.zeros((n,n,n,6,6),dtype=object)
        for r,c in y.items():
            if not np.any(c):continue
            i,j,k=(v+1 for v in r)
            b[i:i+n-2,j:j+n-2,k:k+n-2]+=a@c
        m.append(F(sum((a*b[1:-1,1:-1,1:-1]).flat),den**(2*p-1)))
        m.append(F(sum((b*b).flat),den**(2*p)))
        a=b
        print('power',p,'moments',float(m[-2]),float(m[-1]),flush=True)
    assert all(0<=b<=a for a,b in zip(m,m[1:]))
    return m[:degree+1]

def sqrt_interval(q,ndigits=24):
    q=F(q); scale=10**ndigits; n=isqrt(q.numerator*scale**2//q.denominator)
    lo,hi=F(n,scale),F(n+1,scale);assert lo*lo<=q<hi*hi
    return lo,hi

def bounds(m,M,n):
    a=F(1,2); tail=F(1); partial=m[0]
    for k in range(1,n+1):
        tail-=a;partial-=a*m[k]
        a*=F(2*k-1,2*k+2)
    lo=partial-tail*m[n+1];hi=partial
    factor=F('13.605693122994')/2
    fl,fh=sqrt_interval(M/F('10947.356803978071'))
    return lo*fl*factor,hi*fh*factor

if __name__=='__main__':
    rows=[]
    for aid,digest in ART:
        co,_=parse(aid,digest)
        M=max(sum(abs(c[i,j]) for c in co.values() for j in range(6)) for i in range(6))
        mm=moments(co,M,15)
        bs=[]
        for n in [2,4,8,14]:
            lo,hi=bounds(mm,M,n)
            unit=10**9
            ll=F(lo.numerator*unit//lo.denominator,unit);hh=F(-((-hi.numerator*unit)//hi.denominator),unit)
            assert ll<=lo<=hi<=hh
            bs.append(dict(degree=n,lower_eV=str(ll),upper_eV=str(hh),width_eV=float(hh-ll)))
        rows.append(dict(artifact=aid,upper_force=str(M),moments=[str(x) for x in mm],bounds=bs));print(aid,bs,flush=True)
    (ROOT/'r007_moments.json').write_text(json.dumps(rows,indent=2)+'\n')
