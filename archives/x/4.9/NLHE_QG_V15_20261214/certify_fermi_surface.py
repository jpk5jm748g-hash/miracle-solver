"""Strict exact-rational 2D coarea certificate for zero-T D_yz.
Original 3D certified enclosure is in certify.py. The coarea reduction
is derived in paper.tex, and this independent script uses only
fractions, math.isqrt and polynomial interval enclosures.
No floating point enters any bound or comparison.
"""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import sys,time

def cos_bounds(x):
    x=Q(x)
    a=1-x*x/Q(2)+x**4/Q(24)
    return a-x**6/Q(720), a

def sqrt_bounds(q, digits=18):
    assert q>=0, q
    sc=10**digits
    z=isqrt((q.numerator*sc*sc)//q.denominator)
    return Q(z,sc), Q(z+1,sc)

def atan_bounds_recip(n,terms=25):
    x=Q(1,n)
    s=sum(((-1)**j)*x**(2*j+1)/Q(2*j+1) for j in range(terms))
    nextterm=x**(2*terms+1)/Q(2*terms+1)
    if terms%2==0:
        return s,s+nextterm
    return s-nextterm,s

def pi_bounds():
    a,b=atan_bounds_recip(5)
    c,d=atan_bounds_recip(239)
    return 16*a-4*d,16*b-4*c

def run(N=64,digits=18, scale=10**23):
    coords=[Q(j,10*N) for j in range(N+1)]
    cs=[cos_bounds(x) for x in coords]
    rtlo,rthi=sqrt_bounds(Q(2),digits+6)
    mu_lo,mu_hi=rtlo+Q(1,500),rthi+Q(1,500)
    m2lo,m2hi=mu_lo**2,mu_hi**2
    pi_lo,pi_hi=pi_bounds()
    assert pi_lo>Q(3) and pi_hi<Q(4)
    assert mu_lo>0
    h2=Q(1,100*N*N)
    lower_units=upper_units=0
    full=cut=excluded=0
    # x -> A(u), monotone on the positive octant
    for i in range(N):
        alo=5-4*cs[i][1]
        ahi=5-4*cs[i+1][0]
        amp_lo=2*cs[i+1][0]-1
        amp_hi=2*cs[i][1]-1
        for j in range(N):
            # b(w)=2-cos(w), increasing
            blo=2-cs[j][1]
            bhi=2-cs[j+1][0]
            if alo+blo*blo>m2hi:
                excluded+=1
                continue
            inside=(ahi+bhi*bhi<m2lo)
            if inside:full+=1
            else:cut+=1
            s_hi=sqrt_bounds(m2hi-alo,digits)[1]
            cmin=3-cs[j][1]-s_hi
            assert cmin>0 and cmin<1, (i,j,'cmin',cmin)
            sinhi=sqrt_bounds(1-cmin*cmin,digits)[1]
            upper_cell=amp_hi*sinhi*h2
            unit=upper_cell*scale
            upper_units+=(unit.numerator+unit.denominator-1)//unit.denominator
            if inside:
                s_lo=sqrt_bounds(m2lo-ahi,digits)[0]
                cmax=3-cs[j+1][0]-s_lo
                assert cmax>=0 and cmax<=1, (i,j,'cmax',cmax)
                sinlo=sqrt_bounds(1-cmax*cmax,digits)[0]
                lower_cell=amp_lo*sinlo*h2
                unit=lower_cell*scale
                lower_units+=unit.numerator//unit.denominator
    # D= [1/(2*pi^3*mu^3)] integral positive u,w amp(u)*sin(v*) du dw
    lower=Q(lower_units,scale)/(2*pi_hi**3*mu_hi**3)
    upper=Q(upper_units,scale)/(2*pi_lo**3*mu_lo**3)
    assert lower>0 and upper>lower
    print('N',N,'counts',full,cut,excluded,'bounds',float(lower),float(upper),'width_pct',float((upper-lower)/lower*100))
    if N>=128:
        name=Path(__file__).parent/f'coarea_certificate_N{N}.txt'
        name.write_text('Rational 2D Fermi-surface integral inclusion; all decisions exact\n'
                        f'N={N}; full={full}; boundary={cut}; excluded={excluded}\n'
                        f'lower={lower.numerator}/{lower.denominator}\n'
                        f'upper={upper.numerator}/{upper.denominator}\n'
                        f'display_lower={float(lower):.15e}\n'
                        f'display_upper={float(upper):.15e}\n'
                        f'π_lo={pi_lo.numerator}/{pi_lo.denominator}\n'
                        f'π_hi={pi_hi.numerator}/{pi_hi.denominator}\n')
    return lower,upper

if __name__=='__main__':
    for v in sys.argv[1:] or ['64']:
        t=time.time();run(int(v));print('seconds',round(time.time()-t,2))
