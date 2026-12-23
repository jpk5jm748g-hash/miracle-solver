"""Exact rational, conservative interval certificate for zero-T BCD D_yz.
No floating point participates in the proof bounds. Grid in octant [0,1/10]^3.
For a numeric print only, floats are used to display exact rational results.
"""
from fractions import Fraction as F
from math import isqrt
import sys, time

def cc(t):
    u=1-t*t/2+t**4/24
    return u-t**6/720,u

def sqbounds(q, scale=10**6):
    low=isqrt(q.numerator*scale*scale//q.denominator)
    return F(low,scale),F(low+1,scale)

def run(N=24):
    coords=[F(j,10*N) for j in range(N+1)]
    cs=[cc(t) for t in coords]
    # 1.41421356 < sqrt(2) < 1.41421357; both by squaring
    rootlo=F(141421356,10**8)
    roothi=F(141421357,10**8)
    assert rootlo**2<2<roothi**2
    mu2lo=2+F(1,250000)+rootlo/F(250)
    mu2hi=2+F(1,250000)+roothi/F(250)
    assert (6-4*cc(F(1,10))[1])>mu2hi
    assert 1+(2-cc(F(1,10))[1])**2>mu2hi
    scale=10**20
    lower_units=0; upper_units=0
    inner=outer=border=0
    h3=F(1,1000*N**3)
    for i in range(N):
        a_lo=5-4*cs[i][1]
        a_hi=5-4*cs[i+1][0]
        mlo=2*cs[i+1][0]-1
        mhi=2*cs[i][1]-1
        for j in range(N):
            b_lo=cs[j+1][0]
            b_hi=cs[j][1]
            v2hi=coords[j+1]**2
            for k in range(N):
                dzlo=3-cs[j][1]-cs[k][1]
                dzhi=3-cs[j+1][0]-cs[k+1][0]
                elo2=a_lo+dzlo**2
                if elo2>mu2hi: outer+=1;continue
                ehi2=a_hi+dzhi**2
                inside=(ehi2<mu2lo)
                if inside: inner+=1
                else: border+=1
                sl,_=sqbounds(elo2)
                ahi=mhi*b_hi/(2*elo2*sl)
                term=ahi*h3*scale
                upper_units+=(term.numerator+term.denominator-1)//term.denominator
                if inside:
                    _,sh=sqbounds(ehi2)
                    blo=b_lo-3*dzhi*v2hi/elo2
                    assert blo>0 and mlo>0
                    alo=mlo*blo/(2*ehi2*sh)
                    term=alo*h3*scale
                    lower_units+=term.numerator//term.denominator
    # 8 octants / (2pi)^3 = 1/pi^3;
    # Archimedes: 223/71 < pi < 22/7
    Dlo=F(lower_units,scale)/(F(22,7)**3)
    Dhi=F(upper_units,scale)/(F(223,71)**3)
    assert Dlo>0 and Dhi>Dlo
    print(f'N={N} inner={inner} border={border} outer={outer} exact_rational_D_enclosure=[{float(Dlo):.12g},{float(Dhi):.12g}]')
    print('ratio bound=',float(Dhi/Dlo))
    if N in (24,128):
        with open(f'rational_certificate_N{N}.txt','w') as out:
            out.write(f'N={N}; cell side=1/{10*N}; inner={inner}; boundary={border}; outer={outer}\n')
            out.write(f'lower_N= {Dlo.numerator}/{Dlo.denominator}\n')
            out.write(f'upper_N= {Dhi.numerator}/{Dhi.denominator}\n')
            out.write(f'numerical display= [{float(Dlo)}, {float(Dhi)}]\n')
            out.write('All arithmetic underlying endpoints uses Python fractions and integer isqrt.\n')
    return float(Dlo),float(Dhi)
if __name__=='__main__':
    for s in sys.argv[1:] or ['24']:
        t=time.monotonic();run(int(s));print('time',round(time.monotonic()-t,2))
