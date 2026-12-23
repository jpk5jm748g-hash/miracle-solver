"""Exact rational enclosures for zero-/first-/second-frequency moments of the
N=1 3D separable Gaussian RF injection spectrum. Uses exp intervals with exact
fraction arithmetic; no floating point is needed for certificates.
"""
from certify_energy import CACHE,D
from fractions import Fraction

def moment(gamma):
    low=2*sum((Fraction(CACHE[n][0],D)**2 for n in range(1,14)),Fraction(0))
    up=2*sum((Fraction(CACHE[n][1],D)**2 for n in range(1,14)),Fraction(0))
    up+=2*(Fraction(3,8)**196)/(1-Fraction(3,8)**29)
    return 3*gamma,3*gamma**2*low,3*gamma**2*up

if __name__=='__main__':
    for g in [1,2,4]:
        mu,lo,hi=moment(g)
        print('gamma',g,'mu1 exact',mu,'variance certified [',f'{float(lo):.12f}',',',f'{float(hi):.12f}',']')
