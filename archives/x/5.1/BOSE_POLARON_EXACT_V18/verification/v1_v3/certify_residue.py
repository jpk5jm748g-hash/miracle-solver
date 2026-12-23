"""Certified three-dimensional RF ground-line residue for the N=1 separable
Gaussian benchmark. Integer rational trial coefficients, exact Gaussian bounds.
No floating-point spectral diagonalization enters the proof.
"""
from certify_energy import C,D,CACHE
from fractions import Fraction
import json,sys

def cert(rec):
    gamma=int(rec['gamma']);K=int(rec['K']);c=list(map(int,rec['c_int']));e=int(rec['energy_int'])
    phimin=c[0]+2*sum(c[1:]);phimax=abs(c[0])+2*sum(abs(x) for x in c[1:])
    q=-c[1]-sum(j*j*max(c[j],0) for j in range(2,K+1))
    assert c[0]==C and phimin>0 and q>0
    Rnum=0
    for n in range(-K-13,K+14):
        cj=c[abs(n)] if abs(n)<=K else 0
        a=n*n*cj*D-e*cj*(D//C);b=a
        for j in range(-K,K+1):
            cj2=c[abs(j)];low,high=CACHE.get(abs(n-j),(0,1))
            if cj2<0:low,high=high,low
            a+=gamma*cj2*low;b+=gamma*cj2*high
        Rnum+=max(abs(a),abs(b))
    tail=Fraction(2*gamma*phimax,C)*Fraction(3,8)**98/(1-Fraction(3,8)**14)
    eps=(Fraction(Rnum,C*D)+tail)/Fraction(phimin,C)
    theta=80*eps*Fraction(phimax*phimax,phimin*phimin)
    assert 0<theta<1
    S=Fraction(c[0]**2+2*sum(x*x for x in c[1:]),C*C)
    Ztrial=1/S**3
    low=Ztrial*(1-theta)**6
    high=Ztrial/(1-theta)**6
    # Outward rounding to 10 decimal places using exact integer arithmetic.
    p=10**10
    lo=(low.numerator*p)//low.denominator
    hi=(high.numerator*p+high.denominator-1)//high.denominator
    return f'{lo//p}.{lo%p:010d}',f'{hi//p}.{hi%p:010d}'
if __name__=='__main__':
    inp=sys.argv[1] if len(sys.argv)>1 else 'trial_coefficients.json'
    data=json.load(open(inp))
    for r in data['records']:
        print('gamma',r['gamma'],'Z_3 certified',cert(r))
