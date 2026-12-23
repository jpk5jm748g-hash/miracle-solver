from fractions import Fraction
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from pathlib import Path
import json

D=10**40
COEFDEC=30
C=10**COEFDEC

def gauss_interval(d):
    d=abs(d)
    if d>=14:
        return 0,1
    x=Fraction(d*d,2)
    powtwo=1
    while x>powtwo:
        powtwo*=2
    t=x/powtwo
    s=Fraction(1)
    term=Fraction(1)
    lo=hi=None
    for i in range(1,50):
        term*=(-t)/i
        s+=term
        if i==48: hi=s
        if i==49: lo=s
    assert 0<=lo<=hi<=1
    lo=lo**powtwo
    hi=hi**powtwo
    a=(lo.numerator*D)//lo.denominator
    b=(hi.numerator*D+hi.denominator-1)//hi.denominator
    assert 0<=a<=b<=D
    return a,b

CACHE={d:gauss_interval(d) for d in range(14)}

def verify(entry):
    gamma=int(entry['gamma']); K=int(entry['K']); E=int(entry['energy_int']); c=list(map(int,entry['c_int']))
    assert len(c)==K+1 and c[0]==C and gamma>=0
    phi0=c[0]+2*sum(c[1:]); Q=-c[1]-sum(j*j*max(c[j],0) for j in range(2,K+1))
    assert Q>0 and phi0>0, 'global positivity certificate failed'
    Lsum=abs(c[0])+2*sum(abs(x) for x in c[1:])
    Rnumer=0
    for n in range(-K-13,K+14):
       cj=c[abs(n)] if abs(n)<=K else 0
       a=(n*n*cj)*D-E*cj*(D//C)
       b=a
       for j in range(-K,K+1):
          cl=c[abs(j)]
          low,high=CACHE.get(abs(n-j),(0,1))
          if cl<0: low,high=high,low
          a+=gamma*cl*low
          b+=gamma*cl*high
       assert a<=b
       Rnumer+=max(abs(a),abs(b))
    # remainder for |n|>=K+14, exact upper bound on gaussian convolution tail
    geometric=Fraction(3,8)**98/(1-Fraction(3,8)**14)
    tail=Fraction(2*gamma*Lsum,C)*geometric
    R=Fraction(Rnumer,C*D)+tail
    err=R/Fraction(phi0,C)
    ecenter=Fraction(E,C)
    lo=ecenter-err; hi=ecenter+err
    def format_out(x,up,places=12):
      f=10**places
      y=x*f
      q= (-(-y.numerator//y.denominator)) if up else (y.numerator//y.denominator)
      return '%d.%0*d'%(q//f,places,q%f)
    return dict(gamma=gamma,K=K,energy_lower=format_out(lo,False,12),energy_upper=format_out(hi,True,12),per_dim_error_upper=format_out(err,True,16),phi_min=format(float(Fraction(phi0,C)),'.12g'),positive_Q=format(float(Fraction(Q,C)),'.12g'),residual_l1_bound=str(float(R)))

if __name__=='__main__':
 import sys
 infile=Path(sys.argv[1])
 data=json.loads(infile.read_text())
 for rec in data['records']:
  print(verify(rec))
