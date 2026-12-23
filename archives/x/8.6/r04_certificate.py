"""Exact rational certificates for R04. No floating-point operations in tests.
The material fit is a nominal Drude model, not an uncertainty certificate for fabricated gold.
"""
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path
from slab_certificate import I,C
import json
HERE=Path(__file__).resolve().parent

def sqrtI(x, digits=45):
    assert x.a>=0
    scale=10**digits
    def floor_root(y):
        return isqrt((y.numerator*scale**2)//y.denominator)
    return I(Q(floor_root(x.a),scale),Q(floor_root(x.b)+1,scale))

def atan_bound(d,n=40):
    s=sum(((-1)**j*Q(1,(2*j+1)*d**(2*j+1)) for j in range(n)),Q(0))
    t=s+(-1)**n*Q(1,(2*n+1)*d**(2*n+1))
    return I(min(s,t),max(s,t))
def rndI(x):
    s=10**45
    return I(Q(x.a*s//1,s),Q(-((-x.b*s)//1),s))
pi=rndI(16*atan_bound(5)-4*atan_bound(239))
assert pi.b<Q(22,7)

def cexp(z,n=64):
    # Taylor remainder bounded by geometric majorant for all complex z in rectangle.
    z=C(rndI(z.r),rndI(z.i))
    B=max(abs(z.r.a),abs(z.r.b))+max(abs(z.i.a),abs(z.i.b))
    ratio=B/Q(n+2); assert ratio<1
    # round intermediate interval endpoints outward to avoid denominator blowup
    def rounded(x):
        s=10**45
        return I(Q(x.a*s//1,s),Q(-((-x.b*s)//1),s))
    def rnd(w):return C(rounded(w.r),rounded(w.i))
    term=C(1);v=C(1)
    for j in range(1,n+1):
        term=rnd(term*z*Q(1,j));v=rnd(v+term)
    tail=B**(n+1)/factorial(n+1)/(1-ratio)
    return v+C(rndI(I(-tail,tail)),rndI(I(-tail,tail)))

def material(tau,thickness):
    en=Q(4,5);wp=Q('8.45');hbar=Q('0.6582119569');nu=hbar/tau
    er=1-wp**2/(en**2+nu**2);ei=wp**2*nu/(en*(en**2+nu**2))
    modulus=sqrtI(I(er**2+ei**2));ki=sqrtI((modulus-er)/2);nr=I(ei)/(2*ki)
    m=C(rndI(nr),rndI(ki));r=(1-m)/(1+m)
    ph=C(-2*pi*ki*thickness,2*pi*nr*thickness);z=cexp(ph);z2=z*z
    den=1-r*r*z2;rr=r*(1-z2)/den;tt=(1-r*r)*z/den
    R,T=rr.abs2(),tt.abs2();A=1-R-T
    assert 0<R.a<R.b<1 and 0<T.a<T.b<1 and 0<A.a<A.b<1
    assert max(R.b-R.a,T.b-T.a,A.b-A.a)<Q(1,10**25)
    return dict(tau_fs=str(tau),d_over_lambda=str(thickness),epsilon_real=str(er),epsilon_imag=str(ei),R=R.strings(),T=T.strings(),A=A.strings(),halfspace_R=r.abs2().strings())

def exp_gt(x,target,n):
    return sum((Q(x)**j/factorial(j) for j in range(n+1)),Q(0))>target

def cycle():
    gamma=Q(1,1000);gd=Q(1,10**6);k=Q(2);kp=Q(1999,1000);g=Q(1);gs=Q(100);T=Q(32);Ts=Q(100)
    # ||A+mu I|| <= g+|k-gamma|/4 < 1.5; v>0.8 -> norm prefactor < 3 < 4.
    assert g+abs(k-gamma)/4<Q(3,2) and g*g-(k-gamma)**2/16>Q(4,5)**2
    assert (k+gamma)*T/2>32 and exp_gt(32,16*10**10,64)
    assert exp_gt(100,10**40,160)
    einf=kp/(k+gamma)*4*g*g/(4*g*g+k*gamma)
    swloss=gamma*Q(22,7)/(gs-abs(gamma-gd)/4)
    x=gd*Ts+swloss
    # reverse write/read b-matched pulses; residual cavity amplitude <= exp(-100).
    lb=(einf-Q(1,10**10))**2*(1-x)-Q(2,10**40)
    assert lb>Q('0.99687')
    return dict(eta_infinite_exact=str(einf),eta_infinite=I(einf).strings(),loss_exponent_upper=str(x),cycle_lower_exact=str(lb),cycle_lower=I(lb).strings(),strict_threshold='0.99687')

if __name__=='__main__':
    result=dict(film=[material(Q(14),d) for d in (Q(1,40),Q(1,20),Q(1,10))],cycle=cycle())
    (HERE/'r04_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
