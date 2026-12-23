"""V13: integer interval lattice RPA quadrature, exact rational Knudsen bounds,
and floating-point spectral benchmark. No external solver."""
from fractions import Fraction as Q
from math import isqrt, factorial, pi, log, ceil
from pathlib import Path
import json
S=10**24
class I:
    __slots__=('l','u')
    def __init__(self,x=0,u=None):
        if u is not None: self.l,self.u=x,u; return
        if isinstance(x,I): self.l,self.u=x.l,x.u; return
        x=Q(x)*S; self.l=x.numerator//x.denominator; self.u=-((-x.numerator)//x.denominator)
    def __add__(a,b):
        b=I(b); return I(a.l+b.l,a.u+b.u)
    __radd__=__add__
    def __neg__(a): return I(-a.u,-a.l)
    def __sub__(a,b): return a+-I(b)
    def __rsub__(a,b): return I(b)+-a
    def __mul__(a,b):
        b=I(b); z=[a.l*b.l,a.l*b.u,a.u*b.l,a.u*b.u]; return I(min(z)//S,-((-max(z))//S))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=I(b); assert not b.l<=0<=b.u
        z=[(x*S,y) for x in (a.l,a.u) for y in (b.l,b.u)]
        return I(min(x//y for x,y in z),max(-((-x)//y) for x,y in z))
    def __rtruediv__(a,b): return I(b)/a
    def sq(a):
        lo=0 if a.l<=0<=a.u else min(a.l*a.l,a.u*a.u)
        hi=max(a.l*a.l,a.u*a.u); return I(lo//S,-((-hi)//S))
    def sqrt(a):
        assert a.l>=0; lo=isqrt(a.l*S); hi=isqrt(a.u*S); return I(lo,hi+(hi*hi<a.u*S))
    def endpoints(a):
        def dec(x): return ('-' if x<0 else '')+str(abs(x)//S)+'.'+str(abs(x)%S).zfill(24)
        return [dec(a.l),dec(a.u)]

def bracket(q, terms):
    p=sum(((-1)**k*q**(2*k+1)/Q(2*k+1) for k in range(terms)),Q(0)); r=(-1)**terms*q**(2*terms+1)/Q(2*terms+1)
    return I(I(min(p,p+r)).l,I(max(p,p+r)).u)
PI=16*bracket(Q(1,5),40)-4*bracket(Q(1,239),14)
assert PI.u < I(Q(22,7)).l

def symerr(q):
    b=I(q); return I(-b.u,b.u)

def trig(x):
    s=x; c=I(1); st=x; ct=I(1); xx=x.sq()
    for k in range(1,31):
        st=-st*xx/((2*k)*(2*k+1)); s+=st
        ct=-ct*xx/((2*k-1)*(2*k)); c+=ct
    return c+symerr(Q(22,7)**61/factorial(61)),s+symerr(Q(22,7)**62/factorial(62))

def expi(x):
    assert x.l>=-4*S and x.u<=4*S
    a=I(1); v=I(1)
    for k in range(1,41): a=a*x/k; v+=a
    return v+symerr(Q(4**41,factorial(41))/(1-Q(4,42)))

def rpa(n):
    assert n%4==0 and n%3!=0
    cs=[trig(PI*Q(2*j+1-n,n)) for j in range(n)]
    states={}
    for i in range(n):
        for j in range(n):
            x=1+cs[i][0]+cs[j][0]; y=cs[i][1]+cs[j][1]
            e=(x.sq()+y.sq()).sqrt(); assert e.l>0
            fp=1/(1+expi(e)); states[i,j]=(x,y,e,fp)
    # E=1/2, Gamma=2; z^2=-15/4+2i.
    zr=I(Q(-15,4)); zi=I(2); re=I(0); im=I(0)
    for i in range(n):
        for j in range(n):
            x,y,e,f=states[i,j]; X,Y,E,F=states[(i+n//4)%n,j]
            dot=(x*X+y*Y)/(e*E)
            for b in (-1,1):
                for B in (-1,1):
                    d=B*E-b*e; occ=(f if b==1 else 1-f)-(F if B==1 else 1-F)
                    a=(1+b*B*dot)/2*occ*d
                    ar=zr-d.sq(); denom=ar.sq()+zi.sq()
                    re+=a*ar/denom; im-=a*zi/denom
    re=re*Q(2,n*n); im=im*Q(2,n*n)
    # Lipschitz midpoint bound 2g*(beta*t/(sqrt(2)*Gamma)+2t/Gamma**2)*pi/n
    err=I(Q(7,2*n))*PI
    V=I(Q(1,2)); a=1-V*re; b=-V*im; den=a.sq()+b.sq()
    wr=V*a/den; wi=-V*b/den; werr=err*Q(1,4)
    re_full=re+I(-err.u,err.u); im_full=im+I(-err.u,err.u)
    wr_full=wr+I(-werr.u,werr.u); wi_full=wi+I(-werr.u,werr.u)
    return dict(n=n,pi=PI.endpoints(),grid_polarization_real=re.endpoints(),grid_polarization_imag=im.endpoints(),grid_screened_real=wr.endpoints(),grid_screened_imag=wi.endpoints(),polarization_quadrature_error_upper=err.endpoints()[1],screening_error_upper=werr.endpoints()[1],full_polarization_real=re_full.endpoints(),full_polarization_imag=im_full.endpoints(),full_screened_real=wr_full.endpoints(),full_screened_imag=wi_full.endpoints())

def boundary():
    a=Q(1); b=Q(3); B=Q(9,8); c0=Q(1,2)
    P=2*abs(B)/a**3; Q2=6*abs(B)/a**4; M=24*abs(B)/a**5; M4=120*abs(B)/a**6
    data=[]
    for eps in [Q(1,100),Q(1,1000),Q(1,10000)]:
        delta=2*eps*P/c0+eps**2*Q2+2*eps**3*M/c0
        barrier=b*b-a*a+4*eps*b/c0+2*eps*b
        error=delta+eps**2*M4/2*barrier+eps*P+eps**2*Q2+eps**3*M
        flux=eps*error*b**3/(2*(b-a))
        data.append(dict(Kn=float(eps),angular_distribution_bound=float(error),scaled_torque_flux_error=float(flux),hydro_torque_flux=float(eps*B/2),exact_error_fraction=str(error)))
    return data

def spectral():
    import numpy as np
    out=[]
    for lam in (0.2,0.1,0.05,0.025):
        e=lam**2; N=ceil(2/lam**3); edges=np.linspace(-1.,1.,N+1); x=(edges[1:]+edges[:-1])/2
        def G(t): return t+t*t/4-2*t**3/3-t**4/4+t**5/5+t**6/12
        weights=G(edges[1:])-G(edges[:-1]); K=float(np.sum(weights*e/(e*e+x*x))); J=float(np.sum(weights*x/(e*e+x*x)))
        mesh=3/(N*e); even=6.5*e*log(1+1/e**2)+2*e; odd=pi*6.5*e
        assert abs(K-pi)<=mesh+even and abs(J-8/15)<=mesh+odd
        out.append(dict(lam=lam,N=N,even=K,odd=J,even_error_bound=mesh+even,odd_error_bound=mesh+odd))
    return out

if __name__=='__main__':
    result=dict(lattice_rpa=rpa(128),boundary=boundary(),spectral=spectral())
    Path(__file__).with_name('premeasurement_v13.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
