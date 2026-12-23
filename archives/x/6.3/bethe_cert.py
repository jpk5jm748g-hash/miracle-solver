#!/usr/bin/env python3
"""Independent hydrogen 1S/2S spectral Bethe logarithms, with interval Taylor quadrature.
mpmath.iv outward interval implementation; no tabulated Bethe log enters calculation.
"""
import mpmath as mp, json, sys, math
from pathlib import Path
iv=mp.iv; iv.dps=45; mp.mp.dps=50
D=8
V=iv.mpf
class J:
    def __init__(self,x): self.a=x if isinstance(x,list) else [V(x)]+[V(0)]*D
    @classmethod
    def var(cls,x): return cls([x,V(1)]+[V(0)]*(D-1))
    def __add__(s,t):
        t=t if isinstance(t,J) else J(t);return J([a+b for a,b in zip(s.a,t.a)])
    __radd__=__add__
    def __neg__(s):return J([-a for a in s.a])
    def __sub__(s,t):return s+-t if isinstance(t,J) else s+(-V(t))
    def __rsub__(s,t):return -s+t
    def __mul__(s,t):
        t=t if isinstance(t,J) else J(t);return J([sum((s.a[k]*t.a[n-k] for k in range(n+1)),V(0)) for n in range(D+1)])
    __rmul__=__mul__
    def recip(s):
        a=[1/s.a[0]]
        for n in range(1,D+1):a.append(-sum((s.a[k]*a[n-k] for k in range(1,n+1)),V(0))/s.a[0])
        return J(a)
    def __truediv__(s,t):return s*(t.recip() if isinstance(t,J) else 1/V(t))
    def __rtruediv__(s,t):return s.recip()*t
    def __pow__(s,n):
        if n<0:return s.recip()**(-n)
        z=J(1)
        while n:
            if n%2:z=z*s
            n//=2
            if n:s=s*s
        return z
    def exp(s):
        a=[iv.exp(s.a[0])]
        for n in range(1,D+1):a.append(sum((k*s.a[k]*a[n-k] for k in range(1,n+1)),V(0))/n)
        return J(a)
    def diff(s):return J([k*s.a[k] for k in range(1,D+1)]+[V(0)])
    def integ(s,c):return J([c]+[s.a[k-1]/k for k in range(1,D+1)])
    def log(s):return (s.diff()*s.recip()).integ(iv.ln(s.a[0]))
    def atan(s):return (s.diff()/(1+s*s)).integ(iv.atan2(s.a[0],V(1)))

def func(x,q,high,p=False):
    b=V(1)/(q*q); y=x*x
    if high:
        # reciprocal momentum: atan(q/t)=pi/2-atan(t/q)
        weight=16*x*(1+y if q==2 else 1)/(1+y*b)**(3 if q==2 else 2) if q==2 else 16*x/(1+y)**2
        weight=weight*(-4*x*(J(iv.pi/2)-(x/q).atan())).exp()/(1-(-J(2*iv.pi)*x).exp())
        if p: weight=weight*(y/(36*(1+y))+2*y/(9*(1+y*b)))
        return weight*((1+y*b).log()-2*x.log())
    weight=16*x*(1+y)/(y+b)**3 if q==2 else 16*x/(1+y)**2
    weight=weight*(-4*(q*x).atan()/x).exp()/(1-(-J(2*iv.pi)/x).exp())
    if p:weight=weight*(1/(36*(1+y))+2/(9*(y+b)))
    return weight*(y+b).log()

def integrate(q,high,levels,sub,p=False):
    total=V(0)
    for j in range(1,levels+1):
        a=V(1)/2**j; step=a/sub; h=step/2
        for i in range(sub):
            lo=a+i*step; hi=lo+step; c=lo+h
            f=func(J.var(c),q,high,p).a
            # Taylor through order 7, odd terms integrate to zero; 8th coefficient range over cell.
            z=func(J.var(V([lo.a,hi.b])),q,high,p).a[D]
            total+=sum((2*f[k]*h**(k+1)/(k+1) for k in range(0,D,2)),V(0))+2*z*h**(D+1)/(D+1)
    return total

def endpoints(x):
    # Outward decimal rounding at 40 places, via exact binary endpoint ratios.
    from fractions import Fraction as F
    def exact(t):
        sign,man,exp,bc=t
        return F((-1 if sign else 1)*man)*F(2)**exp
    D=10**40; a=exact(x._mpi_[0])*D; b=exact(x._mpi_[1])*D
    def fmt(i):
        sign="-" if i<0 else ""; i=abs(i); return f"{sign}{i//D}.{i%D:040d}"
    return [fmt(a.numerator//a.denominator),fmt(-((-b.numerator)//b.denominator))]

def solve(q,N=512,sub=16,p=False):
    assert not p or q==2
    b=V(1)/(q*q); disc=-V(256)/2187*iv.ln(V(3)/4) if p else V(0)
    for n in range(q+1,N+1):
        x=V(1)/n; y=x*x
        w=16*x**3*((1-y)/(b-y)**3 if q==2 else 1/(1-y)**2)*iv.exp(2*n*iv.ln((n-q)*V(1)/(n+q)))
        if p:w*=1/(36*(1-y))+2/(9*(b-y))
        disc+=w*iv.ln(b-y)
    # bound all omitted terms using a common coefficient multiplying n^-3
    ymax=V(1)/(N+1)**2; y=V([0,ymax.b]); z=q*q*y
    logexp=V([-4*q*(1+z.b/(3*(1-z.b))),-4*q]); ratio=(1-y)/(b-y)**3 if q==2 else 1/(1-y)**2
    coeff=16*ratio*iv.exp(logexp)*iv.ln(b-y)
    if p:coeff*=1/(36*(1-y))+2/(9*(b-y))
    n=N+1; sm=V([ (V(1)/(2*n*n)+V(1)/(2*n**3)).a, (V(1)/(2*(V(N)+V('0.5'))**2)).b ])
    disc+=coeff*sm
    low=integrate(q,False,12,sub*2,p); high=integrate(q,True,45,sub,p)
    d=V(1)/2**12; e=V(1)/2**45
    # low: 1/(1-exp(-2pi/k)) < 2; exp factor <=1; |ln(b+k²)| <= 2 for q=2, <=k² for q=1.
    # integrate low tail with sharp ratio bound, and log interval (same as discrete coefficient); w ~ k
    y=V([0,(d*d).b]); ratio=(1+y)/(b+y)**3 if q==2 else 1/(1+y)**2
    # denominator range [1-exp(-2pi/d),1]; enlarge to enclosure explicitly
    fac=16*ratio*iv.exp(V([-4*q,(-4*q+V(4*q**3)/3*d*d).b]))/V([(1-iv.exp(-2*iv.pi/d)).a,1])
    if p:fac*=1/(36*(1+y))+2/(9*(y+b))
    low+=fac*iv.ln(b+y)*d*d/2
    # high tail: weight <= (8/pi)(1+2pi e)(1+e²) and log<=b*t²-2ln t, >=0
    tail=8/iv.pi*(1+2*iv.pi*e)*(1+e*e)*(b*e**3/3+2*e*(1-iv.ln(e)))
    high+=V([0,tail.b]); val=disc+low+high
    if p: # previously bounded high tail by multiplier <= 1, valid on k>=1
        pass
    return {'n':q,'l':int(p),'discrete_interval':endpoints(disc),'low_continuum_interval':endpoints(low),'high_continuum_interval':endpoints(high),'bethe_log_interval':endpoints(val),'width':mp.nstr(mp.mpf(val.delta._mpi_[1]),18),'N':N,'subdivisions_per_dyadic_shell':sub,'Taylor_order':D,'interval_backend':'mpmath.iv '+mp.__version__}
if __name__=='__main__':
    out=[]
    for q,p in ((1,False),(2,False),(2,True)):
        r=solve(q,sub=int(sys.argv[1]) if len(sys.argv)>1 else 16,p=p);out.append(r);print(json.dumps(r),flush=True);Path('bethe_results.json').write_text(json.dumps(out,indent=2)+'\n')
