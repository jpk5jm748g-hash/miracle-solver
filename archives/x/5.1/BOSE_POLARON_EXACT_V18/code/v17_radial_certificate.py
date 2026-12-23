"""Outward integer interval Taylor propagation of the zero-energy radial Gaussian ODE.
Uses analytic Cauchy bounds (disk radius 1/10), not a floating point ODE solver.
For attractive sign, certify first resonance with tail slope and Sturm positivity.
For repulsive sign, certify scattering length by integrating the derivative tail.
"""
from fractions import Fraction as F
from pathlib import Path
import json, sys
sys.set_int_max_str_digits(0)
Q=10**45
class I:
    __slots__=('l','h')
    def __init__(self,l,h=None): self.l=l;self.h=l if h is None else h;assert self.l<=self.h
    def __add__(a,b): return I(a.l+b.l,a.h+b.h)
    def __neg__(a): return I(-a.h,-a.l)
    def __sub__(a,b): return a+-b
    def __mul__(a,b):
        p=[a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h];return I(min(p)//Q,-((-max(p))//Q))
    def __truediv__(a,b):
        assert b.l>0
        p=[F(x*Q,y) for x in (a.l,a.h) for y in (b.l,b.h)]
        l,h=min(p),max(p);return I(l.numerator//l.denominator,-((-h.numerator)//h.denominator))
    def ab(a): return max(abs(a.l),abs(a.h))
    def hull(a): return [str(F(a.l,Q)),str(F(a.h,Q))]
    def floats(a): return [a.l/Q,a.h/Q]
def C(v):
    f=F(v)*Q;return I(f.numerator//f.denominator,-((-f.numerator)//f.denominator))
zero=C(0); one=C(1)
# rigorously e^(-x), x>=0, with x/128<=1; alternating series then 7 squarings.
def expneg(x):
    x=F(x,128);assert 0<=x<=1
    t=s=F(1)
    for j in range(1,34): t=-t*x/j;s+=t
    b=s-t*x/34
    a=I(C(s).l,C(b).h)
    for _ in range(7): a=a*a
    return a
h=F(1,100); n=1000; order=18; R=n*h; H=C(h); H2=H*H
# w at left endpoints using multiplicative recurrence; exact interval ratios.
# Step w_{i+1}=w_i exp(-(2i+1) h^2/2), avoid repeated rational powers.
rat=expneg(h*h/2);dec=expneg(h*h);w=one;weights=[]
for i in range(n):
    weights.append(w);w=w*rat;rat=rat*dec
wR=w
# y'' = sign*lambda*w*y. coefficients in z=(r-r0)/h.
# Use Taylor to order 'order' for both components. For |r-r0|<=0.1,
# |w|<=exp(.005)<2; for lambda<=4, ||(y,y')||_1 <= exp(.8) B <3B.
# Cauchy tail at h: <=3B*10^(-order-1)/(1-.1) for y,y'.
def integrate(lam,sign):
    lam=F(lam);assert 0<lam<=4
    b=C(sign*lam);u=zero;v=one; min_u=Q; min_step_u=Q
    for i,w0 in enumerate(weights):
        a=C(-i*h*h);cs=[w0,a*w0]
        for k in range(1,order): cs.append((a*cs[-1]-H2*cs[-2])/C(k+1))
        ys=[u,H*v]
        for k in range(order):
            sm=zero
            for j in range(k+1):sm=sm+cs[j]*ys[k-j]
            ys.append(b*H2*sm/C((k+1)*(k+2)))
        # propagate derivative by differentiating degree order+1 (degree order in z)
        vs=[ys[k+1]*C(k+1)/H for k in range(order+1)]
        rem=F(10,3)*F(u.ab()+v.ab(),Q)*F(1,10**(order+1))
        er=C(rem).h
        # for z in [0,1], lower y bound by summing negative coefficient endpoints.
        if i:
            ul=ys[0].l+sum(min(0,c.l) for c in ys[1:order+1])-er
            min_step_u=min(min_step_u,ul);assert ul>0,(i,ul)
        else:
            vl=vs[0].l+sum(min(0,c.l) for c in vs[1:])-er
            assert vl>0
        u=I(sum(x.l for x in ys[:order+1])-er,sum(x.h for x in ys[:order+1])+er)
        v=I(sum(x.l for x in vs)-er,sum(x.h for x in vs)+er)
        min_u=min(min_u,u.l)
    return u,v,min_step_u
lo=F('1.34200230');hi=F('1.34200234')
res={}
for name,lam in [('lower',lo),('upper',hi)]:
    u,v,mins=integrate(lam,-1)
    if name=='lower':
        # While u positive, concavity gives u(R+s)<=u(R)+v(R)s.
        # e^{-(R+s)^2/2} <= e^{-R^2/2}e^{-Rs}.
        tail=C(lam)*wR*(u/C(R)+v/C(R*R));assert v.l>tail.h
        res[name]={'lambda':str(lam),'uR':u.hull(),'vR':v.hull(),'vR_float':v.floats(),'tail_slope_upper':str(F(tail.h,Q)),'positive_on_0_R':True}
    else:
        assert u.l>0 and v.h<0
        res[name]={'lambda':str(lam),'uR':u.hull(),'vR':v.hull(),'vR_float':v.floats(),'positive_on_0_R':True}
# Repulsive scattering: y''=lambda w y, f=y/(r v_inf).
# For r>=R, y<=r v(r) by convexity and y(0)=0.
# Thus v'/v <=lambda r w; v_inf <=v_R exp(lambda w_R).
# a_R=R-y_R/v_R and a' =lambda w (y/v)^2 <=lambda r^2 w.
# a_inf-a_R <=lambda w_R(R+1/R), using integration by parts.
sc=[]
for lam in [F(1),F(2),F(4)]:
    u,v,mins=integrate(lam,+1);assert v.l>0
    ar=C(R)-u/v;tail=C(lam)*wR*C(R+1/R)
    av=I(ar.l,ar.h+tail.h);assert av.l>0
    sc.append({'lambda':str(lam),'a_exact':av.hull(),'a_float':av.floats(),'uR':u.floats(),'vR':v.floats(),'tail_upper':str(F(tail.h,Q))})
out={'Q':str(Q),'step':str(h),'steps':n,'order':order,'R':str(R),'critical_lambda':[str(lo),str(hi)],'critical_details':res,'repulsive_scattering':sc}
root=Path(__file__).resolve().parents[1];(root/'verification/v17/RADIAL_CERTIFICATE.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
