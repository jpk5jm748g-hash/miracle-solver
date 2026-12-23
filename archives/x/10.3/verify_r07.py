#!/usr/bin/env python3
"""R07: exact finite-correlation scattering, robust parameter box, capacity enclosure.
No finite-device FEM, physical reservoir fitting, or external solver is claimed.
"""
from fractions import Fraction as F
from pathlib import Path
from math import comb, log, log2, sqrt
import json, sys, sympy as s
P=Path(__file__).resolve().parent
# Frequency rates are divided by 2*pi MHz. All scattering checks use exact rationals.
R=s.Rational; I=s.I; x=s.symbols('x',real=True)
u=R('0.640003');v=R('64.070732');ke=R('0.001');ko=R('0.1');km=R('0.0001');ge=R('0.15');go=R('1.5');gl=ge**2;gr=go**2;nb=R('0.0000062');X=R('0.005')
# Independent damped auxiliary modes: linewidths 10, 100, 1 MHz, respectively.
Bs=[R(10),R(100),R(1)];ks=[ke,ko,km];ws=[u,v,R(0)]
d=[B-2*I*x for B in Bs];f=[(w/2-I*x)*di+k*B/2 for w,di,k,B in zip(ws,d,ks,Bs)]
dp=s.prod(d);DN=f[0]*f[1]*f[2]+gl*f[1]*d[0]*d[2]+gr*f[0]*d[1]*d[2]
DM=((u+ke)/2-I*x)*((v+ko)/2-I*x)*(km/2-I*x)+gl*((v+ko)/2-I*x)+gr*((u+ke)/2-I*x)
def sq(p):return s.Poly(s.expand(p*s.conjugate(p)),x)
def pos_on_band(p):
    # even real polynomial; convert to Bernstein basis over z=x^2 in [0,X^2]
    assert all(c==0 for (j,),c in p.terms() if j%2)
    z=s.symbols('z');q=s.Poly(sum(c*z**(j//2) for (j,),c in p.terms()),z);n=q.degree()
    if q.is_zero:return True
    b=[sum(q.nth(j)*X**(2*j)*R(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
    return min(b)>=0
D=sq(DN);Dm=sq(DM);N=u*v*gl*gr*sq(dp)
assert pos_on_band(D-s.Poly(R(1),x)) # chosen units, direct strict denominator bound
# Noise numerators after canceling the auxiliary-mode denominators.
Nf=nb*v*(ke*Bs[0]**2*gl*gr*sq(d[1]*d[2])+km*Bs[2]**2*gr*sq(f[0]*d[1]))
Nr=nb*u*(ke*Bs[0]**2*sq(f[1]*f[2]+gr*d[1]*d[2])+km*Bs[2]**2*gl*sq(f[1]*d[0]))
Diff=u*v*gl*gr*sq(dp*DM-DN)
# Binary searches over rational decimal grids; positivity is sufficient, not necessary.
def largest_lower(num,den,scale):
    a,b=0,scale+1
    while b-a>1:
        m=(a+b)//2
        if pos_on_band(num-R(m,scale)*den):a=m
        else:b=m
    assert pos_on_band(num-R(a,scale)*den)
    return F(a,scale)
def smallest_upper(num,den,scale):
    a,b=0,1
    while not pos_on_band(R(b,scale)*den-num):b*=2
    while b-a>1:
        m=(a+b)//2
        if pos_on_band(R(m,scale)*den-num):b=m
        else:a=m
    assert pos_on_band(R(b,scale)*den-num)
    return F(b,scale)
eta=largest_lower(N,D,10**10);nf=smallest_upper(Nf,D,10**14);nr=smallest_upper(Nr,D,10**14);dif=smallest_upper(Diff,D*Dm,10**16)
print('R07 colored passive scattering exact Bernstein PASS',float(eta),float(nf),float(nr),float(dif),flush=True)
# Interval arithmetic for a robust passive Markov box. Each real input may vary independently.
class IV:
    def __init__(self,a,b=None): self.a=F(a);self.b=F(a if b is None else b);assert self.a<=self.b
    def __add__(self,o):
        if not isinstance(o,IV):o=IV(o)
        return IV(self.a+o.a,self.b+o.b)
    __radd__=__add__
    def __neg__(self):return IV(-self.b,-self.a)
    def __sub__(self,o):return self+-o if isinstance(o,IV) else self+IV(-F(o))
    def __mul__(self,o):
        if not isinstance(o,IV):o=IV(o)
        v=[self.a*o.a,self.a*o.b,self.b*o.a,self.b*o.b];return IV(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,o):
        if not isinstance(o,IV):o=IV(o)
        assert o.a>0;return self*IV(1/o.b,1/o.a)
    def sq(self):return IV(0 if self.a<=0<=self.b else min(self.a**2,self.b**2),max(self.a**2,self.b**2))
def cadd(a,b):return a[0]+b[0],a[1]+b[1]
def cmul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def csq(a):return a[0].sq()+a[1].sq()
def robust(tol,det):
    def box(q):return IV(F(q)*(1-tol),F(q)*(1+tol))
    U,V,Ke,Ko,Km,Ge,Go=map(box,[u,v,ke,ko,km,ge,go]);Gl,Gr=Ge.sq(),Go.sq()
    w=IV(-F(X)-det,F(X)+det);a=((U+Ke)/2,w);c=((V+Ko)/2,w);b=(Km/2,w)
    # each detuning can vary independently. Reflection numerator in loss-normalized form.
    cb=cmul(c,b);z=cadd(cb,(Gr,IV(0)));refl=cadd(cmul(((Ke-U)/2,w),z),cmul((Gl,IV(0)),c))
    rr=csq(refl)/(U*V*Gl*Gr);le=Ke*csq(z)/(V*Gl*Gr);lo=Ko/V;lm=Km*csq(c)/(V*Gr)
    return 1/(1+rr.b+le.b+lo.b+lm.b),[rr.b,le.b,lo.b,lm.b]
rob,parts=robust(F(1,100),F(1,10000));assert rob>F('0.99')
print('R07 robust passive parameter box PASS',float(rob),flush=True)
# Exact logs, rounded to a fixed rational grid before evaluation to avoid large intermediate fractions.
# 16 decimal digits of range-reduced argument, 24 positive atanh terms and rigorous remainder.
S=10**16
from functools import lru_cache
@lru_cache(maxsize=8192)
def lnu(x):
    assert 1<=x<=2
    z=(x-1)/(x+1);zz=z*z;power=z;v=F(0)
    for k in range(24):v+=2*power/(2*k+1);power*=zz
    return v,v+2*power/(49*(1-zz))
L2=lnu(F(2))
def lg(q):
    assert q>0;k=0
    while q<1:q*=2;k-=1
    while q>2:q/=2;k+=1
    a=F(q.numerator*S//q.denominator,S);b=min(F(2),a+F(1,S));l=lnu(a)[0];h=lnu(b)[1]
    return k+l/L2[1],k+h/L2[0]
def ent(q):
    if not q:return F(0),F(0)
    a,b=lg(1+q);c,d=lg(q);return (1+q)*a-q*d,(1+q)*b-q*c
A=F(900000);nm=F(1,10)
def front(U):
    t=A*A*U/((U+1+A)*((1+A)*U+1+2*A));h=(U+1)**2/(A*U);return t,h
cap=F('0.997023016337')
assert ((A+1)*(1-cap)/(1+cap))**2<1+2*A
def caps(t,h):
    n=nm*h*t
    if t-n<=F(1,2):return F(0),F(0)
    N=n/(1-t);l,u=lg(t/(1-t));a,b=ent(N);c,d=ent(n);e,f=ent(t*N)
    return max(F(0),l-b),max(F(0),u+d-e)
# Independent certificate of global FKG upper envelope: bound at midpoint plus interval derivative.
# U in [1,1341], both t and h increasing; U>=U* is dominated by U*.
# Derivative via rational interval ops, log bounds; all denominators positive on chosen cells.
def ivlg(q):return IV(lg(q.a)[0],lg(q.b)[1])
def gp(q):return ivlg(IV(1)+IV(1)/q)
ln2=IV(L2[0],L2[1]);
def derivative(a,b):
    w=IV(a,b);ta,ha=front(a);tb,hb=front(b);t=IV(ta,tb);h=IV(ha,hb)
    # log derivative t'/t, use cancellation exact formula: (D-U D')/D
    D=(w+1+A)*((1+A)*w+1+2*A)
    tp=t*(IV((1+A)*(1+2*A))-(1+A)*w.sq())/(w*D)
    hp=(IV(1)-IV(1)/w.sq())/A
    n=nm*h*t;np=nm*(hp*t+h*tp);loss=IV(1)-t;N=n/loss;Np=np/loss+n*tp/loss.sq()
    return tp/(ln2*t*loss)+gp(n)*np-gp(t*N)*(tp*N+t*Np)
# monotone rectangle for coarse cells; derivative enclosure on small cells reduces width quadratically near optimum.
lo=caps(*front(F('1145.88')))[0];peak_witness=caps(*front(F('1147.54')))[1];goal=peak_witness+F('0.000001')
stack=[(F(j),F(min(j+20,1341))) for j in range(1,1341,20)]
# final tail [1341,infinity): upper transmission and min h at 1341 after Pareto reduction.
hi=caps(cap,front(F(1341))[1])[1];cells=0;max_depth=0
assert hi<goal
while stack:
    a,b=stack.pop();cells+=1
    ta,ha=front(a);tb,hb=front(b)
    bound=caps(tb,ha)[1]
    if bound>goal and ta-nm*hb*tb>F(1,2):
        m=(a+b)/2;mid=caps(*front(m))[1];dv=derivative(a,b)
        bound=min(bound,mid+max(abs(dv.a),abs(dv.b))*(b-a)/2)
        # If derivative signed, a boundary value is sufficient.
        if dv.a>=0:bound=min(bound,caps(*front(b))[1])
        if dv.b<=0:bound=min(bound,caps(*front(a))[1])
    if bound<=goal:hi=max(hi,bound);continue
    assert b-a>F(1,2**16) and cells<20000
    m=(a+b)/2;stack.extend([(a,m),(m,b)])
assert hi-lo<F('0.002421')
print('R07 capacity exact global enclosure PASS',float(lo),float(hi),'cells',cells,flush=True)
# Cold mediator-only family (R06 target occupation), with all other ports vacuum.
# This is not the R06 finite-pulse channel; it is the independent dimensionless resource family.
lo_warm,hi_warm,cells_warm=lo,hi,cells
nm=F('0.0000062')
lo_cold=caps(*front(F('1341.63')))[0]
peak_cold=caps(*front(F('1341.63')))[1]
hi_cold=caps(cap,front(F(1341))[1])[1]
goal_cold=peak_cold+F('0.00000006')
assert hi_cold<goal_cold
stack=[(F(j),F(min(j+20,1341))) for j in range(1,1341,20)]
cells_cold=0
while stack:
    a,b=stack.pop();cells_cold+=1
    ta,ha=front(a);tb,hb=front(b);bound=caps(tb,ha)[1]
    if bound>goal_cold and ta-nm*hb*tb>F(1,2):
        m=(a+b)/2;dv=derivative(a,b);bound=min(bound,caps(*front(m))[1]+max(abs(dv.a),abs(dv.b))*(b-a)/2)
        if dv.a>=0:bound=min(bound,caps(*front(b))[1])
        if dv.b<=0:bound=min(bound,caps(*front(a))[1])
    if bound<=goal_cold:hi_cold=max(hi_cold,bound);continue
    assert b-a>F(1,2**16) and cells_cold<20000
    m=(a+b)/2;stack.extend([(a,m),(m,b)])
assert hi_cold-lo_cold<F('0.0000005')
print('R07 cold mediator-only capacity enclosure PASS',float(lo_cold),float(hi_cold),'cells',cells_cold,flush=True)
def outward(q,upper=False,scale=10**8):
    a=q*scale;k=-((-a.numerator)//a.denominator) if upper else a.numerator//a.denominator
    return float(F(k,scale))
# Coupling co-design using R05 doublet rotation at retuned splitting.
q=F('0.004');delta_ratio=F('0.05')
assert (1-q)**4*(1-delta_ratio**2)>=F('0.99')**2
assert (1+q)**2<=F('1.01')
Nlo=225*(1-q)**2;Nhi=225*(1+q)**2
# Engineering thermal diagnostic at the upper optical-loss and photon-number corners.
prev=json.loads((P/'results_r06.json').read_text())['thermal_and_LC']
power=prev['optical_absorption_upper_assumed_W']*float((1+q)**2*F('1.01'))
thermal_req=power/prev['temperature_margin_K']
report={'python':sys.version.split()[0],'sympy':s.__version__,'colored_passive':{'aux_linewidths_MHz':[10,100,1],'eta_lower':float(eta),'eta_lower_exact':str(eta),'forward_noise_upper':float(nf),'reverse_noise_upper':float(nr),'complex_transfer_difference_squared_upper':float(dif),'scope':'stationary passive linear auxiliary-mode model, not nonlinear/full microscopic'},'robust_passive':{'independent_relative_rate_and_coupling_tolerance':.01,'each_resonance_detuning_Hz':100,'band_Hz':10000,'eta_lower':outward(rob),'eta_lower_exact':str(rob),'loss_ratios_upper':[float(v) for v in parts]},'capacity':{'lower':outward(lo),'upper':outward(hi,True),'cells':cells,'scope':'same mediator-only network family as R06, regularized unassisted, unrestricted energy; not equality'},'cold_capacity':{'lower':outward(lo_cold,scale=10**10),'upper':outward(hi_cold,True,scale=10**10),'cells':cells_cold,'mechanical_occupation':float(nm),'scope':'mediator-only thermal memoryless dimensionless-resource family; not full finite-pulse channel'},'doublet_thermal':{'detuning_fraction_cap':float(delta_ratio),'differential_g_and_pump_amplitude_each_relative_tolerance':float(q),'pump_photon_number_interval':[float(Nlo),float(Nhi)],'G_o_relative_lower':sqrt(float((1-q)**4*(1-delta_ratio**2))),'G_o_relative_upper':float((1+q)**2),'absorbed_power_W_if_all_internal_loss_absorbed':power,'thermal_link_W_per_K_required_without_other_heat':thermal_req,'scope':'assigned parameter co-design and thermal diagnostic, no measured inputs'}}
(P/'results_r07.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
