#!/usr/bin/env python3
"""Interval-arithmetic quadrature certificate for the R02 N=3 interacting matrix element.
Exact rational signs certify Bethe and Gauss nodes; mpmath.iv encloses evaluations.
No external solver. Run with Python/multiprecision interval arithmetic.
"""
from fractions import Fraction as F
from pathlib import Path
import itertools, json, math
from mpmath import iv
from scipy.special import roots_legendre
iv.dps=40
R=Path(__file__).resolve().parents[1]
def rat(x):
    x=F(x);return iv.mpf(x.numerator)/iv.mpf(x.denominator)
def hull(a,b):return iv.mpf([rat(a).a,rat(b).b])
def smallatan(x):
    if x<0:
        a,b=smallatan(-x);return -b,-a
    assert x<=F(1,2)
    s=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(40)),F(0));return s,s+x**81/81
a,b=smallatan(F(1,5));c,d=smallatan(F(1,239));PI=(16*a-4*d,16*b-4*c)
def atan(x):
    if x>1:
        a,b=atan(1/x);return PI[0]/2-b,PI[1]/2-a
    if x>F(1,2):
        a,b=smallatan((x-1)/(1+x));return PI[0]/4+a,PI[1]/4+b
    return smallatan(x)
def fb(x,m):
    a,b=atan(x);c,d=atan(2*x);p,q=sorted([2*(x-m)*PI[0],2*(x-m)*PI[1]]);return p+2*a+2*c,q+2*b+2*d
br=[]
for m in (1,2):
    lo,hi=F(0),F(m+1)
    for _ in range(45):
        mid=(lo+hi)/2;a,b=fb(mid,m)
        if a>0:hi=mid
        elif b<0:lo=mid
        else:raise AssertionError('root sign not resolved')
    assert fb(lo,m)[1]<0 and fb(hi,m)[0]>0;br.append((lo,hi))
ks=[hull(*x) for x in br];L=2*hull(*PI);sig=rat(F(3,5))
# Degree 24 Gauss nodes: each is enclosed in a disjoint exact rational sign bracket.
n=24;panels=8
def leg(x,n):
    p,q=1,x
    for j in range(2,n+1):p,q=q,((2*j-1)*x*q-(j-1)*p)/j
    return p,q
nodes=[];weights=[];brnodes=[]
for seed in roots_legendre(n)[0]:
    center=F(str(float(seed)));lo=center-F(1,10**12);hi=center+F(1,10**12)
    fl=leg(lo,n)[1];fh=leg(hi,n)[1];assert fl*fh<0 and -1<lo<hi<1
    for _ in range(60):
        mid=(lo+hi)/2;fm=leg(mid,n)[1]
        if fm*fl>0:lo=mid;fl=fm
        else:hi=mid;fh=fm
    assert fl*fh<0 and (not brnodes or brnodes[-1][1]<lo);brnodes.append((lo,hi))
    x=hull(lo,hi);p,q=leg(x,n);der=n*(p-x*q)/(1-x*x)
    weight=2/((1-x*x)*der*der);assert weight.a>0
    nodes.append(x);weights.append(weight)
assert len(brnodes)==n
U=[(j+(x+1)/2)/panels for j in range(panels) for x in nodes];W=[w/(2*panels) for j in range(panels) for w in weights]
perms=list(itertools.permutations((-1,0,1)))
def coeff(k):
    out=[]
    for p in perms:
        a=iv.mpc(1)
        for j in range(3):
            for l in range(j+1,3):
                if p[j]>p[l]:
                    u=(p[l]-p[j])*k;a*=iv.mpc(u,-1)/iv.mpc(u,1)
        out.append(a)
    return out
cs=[coeff(k) for k in ks]
def phase(t):return iv.mpc(iv.cos(t),iv.sin(t))
def wave(aexp,bexp,C):
    # P=0, phase -p[0]*ka+p[2]*kb.
    return sum((Cj*aexp[-p[0]+1]*bexp[p[2]+1] for Cj,p in zip(C,perms)),iv.mpc(0))
def pe(t):
    z=phase(t);return [iv.mpc(z.real,-z.imag),iv.mpc(1),z]
def g(z):return sum((iv.exp(-((z+j*L)/sig)**2/2) for j in (-1,0,1)),iv.mpf(0))
# Omitted terms |j|>=2: real argument belongs to [0,L].
tail=2*iv.exp(-L**2/(2*sig**2))/(1-iv.exp(-3*L**2/(2*sig**2)))
I1=iv.mpf(0);I2=iv.mpf(0);Nr=iv.mpf(0);Ni=iv.mpf(0)
for i,(u,wu) in enumerate(zip(U,W)):
    a=L*u;ga=g(a);ae=[pe(k*a) for k in ks];common=6*L**3*(1-u)**2*wu
    for v,wv in zip(U,W):
        b=L*(1-u)*v;gb=g(b);gab=g(a+b);V=ga*gb+ga*gab+gb*gab
        A,B=(wave(ae[j],pe(ks[j]*b),cs[j]) for j in (0,1));weight=common*(1-v)*wv
        I1+=weight*(A.real**2+A.imag**2);I2+=weight*(B.real**2+B.imag**2)
        Z=iv.mpc(B.real,-B.imag)*A;Nr+=weight*V*Z.real;Ni+=weight*V*Z.imag
    if i%32==0:print('interval rows',i,'/',len(U),flush=True)
# R02 analytic error argument with disk radius 1/5 and 24-point rule on 8 panels.
r=rat(F(1,5));K=iv.mpf(2);rho=1/(2*panels*r)
M=6*L**3*(1+r)**3*36*iv.exp(4*K*L*r)*27*iv.exp((2*L*r)**2/sig**2)
err=4*M*rho**(2*n)/(1-rho)
# Rounding included in interval quadrature; analytic disk error and potential truncation separate.
def pad(x,e):return x+iv.mpf([-e.b,e.b])
I1=pad(I1,err);I2=pad(I2,err);Nr=pad(Nr,err+648*L**3*tail);Ni=pad(Ni,err+648*L**3*tail)
assert I1.a>0 and I2.a>0
Zr=Nr/iv.sqrt(I1*I2);Zi=Ni/iv.sqrt(I1*I2);mod=iv.sqrt(Zr**2+Zi**2)
assert mod.a>rat(F('0.14198612')) and mod.b<rat(F('0.14198615'))
# outward decimal export, not a floating-only claim
def report(x):return [math.nextafter(float(x.a),-math.inf),math.nextafter(float(x.b),math.inf)]
J={'method':'rational root signs + mpmath.iv at 40 digits + analytic quadrature/truncation bound','bethe_brackets':[[str(a),str(b)] for a,b in br],'gauss_nodes':n,'panels':panels,'gauss_node_brackets':[[str(a),str(b)] for a,b in brnodes],'quadrature_bound':report(err),'gaussian_tail_bound':report(tail),'norm1':report(I1),'norm2':report(I2),'matrix_real':report(Zr),'matrix_imag':report(Zi),'matrix_abs':report(mod),'certified_outer_interval':['0.14198612','0.14198615']}
(R/'results/form_factor_certificate.json').write_text(json.dumps(J,indent=2)+'\n')
print(json.dumps({k:v for k,v in J.items() if k!='gauss_node_brackets'},indent=2));print('INTERVAL CERTIFICATE PASSED')
