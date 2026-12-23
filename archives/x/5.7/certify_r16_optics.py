#!/usr/bin/env python3
"""Exact fixed-point interval contraction for local slab inverse roots.
The nominal isotropic proxy geometry and archived fitted angles are inputs,
not calibrated experimental parameters. No global uniqueness claimed.
"""
from fractions import Fraction as F
import math,json,csv
from pathlib import Path
SCALE=10**32
class I:
    def __init__(self,x=0):
        if isinstance(x,I): self.l,self.h=x.l,x.h;return
        x=F(str(x)) if not isinstance(x,F) else x
        a=x.numerator*SCALE;b=x.denominator;self.l=a//b;self.h=-((-a)//b)
    @staticmethod
    def raw(l,h):
        t=I();t.l=l;t.h=h;return t
    @staticmethod
    def box(x,r):
        x=I(x);r=I(r);return I.raw(x.l-r.h,x.h+r.h)
    def __add__(a,b):
        b=I(b);return I.raw(a.l+b.l,a.h+b.h)
    __radd__=__add__
    def __neg__(a):return I.raw(-a.h,-a.l)
    def __sub__(a,b):return a+-I(b)
    def __rsub__(a,b):return I(b)+-a
    def __mul__(a,b):
        b=I(b);v=[a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h];return I.raw(min(v)//SCALE,-((-max(v))//SCALE))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=I(b);assert b.l*b.h>0
        p=[F(x*SCALE,y) for x in (a.l,a.h) for y in (b.l,b.h)];lo=min(p);hi=max(p)
        return I.raw(lo.numerator//lo.denominator,-((-hi.numerator)//hi.denominator))
    def __rtruediv__(a,b):return I(b)/a
    def __pow__(a,n):
        assert n>=0
        s=I(1)
        for j in range(n):s=s*a
        return s
    def sqrt(a):
        assert a.l>=0;return I.raw(math.isqrt(a.l*SCALE),math.isqrt(a.h*SCALE)+1)
    def upper(a):return F(max(abs(a.l),abs(a.h)),SCALE)
    def lower(a):return F(0) if a.l<=0<=a.h else F(min(abs(a.l),abs(a.h)),SCALE)
    def mid(a):return F(a.l+a.h,2*SCALE)
class C:
    def __init__(self,x=0,y=0):
        if isinstance(x,C):self.x,self.y=x.x,x.y;return
        self.x,self.y=I(x),I(y)
    def __add__(a,b):
        b=C(b);return C(a.x+b.x,a.y+b.y)
    __radd__=__add__
    def __neg__(a):return C(-a.x,-a.y)
    def __sub__(a,b):return a+-C(b)
    def __rsub__(a,b):return C(b)+-a
    def __mul__(a,b):
        b=C(b);return C(a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x)
    __rmul__=__mul__
    def upper(a):
        x=a.x.upper(); y=a.y.upper(); v=x*x+y*y
        return F(math.isqrt(v.numerator*SCALE*SCALE//v.denominator)+1,SCALE)
    def nonzero(a):return max(a.x.lower(),a.y.lower())>0
    def mid(a):return complex(float(a.x.mid()),float(a.y.mid()))
# Machin formula, alternating arctangent series with explicit next-term bound.
def at_inv(m):
    p=sum((F((-1)**k,(2*k+1)*m**(2*k+1)) for k in range(60)),F(0));e=F(1,121*m**121)
    return I.box(p,e)
pi=16*at_inv(5)-4*at_inv(239)
assert pi.l>3*SCALE and pi.h<4*SCALE
# All angles in the archived nominal model have radians < 4 in magnitude.
def trig(x):
    assert x.upper()<=4
    y=-(x*x);cs=I(1);ss=x;c=I(1);s=x
    for j in range(1,41):
        c=c*y/((2*j-1)*(2*j));s=s*y/((2*j)*(2*j+1));cs=cs+c;ss=ss+s
    tail=F(1,10**31)
    assert F(4)**81/math.factorial(81)<tail and F(4)**82/math.factorial(82)<tail
    return ss+I.box(0,tail),cs+I.box(0,tail)
# SI exact constants and decimal Sellmeier coefficients used in R13.
lam=F('6.62607015e-34')*299792458/(2*F('1.602176634e-19')); l=lam*10**6
es=1+sum((F(B)*l*l/(l*l-F(L)**2) for B,L in [('0.6961663','.0684043'),('.4079426','.1162414'),('.8974794','9.896161')]),F(0))
s0,c0=trig(pi*F(65,180));s2=s0*s0;q2=(I(es)-s2).sqrt();alpha=2*pi*F(25,10**9)/lam
assert alpha.upper()<F(3,10)
J=C(0,1);tail=F(1,10**30)
# Entire functions of x=epsilon-sin^2(theta), derivatives in x.
# j>=21 tails and derivatives bounded by first absolute term times 2.
assert 2*F(3,10)**42*20**21/math.factorial(42)<tail
assert 2*21*F(3,10)**42*20**20/math.factorial(42)<tail
assert 2*F(3,10)**43*20**21/math.factorial(43)<tail
assert 2*21*F(3,10)**43*20**20/math.factorial(43)<tail
# ratios <1/2 thereafter (including derivative j factor).
assert F(2)*F(3,10)**2*20/(43*44)<F(1,2)
cc=[alpha**(2*j)*F((-1)**j,math.factorial(2*j)) for j in range(21)]
ss=[alpha**(2*j+1)*F((-1)**j,math.factorial(2*j+1)) for j in range(21)]
def poly(cs,x):
    p=C();d=C()
    for a in reversed(cs):d=d*x+p;p=p*x+C(a)
    e=C(I.box(0,tail),I.box(0,tail));return p+e,d+e
# simple first-derivative jet with interval value and derivative
class Jet:
    def __init__(self,v,d=0):self.v,self.d=C(v),C(d)
    def __add__(a,b):
        if not isinstance(b,Jet):b=Jet(b)
        return Jet(a.v+b.v,a.d+b.d)
    __radd__=__add__
    def __neg__(a):return Jet(-a.v,-a.d)
    def __sub__(a,b):return a+-b if isinstance(b,Jet) else a+-Jet(b)
    def __mul__(a,b):
        if not isinstance(b,Jet):b=Jet(b)
        return Jet(a.v*b.v,a.d*b.v+a.v*b.d)
    __rmul__=__mul__
def equation(z,target,geom):
    s2,c0,q2,es,alpha=geom
    cc=[alpha**(2*j)*F((-1)**j,math.factorial(2*j)) for j in range(21)]
    ss=[alpha**(2*j+1)*F((-1)**j,math.factorial(2*j+1)) for j in range(21)]
    x=z-C(s2);assert x.upper()<=20
    cv,cd=poly(cc,x);sv,sd=poly(ss,x);c=Jet(cv,cd);s=Jet(sv,sd);xj=Jet(x,1);zj=Jet(z,1)
    polys=[]
    for pol in [0,1]:
        E=Jet(1) if pol==0 else zj
        Y2=C(q2 if pol==0 else q2/I(es)); Y0=C(c0)
        # Multiply numerator and denominator of r by E for p, by 1 for s.
        L=E*c-(E*E*s)*J*Y2; M=E*c*Y2-xj*s*J
        N=L*Y0-M;D=L*Y0+M;polys.append((N,D))
    (Ns,Ds),(Np,Dp)=polys
    return Np*Ds-Dp*Ns*target,(Ns.v,Ds.v,Dp.v)

def geometry(drad,arad,nrad,dc=0,ac=0,nc=0):
    d=I.box(25+dc,drad); a=I.box(65+ac,arad); n=I.box(I(es).sqrt()+nc,nrad); ee=n*n
    si,co=trig(pi*a/180); s2=si*si; q=(ee-s2).sqrt(); al=2*pi*d*F(1,10**9)/lam
    assert al.upper()<F(3,10)
    return s2,co,q,ee,al

# Exact Euclidean complex norm and optional dyadic split of nuisance-parameter box.
from itertools import product
O=Path('results'); roots=json.loads((O/'r13_optics.json').read_text()); fits=json.loads((O/'r12_ellipsometry_fit.json').read_text()); data=list(csv.DictReader((O/'r12_paired_2ev.csv').open()))
nom=geometry(0,0,0); rows=[]
for w in [400,800]:
    fit=next(v for v in fits if v['wavelength_nm']==w and v['sign']==-1)
    for rec in [v for v in roots['points'] if v['wavelength_nm']==w and v['phase_sign']==-1 and v['status']=='root']:
        d=next(v for v in data if int(v['wavelength_nm'])==w and F(v['delay_ps'])==F(str(rec['delay_ps'])))
        psi=(F(str(fit['psi0_deg']))+F(d['dpsi']))/180; phase=-(F(str(fit['delta0_deg_mod360']))+F(d['ddelta']))/180
        p,q=trig(pi*psi);a,b=trig(pi*phase);target=C((p/q)*b,(p/q)*a)
        x,y=F(str(rec['eps1'])),F(str(rec['eps2']));z0=C(x,y);f0,_=equation(z0,target,nom)
        approx=1/f0.d.mid(); B=C(F(str(approx.real)),F(str(approx.imag)))
        tests=[]
        for scale in [F('.05'),F('.1')]:
            rr=[scale*F('.1'),scale*F('.05'),scale*F('.001')]
            Y=target+C(I.box(0,scale*F('1e-5')),I.box(0,scale*F('1e-5')))
            passed=None
            for split in [1,2]:
                radii=[r/split for r in rr]
                centers=list(product(*[[F(0)] if split==1 else [-r/2,r/2] for r in rr]))
                geoms=[geometry(*radii,*cc) for cc in centers]
                for rad in map(F,['.025','.035','.045','.055','.065','.075','.085','.095','.11','.13','.16','.20','.25']):
                    z=C(I.box(x,rad),I.box(y,rad)); allk=[];allv=[]
                    for geom in geoms:
                        f,den=equation(z,Y,geom); fcenter,_=equation(z0,Y,geom)
                        k=(1-B*f.d).upper(); v=(B*fcenter.v).upper()
                        if not(all(a.nonzero() for a in den) and y>rad and k<1 and v<(1-k)*rad):break
                        allk.append(k);allv.append(v)
                    if len(allk)==len(geoms):
                        passed=dict(radius=float(rad),max_contraction=float(max(allk)),max_displacement=float(max(allv)),subboxes=len(geoms),exact_radius=str(rad),exact_contraction=str(max(allk)));break
                if passed:break
            tests.append(dict(scale=float(scale),certificate=passed))
        rows.append(dict(wavelength_nm=w,delay_ps=rec['delay_ps'],center=[str(x),str(y)],tests=tests))
        print(w,rec['delay_ps'],[(r['scale'],None if r['certificate'] is None else r['certificate']['radius']) for r in tests],flush=True)
summary=[]
for i,scale in enumerate([.05,.1]):
    a=[r['tests'][i]['certificate'] for r in rows];b=[r for r in a if r]
    summary.append(dict(scale=scale,passed=len(b),total=len(rows),max_radius=max((r['radius'] for r in b),default=None),max_contraction=max((r['max_contraction'] for r in b),default=None),max_subboxes=max((r['subboxes'] for r in b),default=None)))
assert len(rows)==26
(O/'r16_optics.json').write_text(json.dumps(dict(scope='local inverse, hypothetical geometry box; Euclidean norm enclosure, subbox coverage with a common disk; no actual experimental calibration',points=rows,summary=summary),indent=2)+'\n');print(summary,flush=True)
