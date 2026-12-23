"""Global constrained-power upper enclosure for 100-cycle readout precision >=16.
Uses the monotone elimination of detector error and outward-rounded intervals.
"""
from fractions import Fraction as Q
from pathlib import Path
import json, mpmath
from mpmath import iv
from certify_r06 import I,rat,interval,D,B,AUX
iv.dps=35
N=100; R=I(16); emax=I('0.01'); emin=1/(iv.exp(I(10))+2)

def current(X,Y):
    s=iv.sin(X)**2;a=iv.exp(-Y);d=D*(1-a)/(1-a+2*a*s);b=B-D*(D-d)/(1+a);mu=s*d;A=s*b
    v=A-mu**2;C=s*a*(s*(b-d**2)-2*v);l=a*(1-2*s)
    Vn=v+2*C*((N-1)-N*l+l**N)/(N*(1-l)**2)
    return s,a,d,b,mu,A,Vn

def power(X,Y,e):
    E=I('.02')*iv.log((1-2*e)/e);L=E*(1-3*e);t=X+Y+I('.2')+4*iv.pi/30+iv.pi/10+E
    s,a,d,b,mu,A,_=current(X,Y);n=mu-L*A-AUX
    ds=-2*a*d/(1-a+2*a*s);da=-2*s*D/(1-a+2*a*s)**2
    ns=d-L*b+s*(1-L*D/(1+a))*ds;na=s*((1-L*D/(1+a))*da-L*D*(D-d)/(1+a)**2)
    return n/t,(ns*iv.sin(2*X)*t-n)/t**2,(-a*na*t-n)/t**2

def main():
    lower=I('0.03442470'); upper=I('0.03443000')
    x,y,e=I('1.51228'),I('3.04965'),I('0.0086768');_,_,_,_,mu,A,Vn=current(x,y);k=1-3*e
    precision=N*mu**2/(Vn+2*e/k**2+3*e*A/k);p=power(x,y,e)[0]
    assert precision.a>R and p.a>lower and e.a>emin.b and e.b<emax.a,(precision,p)
    T0=I('.2')+4*iv.pi/30+iv.pi/10+I('.02')*iv.log(I(98))
    assert (D*I('.1')**2/T0).b<lower and (D*(iv.exp(I('.1'))-1)/(2*T0)).b<lower and (D/8).b<lower
    # Extend x upper to 1.6; this is an upper-bound relaxation, so no boundary derivative argument required.
    stack=[(Q('.1'),Q('1.6'),Q('.1'),Q(8))];boxes=cuts=inf=0
    while stack:
        a,b,c,d=stack.pop();boxes+=1
        assert boxes<300000,'subdivision cap'
        X,Y=interval(a,b),interval(c,d)
        # First use maximal error to bound power before evaluating expensive precision expression.
        V,Vx,Vy=power(X,Y,emax)
        xc,yc=(a+b)/2,(c+d)/2
        if V.b<upper: cuts+=1;continue
        Vc=power(rat(xc),rat(yc),emax)[0]
        ub=Vc+Vx*interval(a-xc,b-xc)+Vy*interval(c-yc,d-yc)
        if ub.b<upper:cuts+=1;continue
        _,_,_,_,mu,A,Vn=current(X,Y);K=N*mu**2/R-Vn
        if K.b<0:inf+=1;continue
        bmin=2+3*max(I(0),A.a);Kmax=K.b
        z=2*Kmax/(bmin+iv.sqrt(bmin*bmin+24*Kmax));eb=(z/(1+3*z)).b
        if eb<emin.a:inf+=1;continue
        ee=min(emax.b,eb)
        V,Vx,Vy=power(X,Y,ee)
        if V.b<upper:cuts+=1;continue
        Vc=power(rat(xc),rat(yc),ee)[0];ub=Vc+Vx*interval(a-xc,b-xc)+Vy*interval(c-yc,d-yc)
        if ub.b<upper:cuts+=1;continue
        if b-a>=(d-c)/2:stack.extend([(a,xc,c,d),(xc,b,c,d)])
        else:stack.extend([(a,b,c,yc),(a,b,yc,d)])
    result=dict(status='PASS',target_precision=16,N=N,boxes=boxes,power_exclusions=cuts,precision_exclusions=inf,objective_bounds=['0.03442470','0.03443000'],candidate=['1.51228','3.04965','0.0086768'],candidate_precision_interval=str(precision),candidate_power_interval=str(p),backend='mpmath.iv',precision_digits=iv.dps)
    Path(__file__).with_name('certificate_precision_r06_tight_r07.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
