"""Certified finite-interpolant harmonic thermal free energy, including acoustic log singularity.
Every bound is rational arithmetic. Numerical constants are the declared decimal model units.
"""
from fractions import Fraction as F
from r007_moments import sqrt_interval
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parent
N=14

def atan_bounds(x,n=24):
    s=sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n));t=s+(-1)**n*x**(2*n+1)/F(2*n+1)
    return min(s,t),max(s,t)
a,b=atan_bounds(F(1,5));c,d=atan_bounds(F(1,239))
p0,p1=16*a-4*d,16*b-4*c
assert F('9.86960440108')<p0*p0<p1*p1<F('9.86960440110')

def log_unit(x,J=28):
    assert 1<=x<=2
    z=(x-1)/(x+1);v=2*sum(z**(2*j+1)/F(2*j+1) for j in range(J))
    rem=2*z**(2*J+1)/(F(2*J+1)*(1-z*z))
    return v,v+rem
LOG2=log_unit(F(2))
def logq(x):
    x=F(x);assert x>0;k=0
    while x<1:x*=2;k-=1
    while x>2:x/=2;k+=1
    l,h=log_unit(x);return l+min(k*LOG2[0],k*LOG2[1]),h+max(k*LOG2[0],k*LOG2[1])

def singular_tail(M,eps,m):
    t0=F(1,2**20); C=M/(2*eps)
    # normalized reciprocal cube [-1/2,1/2]^3; acoustic eigenvalues >=8 eps |u|^2 / M.
    assert t0<4*eps/M
    tail=2*C*t0*sqrt_interval(C*t0)[1]
    for j in range(20,0,-1):
        base=F(1,2**j)
        for i in range(8):
            l=base*(1+F(i,8));h=base*(1+F(i+1,8))
            count=F(6)
            if h<1:count=min(count,m[N+1]/(1-h)**(N+1))
            if h<4*eps/M:
                count=min(count,F(3),3*C*h*sqrt_interval(C*h)[1])
            tail+=count*(1-l)**N*(h-l)/l
    return tail

def regular(M,m,T):
    ERy=F('13.605693122994'); mass=F('10947.356803978071'); kb=F('0.00008617333262145')
    a2=(ERy/(2*kb*T))**2/mass
    pi2lo=F('9.86960440108'); pi2hi=F('9.86960440110')
    # Euler sinh product: sum log(1+b lambda), b=a^2/(pi^2 j^2).
    # use monotonicity in b, then exact moments of Y=1-D/M.
    def term(b):
        r=b*M/(1+b*M);l,h=logq(1+b*M)
        s=sum(r**k*m[k]/k for k in range(1,N+1))
        rem=r**(N+1)*m[N+1]/((N+1)*(1-r))
        return 6*l-s-rem,6*h-s
    J=24;lo=hi=F(0)
    for j in range(1,J+1):
        lo+=term(a2/(pi2hi*j*j))[0];hi+=term(a2/(pi2lo*j*j))[1]
    # tail: log(1+b lambda) >= b lambda - b^2 lambda^2/2;
    # sum j^-2 in [1/(J+1),1/J], sum j^-4 <=1/(3 J^3).
    tr=M*(6-m[1]);tr2=M*M*(6-2*m[1]+m[2]); b0=a2/pi2hi;b1=a2/pi2lo
    lo+=b0*tr/(J+1)-b1*b1*tr2/(6*J**3)
    hi+=b1*tr/J
    return lo,hi

def outward(x,lower):
    s=10**9;return F((x.numerator*s//x.denominator if lower else -((-x.numerator*s)//x.denominator)),s)

if __name__=='__main__':
    data=json.loads((ROOT/'r007_moments.json').read_text());gr=json.loads((ROOT/'r007_gram_verification.json').read_text());out=[]
    for r,g in zip(data,gr):
        assert r['artifact']==g['artifact'];M=F(r['upper_force']);eps=F(g['eps']);m=list(map(F,r['moments']))
        tail=singular_tail(M,eps,m);L,H=logq(M);part=sum(m[k]/k for k in range(1,N+1));detlo=6*L-part-tail;dethi=6*H-part
        print(r['artifact'],'log tail bound',float(tail),'log det enclosure',float(detlo),float(dethi),flush=True)
        rr=[]
        for T in [300,1000]:
            kb=F('0.00008617333262145');ERy=F('13.605693122994');mass=F('10947.356803978071')
            l,h=logq(ERy/(kb*T));ml,mh=logq(mass)
            reglo,reghi=regular(M,m,T)
            flo=kb*T*(6*l-3*mh+detlo/2+reglo);fhi=kb*T*(6*h-3*ml+dethi/2+reghi)
            flo=outward(flo,True);fhi=outward(fhi,False)
            assert flo<fhi
            rr.append(dict(T_K=T,lower_eV=str(flo),upper_eV=str(fhi),lower_approx=float(flo),upper_approx=float(fhi)))
            print(rr[-1],flush=True)
        out.append(dict(artifact=r['artifact'],log_tail_upper_approx=float(tail),log_det_lower_approx=float(detlo),log_det_upper_approx=float(dethi),intervals=rr))
    (ROOT/'r007_thermal_bounds.json').write_text(json.dumps(out,indent=2)+'\n')
