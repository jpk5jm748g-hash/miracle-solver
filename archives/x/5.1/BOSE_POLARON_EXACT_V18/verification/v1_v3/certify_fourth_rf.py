"""Rigorous rational fourth centered moment certificate for the V1/V2
N=1, 3D separable periodized Gaussian reference model.
No floating point is used in the certificate, only fractions/integers.
"""
from fractions import Fraction as F
import sys, json
from pathlib import Path
from certify_energy import CACHE,D

J=13
q=F(3,8)
r=F(5,8)


def interval_F4():
    c0={k: CACHE[abs(k)][0] if k else 0 for k in range(-J,J+1)}
    c1={k: CACHE[abs(k)][1] if k else 0 for k in range(-J,J+1)}
    L=U=0
    for s in range(-2*J,2*J+1):
        vlo=sum(c0.get(k,0)*c0.get(s-k,0) for k in range(-J,J+1))
        vhi=sum(c1.get(k,0)*c1.get(s-k,0) for k in range(-J,J+1))
        L+=vlo*vlo
        U+=vhi*vhi
    lower=F(L,D**4); upper=F(U,D**4)
    tail_f=2*(r**((J+1)**2))/(1-r**(2*(J+1)+1))
    bound_f=2*sum(F(CACHE[n][1],D) for n in range(1,J+1))
    upper+=4*tail_f*(bound_f+tail_f)**3
    return lower,upper

def interval_S2():
    lo=sum(2*F(CACHE[n][0]**2,D**2) for n in range(1,J+1))
    hi=sum(2*F(CACHE[n][1]**2,D**2) for n in range(1,J+1))
    hi+=2*(q**((J+1)**2))/(1-q**(2*(J+1)+1))
    return lo,hi

def interval_D4():
    lo=sum(n**4 *F(CACHE[n][0]**2,D**2) for n in range(1,J+1))
    hi=sum(n**4 *F(CACHE[n][1]**2,D**2) for n in range(1,J+1))
    a=(J+1)**4*q**((J+1)**2)
    ratio=F((J+2)**4,(J+1)**4)*q**(2*(J+1)+1)
    assert ratio<1
    hi+=a/(1-ratio)
    return lo,hi

def interval_T():
    lo=hi=F(0)
    for j in range(1,J):
        for k in range(1,J+1-j):
            Q=j*j+j*k+k*k
            a,b=CACHE[j]; c,d=CACHE[k]; e,f=CACHE[j+k]
            lo+=Q*F(a*c*e,D**3)
            hi+=Q*F(b*d*f,D**3)
    # If s=j+k >=14, Q=s^2-j*k >= s^2/2 >=7s.
    # Q<=s^2, number of (j,k)>0 at fixed s is s-1;
    # (s-1)*s^2 <s^3<=2^s for all s>=14.
    # e^{-Q} <=(3/8)^Q and hence tail <=sum_{s>=14}(2*(3/8)^7)^s.
    base=2*q**7
    assert base<1
    hi+=base**(J+1)/(1-base)
    return lo,hi


def outward(x, upper=False, digits=12):
    sc=10**digits
    f=x*sc
    k=(-(-f.numerator//f.denominator)) if upper else f.numerator//f.denominator
    return f'{k//sc}.{k%sc:0{digits}d}'


def certify():
    F4=interval_F4(); S2=interval_S2(); D4=interval_D4(); T=interval_T()
    result={}
    for gamma in (1,2,4):
        low=6*gamma**2*D4[0]+24*gamma**3*T[0]+gamma**4*(3*F4[0]+18*S2[0]**2)
        hi=6*gamma**2*D4[1]+24*gamma**3*T[1]+gamma**4*(3*F4[1]+18*S2[1]**2)
        assert low<=hi
        result[str(gamma)]={'gamma':gamma,'central_fourth_lower':outward(low),
                              'central_fourth_upper':outward(hi,True),
                              'interval_width_upper':outward(hi-low,True,15)}
    return {'cutoff':J,'method':'exact integer/Fraction interval arithmetic with uniform Gaussian and geometric tails',
            'formula':'mu4=6*gamma^2*sum(n^4 exp(-n^2))+24*gamma^3*sum((j^2+jk+k^2)exp(-(j^2+jk+k^2)))+gamma^4*(3*<f^4>+18*<f^2>^2), f=2*sum(exp(-n^2/2)cos(nx))',
            'results':result,
            'component_intervals_12digit':{n:[outward(v[0]),outward(v[1],True)] for n,v in [('F4',F4),('S2',S2),('D4',D4),('T',T)]}}

if __name__=='__main__':
    ans=certify()
    print(json.dumps(ans,indent=2))
    if len(sys.argv)>1:
        Path(sys.argv[1]).write_text(json.dumps(ans,indent=2)+'\n')
