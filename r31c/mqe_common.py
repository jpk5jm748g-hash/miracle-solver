"""Exact rational kernel of the QUENCH R12/R11 scalar MQE certificates (copied from the
archived QUENCH_R13/code/r12_mqe.py and r11_mqe.py; same R01 benchmark constants).
Only Fraction/int arithmetic enters any certificate inequality."""
from fractions import Fraction as Q
from math import factorial, isqrt
B=Q(979,15); b=Q('65.2668'); C=40; K=Q('.02'); D=K/C; R=Q('.00015'); I=1000; Ec=Q('.0001'); L=2
GLOB=Q('3.065'); PI=Q('3.1415926'); IM=1+2*Q(1,2**100)/(1-Q(1,2**100))
def ceilgrid(x,n): return Q((x*n).__ceil__(),n)
def expup(x,n=12):
    assert 0<=x<n+2
    return sum(x**j/factorial(j) for j in range(n+1))+x**(n+1)/factorial(n+1)/(1-x/Q(n+2))
def rootlo(x,n=10**10):
    assert x>=0
    z=x*n*n
    return Q(isqrt(z.numerator//z.denominator),n)
def heat(t):
    assert L*L/(D*t)>100
    return ceilgrid(IM/rootlo(PI*D*t),10**8)
def field(T):
    a=max(Q(0),80*(90-T)); lo,hi=0,150000000
    if not a:return Q('.15'),Q('.15')
    num=(a.numerator*150000)**20; den=a.denominator
    while hi-lo>1:
        j=(lo+hi)//2
        if num*j<=100000*(den*(150000000-j))**20:lo=j
        else:hi=j
    return Q(lo,10**9),Q(hi,10**9)
def gamma_core(z, top):
    """R06 adaptive coefficient on 84<z<=90 (endpoint-concavity test of R05/R06); falls back to top."""
    g=max(Q(0),ceilgrid((I*field(z)[1]-3*(z-B))/(z-b),100000))
    if g>=top:return top
    for T in (Q(84),z):
        E=(3*(T-B)+g*(T-b))/I; rem=I-E/R; a=80*(90-T)
        assert E>0
        if rem>0 and a**20*E/Ec<rem**20:return top
    return g
