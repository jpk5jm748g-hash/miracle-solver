"""R6 exact arithmetic certificates; Python standard library only."""
from fractions import Fraction as F
from math import isqrt, factorial
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
import json
from pathlib import Path

def sqrtenclose(x,scale=10**30):
    k=isqrt(x.numerator*scale**2//x.denominator)
    return F(k,scale),F(k+1,scale)
def dec(x,upper=False):
    with localcontext() as c:
        c.prec=18;c.rounding=ROUND_CEILING if upper else ROUND_FLOOR
        return str(Decimal(x.numerator)/Decimal(x.denominator))
def interval(lo,hi):
    assert lo<=hi
    return [dec(lo),dec(hi,True)]
# Robust coupling example: a=1, b=10001, multiplicative fabrication +/-1%.
a,b,l,u=F(1),F(10001),F(99,100),F(101,100)
xl,xh=sqrtenclose(a*b/(l*u)); ql,qh=sqrtenclose(b*l/(a*u))
m=lambda q:(q-1)/(q+1)
robust={'x':interval(xl,xh),'worst_half_diamond':interval(1-m(qh)**2,1-m(ql)**2)}
# Exact rational threshold for a target epsilon: m^2 >=1-eps; q=(1+m)/(1-m).
el,eh=sqrtenclose(F(99,100)); robust['b_over_a_for_1pct']=interval(u/l*((1+el)/(1-el))**2,u/l*((1+eh)/(1-eh))**2)
# Taylor intervals on 0<=z<=1.57 (alternating decreasing after initial cosine term).
def trig(z,n=24):
    assert 0<=z<=F(157,100)
    s=sum(((-1)**j*z**(2*j+1)/factorial(2*j+1) for j in range(n)),F(0))
    c=sum(((-1)**j*z**(2*j)/factorial(2*j) for j in range(n)),F(0))
    sr=z**(2*n+1)/factorial(2*n+1);cr=z**(2*n)/factorial(2*n)
    return s,s+sr,c,c+cr
# For x=100,a=1: z=kT/2, z tan z=s T/2. Roots lie below 1.57 for these slots.
finite=[]
for T in [F(1,100),F(1,20),F(1,10),F(1,2),F(1),F(2)]:
    x=F(100);s=(a+x)/2;v=s*T/2
    def sign(z):
        sl,sh,cl,ch=trig(z)
        lo=z*sl-v*ch;hi=z*sh-v*cl
        return -1 if hi<0 else (1 if lo>0 else 0)
    lo,hi=F(0),F(157,100)
    assert sign(lo)==-1 and sign(hi)==1
    for _ in range(75):
        mid=(lo+hi)/2; sig=sign(mid)
        if sig<0:lo=mid
        elif sig>0:hi=mid
        else:break
    assert sign(lo)==-1 and sign(hi)==1
    kl,kh=2*lo/T,2*hi/T
    f=lambda k:x*x/(4*(s*s+k*k))
    finite.append({'T':str(T),'k':interval(kl,kh),'best_target_projection':interval(f(kh),f(kl)), 'necessary_error':interval(1-f(kl),1-f(kh))})
# Pi enclosure via Machin identity, rational alternating arctan series.
def atan(x,n=30):
    z=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    return z,z+x**(2*n+1)/F(2*n+1)
p1,p2=atan(F(1,5));p3,p4=atan(F(1,239));pl,ph=16*p1-4*p4,16*p2-4*p3
assert F(314159,100000)<pl<ph<F(314160,100000)
# cos monotone on [0,pi/2]. For chain length=1, cos(pi/2)=0 exactly.
def one_minus_cos_div(L):
    if L==1:return F(1),F(1)
    _,_,cl,ch=trig(ph/(L+1));_,_,dl,dh=trig(pl/(L+1))
    return 1-dh,1-cl
pump=[]
for N,K in [(100,1),(100,5),(100,10),(100,50),(1000,10),(1000,100),(20,40)]:
    L=(N+K-1)//K;dl,dh=one_minus_cos_div(L);_,d1=one_minus_cos_div(N)
    ub=min(F(1),ph**2*K**2*d1/8)
    pump.append({'N':N,'uses':K,'chain_length':L,'necessary_half_diamond':interval(dl/2,dh/2),'sine_state_sufficient_upper':dec(ub,True)})
    assert dl/2<=ub
# Exact two-mode rank-deficient dissipation witness (real unitarily transformed basis).
# A=[[-1,1],[-1,0]], P=[[1,-1/2],[-1/2,3/2]] gives A^T P+P A=-I.
A=[[F(-1),F(1)],[F(-1),F(0)]];P=[[F(1),F(-1,2)],[F(-1,2),F(3,2)]]
def tr(M):return list(map(list,zip(*M)))
def mul(X,Y):return [[sum((a*b for a,b in zip(row,col)),F(0)) for col in zip(*Y)] for row in X]
def add(X,Y):return [[a+b for a,b in zip(r,s)] for r,s in zip(X,Y)]
assert add(mul(tr(A),P),mul(P,A))==[[-1,0],[0,-1]]
def pd(M):return M[0][0]>0 and M[0][0]*M[1][1]-M[0][1]**2>0
I=[[F(1),F(0)],[F(0),F(1)]]
assert pd([[P[i][j]-I[i][j]/2 for j in range(2)] for i in range(2)])
assert pd([[2*I[i][j]-P[i][j] for j in range(2)] for i in range(2)])
d=F(1,100);port={'rank_deficient':True,'lyapunov_identity':'A^T P+P A=-I','P_interval':'(1/2)I<P<2I','perturbation_norm':str(d),'uniform_resolvent_upper':dec(4/(1-4*d),True)}
# Published C=12 mapped only to R4 stationary idealized model, not measurement.
physical={'reported_C':12,'fixed_total_linewidth_model_min_error':str(1-F(12,14)**2),'fixed_total_linewidth_model_min_error_decimal':dec(1-F(12,14)**2,True)}
res={'robust':robust,'finite_packet':finite,'shared_pump':pump,'rank_deficient_port':port,'literature_screen':physical,'scope':'exact rational certificates of mathematical models; no physical solver or experiment'}
print(json.dumps(res,indent=2))
