"""Exact rational enclosures. Standard Python only. Run without -O."""
from fractions import Fraction as F
from math import isqrt, factorial
from functools import lru_cache
from itertools import product
import sys
if not __debug__: raise RuntimeError("Enable assertions")
def p(x,n):
    return sum(x**k/F(factorial(k)) for k in range(n+1))
def e_bounds(x,n=20):
    lo=p(x,n)
    return lo,lo+x**(n+1)/factorial(n+1)/(1-x/(n+2))
def show(label,value):
    print(label, str(value), " approx ", float(value))
print("Python",sys.version)
theta=F(300)*F('1.380649e-23')/F('1.602176634e-19')
th0=F('.02585'); th1=F('.02586')
assert th0<theta<th1
g=F('.32'); om=F('.3'); u=F('.016'); u0=F('.070')
a=1/(2*F('.15')**2)
q=F(1,4*10**9)
assert p(a,42)*q>1
Z3=((1+q)/(1-q))**3
wmin=1/Z3**2
assert 1-wmin<F('0.000000004')
c=2*g*g/om
assert F('.596')<c*wmin-u-u0<c-u-u0<F('.597')
# For shifted 1D sums at integer and half-integer centres.
assert (1+q)/(1-q)<2 and 2/p(a/2,6)/(1-q)<2
assert 8*c/p(F(10),10)<u and a/2-1>10
assert u/p(F(1),5)<F('.006')
assert F('1.15')**2*3<4 and p(F('1.15'),5)*F('.32')>1
assert u**2*((F('1.32')/F('.68'))**3-1)<F('.041')**2
t0=[F('.504'),F('.324'),F('.288')]
low=[16154,10384,9230];high=[16156,10386,9233]
for b,L,H in zip(t0,low,high):
    assert F(L,10**5)<b/e_bounds((g/om)**2)[1]
    assert b/e_bounds((g/om)**2*(2*wmin-1))[0]<F(H,10**5)
# Cosine j*pi/m for m a power of 2, exact outward rounding by integer square roots.
S=10**9
def up_sqrt(x):
    r=isqrt(x)
    return r+int(r*r<x)
@lru_cache(None)
def cosbox(j,m):
    if j==0: return S,S
    if j==m: return -S,-S
    if 2*j==m: return 0,0
    if 2*j>m:
        l,h=cosbox(m-j,m)
        return -h,-l
    l,h=cosbox(j,m//2)
    return isqrt((S+l)*S//2),up_sqrt(((S+h)*S+1)//2)
N=64
def axis(i,j):
    # [-2 t cos left, -2 t cos right], integer units of 1/S eV
    lo,hi=cosbox(j,N)[1],cosbox(j+1,N)[0]
    A=[-2*t*lo for t in (low[i],high[i])]
    B=[-2*t*hi for t in (low[i],high[i])]
    return min(A)//100000,-((-max(B))//100000)
axes=[[axis(i,j) for j in range(N)] for i in range(3)]
ml=6*S//100;mh=18*S//100;D=8*S//100;T=2586*S//100000
def rw(v):
    # P4(v/T) - 1 and P4(v/T) + 1 with a common denominator suppressed
    a=v*(24*T**3+v*(12*T**2+v*(4*T+v)))
    return a,a+48*T**4
def occ(v):
    if v<0: return 0
    a,b=rw(v)
    return S+(S*v*a)//(up_sqrt(v*v+D*D)*b)
def chi(d):
    r=up_sqrt(d*d+D*D)
    a,b=rw(r)
    return (S*S*a)//(2*r*b)
nlo=nhi=ch=0
for x,y,z in product(*axes):
    l=x[0]+y[0]+z[0];h=x[1]+y[1]+z[1]
    nlo+=occ(l-ml);nhi+=occ(mh-h);ch+=chi(max(h-ml,mh-l))
b0=2-F(nlo,N**3*S); b1=F(nhi,N**3*S); mean=F(ch,N**3*S)
show("n(.06) upper",b0);show("n(.18) lower",b1);show("mean chi lower",mean)
assert b0<F('1.267') and b1>F('1.286') and mean>F('1.8612')
ray=F('.596')*mean-F('.006')/(4*th0)
show("Rayleigh quotient lower",ray)
assert ray>F('1.051')
# Gap and curvature constants. Every numerical quantity uses eV as energy unit.
assert 1/(4*th0*F('.596'))<F('4.04')**2
assert F('.041')*F('4.04')<F('.17')
assert (F('.597')+F('.041'))/2<F('.32')
assert 2*sum(F(H,100000)**2 for H in high)<F('.092')
assert p(F('.6')/th1,3)>199
assert F('.6')**2+F('.32')**2==F('.68')**2
assert (F('.99')*F('.6')/F('.68')-F('.092')/F('.6')**2)/2>F('.28')
assert F('.092')+F('.6')**2+F('.32')**2+F('.052')**2<F('.747')**2
I=F('.09230')**2*F('.83')**2/F('.747')**3
J=(F('.006')*F('4.04'))**2/(2*th0)
show("I/delta^2 lower",I);show("J/delta^2 upper",J)
assert I>F('.014') and J<F('.0114') and J<I*F('.91')**2
assert F('.08')*F('.83')/F('1.17')>F('.0567')
assert (F('.08')/F('1.17')/F('.597'))**2>F('.013')
assert F('.014')*F('.09')*(F('.08')/F('1.17'))**2>F('.0000058')
# R26. log 2 < .6932 and 3 exp(-38)<.0008. Pi by alternating Machin series.
assert min(2*t0[0],4*t0[2])>38*th1
assert p(F('.6932'),8)>2 and 3/p(F(38),4)<F('.0008')
def atan_inv(q,m):return sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(m+1))
pi_l=16*atan_inv(5,5)-4*atan_inv(239,4)
pi_h=16*atan_inv(5,4)-4*atan_inv(239,5)
assert pi_l**2>F('9.86')
diff=4*t0[1]-F(7,2)*g*g/om-u-u0/16-2*th1*F('.694')
show('f(0)-f(1) lower',diff)
show('R26 curvature lower',diff*F('9.86'))
assert diff>F('.04506465')
assert diff*F('9.86')>F('.444')
assert 2*t0[1]*(2*pi_h)**2<F('25.583')
print("PASS. Exact inequalities for R21 and R26. Analytic steps are in the note.")
