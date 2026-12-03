# Generic, normalized passive transmission-line cascade.
from flint import arb, acb, ctx
import sys, flint
ctx.prec=128
j=acb(0,1); one=acb(1); zero=acb(0)
k=2*arb.pi()*10**8/299792458
Z=arb("49.94"); r=(1+1/arb("2.3"))/(arb(".2")*arb("2.3").log()*10**5)
def mm(A,B):
    return [A[0]*B[0]+A[1]*B[2],A[0]*B[1]+A[1]*B[3],A[2]*B[0]+A[3]*B[2],A[2]*B[1]+A[3]*B[3]]
def mul(a,b):
    A,dA=a;B,dB=b
    return mm(A,B),[x+y for x,y in zip(mm(dA,B),mm(A,dB))]
I=([one,zero,zero,one],[zero]*4)
def power(a,n):
    b=I
    while n:
        if n&1: b=mul(b,a)
        n//=2
        if n: a=mul(a,a)
    return b
def seg(x,L,eps):
    a=j*x+r*(j*x).sqrt(); b=j*x*eps
    da=j+r*j/(2*(j*x).sqrt()); db=j*eps
    q=(a*b).sqrt(); z=(a/b).sqrt()
    assert q.real>0 and q.imag>0 and z.real>0
    dq=(da*b+a*db)/(2*q)
    dz=z*(da/a-db/b)/2
    y=k*L*q; dy=k*L*dq
    ch=y.cosh(); sh=y.sinh()
    c=(z+1/z)/2; d=(1/z-z)/2
    dc=dz*(1-1/z**2)/2; dd=-dz*(1+1/z**2)/2
    return [ch+c*sh,d*sh,-d*sh,ch-c*sh],[sh*dy+dc*sh+c*ch*dy,dd*sh+d*ch*dy,-dd*sh-d*ch*dy,sh*dy-dc*sh-c*ch*dy]
def lump(x,a,series):
    b=j*a/2; v=x*b; sig=-1 if series else 1
    return [1+v,sig*v,-sig*v,1-v],[b,sig*b,-sig*b,-b]
# 20 symmetric five-unit cells and mirrored passive port fixtures.
# All input values are synthetic textbook circuit parameters.
def network(x):
    A=seg(x,arb("2.49975"),arb(1))
    B=seg(x,arb(".0005"),arb("2.1"))
    U=power(mul(mul(A,B),A),20)
    P=lump(x,2*arb.pi()*10**8*arb("2.5e-10")/Z,True)
    Q=lump(x,2*arb.pi()*10**8*arb("2.5e-13")*Z,False)
    M,D=mul(mul(mul(mul(P,Q),U),Q),P)
    assert abs(M[0])>0
    T=abs(1/M[0])**2
    R=abs(M[2]/M[0])**2
    tau=(D[0]/M[0]).imag*10/(2*arb.pi()) # ns at f0=100 MHz
    return T,R,tau
N=65536
for n in range(N):
    x=arb(19)/20+arb(2*n+1)/(20*N)+arb(0,arb(1)/(20*N))
    T,R,tau=network(x)
    assert T>arb(".95") and T<arb("1.04"),(n,T)
    assert R<arb(".001"),(n,R)
    assert tau>arb(320) and tau<arb(350),(n,tau)
print(sys.version, "python-flint",flint.__version__,"precision",ctx.prec)
print("PASS nominal: 65536 closed cells [0.95,1.05], T>0.95, R<0.001, 320<tau_ns<350")
# Phase-independent perturbation norm for broad deterministic tolerance box:
# r<=1e-4, total length=100, total dielectric length<=0.012,
# epsr<=2.2, two series and two shunt fixtures <=0.3 nH/pF.
x=arb("1.05")
b=k*(100*arb(".0001")*x.sqrt()+arb(".012")*x*arb("1.2"))
b+=2*(2*arb.pi()*10**8*x)*(arb("3e-10")/Z+arb("3e-13")*Z)
lower=(-2*b).exp(); reflect=((b.exp()-1)*b.exp())**2
assert b<arb(".10") and lower>arb(".81") and reflect<arb(".014")
print("PASS tolerance:", "B",b,"T lower",lower,"R upper",reflect)
