from flint import arb, acb, ctx
import sys, flint
ctx.prec=160
j=acb(0,1); p=arb(1)/5; B=arb(23)/10; e=1+100000000*j
center=acb(arb("0.200060904"),arb("0.0000608977136"))
r=arb("0.000001"); A=acb(4355,-4353)
def pieces(u, finite=False):
    q=(p*p-u*u).sqrt()
    k=(u*u-p*p*e).sqrt()
    i1=k.bessel_i(1,scaled=True)
    k1=(k*B).bessel_k(1,scaled=True)
    assert q.real>0 and k.real>0 and abs(i1)>0 and abs(k1)>0
    Zi=j*k/(p*e)*k.bessel_i(0,scaled=True)/i1
    Zo=-j*k/(p*e)*(k*B).bessel_k(0,scaled=True)/k1
    if finite:
        D=B+arb(1)/10
        kext=(u*u-p*p).sqrt()
        assert kext.real>0
        ex1=(kext*D).bessel_k(1,scaled=True)
        assert abs(ex1)>0
        Zex=-j*kext/p*(kext*D).bessel_k(0,scaled=True)/ex1
        d=k*D; b=k*B
        den=d.bessel_i(0,scaled=True)+j*Zex*p*e/k*d.bessel_i(1,scaled=True)
        assert abs(den)>0
        rho=(-2*k*(D-B)).exp()*(-(d.bessel_k(0,scaled=True)-j*Zex*p*e/k*d.bessel_k(1,scaled=True))/den)
        denb=rho*b.bessel_i(1,scaled=True)-b.bessel_k(1,scaled=True)
        assert abs(denb)>0
        Zo=j*k/(p*e)*(rho*b.bessel_i(0,scaled=True)+b.bessel_k(0,scaled=True))/denb
    return q,Zi,Zo
def F(u,finite=False):
    q,Zi,Zo=pieces(u,finite)
    a=q.bessel_j(0)+j*Zi*p/q*q.bessel_j(1)
    b=q.bessel_y(0)+j*Zi*p/q*q.bessel_y(1)
    c=(q*B).bessel_j(0)+j*Zo*p/q*(q*B).bessel_j(1)
    d=(q*B).bessel_y(0)+j*Zo*p/q*(q*B).bessel_y(1)
    return a*d-b*c
# Each case is a separate closed square at a fixed dimensionless frequency.
cases=[
 (100000000, "0.200060904","0.0000608977136","0.000001",4355,-4353),
 (1000000000,"0.20001925943","0.000019258836","0.0000003",13768,-13766),
 (10000000000,"0.200006090367","0.000006090308","0.0000001",43533,-43532),
]
for M,cr,ci,rr,ar,ai in cases:
    e=1+M*j
    center=acb(arb(cr),arb(ci)); r=arb(rr); A=acb(ar,ai)
    print("CASE",M)
    box=center+acb(arb(0,r),arb(0,r))
    # square-root arguments stay off the principal branch cut;
    # nonvanishing denominators on the closed square:
    assert (p*p-box*box).imag<0
    assert (box*box-p*p*e).imag<0
    pieces(box)
    pieces(box,True)
    N=1024
    bound=abs(A)*r
    worst=arb(0); finite_worst=arb(0)
    for k in range(N):
        x=-r+(2*k+1)*r/N
        t=arb(x,r/N)
        for z in [acb(t,r),acb(t,-r),acb(r,t),acb(-r,t)]:
            u=center+z
            err=abs(F(u)-A*z)
            assert err<bound,(k,z,err,bound)
            if err.upper()>worst: worst=err.upper()
            ef=abs(F(u,True)-A*z)
            assert ef<bound,(k,z,ef,bound)
            if ef.upper()>finite_worst: finite_worst=ef.upper()
    print(sys.version, "python-flint",flint.__version__,"precision",ctx.prec)
    print("PASS: 4096 closed contour cells; analytic determinant; one zero counted with multiplicity by Rouche")
    print("max error upper",worst,"linear lower",bound)
    print("PASS: finite outer conductor D=2.4 and evanescent vacuum exterior, one zero in same square")
    print("finite max error upper",finite_worst)
    print("root center",center,"radius",r)
