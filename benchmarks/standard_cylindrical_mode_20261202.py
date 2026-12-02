from flint import arb, acb, ctx
import sys, flint
ctx.prec=160
j=acb(0,1); p=arb(1)/5; B=arb(23)/10; e=1+100000000*j
center=acb(arb("0.200060904"),arb("0.0000608977136"))
r=arb("0.000001"); A=acb(4355,-4353)
def pieces(u):
    q=(p*p-u*u).sqrt()
    k=(u*u-p*p*e).sqrt()
    i1=k.bessel_i(1,scaled=True)
    k1=(k*B).bessel_k(1,scaled=True)
    assert q.real>0 and k.real>0 and abs(i1)>0 and abs(k1)>0
    Zi=j*k/(p*e)*k.bessel_i(0,scaled=True)/i1
    Zo=-j*k/(p*e)*(k*B).bessel_k(0,scaled=True)/k1
    return q,Zi,Zo
def F(u):
    q,Zi,Zo=pieces(u)
    a=q.bessel_j(0)+j*Zi*p/q*q.bessel_j(1)
    b=q.bessel_y(0)+j*Zi*p/q*q.bessel_y(1)
    c=(q*B).bessel_j(0)+j*Zo*p/q*(q*B).bessel_j(1)
    d=(q*B).bessel_y(0)+j*Zo*p/q*(q*B).bessel_y(1)
    return a*d-b*c
box=center+acb(arb(0,r),arb(0,r))
# square-root arguments stay off the principal branch cut;
# nonvanishing denominators on the closed square:
assert (p*p-box*box).imag<0
assert (box*box-p*p*e).imag<0
pieces(box)
N=1024
bound=abs(A)*r
worst=arb(0)
for k in range(N):
    x=-r+(2*k+1)*r/N
    t=arb(x,r/N)
    for z in [acb(t,r),acb(t,-r),acb(r,t),acb(-r,t)]:
        u=center+z
        err=abs(F(u)-A*z)
        assert err<bound,(k,z,err,bound)
        if err.upper()>worst: worst=err.upper()
print(sys.version, "python-flint",flint.__version__,"precision",ctx.prec)
print("PASS: 4096 closed contour cells; analytic determinant; one zero counted with multiplicity by Rouche")
print("max error upper",worst,"linear lower",bound)
print("root square: Re=[0.200059904,0.200061904], Im=[0.0000598977136,0.0000618977136]")
