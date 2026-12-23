from flint import arb,ctx
import flint,os,platform
ctx.prec=192
print("Python",platform.python_version(),"python-flint",flint.__version__,"SHA",os.environ["GITHUB_SHA"])
def T(f,sgn):
    denom=1-f*f+sgn*arb(3)/20*f
    assert denom>0
    ep=arb(3)/2+(arb(1)/10)/denom
    n=ep.sqrt()
    return 1/(1+((n-1/n)/2)**2*(4*arb.pi()*f*n).sin()**2)
print("T at 0.8",T(arb(4)/5,-1),T(arb(4)/5,1))
for j in range(200):
    f=arb(str(15801+2*j))/20000+arb(0,"0.00005")
    a,b=T(f,-1),T(f,1)
    assert a>arb("0.89") and b>arb("0.96"),(j,a,b)
    assert b-a>arb("0.055"),(j,b-a)
print("PASS: 200 interval cells covering [0.79,0.81]; T_minus>0.89; T_plus>0.96; contrast>0.055")
