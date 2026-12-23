from flint import arb, ctx
import flint, os, platform
ctx.prec = 192
print("Python", platform.python_version(), "FLINT binding", flint.__version__, "SHA", os.getenv("GITHUB_SHA"))
def trans(k):
    x=k*k
    b=(2*x-1).sqrt()
    return 1/(1+x*x/(4*(x-1)*(2*x-1))*(b/2).sin()**2)
# Complete coverage of the normalized frequency interval [1.9,2.1].
# Decimal centers and radius are enclosed by Arb.
for j in range(200):
    k=arb(f"{19005+10*j}/10000", "0.0005")
    t=trans(k)
    assert t > arb("0.80"), (j,t)
    assert t < arb("1.0000000001"), (j,t)
t0=trans(arb(2))
print("Transmission at k=2:",t0)
print("PASS: 200 interval cells, T > 0.80 throughout [1.9,2.1]")
