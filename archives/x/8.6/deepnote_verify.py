import mpmath as mp
import json
mp.mp.dps=70
x=2*mp.pi/5
def gamma(z):
    return mp.mpf(1) if z==0 else mp.mpf('1.5')*(mp.sin(z)/z+mp.cos(z)/z**2-mp.sin(z)/z**3)
rows=[]
for N in (4,8,12,16,24,32):
    col=[gamma(2*x*mp.sin(mp.pi*j/N)) for j in range(N)]
    ev=[mp.fsum(col[j]*mp.cos(2*mp.pi*m*j/N) for j in range(N)) for m in range(N)]
    bound=N*x**N/mp.factorial(N//2)**2
    assert min(ev)>0 and ev[N//2]<=bound and abs(sum(ev)-N)<mp.mpf('1e-60')
    rows.append(dict(N=N,bright=mp.nstr(ev[0],18),dark=mp.nstr(ev[N//2],18),minimum=mp.nstr(min(ev),18),bound=mp.nstr(bound,18)))
for g in (mp.mpf(1),mp.mpf(10),mp.mpf(100)):
    gam=mp.mpf(1)
    f=lambda k: k/(k+gam)*4*g*g/(4*g*g+k*gam)
    assert abs(f(2*g)-(2*g/(2*g+gam))**2)<mp.mpf('1e-65')
    assert all(f(k)<=f(2*g)+mp.mpf('1e-65') for k in (g/10,g,2*g,5*g,100*g))
print(json.dumps(dict(precision_digits=mp.mp.dps,ring_rows=rows,cavity_optima=[mp.nstr((2*g/(2*g+1))**2,18) for g in (mp.mpf(1),mp.mpf(10),mp.mpf(100))]),indent=2))
