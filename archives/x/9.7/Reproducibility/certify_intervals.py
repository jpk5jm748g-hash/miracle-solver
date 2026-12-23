#!/usr/bin/env python3
"""Independent *enclosing* numerical inequality certificate for R47 using interval arithmetic.
I_1: nonnegative power series + geometric tail. K_1: unimodal integral,
interval endpoint Riemann sums and an explicit infinite tail bound.
This is intentionally conservative, unlike ordinary rounded special function calls.
"""
import json
from pathlib import Path
import mpmath as mp
iv=mp.iv
iv.dps=32
P=Path(__file__).resolve().parent

def lower(x): return x.a

def upper(x): return x.b

def as_float(x):
    # x should be singleton bound (x.a==x.b), mp.iv internal converter
    return float(str(x).strip('[]').split(',')[0])

def enclose(low,hi):
    return iv.mpf([str(low).lstrip('[').rstrip(']'),str(hi).lstrip('[').rstrip(']')])

def I1(x,N=110):
    term=x/2
    total=term
    for j in range(N):
        term=term*(x*x/4)/((j+1)*(j+2))
        total=total+term
    ratio=(x*x/4)/((N+2)*(N+3))
    assert upper(ratio) < 1
    nextterm=term*(x*x/4)/((N+1)*(N+2))
    tail=nextterm/(1-ratio)
    return iv.mpf([lower(total),upper(total+tail)])

def K1(x,n=5000,T=8):
    dt=iv.mpf(T)/n
    ts=[iv.mpf(j)*dt for j in range(n+1)]
    fs=[]
    for t in ts:
        c=(iv.exp(t)+iv.exp(-t))/2
        fs.append(c*iv.exp(-x*c))
    sumlo=iv.mpf(0)
    sumhi=iv.mpf(0)
    peak=iv.exp(-1)/x
    for j in range(n):
        t0=ts[j];t1=ts[j+1]
        f0=fs[j];f1=fs[j+1]
        l=min(lower(f0),lower(f1))
        h=max(upper(f0),upper(f1))
        if not (upper(x*(iv.exp(t1)+iv.exp(-t1))/2)<=1 or lower(x*(iv.exp(t0)+iv.exp(-t0))/2)>=1):
            h=max(h,upper(peak))
        sumlo+=l*dt
        sumhi+=h*dt
    # Substitution u=sinh(t): tail <= e^{-x*sinh T}/x.
    tail=iv.exp(-x*(iv.exp(T)-iv.exp(-T))/2)/x
    return iv.mpf([lower(sumlo),upper(sumhi+tail)])

b=iv.mpf('0.5');L=iv.mpf('30');s=iv.mpf('1');R=iv.mpf('20');a=iv.mpf('1');xi=iv.mpf('0.01');Z=iv.mpf('2')
kap=iv.pi/(2*Z)
xs={'b':kap*b,'sminus':kap*(s-xi),'Rplus':kap*(R+a),'L':kap*L}
Is={key:I1(x) for key,x in xs.items()}
Ks={key:K1(x) for key,x in xs.items()}
U=Is['sminus']*Ks['b']-Ks['sminus']*Is['b']
V=Is['L']*Ks['Rplus']-Ks['L']*Is['Rplus']
Den=Is['L']*Ks['b']-Ks['L']*Is['b']
assert lower(U)>0 and lower(V)>0 and lower(Den)>0
g=U*V/Den
x=kap*((R-a)-(s+xi))
tail=iv.sqrt(iv.pi/(4*x))*iv.exp(-2*x)/(1-iv.exp(-x))
c=(s-xi)/(s+xi)
h=iv.cos(kap*a)*iv.cos(kap*xi)
cert=4*a/Z*(c*h*g-tail)
print('Enclosed intervals with guaranteed analytic integration tails:')
for name,y in [('U',U),('V',V),('Den',Den),('g11min',g),('tail',tail),('logical_lower',cert)]:
 print(name, y)
assert lower(cert)>iv.mpf('1e-8'),cert
assert upper(cert)<iv.mpf('1.04e-8'),cert
result={'method':'positive I1 power-series tail and K1=integral exp(-x cosh t) cosh(t) dt by derivative-monotone interval Riemann sums + exp(-x sinh(8))/x tail; mpmath.iv directed interval arithmetic','K1_partition_n':5000,'integration_T':8,'I1_series_terms':111,'strict_lower_gt_1e_minus_8':True,'K1_enclosures':{k:str(v) for k,v in Ks.items()},'g11_interval':str(g),'logical_dimensionless_lower_interval':str(cert),'tail_interval':str(tail),'certificate_passed':True}
(P/'interval_certificate.json').write_text(json.dumps(result,indent=2))
