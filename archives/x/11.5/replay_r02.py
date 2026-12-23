"""Independent replay from finite rational weights; no optimization required."""
import json
from pathlib import Path
from mpmath import iv
iv.dps=60
Q=iv.mpf(199)/200; D=iv.mpf(9)/10; P=iv.pi/2; DEN=10**15
def interval_certificate(z):
    n=len(z); x=[P*int(j)/DEN for j in z]; t=[iv.tan(j) for j in x]
    # sec^2 factors, tail excluding current coordinate
    tail=[iv.mpf(1)]*n; prod=iv.mpf(1)
    for j in range(n-1,-1,-1):
        tail[j]=prod; prod*=1+t[j]**2
    assert iv.ln(prod).b<iv.mpf(1)/2
    wt=[Q**(j-n)/D*tail[j] for j in range(n)]
    f=iv.mpf(0); g=[]
    for j in range(n):
        f+=wt[j]*t[j]**2
        g.append(2*t[j]*(f+wt[j]))
    # Use outward lower endpoint of the smallest derivative, not floating minimum.
    m=min(v.a for v in g)
    lb=(f+P*m-sum((a*b for a,b in zip(g,x)),iv.mpf(0))).a
    S=D*Q**n/prod
    return f,lb,S

w=json.loads(Path('r02_angle_certificates.json').read_text()); assert w['denominator']==DEN
assert set(w['numerators'])==set(map(str,range(18,113)))
assert (D*Q**118).b<iv.mpf('0.5')
assert iv.ln(2*D*Q**18).b<iv.mpf('0.5')
for n in range(113,118): assert (D*Q**n*iv.cos(P/n)**(2*n)).b<iv.mpf('0.5')
rows={}
for n,z in w['numerators'].items():
    assert len(z)==int(n) and all(type(v)==int and v>0 for v in z) and sum(z)==DEN
    rows[int(n)]=interval_certificate(z)
f,lb,S=rows[112]; assert S.a>iv.mpf('0.5')
other=min([((iv.cos(P/17)**(-34)-1)/D).a]+[v[1] for k,v in rows.items() if k!=112]); assert other>f.b
assert (f.b-lb).b<iv.mpf('4.675e-15')
print('PASS: 95 independent rational-witness certificates; N=112, cost interval',lb,f.b)
