"""Exact rational polynomial envelope certificate; no external solver."""
from fractions import Fraction as F
from math import comb
import json, platform
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def add(a,b):
    return [ (a[i] if i<len(a) else F(0))+(b[i] if i<len(b) else F(0)) for i in range(max(len(a),len(b))) ]
def scale(a,b): return [b*x for x in a]
def mul(a,b):
    out=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): out[i+j]+=x*y
    return out
def der(a): return [i*a[i] for i in range(1,len(a))]
def integ(a): return [F(0)]+[x/(i+1) for i,x in enumerate(a)]
def val(a,x):
    s=F(0)
    for v in a[::-1]: s=s*x+v
    return s
def bernstein(a):
    n=len(a)-1
    return [sum(a[i]*F(comb(k,i),comb(n,i)) for i in range(k+1)) for k in range(n+1)]
def split(b):
    rows=[b]
    while len(rows[-1])>1: rows.append([(x+y)/2 for x,y in zip(rows[-1],rows[-1][1:])])
    return [r[0] for r in rows],[r[-1] for r in rows[::-1]]
def envelope(a,depth=10):
    bs=[bernstein(a)]
    for _ in range(depth): bs=[z for b in bs for z in split(b)]
    return min(min(b) for b in bs),max(max(b) for b in bs)
def round_up(x,d=18):
    q=10**d;return F(-(-x.numerator*q//x.denominator),q)
def exact(x): return {'decimal':float(x),'fraction':str(x)}
# rates in units of total selected model optical loss gamma (not vacuum Gamma0)
g=F(50000); ki=F(10000); ke=F(10000000); k=ki+ke
h=F(1000); kl=k; gs=F(1,10000); gp=F(1,1000)
Ts=F(1,2); delta=F(1,5000); r=F(1,10000); trans=F(9999,10000)
f=[F(0),F(0),F(16),F(-32),F(16)]; f2=mul(f,f)
geff=1+4*h*h/kl

def design(T,depth=10):
    y=scale(add(scale(der(f),1/T),scale(f,k/2)),1/g)
    y2=mul(y,y)
    ym=8/T/g+k/(2*g)
    assert envelope(y,6)[1]<=ym and envelope(y,6)[0]>=-ym
    bm=2*h*ym/kl
    Dpoly=scale(integ(add(scale(f2,k),scale(y2,geff))),T)
    P=add(add(f2,y2),add(Dpoly,[bm*bm]))
    _,U=envelope(P,depth); U=round_up(U)
    D=val(Dpoly,F(1)); assert U>=D
    A2=(1-delta-gs*T)/U
    # absolute bound for coupling: (A/sqrt(delta))*(|y'/T+y/2+g*f| + h*bm)
    q=add(add(scale(der(y),1/T),scale(y,F(1,2))),scale(f,g))
    lo,hi=envelope(q,depth); qmax=round_up(max(-lo,hi)+h*bm)
    Om2=A2*qmax*qmax/delta
    eta=ke*T*A2*val(integ(f2),F(1))
    return {'T':T,'U':U,'D':D,'A2':A2,'Omega2_upper':Om2,'eta_read':eta,'Pmax_over_D':U/D,'qmax':qmax,'b_unit_max':bm}

if __name__=='__main__':
    rows=[]
    for T in [F(1,100),F(1,50),F(1,25),F(1,20),F(1,10),F(1,5),F(1,2),F(1)]:
        a=design(T,8); rows.append({k:float(v) for k,v in a.items()})
    d=design(F(1,10),12)
    # Lossless delayed reflector with return |r| and matched write = adjoint read.
    feedback=(1-r)/(1+r)
    eta_leg=d['eta_read']*feedback*trans
    pop=eta_leg*eta_leg*(1-gs*Ts)
    # hold-only dephasing; sqrt(pop)>=pop (valid for 0<=pop<=1)
    Favg=(3+pop+2*pop*(1-gp*Ts))/6
    # fixed model arbitrary-control upper (no parasitic mode and no spin loss for optimistic bound)
    beta=ke/(k+k*k/(4*g*g))
    assert pop>F(99,100), (float(pop),rows)
    assert d['Omega2_upper'] < F(200000)**2
    result={'python':platform.python_version(),'rates':{k:exact(v) for k,v in dict(g=g,ki=ki,ke=ke,k=k,h=h,kl=kl,gs=gs,gp=gp,Ts=Ts,r=r,trans=trans,geff=geff,delta=delta).items()},'design':{k:exact(v) for k,v in d.items()},'eta_leg_lower':exact(eta_leg),'cycle_lower':exact(pop),'average_logical_fidelity_lower':exact(Favg),'fixed_port_optimistic_cycle_upper':exact(beta*beta),'cooperativity_intrinsic':exact(4*g*g/ki),'duration_screen':rows,'arithmetic':'Exact Fraction; Bernstein convex hull on 4096 dyadic intervals; outward rounding of upper bounds only.'}
    (ROOT/'r09_certificate.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:(float(v) if isinstance(v,F) else v) for k,v in d.items()},indent=2)); print('cycle lower',float(pop),'fidelity lower',float(Favg),'upper',float(beta**2))
