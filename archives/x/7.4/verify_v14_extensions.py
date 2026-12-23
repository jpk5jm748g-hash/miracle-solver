"""Exact local Clifford/CAR verification and rational transport checks.
No third-party solver, no floating-point algebra for conservation or overlaps.
"""
import json, sys, math
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
Z=(0,0); ONE=(1,0); I=(0,1)
def plus(a,b): return (a[0]+b[0],a[1]+b[1])
def times(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def add(*ps):
    d={}
    for p in ps:
        for k,v in p.items(): d[k]=plus(d.get(k,Z),v)
    return {k:v for k,v in d.items() if v!=Z}
def scl(p,c):
    if isinstance(c,int): c=(c,0)
    return {k:times(c,v) for k,v in p.items() if times(c,v)!=Z}
def mul(p,q):
    d={}
    for a,b in p.items():
        for c,e in q.items():
            x=c; n=0
            while x:
                bit=x&-x; n+=(a>>bit.bit_length()).bit_count(); x^=bit
            v=times(times(b,e),((-1)**(n%2),0)); k=a^c
            d[k]=plus(d.get(k,Z),v)
    return {k:v for k,v in d.items() if v!=Z}
def comm(p,q): return add(mul(p,q),scl(mul(q,p),-1))
def gamma(x,s,z): return {1<<(4*x+2*s+z):ONE}
def c2(x,s,dag=False): return add(gamma(x,s,0),scl(gamma(x,s,1),(0,-1 if dag else 1)))
def n2(x,s): return scl(mul(gamma(x,s,0),gamma(x,s,1)),I)
def hop4(x,y,s): return scl(add(mul(c2(y,s,True),c2(x,s)),mul(c2(x,s,True),c2(y,s))),-1)
def j4(x,y,s): return scl(add(mul(c2(y,s,True),c2(x,s)),scl(mul(c2(x,s,True),c2(y,s)),-1)),I)
def density(x,L=None,tw=False):
    y=x+1; z=x+2
    a=[1,1]; b=[1,1]
    if L is not None:
        if tw: a[1]=-1 if y>=L else 1; b[1]=-1 if z>=L else 1
        y%=L; z%=L
    ht=add(*(scl(hop4(x,y,s),a[s]) for s in range(2)))
    hu=mul(n2(x,0),n2(x,1))
    j=add(*(scl(j4(x,y,s),a[s]) for s in range(2)))
    q0=add(*(scl(j4(x,z,s),-2*b[s]) for s in range(2)))
    q1=add(*(scl(mul(j4(x,y,s),add(n2(x,1-s),n2(y,1-s))),a[s]) for s in range(2)))
    return ht,hu,j,q0,q1 # 4H_t, 4H_U, 4J/t, 8Q_0, 8Q_1

def canonical(p):
    out={}
    for k,v in p.items():
        shift=0
        if k: shift=4*(((k&-k).bit_length()-1)//4)
        key=k>>shift
        out[key]=plus(out.get(key,Z),v)
    return {k:v for k,v in out.items() if v!=Z}
# Q anchor at 3 on an ordinary interval; H anchor 1..6 includes every overlap.
_,_,_,q0,q1=density(3)
ht=add(*(density(x)[0] for x in range(1,7)))
hu=add(*(density(x)[1] for x in range(1,7)))
terms=[comm(ht,q0),add(comm(ht,q1),comm(hu,q0)),comm(hu,q1)]
local=[]
for name,P in zip(('t^3','t^2 U','t U^2'),terms):
    canon=canonical(P)
    local.append(dict(coefficient=name,raw_nonzero_words=len(P),translation_class_residuals=len(canon)))
    assert not canon

def ring(L,tw):
    ds=[density(x,L,tw) for x in range(L)]
    return [add(*(d[i] for d in ds)) for i in range(5)]
ringchecks=[]
for L in (5,6,7,8,9):
    for tw in (False,True):
        h,u,j,a,b=ring(L,tw)
        residuals=[len(comm(h,a)),len(add(comm(h,b),comm(u,a))),len(comm(u,b))]
        assert residuals==[0,0,0]
        ringchecks.append(dict(L=L,spin_exchange_diagonal=tw,residuals=residuals))

def expectation(P,p):
    result=(F(0),F(0))
    for key,coeff in P.items():
        v=(F(coeff[0]),F(coeff[1])); k=key
        while k:
            a=(k&-k).bit_length()-1
            if a%2 or not (k&(1<<(a+1))): v=Z; break
            v=times(v,(0,1-2*p)); k^=(3<<a)
        result=plus(result,v)
    assert result[1]==0
    return F(result[0])
checks=[]
for L in (5,6,7):
    for tw in (False,True):
        _,_,j,a,b=ring(L,tw)
        for p,t,U in ((F(1,3),2,3),(F(2,5),1,-2),(F(1,2),3,4)):
            J=scl(j,t); Q=add(scl(a,t*t),scl(b,t*U))
            m=F(expectation(mul(J,J),p),16*L)
            overlap=F(expectation(mul(J,Q),p),32*L)
            z=F(expectation(mul(Q,Q),p),64*L)
            target=4*t*t*p*(1-p)
            assert m==target and overlap==U*(2*p-1)*m
            assert z==m*(t*t+U*U*(p*p+(1-p)**2))
            checks.append(dict(L=L,twist=tw,p=str(p),t=t,U=U,m=str(m),overlap=str(overlap),Qnorm=str(z),mazur=str(overlap**2/z)))
# Exact Stieltjes identity with possible signed zero-frequency optical term.
response=[]
for eta in (F(1,100),F(1,3),F(2)):
    for k in (F(1,5),F(3),F(8)):
        beta=F(2,3); spectrum=[(F(0),F(7,3)),(F(1),F(3,2)),(F(3),F(1,9))]
        m=sum(w for x,w in spectrum); A=sum(eta*w/(eta*eta+x*x) for x,w in spectrum)
        lhs=beta*A+(k-beta*m)/eta
        rhs=(k-beta*sum(x*x*w/(eta*eta+x*x) for x,w in spectrum))/eta
        assert lhs==rhs
        response.append(dict(eta=str(eta),k=str(k),signed_ward=str(k-beta*m),residual='0'))
result=dict(python=sys.version,method='Exact Gaussian integers and fractions; canonical translation classes on an interval',local_CAR=local,ring_polynomial_checks=ringchecks,trace_checks=checks,weighted_response_checks=response,dc_scope='Interacting decoupled clean chains at sufficiently high T by Mazur and inherited high-T Ward limit; no interacting finite positive dc claimed.')
Path(__file__).with_name('verified_v14_results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'local':local,'ring_checks':len(ringchecks),'trace_checks':len(checks),'weighted_response_checks':len(response),'example':checks[0]},indent=2))
