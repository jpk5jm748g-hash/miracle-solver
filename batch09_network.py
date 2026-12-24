"""Batch 09 certificate: lossless two-port eigenchannel designs (book Sec. 6.1.25, 6.1.35, 6.1.40).
Exact rational check that inf_{|delta|<=B} |S21(i delta)|^2 >= w_cert for explicit
all-pass pairs A1, A2 with S21=(A1-A2)/2, total rate budget G=1, band B=1/4.
Factors (book p. 5462): a_d(s)=(s-d)/(s+d), a_{d,b}(s)=((s-d)^2+b^2)/((s+d)^2+b^2).
Method: on s=i*delta, a factor equals (-1)^k conj(D)/D with D the denominator.
With E = D1*conj(D2) = a + i b (a even, b odd in delta), and n = total number of poles,
|A1-A2|^2/4 = a^2/(a^2+b^2) if n odd, b^2/(a^2+b^2) if n even.
So the claim is P(y) = (1-w)a^2 - w b^2 >= 0 (n odd) on y=delta^2 in [0,B^2].
Positivity is proved by exact Sturm root count plus one sign evaluation. Standard library only.
"""
from fractions import Fraction as F

# complex polynomials in delta: list of (re,im) Fraction coefficient pairs, index = power
def cmul(p,q):
    r=[(F(0),F(0))]*(len(p)+len(q)-1)
    for i,(a,b) in enumerate(p):
        for j,(c,d) in enumerate(q):
            x,y=r[i+j]; r[i+j]=(x+a*c-b*d, y+a*d+b*c)
    return r
def cconj(p): return [(a,-b) for a,b in p]
def den_single(d):   # s+d at s=i delta: d + i delta
    return [(F(d),F(0)),(F(0),F(1))]
def den_pair(d,b):   # (s+d)^2+b^2 = d^2+b^2-delta^2 + 2 i d delta
    return [(F(d)**2+F(b)**2,F(0)),(F(0),2*F(d)),(F(-1),F(0))]
def channel(pairs,singles):
    D=[(F(1),F(0))]; n=0
    for d,b in pairs: D=cmul(D,den_pair(d,b)); n+=2
    for d in singles: D=cmul(D,den_single(d)); n+=1
    return D,n
def radd(p,q):
    m=max(len(p),len(q)); p=p+[F(0)]*(m-len(p)); q=q+[F(0)]*(m-len(q))
    return [x+y for x,y in zip(p,q)]
def rmul(p,q):
    r=[F(0)]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q): r[i+j]+=a*b
    return r
def trim(p):
    while len(p)>1 and p[-1]==0: p=p[:-1]
    return p
def deriv(p): return trim([i*p[i] for i in range(1,len(p))] or [F(0)])
def prem(a,b):
    a=trim(a[:]); b=trim(b)
    while len(a)>=len(b) and any(a):
        c=a[-1]/b[-1]; k=len(a)-len(b)
        for i in range(len(b)): a[i+k]-=c*b[i]
        a=trim(a[:-1]) if a[-1]==0 else trim(a)
    return trim(a)
def ev(p,x):
    r=F(0)
    for c in reversed(p): r=r*x+c
    return r
def sturm(p):
    S=[trim(p),deriv(p)]
    while any(S[-1]) and len(S[-1])>1:
        r=prem(S[-2],S[-1]); S.append([-c for c in r])
        if not any(S[-1]): S.pop(); break
    return S
def changes(S,x):
    v=[ev(s,x) for s in S]; v=[t for t in v if t!=0]
    return sum(1 for i in range(len(v)-1) if v[i]*v[i+1]<0)
def certify(pairs1,singles1,pairs2,singles2,w,B=F(1,4)):
    D1,n1=channel(pairs1,singles1); D2,n2=channel(pairs2,singles2)
    budget=2*(sum(2*F(d) for d,b in pairs1+pairs2)+sum(F(d) for d in singles1+singles2))
    E=cmul(D1,cconj(D2)); a=[x for x,y in E]; b=[y for x,y in E]
    a2=rmul(a,a); b2=rmul(b,b)
    if (n1+n2)%2: P=radd([(1-w)*c for c in a2],[-w*c for c in b2])
    else: P=radd([(1-w)*c for c in b2],[-w*c for c in a2])
    assert all(P[i]==0 for i in range(1,len(P),2))  # even in delta
    Py=trim(P[0::2])                               # polynomial in y=delta^2
    Y=B*B
    S=sturm(Py)
    nroots=changes(S,F(0))-changes(S,Y)            # distinct roots in (0,Y]
    ok = nroots==0 and ev(Py,F(0))>0 and ev(Py,Y)>0
    return budget, len(D1)+len(D2)-2, nroots, ok
if __name__=="__main__":
    # three-state design: A1=a_{d2,b2}, A2=a_{d1}
    d2,b2=F(219,2500),F(1569,5000); d1=F(1,2)-2*d2
    print("3-state", certify([(d2,b2)],[],[],[d1],F(9828,10000)))
    # seven-state design: A1=a_{e1,c1} a_{e2,c2}, A2=a_{e3,c3} a_{e4}
    e1,c1=F(2098,10**6),F(253094,10**6); e2,c2=F(113972,10**6),F(228457,10**6); e3,c3=F(20425,10**6),F(257161,10**6)
    e4=F(1,2)-2*(e1+e2+e3)
    print("e4 =",e4)
    print("7-state", certify([(e1,c1),(e2,c2)],[],[(e3,c3)],[e4],F(9921,10000)))
