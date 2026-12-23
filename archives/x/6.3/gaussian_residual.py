#!/usr/bin/env python3
"""Exact rational interval enclosure of the continuum H^2 expectation.
A posteriori Temple certificate for a fixed finite ECG trial, not a finite
matrix residual. No floating-point decisions enter interval endpoints.
"""
from gaussian_helium import *
from math import comb

def mm(A,B):return tuple(sum(A[2*i+k]*B[2*k+j] for k in range(2)) for i in range(2) for j in range(2))
def tr(A):return A[0]+A[3]
def quad(A,l,r):return sum(l[i]*A[2*i+j]*r[j] for i in range(2) for j in range(2))
def asmat(p):
    a,b,c=mat(p);return a,b,b,c

def ceildiv(n,d):return -((-n)//d)
NTERMS=72
CO=[quantize((F(comb(2*k,k),4**k*(2*k+1)),)*2) for k in range(NTERMS)]

def asin_ratio_square(x):
    # arcsin(sqrt(x))/sqrt(x), 0<=x<1; for x=0 use removable value.
    assert 0<=x<1
    if x==0:return F(1),F(1)
    rlo,rhi=root(1-x)
    ylo=(1-rhi)/2;yhi=(1-rlo)/2
    # clamp exactly using mathematical range 0<=y<=1/2
    yl,yu=quantize((max(F(0),ylo),min(F(1,2),yhi)))
    lo=hi=0
    for cl,ch in reversed(CO):
        lo=cl+lo*yl//P;hi=ch+ceildiv(hi*yu,P)
    hi+=ceildiv(2*P,2**NTERMS)
    zlo=root(2/(1+rhi))[0];zhi=root(2/(1+rlo))[1]
    return mul((F(lo,P),F(hi,P)),(zlo,zhi))

LVS=[(1,0),(0,1),(1,-1)]; CH=[-2,-2,1]

def h2_primitive(p,q):
    A=asmat(p);B=asmat(q);C=tuple(a+b for a,b in zip(A,B));D=C[0]*C[3]-C[1]*C[2]
    K=(C[3]/D,-C[1]/D,-C[2]/D,C[0]/D)
    A2=mm(A,A);B2=mm(B,B)
    # local kinetic means and covariance from Wick's theorem
    ma=3*(tr(A)-tr(mm(A2,K)));mb=3*(tr(B)-tr(mm(B2,K)))
    k2=ma*mb+6*tr(mm(mm(A2,K),mm(B2,K)))
    z=(k2,k2); qs=[quad(K,l,l) for l in LVS]
    KA=mm(mm(K,A2),K);KB=mm(mm(K,B2),K)
    for j,(l,g) in enumerate(zip(LVS,CH)):
        qj=qs[j]
        kr=ma+mb+(quad(KA,l,l)+quad(KB,l,l))/qj
        invr=scale(mul(PIR,invroot(qj)),2)
        z=add(z,scale(invr,g*kr));z=add(z,(2*g*g/qj,)*2)
        for i in range(j):
            r2=quad(K,LVS[i],l)**2/(qs[i]*qj)
            pair=scale(mul(mul(inv(PI),invroot(qs[i]*qj)),asin_ratio_square(r2)),4)
            z=add(z,scale(pair,2*g*CH[i]))
    return mul(scale(invroot(D),1/D),z)

def certify_residual(rec):
    basis=[tuple(map(F,p)) for p in rec['basis']];co=rec['coefficients_integer_common_scale_irrelevant']
    sl=su=ql=qu=0
    for i,p in enumerate(basis):
        for j in range(i+1):
            q=basis[j];w=co[i]*co[j]*(1 if i==j else 2)
            S,_=sym_exact(p,q);Q=add(h2_primitive(p,q),h2_primitive(p,mat_swap(q)))
            s0,s1=quantize(scale(S,w));q0,q1=quantize(scale(Q,w));sl+=s0;su+=s1;ql+=q0;qu+=q1
    assert sl>0
    q=mul((F(ql,P),F(qu,P)),inv((F(sl,P),F(su,P))))
    elo,ehi=map(F,rec['trial_energy_interval_Ha']);assert ehi<F(-5,2) and ehi<0
    v=q[1]-ehi**2;assert v>=0
    low=elo-v/(F(-5,2)-ehi)
    # Combine with previously established exact correlated-exponential lower bound.
    lower=max(low,F(-783,238));D=10**12
    lower=F((lower*D).numerator//(lower*D).denominator,D)
    v=F(ceildiv((v*D).numerator,(v*D).denominator),D)
    print(rec['N'], 'H2',float(q[0]),float(q[1]),'variance<=',float(v),'Temple lower',float(lower),flush=True)
    return {'N':rec['N'],'H2_interval_decimal_Ha2':[float(q[0]),float(q[1])], 'variance_upper_Ha2':str(v),'ground_lower_Ha':str(lower),'ground_upper_Ha':str(ehi),'ground_interval_decimal_Ha':[float(lower),float(ehi)]}
if __name__=='__main__':
    recs=json.loads(Path('gaussian_results.json').read_text()); out=[]
    for r in recs[1:]:
        out.append(certify_residual(r));Path('residual_results.json').write_text(json.dumps(out,indent=2)+'\n')
