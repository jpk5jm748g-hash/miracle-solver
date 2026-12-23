#!/usr/bin/env python3
"""Symmetric explicitly correlated Gaussian Rayleigh-Ritz and rational enclosure.
The eigensolver proposes coefficients; exact rational interval arithmetic checks
only the resulting trial energy, not the completeness of the basis.
"""
from fractions import Fraction as F
from math import isqrt, comb
from itertools import combinations_with_replacement, product
import json
import numpy as np
from scipy.linalg import eigh
from pathlib import Path

# A=(A11,A12,A22), with exp(-a*r1^2-b*r2^2-c*r12^2).
def mat(p):
    a,b,c=p; return a+c,-c,b+c

def mat_swap(p):return (p[1],p[0],p[2])
def data(p,q):
    a,b,c=mat(p); d,e,f=mat(q); U=a+d; V=b+e; W=c+f
    D=U*W-V*V
    # tr(A B C^-1), C^-1=[[W,-V],[-V,U]]/D
    tr=((a*d+b*e)*W-(a*e+b*f+b*d+c*e)*V+(b*e+c*f)*U)/D
    return D,3*tr,(W/D,U/D,(U+W+2*V)/D)

def primitive_float(p,q):
    D,T,qq=data(tuple(map(float,p)),tuple(map(float,q)))
    S=D**(-1.5); H=S*(T+2/np.sqrt(np.pi)*(-2/np.sqrt(qq[0])-2/np.sqrt(qq[1])+1/np.sqrt(qq[2])))
    return S,H

def sym_float(p,q):
    # bra+ket symmetrization = 2 * two primitive integrals (common 2 omitted).
    A=primitive_float(p,q); B=primitive_float(p,mat_swap(q))
    return A[0]+B[0], A[1]+B[1]

# Exact rational interval algebra. sqrt bounds follow integer isqrt, not floating arithmetic.
P=10**36
PI=(F('3.1415926535897932384626433832795028841971'),F('3.1415926535897932384626433832795028841972'))
def add(x,y):return x[0]+y[0],x[1]+y[1]
def scale(x,k):return (x[0]*k,x[1]*k) if k>=0 else (x[1]*k,x[0]*k)
def mul(x,y):
    v=[a*b for a in x for b in y];return min(v),max(v)
def root(x):
    assert x>=0
    z=isqrt((x.numerator*P*P)//x.denominator)
    return F(z,P),F(z+1,P)
def inv(x):
    assert x[0]>0 or x[1]<0
    return 1/x[1],1/x[0]
def invroot(x):return inv(root(x))
def atan_interval(q,n):
    a=sum((F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(n)),F(0))
    b=a+F((-1)**n,(2*n+1)*q**(2*n+1))
    return min(a,b),max(a,b)
pi_machin=add(scale(atan_interval(5,50),16),scale(atan_interval(239,20),-4))
assert PI[0]<pi_machin[0]<=pi_machin[1]<PI[1]
PIR=inv((root(PI[0])[0],root(PI[1])[1]))

def primitive_exact(p,q):
    D,T,qq=data(p,q)
    S=scale(invroot(D),1/D)
    v=add(add(scale(invroot(qq[0]),-2),scale(invroot(qq[1]),-2)),invroot(qq[2]))
    H=mul(S,add((T,T),scale(mul(PIR,v),2)))
    return S,H

def sym_exact(p,q):
    a=primitive_exact(p,q);b=primitive_exact(p,mat_swap(q));return add(a[0],b[0]),add(a[1],b[1])

def quantize(x):
    lo=x[0]*P;hi=x[1]*P
    return lo.numerator//lo.denominator,-((-hi.numerator)//hi.denominator)

def certify(basis,co):
    sl=su=hl=hu=0
    for i,p in enumerate(basis):
        for j in range(i+1):
            q=basis[j]; w=int(co[i])*int(co[j])*(1 if i==j else 2)
            S,H=sym_exact(p,q)
            s0,s1=quantize(scale(S,w));h0,h1=quantize(scale(H,w))
            sl+=s0;su+=s1;hl+=h0;hu+=h1
    assert sl>0
    E=mul((F(hl,P),F(hu,P)),inv((F(sl,P),F(su,P))))
    # outward round to 12 places; assertion is an exact rational test
    D=10**12
    lo=E[0]*D;hi=E[1]*D
    L=F(lo.numerator//lo.denominator,D);U=F(-((-hi.numerator)//hi.denominator),D)
    assert L<=E[0]<=E[1]<=U
    return L,U

def main():
    ex=[F(1,8),F(1,2),F(2),F(8),F(32),F(128)]
    cs=[F(0),F(1,8),F(1,2),F(2),F(8)]
    records=[]
    for ne,nc in [(3,2),(5,4),(6,5)]:
        basis=[(a,b,c) for (a,b),c in product(combinations_with_replacement(ex[:ne],2),cs[:nc])]
        N=len(basis);S=np.empty((N,N));H=S.copy()
        for i,p in enumerate(basis):
            for j in range(i+1):
                ss,hh=sym_float(p,basis[j]);S[i,j]=S[j,i]=ss;H[i,j]=H[j,i]=hh
        norm=1/np.sqrt(S.diagonal());SS=S*norm[:,None]*norm[None,:];HH=H*norm[:,None]*norm[None,:]
        ev,V=eigh(SS);ok=ev>1e-10;X=V[:,ok]/np.sqrt(ev[ok]);e,y=eigh(X.T@HH@X,subset_by_index=[0,0]);v=norm*(X@y[:,0]);v/=np.max(np.abs(v))
        co=[int(round(float(x)*10**12)) for x in v]
        L,U=certify(basis,co)
        records.append({'N':N,'retained_overlap_modes':int(sum(ok)),'float_energy_Ha':float(e[0]),'trial_energy_interval_Ha':[str(L),str(U)],'trial_energy_interval_decimal_Ha':[float(L),float(U)],'variational_upper_bound_Ha':float(U),'basis':[[str(x) for x in p] for p in basis],'coefficients_integer_common_scale_irrelevant':co})
        print(N,e[0],str(L),str(U),flush=True)
    Path('gaussian_results.json').write_text(json.dumps(records,indent=2)+'\n')
if __name__=='__main__':main()
