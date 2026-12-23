#!/usr/bin/env python3
"""Exact rational-plus-pi^2/ln2 residual integration of Hylleraas trial states.
H is the continuum, fixed-nucleus, nonrelativistic helium Hamiltonian (Hartree).
Double precision proposes a trial; exact interval arithmetic independently
certifies its Rayleigh quotient and full-space Temple lower bound.
"""
import json, math
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
import sympy as sp
from gaussian_helium import PI, add, scale, mul, inv, quantize, P
Z=2; zeta=F(2); ss,uu,tt=sp.symbols('s u t')
r1=(ss+tt)/2;r2=(ss-tt)/2;w=r1*r2*uu

def dict_poly(p):
    return {k:F(v) for k,v in sp.Poly(sp.expand(p),ss,uu,tt).terms() if v}
@lru_cache(None)
def J(i,j,k):
    if k%2:return F(0)
    return F(2, (k+1)*(j+k+2))*math.factorial(i+j+k+2)/(2*zeta)**(i+j+k+3)
def I(poly):return sum((v*J(*k) for k,v in poly.items()),F(0))
def shiftI(poly,a):return sum((v*J(*(i+j for i,j in zip(k,a))) for k,v in poly.items()),F(0))
def Hnum(f):
    ds=lambda x:sp.diff(x,ss)-zeta*x
    dt=lambda x:sp.diff(x,tt)
    du=lambda x:sp.diff(x,uu)
    d1=lambda x:ds(x)+dt(x);d2=lambda x:ds(x)-dt(x)
    return sp.expand(-w*(ds(ds(f))+dt(dt(f))+du(du(f)))-r2*uu*d1(f)-r1*uu*d2(f)-2*r1*r2*du(f)-r2*(ss*tt+uu**2)/2*d1(du(f))-r1*(-ss*tt+uu**2)/2*d2(du(f))-Z*(r1+r2)*uu*f+r1*r2*f)
# exact ln(2) enclosure: 2 atanh(1/3)
ln2_lo=sum((F(2,(2*k+1)*3**(2*k+1)) for k in range(90)),F(0));ln2_hi=ln2_lo+F(2,3**181)*F(9,8)
PI2=mul(PI,PI)
# A triple means rational + rational*ln(2) + rational*pi^2.
@lru_cache(None)
def moment1(k):
    if k==0:return F(0),F(1)
    r,l=moment1(k-1);return F(1,k)-r,-l
@lru_cache(None)
def Jinv(i,j,k):
    if k%2:return (F(0),)*3
    d=i+j+k;assert d>=1
    C=F(8)*math.factorial(d-1)/(2*zeta)**d
    if j==0:
        return (-C*sum((F(1,(2*h+1)**2) for h in range(k//2)),F(0)), F(0), C/8)
    r=sum((moment1(k+h)[0] for h in range(j)),F(0));l=sum((moment1(k+h)[1] for h in range(j)),F(0))
    return C*r/j,C*l/j,F(0)

def pmul(p,q):
    out={}
    for a,v in p.items():
        for b,z in q.items():
            k=tuple(i+j for i,j in zip(a,b));out[k]=out.get(k,F(0))+v*z
    return {k:v for k,v in out.items() if v}
def psum_weight(polys,co):
    out={}
    for p,v in zip(polys,co):
        for k,a in p.items():out[k]=out.get(k,F(0))+v*a
    return {k:v for k,v in out.items() if v}
def norm_h2(Pnum):
    rr=ll=pp=F(0)
    for k,v in pmul(Pnum,Pnum).items():
        a,b,c=Jinv(*k);rr+=v*a;ll+=v*b;pp+=v*c
    return add(add((rr,rr),scale((ln2_lo,ln2_hi),ll)),scale(PI2,pp))

def floor12(q):return F((q*10**12).numerator//(q*10**12).denominator,10**12)
def ceil12(q):return -floor12(-q)

def solve(degree):
    exps=[(i,j,k) for i in range(degree+1) for j in range(degree-i+1) for k in range(0,degree-i-j+1,2)]
    N=len(exps); pol=[ss**i*uu**j*tt**k for i,j,k in exps]
    W=[dict_poly(w*f) for f in pol]; H=[dict_poly(Hnum(f)) for f in pol]
    S=np.empty((N,N));M=np.empty((N,N))
    for i,a in enumerate(exps):
        for j in range(i+1):
            s=shiftI(W[j],a);h=shiftI(H[j],a)
            assert h==shiftI(H[i],exps[j]),(i,j)
            S[i,j]=S[j,i]=float(s);M[i,j]=M[j,i]=float(h)
    n=1/np.sqrt(S.diagonal());SN=S*n[:,None]*n[None,:];MN=M*n[:,None]*n[None,:]
    eig,V=eigh(SN);good=eig>2e-14;X=V[:,good]/np.sqrt(eig[good]);eval,y=eigh(X.T@MN@X,subset_by_index=[0,0]);vec=n*(X@y[:,0]);vec/=max(abs(vec));co=[int(round(v*10**19)) for v in vec]
    f={a:F(v) for a,v in zip(exps,co) if v};Pnum=psum_weight(H,co)
    den=I(pmul(pmul(f,f),dict_poly(w)));assert den>0
    E=I(pmul(f,Pnum))/den
    Q=scale(norm_h2(Pnum),1/den);Vup=Q[1]-E*E;assert Q[0]<=Q[1] and Vup>=0 and E<F(-5,2)
    L=E-Vup/(F(-5,2)-E)
    out={'degree':degree,'basis_size':N,'retained_modes':int(sum(good)),'rayleigh_proposal_Ha':float(eval[0]),'exact_rayleigh':str(E),'variance_upper_Ha2':str(ceil12(Vup)),'variance_upper_decimal_Ha2':float(Vup),'ground_lower_Ha':str(floor12(L)),'ground_upper_Ha':str(ceil12(E)),'ground_interval_decimal_Ha':[float(floor12(L)),float(ceil12(E))],'exponents_s_u_t':[list(a) for a in exps],'coefficients_integer_common_scale_irrelevant':co}
    print(degree,N,float(E),float(Vup),out['ground_interval_decimal_Ha'],flush=True)
    return out
if __name__=='__main__':
    records=[]
    for n in [2,4,6,8]:
        records.append(solve(n));Path('hylleraas_results.json').write_text(json.dumps(records,indent=2)+'\n')
