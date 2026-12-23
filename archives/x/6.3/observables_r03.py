#!/usr/bin/env python3
"""Certified contact/finite-part bounds from frozen trials; coarse interacting Bethe log.
All interval endpoints are rational except the final log, bounded by an atanh series.
"""
from fractions import Fraction as F
import json, math
from pathlib import Path
import sympy as sp
import hylleraas_cert as h
import helium_r03 as r3
import helium_r02 as r2
from gaussian_helium import PI,root,scale,add,inv

def ru(x):return root(x)[1]
def rl(x):return root(x)[0]
def outward(a,b):return [str(h.floor12(a)),str(h.ceil12(b))]
def log_interval(x):
    assert x>0
    k=0
    while x>2:x/=2;k+=1
    while x<1:x*=2;k-=1
    # Outward quantization avoids huge rational denominators without losing rigor.
    q=10**24; j=(x*q).numerator//(x*q).denominator
    def series(y):
        t=(y-1)/(y+1);N=60
        l=sum((2*t**(2*j+1)/F(2*j+1) for j in range(N)),F(0));u=l+2*t**(2*N+1)/(F(2*N+1)*(1-t*t))
        return l,u
    l=series(F(j,q))[0];u=series(F(j+1,q))[1]
    return add((l,u),scale((h.ln2_lo,h.ln2_hi),k))

def araki(fp,den,z):
    p=h.pmul(h.pmul(fp,fp),h.dict_poly(h.w));G={};a=2*z
    for (i,j,k),c in p.items():
        if k%2:continue
        for l in range(i+1):
            m=j+k-1+l;assert m>=0
            G[m]=G.get(m,F(0))+2*c*math.factorial(i)/(F(k+1)*math.factorial(l)*a**(i-l+1)*den)
    g0=G.get(0,F(0));assert g0>=0
    R=sum((v*math.factorial(m-1)/a**m for m,v in G.items() if m),F(0))
    return add((R,R),scale(log_interval(a),-g0)),scale(inv(PI),g0/4)

def calc(path):
    a=json.loads(Path(path).read_text()); z=F(a['zeta']);M=None if a['mass']=='infinite' else F(a['mass']);r3.configure(z);r2.zeta=z
    ex=a['exponents'];co=a['coefficients'];f=sum(int(v)*h.ss**i*h.uu**j*h.tt**k for (i,j,k),v in zip(ex,co));fp=h.dict_poly(f)
    den=h.I(h.pmul(h.pmul(fp,fp),h.dict_poly(h.w))); e=F(a['rayleigh']);v=F(a['variance_upper']);L=F(a['lower']);U=F(a['upper']);beta=F(a['beta'])
    q=min(v/(beta-e)**2,(e-L)/(beta-U));assert 0<=q<1
    A=ru(2*q/(1+rl(1-q)));B=ru(v+(e-L)**2)+abs(L)*A
    c=ru(F(68));X=((c*ru(A)+ru(c*c*A+4*B))/2)**2
    # T is the infinite-mass kinetic energy, even for a finite-mass trial.
    Vnum=-2*h.ss*h.uu*f+h.r1*h.r2*f
    tnum=h.dict_poly(h.Hnum(f)-Vnum);Tnorm=ru(h.norm_h2(tnum)[1]/den)
    # total current squared is twice the nuclear kinetic operator for mass=1.
    Pnum=h.dict_poly(2*(r3.hnum(f,F(1))-h.Hnum(f)))
    P2=h.I(h.pmul(fp,Pnum))/den;assert P2>=0
    m0=(ru(P2)+2*ru(A*X))**2
    # Optimize trace estimate over rational lambda; using squared Fourier weight p^4+lambda^4.
    def trbound(a,b):
        # ||f||<=a, ||Delta_x f||<=b
        cand=[]
        for j in range(1,65):
            lam=F(j,4)
            cand.append(ru((b*b+lam**4*a*a)/(4*rl(F(2))*PI[0]*lam)))
        return min(cand)
    UNd=trbound(A,2*X);UEd=trbound(A,X);UNp=trbound(F(1),2*Tnorm);UEp=trbound(F(1),Tnorm)
    cN=r2.contacts(f,den);AS,cEE=araki(fp,den,z)
    def traceC(C,d):return (max(F(0),rl(C[0])-d)**2,(ru(C[1])+d)**2)
    CN=traceC(cN,UNd);CE=traceC(cEE,UEd) if a['parity']==0 else (F(0),F(0))
    if a['parity']:assert cEE==(F(0),F(0))
    Vd=X/rl(4*PI[0]);Vp=Tnorm/rl(4*PI[0]);
    def bilinear(Af,Bf,Ag,Bg,normprod):
        vals=[]
        for R in [F(1,16),F(1,8),F(1,4),F(1,2),F(1),F(2),F(4)]:
            if a['parity']:
                vals.append(4*PI[1]*Bf*Bg*R+normprod/R**3)
            else:
                lo,hi=log_interval(R);c=max(abs(lo),abs(hi+1)) # 0<=Euler gamma<=1
                vals.append(8*PI[1]*ru(R)*(Bf*Ag+Af*Bg)+normprod/R**3+4*PI[1]*c*Af*Ag)
        return min(vals)
    err=2*bilinear(UEp,Vp,UEd,Vd,A)+bilinear(UEd,Vd,UEd,Vd,A*A)
    AStrue=(AS[0]-err,AS[1]+err)
    if a['parity']:AStrue=(max(F(0),AStrue[0]),AStrue[1])
    D=scale((PI[0]*CN[0],PI[1]*CN[1]),F(8))
    out={'file':path,'mass':a['mass'],'parity':a['parity'],'A':float(A),'X':float(X),'T_trial_norm':float(Tnorm),'P_trial_norm_squared':float(P2),'P_exact_norm_squared_upper':float(m0),'contact_nuclear_trial':list(map(float,cN)),'contact_nuclear_exact':outward(*CN),'contact_nuclear_exact_decimal':list(map(float,CN)),'contact_pair_trial':list(map(float,cEE)),'contact_pair_exact':outward(*CE),'contact_pair_exact_decimal':list(map(float,CE)),'AS_trial':list(map(float,AS)),'AS_exact':outward(*AStrue),'AS_exact_decimal':list(map(float,AStrue)),'AS_error':float(err),'D_exact':outward(*D),'D_exact_decimal':list(map(float,D))}
    # s=14/25, b=7; dual Fourier-Sobolev estimate with p=25/17.
    # The negative part is allowed for the excited triplet (real logarithm).
    Up=UNp+UNd;moment=(6*(40*Up+1)+7*ru(m0))**2
    assert D[0]>0 and moment>0
    low=log_interval(2*D[0]/m0)[0]
    if a['parity']:
        neg=F(5,2)+U # upper bound on E+5/2, below 1/2
        assert 0<neg<F(1,2) and 2*D[0]>m0
        high=((D[1]+neg*m0)*(h.ln2_hi+F(25,11)*log_interval(moment/D[0])[1])+m0/2)/D[0]
    else:
        high=h.ln2_hi+F(25,11)*log_interval(moment/D[0])[1]
    out.update({'moment_36_25_upper':str(h.ceil12(moment)),'moment_36_25_upper_decimal':float(moment),'bethe_log_exact':outward(low,high),'bethe_log_exact_decimal':list(map(float,(low,high))),'scope':'interacting helium, 2|H-E| real Bethe-log convention; coarse bound, no precision prediction'})
    if a['parity']==0 and M is None:
        alpha=F('0.0072973525643');la=log_interval(alpha);coefN=scale(add(add((F(19,30),)*2,scale(la,-2)),(-high,-low)),F(16,3))
        coefEE=add((F(164,15),)*2,scale(la,F(14,3)));coefAS=scale(inv(PI),-F(7,6))
        from gaussian_helium import mul
        E5=add(add(mul(coefN,CN),mul(coefEE,CE)),mul(coefAS,AStrue));freq=scale(E5,alpha**3*2*F('3289841960250000')/10**6)
        out['leading_malpha5_coefficient']=outward(*E5);out['leading_malpha5_MHz_interval']=outward(*freq);out['leading_malpha5_MHz_decimal']=list(map(float,freq))
    print(json.dumps({k:v for k,v in out.items() if k not in ['contact_nuclear_exact','contact_pair_exact','AS_exact','D_exact']},indent=2),flush=True)
    return out
if __name__=='__main__':
    files=['he_r03_14_0_inf_2-1_residual.json','he_r03_14_0_finite_2-1_residual.json','he_r03_14_1_inf_1-1_residual.json','he_r03_12_1_finite_1-1_residual.json']
    out=[]
    for p in files:
        out.append(calc(p));Path('observables_r03_results.json').write_text(json.dumps(out,indent=2)+'\n')
