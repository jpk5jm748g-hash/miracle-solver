#!/usr/bin/env python3
"""Symmetry-resolved continuum spectral enclosure. Only coefficient proposal uses floats."""
import json,sys,math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.linalg import svd,eigh
from scipy.special import roots_laguerre,roots_legendre
import sympy as sp
import hylleraas_cert as h
from gaussian_helium import scale
ss,uu,tt=h.ss,h.uu,h.tt

def configure(z):
    h.zeta=z;h.J.cache_clear();h.Jinv.cache_clear()

def hnum(f,M):
    p=h.Hnum(f)
    if M:
        d1=lambda g:sp.diff(g,ss)+sp.diff(g,tt)-h.zeta*g
        d2=lambda g:sp.diff(g,ss)-sp.diff(g,tt)-h.zeta*g
        p-=(h.w*(d1(d1(f))+d2(d2(f)))+uu*(h.r1*h.r1+h.r2*h.r2-uu*uu)*d1(d2(f))+2*h.r2*uu*d1(f)+2*h.r1*uu*d2(f))/(2*M)
    return sp.expand(p)

def certify(ex,co,M,z,beta):
    configure(z)
    f=sum(int(v)*ss**i*uu**j*tt**k for (i,j,k),v in zip(ex,co));fp=h.dict_poly(f);p=h.dict_poly(hnum(f,M));den=h.I(h.pmul(h.pmul(fp,fp),h.dict_poly(h.w)))
    e=h.I(h.pmul(fp,p))/den;q=scale(h.norm_h2(p),1/den);v=q[1]-e*e
    assert den>0 and v>=0 and e<beta,(float(e),beta)
    L=e-v/(beta-e)
    return f,fp,den,e,v,L

def propose(degree,parity,z,M,target,criterion):
    configure(z)
    ex=[(i,j,k) for i in range(degree+1) for j in range(degree-i+1) for k in range(parity,degree-i-j+1,2)]
    a,wa=roots_laguerre(32);b,wb=roots_legendre(24);c,wc=roots_legendre(24)
    a=a/(2*float(z));wa=wa/(2*float(z));b=(b+1)/2;wb=wb/2
    s,x,t0=np.meshgrid(a,b,c,indexing='ij');u=s*x;t=u*t0
    W=(s*s-t*t)*u/4;wt=np.sqrt(wa[:,None,None]*wb[None,:,None]*wc[None,None,:]*s*u*W).ravel()
    s,u,t,W=(a.ravel() for a in (s,u,t,W));r1=(s+t)/2;r2=(s-t)/2
    powers=[[np.ones_like(s)]+[x**i for i in range(1,degree+1)] for x in (s,u,t)]
    def dmon(i,j,k,a,b,c):
        if i<a or j<b or k<c:return 0.
        return math.prod(math.prod(range(n-d+1,n+1)) for n,d in ((i,a),(j,b),(k,c)))*powers[0][i-a]*powers[1][j-b]*powers[2][k-c]
    A=np.empty((len(s),len(ex)));B=np.empty_like(A);zf=float(z)
    for l,(i,j,k) in enumerate(ex):
        d=lambda a,b,c:dmon(i,j,k,a,b,c)
        f=d(0,0,0);ds=d(1,0,0)-zf*f;dt=d(0,0,1);du=d(0,1,0)
        dss=d(2,0,0)-2*zf*d(1,0,0)+zf*zf*f;dtt=d(0,0,2);duu=d(0,2,0)
        dsu=d(1,1,0)-zf*du;dtu=d(0,1,1)
        d1=ds+dt;d2=ds-dt
        H=-(dss+dtt+duu)-d1/r1-d2/r2-2*du/u-(s*t+u*u)/(2*r1*u)*(dsu+dtu)-(-s*t+u*u)/(2*r2*u)*(dsu-dtu)-2*(1/r1+1/r2)*f+f/u
        if M:
            H-=((2*(dss+dtt))+(r1*r1+r2*r2-u*u)/(r1*r2)*(dss-dtt)+2*d1/r1+2*d2/r2)/(2*float(M))
        A[:,l]=wt*f;B[:,l]=wt*H
    norm=np.linalg.norm(A,axis=0);A/=norm;B/=norm
    U,d,Vt=svd(A,full_matrices=False,check_finite=False);del U
    good=d>1e-10;X=Vt[good,:].T/d[good];AX=A@X;BX=B@X
    if criterion=='residual':
        _,sig,V=svd(BX-target*AX,full_matrices=False,check_finite=False);v=V[-1];obj=sig[-1]**2
    else:
        mat=AX.T@BX;mat=(mat+mat.T)/2
        E,V=eigh(mat,subset_by_index=[0,0]);v=V[:,0];obj=E[0]
    vec=(X@v)/norm;vec/=max(abs(vec));co=[int(round(x*10**23)) for x in vec]
    return ex,co,int(sum(good)),float(obj)

def run_case(degree,parity,z,M,criterion):
    beta=F(-17,8) if parity else -F(67,30)
    target=(-2.17522937823679 if M is None else -2.1750) if parity else (-2.903724377034119 if M is None else -2.9033045577)
    print('start',degree,parity,z,M,criterion,flush=True)
    ex,co,rank,obj=propose(degree,parity,z,M,target,criterion)
    print('proposal',len(ex),rank,obj,flush=True)
    f,fp,den,e,v,L=certify(ex,co,M,z,beta)
    out={'degree':degree,'parity':parity,'zeta':str(z),'mass':str(M) if M else 'infinite','criterion':criterion,'rank':rank,'basis_size':len(ex),'objective':obj,'beta':str(beta),'rayleigh':str(e),'variance_upper':str(v),'variance_decimal':float(v),'lower':str(h.floor12(L)),'upper':str(h.ceil12(e)),'interval':[float(h.floor12(L)),float(h.ceil12(e))],'exponents':ex,'coefficients':co}
    print('certified',out['interval'],float(v),flush=True)
    return out
if __name__=='__main__':
    degree=int(sys.argv[1]);parity=int(sys.argv[2]);M=F('7294.29954171') if sys.argv[3]=='finite' else None;z=F(sys.argv[4]);crit=sys.argv[5]
    out=run_case(degree,parity,z,M,crit)
    Path(f'he_r03_{degree}_{parity}_{"finite" if M else "inf"}_{z.numerator}-{z.denominator}_{crit}.json').write_text(json.dumps(out,indent=2)+'\n')
