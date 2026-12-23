#!/usr/bin/env python3
"""Vector dipole resolvent certificates for finite-mass exchange-odd helium.
All accepted matrix integrals, coefficients, and residual endpoints are rational intervals.
Floating linear algebra proposes test functions only.
"""
import json, math, sys, time
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import helium_r04 as r
import hylleraas_cert as h
from gaussian_helium import PI,add,scale,mul,root
from observables_r03 import log_interval,ru,rl,outward
from functools import lru_cache
m=r.oldmul; plus=r.plus; diff=r.diff
s={(1,0,0):F(1)};u={(0,1,0):F(1)};t={(0,0,1):F(1)}
r1=plus((s,F(1,2)),(t,F(1,2)));r2=plus((s,F(1,2)),(t,-F(1,2)));r12=m(r1,r2);w=m(r12,u);r1u=m(r1,u);r2u=m(r2,u)
D11=m(r1,r1);D22=m(r2,r2);D12=plus((D11,F(1,2)),(D22,F(1,2)),(m(u,u),-F(1,2)))
def dotpoly(a,b,fast=False):
    p=r.pmul if fast else m
    return plus((m(p(a[0],b[0]),D11),1),(m(p(a[1],b[1]),D22),1),(m(plus((p(a[0],b[1]),1),(p(a[1],b[0]),1)),D12),1))
def invI(poly):
    a=b=c=F(0)
    for k,v in poly.items():
        x,y,z=h.Jinv(*k);a+=v*x;b+=v*y;c+=v*z
    return add(add((a,a),scale((h.ln2_lo,h.ln2_hi),b)),scale(h.PI2,c))
def deriv(f,z):
    ds=plus((diff(f,0),1),(f,-z));dt=diff(f,2)
    return plus((ds,1),(dt,1)),plus((ds,1),(dt,-1)),diff(f,1)
def current(f,z):
    d1,d2,_=deriv(f,z);return m(r2u,d1),m(r1u,d2)
def Hvec(f,g,z,M):
    a,b,c=deriv(f,z);d,e,q=deriv(g,z);eta=1/M if M else F(0)
    return (plus((r.hnum_dict(f,z,M),1),(m(r2u,a),-1-eta),(m(r12,c),-1),(m(r2u,d),-eta),(m(r12,q),1)),
            plus((r.hnum_dict(g,z,M),1),(m(r1u,b),-eta),(m(r12,c),1),(m(r1u,e),-1-eta),(m(r12,q),-1)))
def Ipair(a,b):return h.I(dotpoly(a,b))
def mat_interval(v,M):
    lo=hi=F(0)
    for i,a in enumerate(v):
        for j in range(i+1):
            x,y=scale(M[i][j],a*v[j]*(1 if i==j else 2));lo+=x;hi+=y
    return lo,hi
def quad(v,M):return sum(v[i]*v[j]*M[i][j]*(1 if i==j else 2) for i in range(len(v)) for j in range(i+1))
def lin(v,b):return sum(x*y for x,y in zip(v,b))
def ilin(v,b):
    a=c=F(0)
    for x,y in zip(v,b):
        l,h=scale(y,x);a+=l;c+=h
    return a,c

def solve(path,obs,degree=4):
    a=json.loads(Path(path).read_text());z=F(a['zeta']);M=None if a['mass']=='infinite' else F(a['mass']);r.r3.configure(z)
    p=a['parity'];e=F(a['rayleigh']);L=F(a['lower']);U=F(a['upper']);beta=F(a['beta']);v=F(a['variance_upper']);q=min(v/(beta-e)**2,(e-L)/(beta-U));A=ru(2*q/(1+rl(1-q)));Y=2*A+ru(4*A*A+e-L);err=2*Y;eps=max(e-L,U-e)
    f={tuple(k):F(v) for k,v in zip(a['exponents'],a['coefficients']) if v};scale0=max(map(abs,f.values()));f={k:v/scale0 for k,v in f.items()}
    den=h.I(m(r.pmul(f,f),w));assert den>0
    J=current(f,z);H0=r.hnum_dict(f,z,None);Pnum=plus((r.hnum_dict(f,z,F(1)),2),(H0,-2));P2=h.I(r.pmul(f,Pnum))/den;assert P2>0
    # Sign of source is immaterial: J=gradient rather than -i gradient.
    basis=[];hb=[]
    for i in range(degree+1):
        for j in range(degree-i+1):
            for k in range(degree-i-j+1):
                x={(i,j,k):F(1)};y={(i,j,k):F((-1)**(p+k))};basis.append((x,y));hb.append(Hvec(x,y,z,M))
    n=len(basis);S=[[F(0)]*n for _ in range(n)];H=[[F(0)]*n for _ in range(n)];Q=[[(F(0),F(0))]*n for _ in range(n)];b=[];c=[]
    for i,x in enumerate(basis):
        b.append(Ipair(x,J));c.append(invI(dotpoly(hb[i],J)))
        for j in range(i+1):
            y=basis[j];S[i][j]=S[j][i]=h.I(m(dotpoly(x,y),w));H[i][j]=H[j][i]=Ipair(x,hb[j]);assert H[i][j]==Ipair(y,hb[i]);Q[i][j]=Q[j][i]=invI(dotpoly(hb[i],hb[j]))
        if i%10==0:print('matrix row',i,'/',n,flush=True)
    print('vector matrix ready',n,'source norm',float(P2),flush=True)
    mlo,mhi=map(F,obs['current_norm_squared']);Dlo,Dhi=map(F,obs['D_exact']);mi=F(obs['TRK_inverse_moment']);gap=F(obs['dipole_gap_lower']);assert gap>0
    # R(q) certificates use trial residual in the full continuum, not projected residual.
    sn=np.array(S,dtype=float);hn=np.array(H,dtype=float);bn=np.array(b,dtype=float);cn=np.array([float((x+y)/2) for x,y in c]);qn=np.array([[float((x+y)/2) for x,y in row] for row in Q]);d=np.sqrt(sn.diagonal());ss=sn/d[:,None]/d[None,:];hh=hn/d[:,None]/d[None,:];bb=bn/d;cc=cn/d;qq=qn/d[:,None]/d[None,:]
    def evalG(k):
        assert k>0
        ell=k-e;v0=np.linalg.solve(hh+float(ell)*ss,bb)/d
        coeff=[F(float(x)) for x in v0];s0=quad(coeff,S);h0=quad(coeff,H);assert s0>=0
        norm=ru(s0/den);R0=(2*lin(coeff,b)-h0-ell*s0)/den
        Eerr=2*err*norm+eps*norm**2
        cr=ilin(coeff,c);sq=mat_interval(coeff,Q)
        resid=(P2+(sq[1]+2*ell*h0+ell*ell*s0-2*(cr[0]+ell*lin(coeff,b)))/den)
        assert resid>=0
        Rlo=max(F(0),R0-Eerr);Rhi=R0+Eerr+(ru(resid)+err+eps*norm)**2/(gap+k)
        gl=max(F(0),mlo-k*Rhi,mlo*mlo/(mlo+k*mi),mlo*gap/(gap+k));gu=min(mhi-k*Rlo,Dhi*mhi/(Dhi+k*mhi));assert gl<=gu,(k,float(gl),float(gu))
        return gl,gu,float(ru(resid))
    # Exact integrated response lower/upper on dyadic subintervals, using convexity.
    # Midpoint Jensen gives lower; endpoint trapezoid upper.
    K=F(128);grid=[F(0)]+[F(2)**j*(1+F(i,4)) for j in range(-5,7) for i in range(4)]+[K]
    G={F(0):(mlo,mhi,0.)};out=[]
    for k in sorted(set(grid[1:]+[(l+r)/2 for l,r in zip(grid,grid[1:])])):
        G[k]=evalG(k);out.append({'k':str(k),'G':outward(*G[k][:2]),'residual_upper':G[k][2]})
    lower=upper=F(0);baseL=baseU=F(0)
    def jensenint(l,r):
        c=mlo*mlo/mi;return c*(log_interval(1+r*mi/mlo)[0]-log_interval(1+l*mi/mlo)[1])
    for l,rr in zip(grid,grid[1:]):
        mid=(l+rr)/2;dx=rr-l
        lower+=max(dx*G[mid][0],jensenint(l,rr));upper+=dx*(G[l][1]+G[rr][1])/2
    # old analytic bound for high k, plus certified force-based lower and upper.
    oldlo,oldhi=map(F,obs['bethe_log_exact']);bestlo=oldlo;besthi=oldhi;bestK=None
    UN=F(obs['nuclear_trace_upper'])
    for ap in [F(1,4),F(3,8),F(7,16),F(15,32),F(31,64)]:
        C0=2/(F(1,2)-ap)
        for j in range(7,23):
            T=F(2)**j
            b0=1-(C0+U)/T
            if b0<=0:continue
            C=(4*UN)**2*PI[1]**3/rl(ap*b0)
            lower2=lower+jensenint(K,T)
            # If force comparison starts at T0 <= T, replace Jensen on high-energy portion.
            for j0 in range(7,j+1):
                T0=F(2)**j0;b1=1-(C0+U)/T0
                if b1<=0:continue
                C1=(4*UN)**2*PI[1]**3/rl(ap*b1)
                lowforce=Dlo*log_interval(T/T0)[0]-2*C1*(1/rl(T0)-1/ru(T))
                lower2=max(lower2,lower+jensenint(K,T0)+lowforce)
            hi=log_interval(2*T)[1]-lower2/Dhi+2*C/(Dlo*rl(T))
            if hi<besthi:besthi=hi;bestK=T
    # Tail nonnegative; upper integral <= integral of Jensen upper for k>=K.
    # At K use min of integrated trapezoid upper and global analytic bound.
    bestlo=max(bestlo,log_interval(2*K)[0]-upper/Dlo)
    assert bestlo<=besthi
    result={'source_file':path,'basis_size':n,'degree':degree,'grid_K':str(K),'wavefunction_current_error_upper':str(h.ceil12(err)),'integrated_G_interval':outward(lower,upper),'old_bethe_interval':outward(oldlo,oldhi),'new_bethe_interval':outward(bestlo,besthi),'best_tail_K':str(bestK),'response':out}
    print('RESULT',result['new_bethe_interval'],[float(x) for x in (bestlo,besthi)],'integration',float(lower),float(upper),flush=True)
    return result
if __name__=='__main__':
    path=sys.argv[1];obs=next(x for x in json.loads(Path(sys.argv[2]).read_text()) if x['file']==path)
    result=solve(path,obs,int(sys.argv[3]) if len(sys.argv)>3 else 4);Path('response_r05_results.json').write_text(json.dumps(result,indent=2)+'\n')
