#!/usr/bin/env python3
"""Outward interval quadrature for local electrostatic p-polarized SiC flux.
Requires IEEE-754 binary64 round-to-nearest for +,-,*,/ and correctly
implemented mpmath.iv for transcendental endpoints. No exp in numpy.
Every grid coordinate is its exact binary64 value; no interval solver claims.
"""
import json, platform, sys
from pathlib import Path
import numpy as np
import mpmath as mp
iv=mp.iv; iv.dps=45
ROOT=Path(__file__).resolve().parent
I=lambda s:iv.mpf(str(s))
D=lambda a:np.nextafter(a,-np.inf)
U=lambda a:np.nextafter(a,np.inf)
def pair(a):return (D(float(a.a)),U(float(a.b)))
def add(a,b):return D(a[0]+b[0]),U(a[1]+b[1])
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
    p=[a[i]*b[j] for i in (0,1) for j in (0,1)]
    return D(np.minimum.reduce(np.broadcast_arrays(*p))),U(np.maximum.reduce(np.broadcast_arrays(*p)))
def sq(a):
    l,h=a; return np.maximum(0,D(np.where((l<=0)&(h>=0),0,np.minimum(l*l,h*h)))),U(np.maximum(l*l,h*h))
def posdiv(a,b):
    assert np.all(b[0]>0)
    return np.maximum(0,D(a[0]/b[1])),U(a[1]/b[0])
def pts(lo,hi,n):return np.linspace(lo,hi,n+1)
def partition(segs):return np.unique(np.concatenate([pts(a,b,n) for a,b,n in segs]))
# Published local SiC Lorentz parameters (Greffet et al. PRL 85,1548).
eps=I('6.7'); t=I('1.495')**2; L=I('1.827')**2; gam=I('.009'); S=eps*(L-t); a=eps+1; b=eps-1
kb=I('1.380649e-23'); h=I('6.62607015e-34'); hb=h/(2*iv.pi); Om=I('1e14'); Th=I(400); Tc=I(300); dT=Th-Tc
A=hb*Om/(kb*Th); B=hb*Om/(kb*Tc); W=hb*Om/(kb*dT)
ss=t+S/a; R=b/a+(2*S/a**2)/(gam*iv.sqrt(ss-gam**2/4))
# ΔΘ/(k_B ΔT) is monotone decreasing in x; endpoint evaluations suffice.
def weight(x):
    if x==0:return (1.,1.)
    q=iv.mpf(float(x)); return pair(W*q*(1/(iv.exp(A*q)-1)-1/(iv.exp(B*q)-1)))
def enclose(n):
    xs=partition([(0,1.4,80*n),(1.4,1.92,420*n),(1.92,4,100*n),(4,20,80*n)])
    ys=partition([(0,7,240*n),(7,12,60*n),(12,20,30*n)])
    X=iv.mpf(float(xs[-1])); Y=iv.mpf(float(ys[-1])); assert (R**2*iv.exp(-2*Y)).b < I('.5')
    wy=np.array([pair((iv.mpf(float(ys[j+1]))**2-iv.mpf(float(ys[j]))**2)/2) for j in range(len(ys)-1)])
    ue=np.array([pair(iv.exp(-iv.mpf(float(y)))) for y in ys]); u=(ue[1:,0][None,:],ue[:-1,1][None,:]);
    ww=np.array([weight(x) for x in xs]); wx=(ww[1:,0],ww[:-1,1]);
    assert np.all(wx[0]>=0)
    lo=0.; hi=0.; N=(len(xs)-1)*(len(ys)-1)
    ap,bp,sp,tp,gp=map(pair,[a,b,S,t,gam]); one=(1.,1.); four=(4.,4.)
    for l in range(0,len(xs)-1,80):
        z=min(l+80,len(xs)-1); x=(xs[l:z,None],xs[l+1:z+1,None]); dx=(D(xs[l+1:z+1,None]-xs[l:z,None]),U(xs[l+1:z+1,None]-xs[l:z,None]));
        tt=sub(tp,sq(x)); gx=mul(gp,x); den=one
        for sign in [-1,1]:
            v=u if sign==1 else neg(u); C=add(ap,mul(bp,v)); H=mul(sp,add(one,v)); re=add(mul(C,tt),H); im=mul(C,gx); den=mul(den,add(sq(re),sq(im)))
        num=mul(four,sq(mul(mul((2.,2.),sp),mul(gx,u))))
        tau=posdiv(num,den); tau=(np.minimum(1,tau[0]),np.minimum(1,tau[1]));
        v=mul(mul(mul(tau,(wx[0][l:z,None],wx[1][l:z,None])),dx),(wy[:,0][None,:],wy[:,1][None,:]));
        lo+=float(np.sum(np.maximum(0,v[0])));hi+=float(np.sum(v[1]));
    # Nonnegative sums: bound every reduction order by a conservative (N+chunks+8)u.
    # All retained sums are normal; zero/subnormal contributions are negligible by the
    # additive bound of N * minimum subnormal included below.
    err=I(int(N+len(xs)+8))*I('2.220446049250313080847263336181640625e-16'); tiny=2*iv.mpf(2)**(-1074)*I(int(N+len(xs)+8));
    Lint=(iv.mpf(lo)-tiny)/(1+err); Uint=(iv.mpf(hi)+tiny)/(1-err)
    tailY=16*R**2*iv.exp(-2*Y)*(Y/2+I('.25'))
    allW=iv.pi**2/6*kb*(Th+Tc)/(hb*Om)
    tailX=W*iv.exp(-A*X)*(X/A+1/A**2)/(1-iv.exp(-A*X))
    tail=tailY*allW+tailX*Y**2/2 # disjoint tails y>Y all x and x>X,y<=Y
    pref=Om*kb*dT/(4*iv.pi**2*I('1e-8')**2)
    low=(pref*Lint).a; high=(pref*(Uint+tail)).b
    return dict(multiplier=n,cells=int(N),flux_10nm_W_m2_interval=[D(float(low)),U(float(high))],dimensionless_interior=[D(float(Lint.a)),U(float(Uint.b))],tail_upper_W_m2=U(float((pref*tail).b)),R_upper=U(float(R.b)))
if __name__=='__main__':
    out={'scope':'local electrostatic p contribution only; no retarded full-wave certificate or material uncertainty','environment':{'python':sys.version,'numpy':np.__version__,'mpmath':mp.__version__,'platform':platform.platform()},'certificates':[]}
    for n in [1,2,4,8,16]:
        row=enclose(n); print(json.dumps(row),flush=True);out['certificates'].append(row)
    (ROOT/'qs_certificate_v4.json').write_text(json.dumps(out,indent=2)+'\n')
