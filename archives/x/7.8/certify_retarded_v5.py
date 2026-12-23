#!/usr/bin/env python3
"""Outward enclosures for the full retarded evanescent planar Lorentz model.
Propagating contribution bounded by [0, Stefan-Boltzmann flux].
Same arithmetic assumptions as certify_qs_v4.py plus correctly rounded sqrt.
"""
from certify_qs_v4 import *
import time, math
c=I(299792458); gap=I('1e-8'); alpha=Om*gap/c
Y=I(24); X=I(20); W=hb*Om/(kb*dT)
M=I(120); R0=I(12001)
assert (b+S/(gam*iv.sqrt(t-gam**2/4))).b < I(600)
assert (2/(1+R)).a > I('.1')
assert (I(600)/M**2).b < I('.05')
assert (M*alpha*X).b < Y
assert (R0**2*iv.exp(-2*Y)).b < I('.5')
allW=iv.pi**2/6*kb*(Th+Tc)/(hb*Om)
tailY=32*R0**2*iv.exp(-2*Y)*(Y/2+I('.25'))*allW
def moment(n):
    return iv.exp(-A*X)*sum(I(math.factorial(n)//math.factorial(n-j))*X**(n-j)/A**(j+1) for j in range(n+1))
tailX=W/(1-iv.exp(-A*X))*(Y**2*moment(1)+2*Y*M*alpha*moment(2)+(M*alpha)**2*moment(3))
pref=Om*kb*dT/(4*iv.pi**2*gap**2)
bb=2*iv.pi**5*kb**4/(15*h**3*c**2)*(Th**4-Tc**4)
def div_signed(a,b):return mul(a,(D(1/b[1]),U(1/b[0])))
def sqrt_pos(a):return (np.maximum(0,D(np.sqrt(np.maximum(0,a[0])))),U(np.sqrt(np.maximum(0,a[1]))))
def cabs2(a,b):return add(sq(a),sq(b))
def one_pol(ar,ai,zr,zi,y,u):
    # N=a*y-z,D=a*y+z; z=zr-i*zi, zi>=0
    yr=mul(ar,y); yi=mul(ai,y); one=(1.,1.)
    pm=sub(one,u); pp=add(one,u); pm=(np.maximum(0,pm[0]),pm[1]);
    d1=cabs2(add(mul(pm,yr),mul(pp,zr)),sub(mul(pm,yi),mul(pp,zi)))
    d2=cabs2(add(mul(pp,yr),mul(pm,zr)),sub(mul(pp,yi),mul(pm,zi)))
    den=mul(d1,d2)
    num=mul((16.,16.),sq(mul(mul(y,u),add(mul(ai,zr),mul(ar,zi)))))
    valid=den[0]>0
    safe=(np.where(valid,den[0],1.),np.where(valid,den[1],1.))
    q=posdiv(num,safe)
    return np.where(valid,np.minimum(1,q[0]),0.),np.where(valid,np.minimum(1,q[1]),1.)
def enclose_full(n):
    xs=partition([(0,1.4,70*n),(1.4,1.92,420*n),(1.92,4,90*n),(4,20,60*n)])
    ys=partition([(0,.1,40*n),(.1,7,240*n),(7,12,60*n),(12,24,30*n)])
    wy=np.array([pair((iv.mpf(float(ys[j+1]))**2-iv.mpf(float(ys[j]))**2)/2) for j in range(len(ys)-1)])
    ue=np.array([pair(iv.exp(-iv.mpf(float(y)))) for y in ys]); u=(ue[1:,0][None,:],ue[:-1,1][None,:]);
    ww=np.array([weight(x) for x in xs]); wx=(ww[1:,0],ww[:-1,1]);
    ep,sp,tp,gp,al=map(pair,[eps,S,t,gam,alpha]); one=(1.,1.); zero=(0.,0.);
    y=(ys[:-1][None,:],ys[1:][None,:]); y2=sq(y)
    lo=np.zeros(2); hi=np.zeros(2); N=(len(xs)-1)*(len(ys)-1)
    for l in range(0,len(xs)-1,48):
        z=min(l+48,len(xs)-1); x=(xs[l:z,None],xs[l+1:z+1,None]); dx=(D(xs[l+1:z+1,None]-xs[l:z,None]),U(xs[l+1:z+1,None]-xs[l:z,None]));
        tt=sub(tp,sq(x)); gx=mul(gp,x); den=add(sq(tt),sq(gx)); assert np.all(den[0]>0)
        er=add(ep,div_signed(mul(sp,tt),den)); ei=posdiv(mul(sp,gx),den)
        a2=sq(mul(al,x)); zr2=add(y2,mul(sub(one,er),a2)); zim=mul(ei,a2)
        mod=sqrt_pos(cabs2(zr2,zim)); zr=sqrt_pos(mul((.5,.5),add(mod,zr2))); zi=sqrt_pos(mul((.5,.5),sub(mod,zr2)))
        # The square-root cancellation in zi is removed by 2*zr*zi=zim.
        mask=zr[0]>0
        zsafe=(np.where(mask,zr[0],1.),np.where(mask,zr[1],1.))
        zi2=posdiv(zim,mul((2.,2.),zsafe)); zi=(np.where(mask,np.maximum(zi[0],zi2[0]),zi[0]),np.where(mask,np.minimum(zi[1],zi2[1]),zi[1]))
        # For p waves, multiply D and N by the Lorentz denominator D0.
        # Im[(E_num*y-z*D0)conj(E_num*y+z*D0)] = 2*y*Im(E_num*conj(z*D0)).
        # Im(E_num*conj(z*D0))=S*gx*zr+(eps*|D0|^2+S*tt)*zi.
        epr=add(mul(ep,tt),sp); epi=neg(mul(ep,gx));
        zdr=sub(mul(tt,zr),mul(gx,zi)); zdi=neg(add(mul(tt,zi),mul(gx,zr)))
        yr=mul(epr,y); yi=mul(epi,y); pm=sub(one,u); pp=add(one,u); pm=(np.maximum(0,pm[0]),pm[1]);
        d1=cabs2(add(mul(pm,yr),mul(pp,zdr)),add(mul(pm,yi),mul(pp,zdi)))
        d2=cabs2(add(mul(pp,yr),mul(pm,zdr)),add(mul(pp,yi),mul(pm,zdi)))
        dp=mul(d1,d2); nump=mul((16.,16.),sq(mul(mul(y,u),add(mul(mul(sp,gx),zr),mul(add(mul(ep,den),mul(sp,tt)),zi)))))
        valid=dp[0]>0; safe=(np.where(valid,dp[0],1.),np.where(valid,dp[1],1.)); qp=posdiv(nump,safe)
        taup=(np.where(valid,np.minimum(1,qp[0]),0.),np.where(valid,np.minimum(1,qp[1]),1.))
        for j,tau in enumerate([one_pol(one,zero,zr,zi,y,u),taup]):
            v=mul(mul(mul(tau,(wx[0][l:z,None],wx[1][l:z,None])),dx),(wy[:,0][None,:],wy[:,1][None,:]));
            lo[j]+=float(np.sum(np.maximum(0,v[0]))); hi[j]+=float(np.sum(v[1]));
    # Bound arbitrary order of nonnegative floating-point summation (conservative).
    err=I(int(N+len(xs)+8))*I('2.220446049250313080847263336181640625e-16'); tiny=2*iv.mpf(2)**(-1074)*I(int(N+len(xs)+8));
    rows=[]
    for L,H in zip(lo,hi):
        low=(pref*(iv.mpf(float(L))-tiny)/(1+err)).a; high=(pref*(iv.mpf(float(H))+tiny)/(1-err)).b
        rows.append([D(float(low)),U(float(high))])
    totlo=sum(iv.mpf(float(r[0])) for r in rows)
    tothi=sum(iv.mpf(float(r[1])) for r in rows)+pref*(tailY+tailX)+bb
    return dict(multiplier=n,cells=int(N),interior_s_p_W_m2=rows,full_retarded_W_m2=[D(float(totlo.a)),U(float(tothi.b))],evanescent_tail_upper_W_m2=U(float((pref*(tailY+tailX)).b)),propagating_upper_W_m2=U(float(bb.b)))
if __name__=='__main__':
    out={'scope':'fixed local SiC retarded two-half-space Fresnel model; not nonlocal, no material uncertainty','environment':{'python':sys.version,'numpy':np.__version__,'mpmath':mp.__version__,'platform':platform.platform()},'certificates':[]}
    for n in map(int,sys.argv[1:] or [1,2,4,8]):
        start=time.time(); row=enclose_full(n); row['seconds']=time.time()-start; print(json.dumps(row),flush=True);out['certificates'].append(row)
        (ROOT/'retarded_certificate_v5.json').write_text(json.dumps(out,indent=2)+'\n')
