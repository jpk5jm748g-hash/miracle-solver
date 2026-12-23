"""R04 local proposals and replayable exact/interval certificates. No remote solver."""
import json, math, platform
from fractions import Fraction as F
import numpy as np
import scipy
from scipy.optimize import linprog
from scipy.special import erfcx
from mpmath import iv, mp
from pathlib import Path
iv.dps=65; mp.dps=65
# 2x2 real symmetric matrices stored as (00,01,11). Real sufficient by conjugation.
N=3; QR=F(97,100); QS=F(91,100); D=F(9,10); P=F(1,10)
G0=(F(1),F(1),F(1)); I=(F(1),F(0),F(1)); C=(F(0),F(0),F(1)); Z=(F(0),)*3
add=lambda a,b:tuple(x+y for x,y in zip(a,b))
scale=lambda a,b:tuple(x*b for x in a)
sub=lambda a,b:add(a,scale(b,-1))
tr=lambda a,b:a[0]*b[0]+2*a[1]*b[1]+a[2]*b[2]
project=lambda a:(a[0],0*a[1],0*a[2])
psd=lambda a:a[0]>=0 and a[2]>=0 and a[0]*a[2]>=a[1]*a[1]
def primal(v):
    G=G0; K=Z; A=0; mats=[]
    for j in range(N):
        if j==0: R=scale(G0,v[0]); S=scale(G0,v[1]); E=scale(G0,1-v[0]-v[1]); mats.extend([(v[0],0*v[0],v[0]),(v[1],0*v[1],v[1]),(1-v[0]-v[1],0*v[0],1-v[0]-v[1])])
        else:
            k=2+6*(j-1); R=tuple(v[k:k+3]); S=tuple(v[k+3:k+6]); E=sub(sub(G,R),S); mats.extend([R,S,E])
        K=add(K,scale(E,D)); A+=S[2]; G=add(scale(R,QR),scale(project(S),QS))
    K=add(K,scale(G,D)); mats.append(sub(K,scale(C,P)))
    return A,mats,K

def dual(v):
    W=tuple(v[:3]); Y=[tuple(v[3+3*j:6+3*j]) for j in range(N)]+[scale(W,D)]; mats=[W]
    for j in range(N): mats.extend([sub(Y[j],scale(Y[j+1],QR)),sub(add(C,Y[j]),scale(project(Y[j+1]),QS)),sub(Y[j],scale(W,D))])
    return P*W[2]-tr(Y[0],G0),mats

def strict_primal():
    G=G0; v=[F(1,3),F(1,3)]
    for j in range(N):
        R=S=scale(G,F(1,3));
        if j: v.extend(R+S)
        G=add(scale(R,QR),scale(project(S),QS))
    assert all(psd(m) and m[0]*m[2]>m[1]*m[1] for m in primal(v)[1]);return v

def strict_dual():
    v=list(I)
    for j in range(N):v.extend(scale(I,N-j+1))
    assert all(psd(m) and m[0]*m[2]>m[1]*m[1] for m in dual(v)[1]);return v

def lp_proposal(fun,n,sign):
    f0,m0,*_=fun([0.]*n); m0=np.array(m0,float); c=[]; ms=[]
    for i in range(n):
        e=[0.]*n;e[i]=1.; f,m,*_=fun(e); c.append(float(f-f0)); ms.append(np.array(m,float)-m0)
    ms=np.array(ms).transpose(1,2,0); c=np.array(c)*sign; A=[]; b=[]
    def cut(j,u):
        w=np.array([u[0]**2,2*u[0]*u[1],u[1]**2]); A.append(-w@ms[j]);b.append(w@m0[j])
    for j in range(len(m0)):
        for t in np.linspace(0,np.pi,32,endpoint=False):cut(j,[np.cos(t),np.sin(t)])
    for step in range(50):
        z=linprog(c,A_ub=np.array(A),b_ub=np.array(b),bounds=[(-1e4,1e4)]*n,method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
        assert z.success,z.message
        vals=fun(z.x)[1];bad=0
        for j,(a,b1,c1) in enumerate(vals):
            ev,V=np.linalg.eigh([[float(a),float(b1)],[float(b1),float(c1)]])
            if ev[0]<-3e-9:cut(j,V[:,0]);bad+=1
        if not bad:break
    return z.x,step+1

def rationalize(fun,x,base):
    v=[F(str(float(z))).limit_denominator(10**11) for z in x]
    for k in range(0,13):
        a=F(0) if k==0 else F(10**(k-1),10**12)
        y=[(1-a)*u+a*b for u,b in zip(v,base)]
        if all(psd(m) for m in fun(y)[1]):return y,a
    raise AssertionError('could not certify')

def exact_control():
    vp,ip=lp_proposal(primal,2+6*(N-1),1);vd,id=lp_proposal(dual,3*(N+1),-1)
    p,ap=rationalize(primal,vp,strict_primal()); d,ad=rationalize(dual,vd,strict_dual())
    u,_,K=primal(p); l,_=dual(d); assert 0<=l<=u and u-l<F(1,10000)
    w={'primal':list(map(str,p)),'dual':list(map(str,d)),'lower':str(l),'upper':str(u),'gap':str(u-l),'lower_float':float(l),'upper_float':float(u),'gap_float':float(u-l),'iterations':[ip,id],'mix':[str(ap),str(ad)],'success_target':str(P),'N':N,'q_r':str(QR),'q_s':str(QS),'d':str(D)}
    print('PASS exact rational SDP primal/dual',float(l),float(u),float(u-l),flush=True);return w

def c_iv(z):return iv.mpc(iv.mpf(str(z.real)),iv.mpf(str(z.imag)))
def ir(f):return iv.mpf(f.numerator)/f.denominator
# Exact polynomial series enclosure for TE l=1, |a|<=1, at s=1. Tail bounded by geometric series.
def radial_iv(a,J=24):
    assert abs(a).b<=1
    y=iv.mpc(1); yp=iv.mpc(0); term=iv.mpc(1)
    for n in range(1,J+1):term*= -a/(2*n*(2*n+3));y+=term;yp+=2*n*term
    # using 1/(10^n n!) bound, subsequent ratios <= 1/10 for both series
    ey=ir(F(2,10**(J+1)*math.factorial(J+1))); ep=2*(J+1)*ey
    y+=iv.mpc(iv.mpf([-1,1])*ey,iv.mpf([-1,1])*ey);yp+=iv.mpc(iv.mpf([-1,1])*ep,iv.mpf([-1,1])*ep)
    return 2+yp/y

def radial_mp(a,J=45):
    y=mp.mpc(1);yp=mp.mpc(0);term=mp.mpc(1)
    for n in range(1,J+1):term*= -a/(2*n*(2*n+3));y+=term;yp+=2*n*term
    return 2+yp/y

def ext_iv(x):
    p=iv.sin(x)/x-iv.cos(x); pp=iv.cos(x)/x-iv.sin(x)/x**2+iv.sin(x)
    c=-iv.cos(x)/x-iv.sin(x); cp=iv.sin(x)/x+iv.cos(x)/x**2-iv.cos(x)
    return p,pp,iv.mpc(p,c),iv.mpc(pp,cp)
def sphere():
    x=iv.mpf(1)/5; e=iv.mpc(22,8); a=x*x*e;p,pp,z,zp=ext_iv(x); m=radial_iv(a)
    b=(m*p-x*pp)/(x*zp-m*z)
    # complex data rounded to 12 decimals, then independent interval residual.
    b0=complex(float(b.real.mid),float(b.imag.mid)); b0=complex(round(b0.real,12),round(b0.imag,12)); bi=c_iv(b0)
    noise=abs(b-bi); assert noise.b<iv.mpf('8e-13')
    xm=mp.mpf(1)/5; pm=mp.sin(xm)/xm-mp.cos(xm); ppm=mp.cos(xm)/xm-mp.sin(xm)/xm**2+mp.sin(xm)
    zm=pm+1j*(-mp.cos(xm)/xm-mp.sin(xm)); zpm=ppm+1j*(mp.sin(xm)/xm+mp.cos(xm)/xm**2-mp.cos(xm))
    bm=mp.mpc(str(b0.real),str(b0.imag)); mo=xm*(ppm+bm*zpm)/(pm+bm*zm)
    aa=mp.mpc(0)
    for j in range(35):
        aa+=5*(radial_mp(aa)-mo)
        if abs(aa)>1:aa/=abs(aa)
        if aa.imag<0:aa=mp.mpc(aa.real,0)
    ee=aa/xm**2; er=complex(round(float(ee.real),12),round(float(ee.imag),12)); ai=x*x*c_iv(er)
    mi=x*(pp+bi*zp)/(p+bi*z); res=abs(radial_iv(ai)-mi)
    # exact inverse constants: h=53/447, delta=2h+h^2<.253; bound |m|<9/4.
    h=F(53,447); delta=2*h+h*h; assert delta<F(253,1000)
    assert iv.exp(iv.mpf('0.1')).b<iv.mpf('1.106')
    assert F(2)+F(2,10)*F(1106,894)<F(9,4)
    beta=x/(x*abs(zp)+iv.mpf(9)/4*abs(z)); lip=5/((1-ir(delta))*x*beta**2)
    # observed m derived directly, not assuming observed b is a realizable sample.
    # residual to exact true m can be enclosed with the synthetic b interval.
    err=5*(res+abs(mi-m))/((1-ir(delta))*x*x)
    assert err.b<iv.mpf('2e-7') and abs(c_iv(er)-e).b<=err.b
    print('PASS sphere exterior inverse',b0,er, 'certified error',err.b,flush=True)
    return {'x':'1/5','epsilon_true':[22,8],'b_measured':[b0.real,b0.imag],'epsilon_recovered':[er.real,er.imag],'noise_upper':float(noise.b),'m_residual_upper':float(res.b),'inverse_Lipschitz_upper':float(lip.b),'synthetic_error_upper':float(err.b),'series_order':24,'iterations':35}

def classical():
    q=iv.mpf('0.99999');d=iv.mpf('0.9999');n=1000;k=100;u=iv.mpf('.05');c=iv.cos(iv.pi/n);s=iv.sin(iv.pi/n)**2;r=q*c*c
    gap=d*q**n*(1+c**n)**2;f=iv.exp(-gap*u/2);M=u*(1-f**k)/(1-f);A=M*s*(1-r**n)/(1-r);e=f**k/2;queries=n*M/u
    assert M.b<iv.mpf('.533') and A.b<iv.mpf('.005209') and e.b<iv.mpf('.00002636')
    print('PASS expected-budget adaptive classical counterexample',M,A,e,flush=True)
    return {'N':n,'max_stages':k,'pulse_mean':.05,'amplitude_gap_squared_per_photon':float(gap.mid),'failure_probability':float(f.mid),'expected_launched_upper':float(M.b),'opaque_absorption_upper':float(A.b),'error_upper':float(e.b),'mean_stage_query_slots_upper':float(queries.b)}

def damage():
    # rates in units Gamma=1; Gaussian time std in units Gamma^-1.
    gw,gr,gh,gd=.4,.2,.3,.1; a=.5
    out=[]
    for sig in [.1,1,5,20]:
        J=gw*math.sqrt(2*math.pi)*sig/a*erfcx(math.sqrt(2)*a*sig); A=(gh+gd)*J; damage=gd*J; scatter=gr*J; T=1-A-scatter
        assert min(A,damage,scatter,T)>=0 and abs(damage-.25*A)<1e-14
        out.append({'sigma_Gamma':sig,'absorption':A,'damage':damage,'scattering':scatter,'transmission':T})
    print('PASS Gaussian microscopic branching ledger',out,flush=True);return out

def fisher():
    # exact rational conditional/flag Fisher ledger, with p=1/2, eta=3/5.
    p=F(1,2);eta=F(3,5);s=1-p+p*eta;A=p*(1-eta)
    B=p/(s*(1-eta));C1=p*(1-p)/(eta*s);D1=4*p*eta*(1-p)/s
    assert B+C1==p/(eta*(1-eta))
    a=1/(eta*(1-eta)**2);c=1/(eta*(1-eta));d=4*eta/(1-eta)
    v=math.sqrt(1/float(d))/(math.sqrt(1/float(a))+math.sqrt(1/float(d)))
    pstar=(1-v)/(1-v+float(eta)*v);w=(math.sqrt(1/float(a))+math.sqrt(1/float(d)))**2
    print('PASS collective iid Fisher ledger',str(B),str(C1),str(D1),'pstar',pstar,'weighted variance*dose',w,flush=True)
    return {'eta':str(eta),'p_example':str(p),'B':str(B),'C':str(C1),'D':str(D1),'dose_optimal_p_equal_weights':pstar,'optimal_dose_times_sum_variance':w}
if __name__=='__main__':
    r={'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'interval_digits':iv.dps},'mode_dependent_control':exact_control(),'sphere':sphere(),'classical':classical(),'damage':damage(),'fisher':fisher()}
    Path('r04_results.json').write_text(json.dumps(r,indent=2)+'\n')
