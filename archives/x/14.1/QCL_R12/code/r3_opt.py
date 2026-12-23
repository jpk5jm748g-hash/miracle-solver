"""Exact rationalized frozen THz multilevel network certificate; not full device optimum."""
import json
import numpy as np
import sympy as sp
from scipy.constants import e,h
from r3 import solve,CFG,D
from r3_thermal import guide
from certify import ev
R=lambda x:sp.Rational(float(x)); x=sp.Symbol('x');P=lambda f:sp.Poly(f,x,domain=sp.QQ)

def one(v,N):
    cfg=CFG['THz'];m=v['nstates'];q=sp.zeros(m);jrow=sp.zeros(1,m)
    for aa,bb,d,g,lf,lb,rf,rb in v['edge_table']:
        a,b=int(aa),int(bb);d=int(d);f=R(lf)+R(rf);t=R(lb)+R(rb);jrow[0,a]+=d*f;jrow[0,b]-=d*t
        if a!=b:q[b,a]+=f;q[a,a]-=f;q[a,b]+=t;q[b,b]-=t
    a,b=v['chosen']['a'],v['chosen']['b'];w=sp.zeros(m,1);w[a]=1;w[b]=-1;A=q.copy();A[m-1,:]=sp.ones(1,m);rhs=sp.zeros(m,1);rhs[m-1]=1;wp=w.copy();wp[m-1]=0;inv=A.inv();p0=inv*rhs;u=inv*wp;d0=(w.T*p0)[0];kappa=-(w.T*u)[0];j0=(jrow*p0)[0];dj=(jrow*u)[0]*d0;assert kappa>0 and d0>0
    L=R(sum(cfg['th']));ns=R(cfg['ns']);vp=R(cfg['field'])*L;g=R(v['chosen']['gap_eV']);G=N*L/10000;assert G<=1;Cg=G*R(v['chosen']['sigma'])*ns/(L*R(1e-9))/100;g0=Cg*d0;ai=R(guide(100e-6,float(g)*e/h)['alpha_cm']);y=ai+x;Afoot=R(100e-6*3e-3);II=R(e)*ns*10**12*Afoot;j=P(j0+dj/kappa*(1-y/g0));phot=P(d0/kappa*(1-y/g0));Pin=P(II*j.as_expr()*(N*vp+R(.5)+R(.15)*II*j.as_expr()));num=P(N*II*g*phot.as_expr()*x);den=Pin*P(y);cons=[P(x-1),P(20-x),P(g0-y),P(5-II*j.as_expr()/Afoot/10**7),j,den-num]
    # j strictly positive throughout x in [1,20] for these cases; no singular quotient
    if min(j.eval(1),j.eval(20))<=0:return None
    roots=[(sp.S(1),sp.S(1)),(sp.S(20),sp.S(20))];crit=num.diff()*den-num*den.diff()
    for poly in [crit]+cons:
        if not poly.is_zero:roots += [I for I,mult in poly.intervals(eps=sp.Rational(1,10**15),inf=1,sup=20)]
    up=sp.S(0);low=sp.S(0);best=None
    for I in roots:
        if any(ev(p,I)[1]<0 for p in cons):continue
        n1=ev(num,I);d1=ev(den,I);assert d1[0]>0;up=max(up,*[n/d for n in n1 for d in d1])
        for z in [I[0],I[1],sum(I)/2,I[0]-sp.Rational(1,10**12),I[1]+sp.Rational(1,10**12)]:
            if all(p.eval(z)>=0 for p in cons):
                yv=num.eval(z)/den.eval(z)
                if yv>low:low=yv;best=z
    if best is None:return None
    assert low<=up
    jj=j.eval(best);I=II*jj;pin=Pin.eval(best);power=num.eval(best)/(ai+best)
    return dict(T_K=v['T_K'],N=N,kappa_ps=float(kappa),g0_cm=float(g0),alpha_i_cm=float(ai),outcoupling_cm=float(best),current_A=float(I),J_kAcm2=float(I/Afoot/10**7),P_W=float(power),Pin_W=float(pin),heat_W=float(pin-power),eta_lower=float(low),eta_upper=float(up),lower_exact=str(low),upper_exact=str(up),width=float(up-low),s_ps=float((g0/(ai+best)-1)/kappa),gain_overlap=float(G),root_intervals=len(roots))
if __name__=='__main__':
    cases=[];results=[]
    for T in [77,150,261,300]:
        v=solve('THz',T,.05,9,24);cases.append(v)
        for N in [100,200,300,369]:
            z=one(v,N)
            if z:results.append(z)
        (D/'r3_opt_cases.json').write_text(json.dumps(cases,indent=2));(D/'r3_opt.json').write_text(json.dumps(results,indent=2))
    print('cases',len(results),'best',max(results,key=lambda z:z['eta_lower']),flush=True)
