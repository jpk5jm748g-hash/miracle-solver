#!/usr/bin/env python3
"""Ideal finite-horizon trap, exact correlated sequential readout, sharp rate-capped binary entropy frontier."""
import json, math
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
from scipy.integrate import quad
from scipy.optimize import brentq
iv.dps=40;I=iv.mpf;D=Path(__file__).resolve().parents[1]/'data'
def mult(A,B):return [[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def monodromy(q):
    a=I('-.01');N=4096;h=iv.pi/N;P=[[I(1),I(0)],[I(0),I(1)]]
    for k in range(N):
        u=-a+2*q*iv.cos(2*(I(k)+I('.5'))*h);w=h*h*u;v=1+w/2+w*w/24;z=h*(1+w/6);P=mult([[v,z],[u*z,v]],P)
    delta=iv.exp(iv.pi)*(4*abs(q)*iv.pi*h/4+N*h**5/120);c0=(P[0][0]+P[1][1])/2;c=c0+I([-delta.b,delta.b]);s=iv.sqrt(1-c*c);B=iv.sqrt(sum((P[i][j]-(c0 if i==j else 0))**2 for i in range(2) for j in range(2)))+2*delta
    return 1+B/s,c,delta
ax=I('.02');w=iv.sqrt(ax);c=iv.cos(w*iv.pi);s=iv.sin(w*iv.pi);# exact axial monodromy, sin cancels
axC=1+iv.sqrt(1/ax+ax)
rad=[monodromy(I('.3')),monodromy(I('-.3'))];C=max(axC.b,*(x[0].b for x in rad));C=I(C);L=iv.exp(iv.pi);a=I('1e-4');delta=I('2.189e-12');r0=a/(4*L*C);periods=int(float(((a/4-delta)/(L*C*delta)).a))-1;assert (L*C*(r0+periods*delta)+delta).b<(a/2).a
# uniform bound on ideal spherical-source sheet Joule loss for a specified positive sheet resistance
G=I('18546400.832691755');eps0=I(['8.85418781e-12','8.85418783e-12']);om=2*iv.pi*I('1e7');coeff=5*iv.pi/9*eps0**2*a**6*G**2*om**2
trap=dict(power_bound_C=str(C),radial_half_trace=[str(x[1]) for x in rad],initial_scaled_radius_m=str(r0.a),certified_periods=periods,duration_s=periods*1e-7,per_period_error_m=str(delta),sheet_average_W_per_ohm=str(coeff),scope='prescribed ideal harmonic source; no collisions, external noise or actual material certification')
# Sequential tests; exact biased random-walk hitting probabilities at each cap.
p=F(247731,250000);q=F(1,100);d=F(4,10**20);eps=F(1,10**6);Ms=[10**3,10**6,10**9,10**12];best={M:None for M in Ms}
for h in range(1,26):
    v={0:F(1)};good=bad=F(0)
    for m in range(1,66):
        z={}
        for i,w in v.items():
            for j,prob in ((i+1,1-q),(i-1,q)):
                if j==h:good+=w*prob
                elif j==-h:bad+=w*prob
                else:z[j]=z.get(j,F(0))+w*prob
        v=z
        assert good+bad+sum(v.values())==1
        if m<h:continue
        g=p*(good-m*d);wrong=(1-p)*bad+m*d
        if g<=0:continue
        ex=(F(h)/(1-2*q)+m*m*d)/g
        for M in Ms:
            if M*wrong/g>=eps:continue
            for K in range(1,51):
                failure=M*(wrong/g+(1-g)**K)
                if failure<=eps:
                    key=(ex,m*K,m,h,K)
                    if best[M] is None or key<best[M][0]:best[M]=(key,dict(M=M,h=h,cap=m,K=K,drift=float(d),correct_vote_lower=float(good),wrong_vote_upper=float(bad),failure_upper=float(failure),expected_reads_upper=float(ex),maximum_reads=m*K,exact_failure=str(failure)))
                    break
assert all(best.values());seq=[best[M][1] for M in Ms]
# sharp rate-capped binary entropy frontier (dimensionless time tau=Gamma*T).
p0=.01;p1=.999999;dp=p1-p0;kBT=8.617333262145e-5*300;DF=kBT*(p1*math.log(p1/p0)+(1-p1)*math.log((1-p1)/(1-p0)))
# (1-r)^2/r=x, stable positive root
root=lambda x:2/(2+x+math.sqrt(x*(x+4)))
def rstar(p,lam):
    ra=root(lam/(1-p))
    if p>=.5:return ra
    b=p/(1-p);rb=root(lam/p)
    return ra if ra<=b else rb if rb>=b else b
# log-survival coordinate s=-log(1-p) avoids narrow layer at p=1
s0=-math.log1p(-p0);s1=-math.log1p(-p1)
def ints(lam):
    def func(s,kind):
        u=math.exp(-s);p=1-u;r=rstar(p,lam);j=(1-r)*min(u,p/r)
        return u/j if kind==0 else u*(-math.log(r))
    t,te=quad(lambda s:func(s,0),s0,s1,epsabs=1e-9,epsrel=1e-10,limit=300)
    sig,se=quad(lambda s:func(s,1),s0,s1,epsabs=1e-9,epsrel=1e-10,limit=300)
    return t,sig,te,se
front=[]
for tau in [15,20,50,100,1000]:
    l=brentq(lambda x:ints(math.exp(x))[0]-tau,-35,35,xtol=1e-12);lam=math.exp(l);t,sig,te,se=ints(lam);assert abs(t-tau)<1e-6
    min_act=dp*math.log((tau+dp)/(tau-dp));front.append(dict(GammaT=tau,lambda_multiplier=lam,time_check=t,entropy_min=sig,efficiency=DF/(DF+kBT*sig),old_activity_bound_efficiency=DF/(DF+kBT*min_act),quad_error_estimates=[te,se]))
# physical J=1 rigid rotor comparison (not exact rovibrational spectrum)
side=I('1.648694');mass=I('1836.15267343');Eh=I('27.211386245988');rot=1/(mass*side**2);rotor=dict(para_E_eV=str((1.5*rot*Eh)),ortho_E_eV=str(2*rot*Eh),splitting_eV=str(rot*Eh/2))
out=dict(trap=trap,sequential=seq,rate_cap=dict(minimum_GammaT=math.log((1-p0)/(1-p1)),reference_free_energy_eV=DF,frontier=front),rigid_rotor=rotor)
(D/'v7_resources.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
