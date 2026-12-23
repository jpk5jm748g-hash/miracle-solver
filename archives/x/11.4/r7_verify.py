"""R7 exact rational interval checks and illustrative delay/actuator computations."""
from fractions import Fraction as Q
from dataclasses import dataclass
import json, math, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.optimize import brentq, minimize_scalar
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

@dataclass(frozen=True)
class I:
    lo: Q
    hi: Q
    def __init__(self,lo,hi=None):
        object.__setattr__(self,'lo',Q(lo));object.__setattr__(self,'hi',Q(lo if hi is None else hi));assert self.lo<=self.hi
    def __add__(self,b):
        b=iv(b);return I(self.lo+b.lo,self.hi+b.hi)
    __radd__=__add__
    def __neg__(self):return I(-self.hi,-self.lo)
    def __sub__(self,b):return self+-iv(b)
    def __rsub__(self,b):return iv(b)+-self
    def __mul__(self,b):
        b=iv(b);v=[a*c for a in (self.lo,self.hi) for c in (b.lo,b.hi)];return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=iv(b);assert not b.lo<=0<=b.hi;return self*I(1/b.hi,1/b.lo)
    def __rtruediv__(self,b):return iv(b)/self
    def __pow__(self,n):
        if n==0:return I(1)
        if n<0:return 1/self**(-n)
        if n%2==0:
            a,b=self.lo**n,self.hi**n;return I(0 if self.lo<=0<=self.hi else min(a,b),max(a,b))
        return I(self.lo**n,self.hi**n)
    def out(self):return [math.floor(self.lo*10**10)/10**10,math.ceil(self.hi*10**10)/10**10]
def iv(x):return x if isinstance(x,I) else I(x)
def F(h,a,b,B,m,r):
    s=-iv(h);v=s+a+B/(s+b)+m*r*s/(s+r)
    p=1-B/(s+b)**2+m*r*r/(s+r)**2
    pp=2*B/(s+b)**3-2*m*r*r/(s+r)**3
    ppp=-6*B/(s+b)**4+6*m*r*r/(s+r)**4
    return v,p,pp,ppp

def J(h,*pars):
    f,p,pp,ppp=F(h,*pars);return f*pp-2*p*p,3*p*pp-f*ppp
# Uniform independent normalized tolerance box: +/-1% in a,b,B,m,r.
nom=list(map(Q,['1/64','1/8','1','1/100','20']))
pars=[I(x*Q(99,100),x*Q(101,100)) for x in nom]
lo,hi=Q('1.80'),Q('1.94')
# Subdivision of h only; all five uncertainty intervals remain simultaneous.
jl,jr=J(lo,*pars)[0],J(hi,*pars)[0]
print('endpoint intervals',jl.out(),jr.out());assert jl.lo>0 and jr.hi<0
cert=[]
for j in range(140):
    h=I(lo+(hi-lo)*j/140,lo+(hi-lo)*(j+1)/140)
    f,p,pp,ppp=F(h,*pars);der=3*p*pp-f*ppp
    assert der.hi<0 and p.lo>0 and f.hi<0
    a,b,B,m,r=pars;c=h-f/p;P=f**2/p;k=a+b+c+r+m*r-3*h
    assert c.lo>h.hi and k.lo>h.hi and h.lo>b.hi and r.lo>h.hi
    cert.append((der,c,P,k))
# Tighten global bracket via interval signs on common uncertainty box.
hlo,hhi=lo,hi
for k0 in range(30):
    z=(hlo+hhi)/2;zz=J(z,*pars)[0]
    if zz.lo>0:hlo=z
    else:break
for k0 in range(30):
    z=(hlo+hhi)/2;zz=J(z,*pars)[0]
    if zz.hi<0:hhi=z
    else:break
# Find finer sign-tested bracket on 0.001 mesh.
pos=[Q(j,1000) for j in range(1800,1941) if J(Q(j,1000),*pars)[0].lo>0]
neg=[Q(j,1000) for j in range(1800,1941) if J(Q(j,1000),*pars)[0].hi<0]
hlo,hhi=max(pos),min(neg);assert hlo<hhi
sub=[]
for j in range(100):
    h=I(hlo+(hhi-hlo)*j/100,hlo+(hhi-hlo)*(j+1)/100);f,p,_,_=F(h,*pars)
    a,b,B,m,r=pars;c=h-f/p;P=f**2/p;k=a+b+c+r+m*r-3*h
    sub.append((c,P,k))
def hull(xs):return I(min(x.lo for x in xs),max(x.hi for x in xs))
c,P,k=[hull([row[j] for row in sub]) for j in range(3)]
# Fixed reference C=10 nF, omega=1e6; B is the branch 1 coefficient.
# L2=1/(C omega^2 P), R2=c omega L2.
rob=dict(parameter_box=[p.out() for p in pars],h=I(hlo,hhi).out(),J_endpoints=[jl.out(),jr.out()],Jprime=hull([v[0] for v in cert]).out(),c=c.out(),P=P.out(),k=k.out(),L2_uH=(100/P).out(),R2_ohm=(100*c/P).out(),subdivisions=140)
print('robust certificate',rob)
# Delay example: normalize tau1=1, a1=.12, a2=.04. Exact theory in paper.
a1,a2=.12,.04
rows=[]
for t2 in [.8,.9,1,1.1,1.2]:
    U=(1+t2)/2;V=(1-t2)/2
    def uv(h):return ((-a1-a2)/2+U*h,(-a1+a2)/2+V*h)
    def dlog(h):
        u,v=uv(h);return U*np.tanh(u)-V*np.tanh(v)
    h=brentq(dlog,min(a1,a2/t2),max(a1,a2/t2),xtol=1e-15)
    u,v=uv(h);c0=np.cosh(u)/np.cosh(v);x=np.exp(-a1+h);y=np.exp(-a2+t2*h)
    P2=-c0*(x+t2*t2*y)+(1+t2)**2*x*y
    rho=.1;M3=c0*(x*np.exp(rho)+t2**3*y*np.exp(t2*rho))+(1+t2)**3*x*y*np.exp((1+t2)*rho)
    assert P2>0 and M3*rho<3*P2
    rows.append(dict(tau2_over_tau1=t2,h=h,c=c0,coupler_power=1-c0**2,determinant_residual=abs(1-c0*(x+y)+x*y),derivative_residual=abs(c0*(x+t2*y)-(1+t2)*x*y),P_second=P2,rouche_ratio=M3*rho/(3*P2)))
# Noncommuting scalar-lag solution, dimensionless time; free terminal time.
a,b,U,tau,S=3.,1.,1.,.1,5.
t_r=U/S

def delivered(t):
    if t<=t_r:return S*(t-tau*(1-np.exp(-t/tau)))
    g0=S*(t_r-tau*(1-np.exp(-t_r/tau)))
    return U+(g0-U)*np.exp(-(t-t_r)/tau)

def control_solution(rtol,atol):
    sol=solve_ivp(lambda t,y:np.array([-a*y[0]-delivered(t)*y[1],delivered(t)*y[0]-b*y[1]]),[0,4],[1,0],rtol=rtol,atol=atol,dense_output=True,max_step=.005)
    res=minimize_scalar(lambda t:-sol.sol(t)[1]**2,bounds=(0,2),method='bounded',options={'xatol':1e-13})
    return sol,res
sol,opt=control_solution(1e-12,1e-14);sol2,opt2=control_solution(2e-13,2e-15)
# Certified discrete search: rational g(mid) enclosure via exp(-x) Taylor
# using exact range reduction, then fixed-point rational midpoint propagator.
# Rounding each state step to 10^-15; Taylor polynomial degree 4.
# norm A <=4, h=1/2000, g Lipschitz <=5, g prime Lipschitz <=50.
# Centered Duhamel bound: local midpoint freeze defect <= (5+50/24)*h^3.
# g approximation error <=1e-12 checked for all nodes.
step=Q(1,2000); scale=10**15; n=4000; v=[Q(1),Q(0)]; maxv=Q(0);imax=0
# exp(-x) by range reduction x/2^k <= 1/2; alternating Taylor with rational error.
def expneg(x):
    assert x>=0
    k=0
    while x>Q(1,2):x/=2;k+=1
    s=Q(1);term=Q(1)
    for j in range(1,15):term*= -x/j;s+=term
    nxt=term*(-x)/15;low,high=s+nxt,s
    # keep denominator sizes bounded by outward rounding at every squaring
    def out(l,h):return I(Q(math.floor(l*scale),scale),Q(math.ceil(h*scale),scale))
    E=out(low,high)
    for j in range(k):E=out(E.lo**2,E.hi**2)
    return E

# Rigorous exponential interval for each unequal-delay root and isolation disk.
def expq(x):return expneg(-x) if x<=0 else 1/expneg(x)
def expi(x):
    x=iv(x);return I(expq(x.lo).lo,expq(x.hi).hi)
for row in rows:
    t2=Q(str(row['tau2_over_tau1']));U0=(1+t2)/2;V0=(1-t2)/2
    def xy(h):return expi(-Q('0.12')+iv(h)),expi(-Q('0.04')+t2*iv(h))
    def slope(h):
        x,y=xy(h);return U0*(x*y-1)/(x*y+1)-V0*(x-y)/(x+y)
    # Floating root is used only to choose rational endpoints; signs are certified separately.
    h0=Q(round(row['h']*10**9),10**9);hh=I(h0-Q(1,10**8),h0+Q(1,10**8))
    assert slope(hh.lo).hi<0 and slope(hh.hi).lo>0
    x,y=xy(hh);cc=(1+x*y)/(x+y);p2=-cc*(x+t2*t2*y)+(1+t2)**2*x*y
    rho=Q(1,10);M3=cc*(x*expq(rho)+t2**3*y*expq(t2*rho))+(1+t2)**3*x*y*expq((1+t2)*rho)
    ratio=M3*rho/(3*p2);assert p2.lo>0 and ratio.hi<1
    row['certified_h']=hh.out();row['certified_power_fraction']=(1-cc**2).out();row['certified_rouche_ratio']=ratio.out()

def g_interval(t):
    if t<=Q(1,5):return 5*(t-Q(1,10)*(1-expneg(10*t)))
    e=expneg(Q(2));g0=5*(Q(1,5)-Q(1,10)*(1-e))
    return 1+(g0-1)*expneg(10*(t-Q(1,5)))
for j in range(n):
    gi=g_interval((Q(j)+Q(1,2))*step);assert gi.hi-gi.lo<Q(1,10**12)
    g=Q(round((gi.lo+gi.hi)/2*scale),scale);assert 0<=g<=1 and max(abs(g-gi.lo),abs(g-gi.hi))<Q(1,10**12)
    term=v[:]; z=v[:]
    for degree in range(1,5):
        term=[(-3*term[0]-g*term[1])*step/degree,(g*term[0]-term[1])*step/degree]
        z=[z[i]+term[i] for i in range(2)]
    v=[Q(round(x*scale),scale) for x in z]
    if v[1]**2>maxv:maxv=v[1]**2;imax=j+1
# Global error: Taylor tail ||exp|| series <=2*(4h)^5/120; accumulated bound uses exact contraction.
# Approx state norm <=1+accum error; use <=2, checked via resulting bound <1.
per=(5+Q(50,24))*step**3+step*Q(1,10**12)+4*(4*step)**5/120+Q(2,scale)
err=n*per;assert err<1
# At each grid node target squared error <= 2*err+err^2.
# |P''| <= 2*4^2+2*(5+4^2)=74. At an interior maximum P'=0.
# After t=2, survival <= exp(-4) < 1/50, below attained lower bound? actual ~.018? check.
# Extend tail using exact state upper bound at endpoint; norm nonincreasing after t=2.
nodeerr=2*err+err**2
lower=max(Q(0),maxv-nodeerr);upper=maxv+nodeerr+Q(74,8)*step**2
endnorm=(sum(x*x for x in v)+nodeerr);assert endnorm<lower,(float(endnorm),float(lower))
control=dict(a=a,b=b,U=U,tau=tau,S=S,n=n,step=float(step),optimal_time_float=opt.x,optimal_probability_float=-opt.fun,independent_ode_difference=abs(opt.fun-opt2.fun),certified_global_probability=I(lower,upper).out(),grid_max_time=float(imax*step),state_error_upper=float(err),terminal_energy_upper=float(endnorm))
print('control',control)
# Plots
fig,ax=plt.subplots(figsize=(6.6,3.5));ax.plot([r['tau2_over_tau1'] for r in rows],[r['coupler_power']*100 for r in rows],'o-',label='Retuned coupling');ax.set(xlabel='Round-trip delay ratio',ylabel='Coupled power (%)');ax.grid(alpha=.25);fig.tight_layout();fig.savefig('r7_delay.pdf');plt.close(fig)
t=np.linspace(0,2,1000);ys=sol.sol(t);fig,ax=plt.subplots(figsize=(6.6,3.6));ax.plot(t,ys[1]**2,label='Target population');ax.axvline(opt.x,ls='--',label='Free-time maximum');ax.set(xlabel='Normalized time',ylabel='Unconditional population');ax.grid(alpha=.25);ax.legend();fig.tight_layout();fig.savefig('r7_lag_transfer.pdf');plt.close(fig)
result=dict(environment={'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__},robust_readout=rob,delay=rows,lag_control=control)
Path('r7_results.json').write_text(json.dumps(result,indent=2)+'\n')
