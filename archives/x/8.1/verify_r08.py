"""R08 internal numerical/exact-rational checks. No external professional solver.
Run from package directory: python verify_r08.py.
All inputs are explicitly selected illustrative models, not material parameters.
"""
import json, sys, platform, math
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
import scipy
from scipy.integrate import solve_ivp, simpson
from scipy.optimize import brentq, linprog, minimize
from scipy.stats import binom

ROOT=Path(__file__).resolve().parent
rng=np.random.default_rng(8122026)

def discrete_greedy(q,a,m,J):
    x=list(q); f=[]; settings=[]
    for _ in range(J):
        y=min(mi*ai*xi for ai,mi,xi in zip(a,m,x))
        settings.append([y/(ai*xi) for ai,xi in zip(a,x)])
        f.append(y); x=[ai*xi-y for ai,xi in zip(a,x)]
    return f,settings,x

def lp_discrete(q,a,m,J):
    rows=[];rhs=[]
    for qi,ai,mi in zip(q,a,m):
        for j in range(J):
            row=np.zeros(J);row[j]=1.
            for k in range(j): row[k]=mi*ai**(j-k)
            rows.append(row);rhs.append(mi*ai**(j+1)*qi)
    res=linprog(-np.ones(J),A_ub=rows,b_ub=rhs,bounds=(0,None),method='highs',options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10,'ipm_optimality_tolerance':1e-10})
    assert res.success
    return -res.fun

# Exhaust finite exact rational competing policies (grid only; proof covers all).
q0=[Q(9,10),Q(4,5)]; a0=[Q(9,10),Q(4,5)];m0=[Q(2,3),Q(1,2)]
J0=4; optf,_,_=discrete_greedy(q0,a0,m0,J0)
exact_cases=0
from itertools import product
for ys in product([Q(i,20) for i in range(8)],repeat=J0):
    x=q0.copy();ok=True
    for j,y in enumerate(ys):
        if any(y>ai*mi*xi for ai,mi,xi in zip(a0,m0,x)):
            ok=False;break
        x=[ai*xi-y for ai,xi in zip(a0,x)]
    if ok:
        exact_cases+=1
        assert all(sum(ys[:j])<=sum(optf[:j]) for j in range(1,J0+1))
errs=[]
for _ in range(100):
    n=int(rng.integers(2,7));J=int(rng.integers(3,20))
    q=rng.uniform(.35,1,n);a=rng.uniform(.75,1,n);m=rng.uniform(.05,.9,n)
    f,setting,_=discrete_greedy(q,a,m,J)
    assert np.all(np.asarray(setting)<=m+1e-12)
    errs.append(abs(sum(f)-lp_discrete(q,a,m,J)))
assert max(errs)<1e-9,max(errs)

# Exact continuous common intensity solution; integrate cumulative success and memories.
q=np.array([.98,.93,.90]);alpha=np.array([.02,.20,.01]);K=np.array([1.2,4.,2.2]);T=4.
def deriv(t,z):
    x=z[:len(q)]; f=min(K*x);return np.r_[-alpha*x-f,f]
t=np.linspace(0,T,4001)
sol=solve_ivp(deriv,[0,T],np.r_[q,0.],t_eval=t,rtol=2e-11,atol=2e-13,max_step=.01)
assert sol.success
x=sol.y[:len(q)];F=sol.y[-1];f=np.min(K[:,None]*x,axis=0);u=f/x
loss=alpha[:,None]*x
ledger=q-x[:,-1]-F[-1]-simpson(loss,x=t,axis=1)
assert np.max(np.abs(ledger))<1e-9 and np.min(x)>0 and np.max(u-K[:,None])<1e-10
# Independently implement exact discrete optimum on progressively finer clocks.
ref=[]
for J in [40,160,640,2560]:
    dt=T/J; a=np.exp(-alpha*dt);m=-np.expm1(-K*dt)
    y,_,_=discrete_greedy(q,a,m,J)
    ref.append(dict(bins=J,success=float(sum(y)),difference_from_continuous=float(sum(y)-F[-1])))
assert abs(ref[-1]['difference_from_continuous'])<1e-3
# Save continuous waveforms (normalized to unconditional probability, f/p is common intensity).
np.savetxt(ROOT/'common_release_r08.csv',np.c_[t[::20],F[::20],f[::20],x[:,::20].T,u[:,::20].T],delimiter=',',header='t,F,f,x1,x2,x3,u1,u2,u3',comments='')

# Joint fixed-clock optimum (homogeneous stages, free output waveform).
r,a,g,G,k,ar,Kr=100.,.01,1.,.01,.005,.005,5.
D=(G+k)/2;v=math.sqrt(g*g-(G-k)**2/16)
tcmax=math.log(r/a)/(r-a);tsmax=math.atan(2*v/D)/v

def L(z):return r*math.exp(-a*z)*(-math.expm1(-(r-a)*z))/(r-a)
def S(z):return g*g*math.exp(-D*z)*(math.sin(v*z)/v)**2
def R(z):return Kr/(Kr+ar)*(-math.expm1(-(Kr+ar)*z))
def dL(z):return -a+(r-a)/math.expm1((r-a)*z)
def dS(z):return 2*v/math.tan(v*z)-D
def dR(z):return (Kr+ar)/math.expm1((Kr+ar)*z)
def durations(lam):
    tc=math.log1p((r-a)/(lam+a))/(r-a)
    ts=math.atan(2*v/(lam+D))/v
    tr=math.log1p((Kr+ar)/lam)/(Kr+ar)
    return np.array([tc,ts,tr])

def obj(z):return -math.log(L(z[0]))-math.log(S(z[1]))-math.log(R(z[2]))
clocks=[]
for total in [.4,.8,1.2,1.6,2.,3.,6.]:
    lam=brentq(lambda z:sum(durations(z))-total,1e-14,1e5,xtol=1e-13)
    z=durations(lam);p=L(z[0])*S(z[1])*R(z[2])
    # Independent constrained solver; restricted to provably sufficient first rising swap lobe.
    res=minimize(obj,np.array([min(tcmax*.6,total/4),min(tsmax*.6,total/3),total-min(tcmax*.6,total/4)-min(tsmax*.6,total/3)]),
       method='SLSQP',bounds=[(1e-8,tcmax),(1e-8,tsmax),(1e-8,total)],constraints=[{'type':'eq','fun':lambda u:sum(u)-total}],options={'ftol':1e-12,'maxiter':300})
    assert res.success,(total,res.message)
    err=abs(p-math.exp(-res.fun));assert err<1e-8
    naive=None
    if total>tcmax+tsmax:naive=L(tcmax)*S(tsmax)*R(total-tcmax-tsmax)
    clocks.append(dict(clock=total,tc=float(z[0]),ts=float(z[1]),tr=float(z[2]),success=p,naive=naive,independent_error=err,log_rate=lam))

# Discrete finite phase-slew feasibility, exact rationals.  MZI phase is in [0,pi].
def phase_contract(q,a,m,w,c):
    # fixed shape w, phase boundary 0, c=cos(max phase step).
    B=[]
    for qi,ai,mi in zip(q,a,m):
        cum=Q(0);terms=[]
        for j,wj in enumerate(w,1):
            bj=wj/ai**j
            terms.append((bj,cum));cum+=bj
        B.append(terms)
    def bounds():
        out=[]
        for i,(qi,mi,terms) in enumerate(zip(q,m,B)):
            for j,(b,z) in enumerate(terms):
                if b:out.append((qi/(z+b/mi),i,j+1,'amplitude'))
            for j in [0,len(w)-1]:
                b,z=terms[j];end=(1-c)/2
                if b:out.append((qi/(z+b/end),i,j+1,'endpoint slew'))
        return out
    def check(p):
        all_t=[];worst=1.
        for qi,mi,terms in zip(q,m,B):
            tt=[]
            for b,z in terms:
                d=qi-p*z
                if d<=0:return False,[],None
                v=p*b/d
                if v<0 or v>mi:return False,[],None
                tt.append(v)
            for l,h in zip([Q(0)]+tt,tt+[Q(0)]):
                C=(1-2*l)*(1-2*h);d=c-C
                # cos(delta phase)=C+4 sqrt(l(1-l)h(1-h))
                if d>0 and 16*l*(1-l)*h*(1-h)<d*d:return False,[],None
                worst=min(worst,float(C)+4*math.sqrt(float(l*(1-l)*h*(1-h))))
            all_t.append(tt)
        return True,all_t,worst
    return bounds,check

# A fixed smooth-ish pulse, finite per-round-trip phase step. Search for one case
# with an active exact endpoint/amplitude bound (then feasible => globally exact).
qrat=[Q(98,100),Q(93,100),Q(90,100)];arat=[Q(999,1000),Q(99,100),Q(999,1000)];mrat=[Q(3,10),Q(4,10),Q(35,100)]
# Nonzero end bins, most weight near middle, integer weights normalized exactly.
ww=[1,2,3,4,5,6,7,8,8,7,6,5,4,3,2,1];w=[Q(v,sum(ww)) for v in ww]
phase=None
for c in [Q(9,10),Q(19,20),Q(97,100),Q(98,100),Q(99,100),Q(199,200)]:
    bounds,check=phase_contract(qrat,arat,mrat,w,c);b=min(bounds())
    feasible,tt,cosmin=check(b[0])
    if feasible:
        phase=dict(success=float(b[0]),exact_success=str(b[0]),active_source=b[1]+1,active_bin=b[2],active_kind=b[3],cos_limit=str(c),max_phase_step_rad=math.acos(float(c)),min_actual_cos=cosmin,phase_settings=[[2*math.asin(math.sqrt(float(v))) for v in t] for t in tt],weights=[float(x) for x in w])
        break
if phase is None:
    # General exact algorithm is given in paper; do not assert an unproved optimum here.
    raise RuntimeError('No exact attaining example found')

# Heralding and simultaneous success: selection is BEFORE non-heralded losses.
qpre=L(tcmax)*S(tsmax);N=10000;n=100;nt=100
avail=[]
for sensitivity,fp in [(1.,0.),(.999,.001),(.99,.01)]:
    pann=qpre*sensitivity+(1-qpre)*fp;pi=qpre*sensitivity/pann
    M=n
    while nt*binom.cdf(n-1,M,pann)>.005:M+=1
    P=math.exp(nt*math.log(binom.sf(n-1,M,pann)))
    down=.984212008
    log10=math.log10(P)+N*math.log10(pi*down)
    required=(.99/P)**(1/N)/pi if P>=.99 else None
    avail.append(dict(sensitivity=sensitivity,false_positive=fp,ready=qpre,announcement=pann,posterior=pi,candidates_per_tile=M,total_candidates=M*nt,availability=P,unheralded_downstream=down,all_log10=log10,required_downstream_for_99=required))


# Gaussian random release phases: same-shot correlated noise versus marginal purity.
# Time bins of the finite-phase design; Brownian phase increments of variance 2*gamma.
w=np.asarray(phase['weights']);lag=abs(np.arange(len(w))[:,None]-np.arange(len(w))[None,:]);gamma=.01
phase_noise=[]
for rho in [0.,.5,.95,1.]:
    var_coeff=2*gamma*(1-rho)
    I=float(w@np.exp(-var_coeff*lag)@w)
    lower=math.exp(-var_coeff*float(w@lag@w))
    assert lower<=I+1e-15 and I<=1+1e-15
    phase_noise.append(dict(correlation=rho,hom=I,jensen_lower=lower))

out=dict(environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()),
  exact_rational_feasible_policies=exact_cases,lp_cases=len(errs),max_lp_difference=max(errs),
  common=dict(q=q.tolist(),alpha=alpha.tolist(),K=K.tolist(),T=T,success=float(F[-1]),ledger_error=float(np.max(abs(ledger))),
  per_source_unconstrained=(q*K/(K+alpha)*(-np.expm1(-(K+alpha)*T))).tolist(),
  bottleneck_change_times=t[np.r_[False,np.diff(np.argmin(K[:,None]*x,axis=0))!=0]].tolist(),
  bottleneck_order=np.argmin(K[:,None]*x[:,np.r_[True,np.diff(np.argmin(K[:,None]*x,axis=0))!=0]],axis=0).tolist(),discrete_refinement=ref),
  joint_clocks=clocks,finite_phase=phase,heralding=avail,gaussian_correlated_phase=phase_noise)
(ROOT/'r08_local_checks.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
