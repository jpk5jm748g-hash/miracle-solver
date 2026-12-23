"""R03: exact rational interval certificate + reproducible floating-point tests.
The proofs are in main.tex. No external solver was used.
"""
from fractions import Fraction as Q
from pathlib import Path
import math, json, platform
import numpy as np
import scipy
from scipy.optimize import brentq
from scipy.linalg import expm
ROOT=Path(__file__).resolve().parent

def h(u): return (1+u)*(math.log1p(u)-math.log1p(-u))
def hp(u): return math.log1p(u)-math.log1p(-u)+2/(1-u)
def objective(q,a):
    b=q/a; w=q/(a*a+q)
    return w*h(-a)+(1-w)*h(b)
def deriv(q,a):
    b=q/a; w=q/(a*a+q); wp=-2*a*q/(a*a+q)**2
    return wp*(h(-a)-h(b))-w*hp(-a)-(1-w)*b/a*hp(b)
def optimum(q):
    if q==0: return 0.,0.
    eps=min(1e-12,(1-q)*1e-6)
    a=brentq(lambda a:deriv(q,a),q+eps,1-eps,xtol=1e-14)
    return a,objective(q,a)
# Exact rational interval operations. All inputs/endpoints are Fractions.
def add(x,y): return (x[0]+y[0],x[1]+y[1])
def scale(c,x): return tuple(sorted((c*x[0],c*x[1])))
def mul(x,y):
    a=[i*j for i in x for j in y]; return min(a),max(a)
def logratio(u,N=160):
    if u<0: return scale(-1,logratio(-u,N))
    assert 0<=u<1
    low=2*sum((u**(2*k+1)/Q(2*k+1) for k in range(N)),Q(0))
    tail=2*u**(2*N+1)/(Q(2*N+1)*(1-u*u))
    return low,low+tail
def h_iv(u): return scale(1+u,logratio(u))
def hp_iv(u): return add(logratio(u),(2/(1-u),)*2)
def derivative_iv(q,a):
    b=q/a; w=q/(a*a+q); wp=-2*a*q/(a*a+q)**2
    return add(add(scale(wp,add(h_iv(-a),scale(-1,h_iv(b)))),scale(-w,hp_iv(-a))),scale(-(1-w)*b/a,hp_iv(b)))
def h_range(lo,hi):
    return mul((1+lo,1+hi),(logratio(lo)[0],logratio(hi)[1]))
def certificate():
    q=Q(9,25); a,_=optimum(float(q)); den=10**10
    lo=Q(math.floor(a*den)-1,den); hi=Q(math.ceil(a*den)+1,den)
    dl=derivative_iv(q,lo); dh=derivative_iv(q,hi)
    assert dl[1]<0<dh[0]
    wlo=q/(hi*hi+q); whi=q/(lo*lo+q)
    v=add(mul((wlo,whi),h_range(-hi,-lo)),mul((1-whi,1-wlo),h_range(q/hi,q/lo)))
    assert v[1]-v[0]<Q(1,10**7)
    # Outward-rounded decimal display derived solely from rational intervals.
    def outward(x,y,d=12):
        n=10**d; L=x*n; U=y*n
        return [str(Q(L.numerator//L.denominator,n)),str(Q(-((-U.numerator)//U.denominator),n))]
    return dict(q=str(q),a_bracket=[str(lo),str(hi)],derivative_signs=['negative','positive'],cost_outward_fraction=outward(*v),cost_interval_float=list(map(float,v)),cost_width_upper=float(v[1]-v[0]),series_terms=160)

def numerical():
    rng=np.random.default_rng(20261201); slacks=[]; qs=[]
    for i in range(2000):
        p,r=rng.dirichlet(np.ones(8)*rng.uniform(.4,4),2)
        m=(p+r)/2; u=(p-r)/(p+r); q=float(m@(u*u)); D=float(p@np.log(p/r)); a,val=optimum(q)
        slacks.append(D-val); qs.append(q)
    assert min(slacks)>-1e-10
    qsl=[]; qres=[]; maxswap=0.; maxledger=0.; maxcov=0.
    for i in range(100):
        n=4
        def state():
            z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); r=z@z.conj().T+np.eye(n); return r/np.trace(r)
        p,r=state(),state(); m=(p+r)/2; de=(p-r)/2; e,v=np.linalg.eigh(m)
        U=v@(2*(v.conj().T@de@v)/(e[:,None]+e[None,:]))@v.conj().T
        q=float(np.trace(m@U@U).real)
        def logm(x):
            e,v=np.linalg.eigh(x); return (v*np.log(e))@v.conj().T
        d=float(np.trace(p@(logm(p)-logm(r))).real); qsl.append(d-optimum(q)[1])
        _,v=np.linalg.eigh(U); pp=np.diag(v.conj().T@p@v).real; rr=np.diag(v.conj().T@r@v).real
        qres.append(abs(q-np.sum((pp-rr)**2/(2*(pp+rr)))))
        # exact binary equality construction for a randomized contrast q and matrix residual
        q=float(rng.uniform(.005,.85)); a,val=optimum(q); b=q/a; w=np.array([b,a])/(a+b); u=np.array([-a,b]); p=w*(1+u); r=w*(1-u)
        # Two-point contrast plus independent Rademacher residual, with random coefficients.
        coeff=rng.normal(size=3); L=rng.normal(size=(3,2)); from itertools import product
        Y=[]; ww=[]; uu=[]
        for k in range(2):
            for z in product([-1,1],repeat=2): Y.append(coeff*u[k]+L@z); ww.append(w[k]/4); uu.append(u[k])
        Y=np.array(Y); ww=np.array(ww); uu=np.array(uu)
        maxcov=max(maxcov,float(np.max(np.abs(Y.T@(ww[:,None]*Y)-(q*np.outer(coeff,coeff)+L@L.T)))),float(np.max(np.abs(Y.T@(ww*uu)-q*coeff))))
        # Physical realization: finite-time commuting ramp followed by identical-Hamiltonian SWAP.
        P=np.diag(p); R=np.diag(r); H0=np.diag(-np.log(p)); H1=np.diag(-np.log(r)); S=np.array([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]])
        # explicit Hamiltonian exponential includes bare dynamics
        H=np.kron(H1,np.eye(2))+np.kron(np.eye(2),H1); t=.73
        V=expm(-1j*(t*H+np.pi/2*S)); out=V@np.kron(P,R)@V.conj().T
        maxswap=max(maxswap,float(np.linalg.norm(out-np.kron(R,P))))
        W=float(np.trace(P@(H1-H0)).real); sigma=float(np.sum(p*np.log(p/r)))
        maxledger=max(maxledger,abs(W-val),abs(W-sigma))
    assert min(qsl)>-1e-10 and max(qres)<1e-10 and maxswap<1e-10 and maxledger<1e-10 and maxcov<1e-10
    # arbitrary two-bath global permutation with no working medium: check spectral energy bound
    finite_slack=[]; tilt_res=[]; engines=0
    for i in range(300):
        if i>=200:
            gap=rng.uniform(.1,2); eh=np.array([0.,gap,2*gap]); ec=eh*rng.uniform(.5,.9)
        else: eh=np.sort(rng.uniform(0,3,3)); ec=np.sort(rng.uniform(0,3,3))
        bh=.5; bc=1.2
        p=np.exp(-bh*eh); p/=p.sum(); r=np.exp(-bc*ec); r/=r.sum()
        ini=np.outer(p,r)
        if i>=200:
            out=ini.copy(); out[1,0],out[0,1]=ini[0,1],ini[1,0]
        else: out=ini.flatten()[rng.permutation(9)].reshape(3,3)
        ph=out.sum(1); pc=out.sum(0)
        dh=float((ph-p)@eh); dc=float((pc-r)@ec); S=bh*dh+bc*dc
        D=float(ph@np.log(ph/p)+pc@np.log(pc/r)); I=float(np.sum(out*np.log(out/np.outer(ph,pc))))
        tilt_res.append(abs(S-D-I)); finite_slack.append(S-2*(dh/(eh[-1]-eh[0]))**2-2*(dc/(ec[-1]-ec[0]))**2)
        if dh<0 and dh+dc<0: engines+=1
    assert min(finite_slack)>-1e-10 and max(tilt_res)<1e-10
    # Global two-qubit control: random Hermitian pulses and exact partial-SWAP saturation.
    glob_slack=[]; hot_slack=[]; efficiency_slack=[]; sat=[]; pos=0
    for i in range(250):
        eh=1.; ec=rng.uniform(.45,.95); bh=.4; bc=1.1; g=1.; t=rng.uniform(.02,3.)
        ph=1/(1+np.exp(bh*eh)); pc=1/(1+np.exp(bc*ec)); d=ph-pc
        p=np.kron([1-ph,ph],[1-pc,pc]); Hh=np.array([0.,0.,eh,eh]); Hc=np.array([0.,ec,0.,ec]);
        H=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)); H=(H+H.conj().T)/2; H/=np.linalg.norm(H,2)
        if i>=150:
            G=np.zeros((4,4)); G[1,2]=G[2,1]=1
            H=G+0.03*H; H/=np.linalg.norm(H,2)
        U=expm(-1j*t*H); p2=abs(U)**2@p; Qh=float((p-p2)@Hh); W=float((p-p2)@(Hh+Hc));
        frac=np.sin(min(g*t,np.pi/2))**2; cap=(eh-ec)*d*frac
        glob_slack.append(cap-W); hot_slack.append(eh*d*frac-Qh); efficiency_slack.append((1-ec/eh)*Qh-W)
        if W>0: pos+=1
        # direct saturator and least entropy
        x=min(g*t,np.pi/2); G=np.zeros((4,4)); G[1,2]=G[2,1]=1
        R=expm(-1j*x*G); pout=abs(R)**2@p; w=float((p-pout)@(Hh+Hc)); sigma=float((pout-p)@(bh*Hh+bc*Hc));
        sat.append(max(abs(w-cap),abs(sigma-(bc*ec-bh*eh)*w/(eh-ec))))
    assert min(glob_slack)>-1e-10 and min(hot_slack)>-1e-10 and min(efficiency_slack)>-1e-10 and max(sat)<1e-10
    global_control=dict(cases=250,positive_work_cases=pos,min_work_slack=min(glob_slack),min_hot_slack=min(hot_slack),min_efficiency_slack=min(efficiency_slack),max_attainment_residual=max(sat))
    table=[]
    for q in [.04,.16,.36,.64,.81]:
        a,val=optimum(q); table.append(dict(q=q,a=a,b=q/a,one_way=val,old_lower=-math.log1p(-q),half_Jeffreys=2*math.sqrt(q)*math.atanh(math.sqrt(q))))
    a,_=optimum(.36); b=.36/a; u=np.array([-a,b]); m=np.array([b,a])/(a+b); p=m*(1+u); r=m*(1-u)
    n=100000; alpha=.01; pp=rng.multinomial(n,p)/n; rr=rng.multinomial(n,r)/n
    qhat=float(np.sum((pp-rr)**2/(2*(pp+rr)))); radius=4*math.sqrt(math.log(8/alpha)/(2*n)); qL=max(0,qhat-radius)
    confidence=dict(synthetic=True,n_per_law=n,alpha=alpha,p_counts=(pp*n).round().astype(int).tolist(),q_counts=(rr*n).round().astype(int).tolist(),q_hat=qhat,q_lower=qL,entropy_lower=optimum(qL)[1])
    return dict(global_control=global_control,confidence_example=confidence,record_cases=len(slacks),min_record_slack=min(slacks),quantum_cases=len(qsl),min_quantum_slack=min(qsl),max_contrast_measurement_error=max(qres),equality_cases=100,max_covariance_residual=maxcov,max_swap_residual=maxswap,max_work_entropy_residual=maxledger,finite_bath_cases=len(finite_slack),positive_engine_cases=engines,min_finite_bath_slack=min(finite_slack),max_ledger_residual=max(tilt_res),table=table)
if __name__=='__main__':
    result=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),certificate=certificate(),numerical=numerical())
    (ROOT/'results_r03.json').write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2))
