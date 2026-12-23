"""Outward-rounded mpmath interval enclosures of the analytic optimal-stroke formulas.
Exact rational collision certificate is in verify_r02.py. These checks rely on mpmath's interval implementation, not a proof assistant.
"""
import json, mpmath as mp
from mpmath import iv
iv.dps=45
mp.mp.dps=50
I=iv.mpf
def lt(a,b): return bool(a.b < b.a)
def lo(a): return mp.mpf(a._mpi_[0])
def hi(a): return mp.mpf(a._mpi_[1])
def enc(a,n=12):
    s=10**n
    return [str(mp.floor(lo(a)*s)/s),str(mp.ceil(hi(a)*s)/s)]
def hull(a,b): return I([lo(a),hi(b)])
def h(p): return -p*iv.log(p)-(1-p)*iv.log(1-p)
def logit(p): return iv.log(p/(1-p))
def D(p,q): return p*iv.log(p/q)+(1-p)*iv.log((1-p)/(1-q))
def q(p,c): return (2*p+c+iv.sqrt(c*c+4*c*p*(1-p)))/(2*(1+c))
def angle(q): return iv.atan2(iv.sqrt(q),iv.sqrt(1-q))
def primitives(p,c):
    z=q(p,c)
    T=2*angle(z)/iv.sqrt(c)-iv.log(z*(1-z))/2
    S=p*logit(z)+iv.log(1-z)+2*iv.sqrt(c)*angle(z)+h(p)
    return T,S

def TS(p0,p1,b,c):
    pc=b-iv.sqrt(c*b*(1-b))
    if lt(pc,p0):
        return iv.log((b-p0)/(b-p1)), (p1-p0)*logit(b)+h(p1)-h(p0)
    if lt(p1,pc):
        a,s=primitives(p0,c); z,w=primitives(p1,c); return z-a,w-s
    if not (lt(p0,pc) and lt(pc,p1)): raise ValueError('ambiguous clipping')
    a,s=primitives(p0,c); z,w=primitives(pc,c)
    return z-a+iv.log((b-pc)/(b-p1)),w-s+(p1-pc)*logit(b)+h(p1)-h(pc)

def certify(p0,p1,b,t,approx_c):
    # c bracket width ~ 2e-7 relative, safely covers float root and interval endpoint uncertainty.
    cl=I(str(approx_c*(1-1e-7))); cu=I(str(approx_c*(1+1e-7)))
    tl,sl=TS(p0,p1,b,cl); tu,su=TS(p0,p1,b,cu)
    assert lt(I(str(t)),tl) and lt(tu,I(str(t))), (tl,tu,t)
    # Sigma monotonically increases with c, since q_c increases pointwise.
    return hull(sl,su),dict(c=enc(hull(cl,cu)),time_lower_c=enc(tl),time_upper_c=enc(tu))

a=json.load(open('results_r02.json')); b=I('0.9'); beta=iv.log(4)
res={}
for key,p0,p1,rows in [('full','0.2','0.8',a['full_cycle']),('partial','0.2','0.5',a['partial'])]:
    tmp=[]
    for row in rows:
        s,meta=certify(I(p0),I(p1),b,row['t'],row['c']); loss=s/beta
        if key=='full':
            W=I('0.6')-loss; R=W/(I('0.6')+loss)
            meta.update(work=enc(W),signed_recovery=enc(R))
        else:
            W=I('0.3')+(h(I('0.5'))-h(I('0.8')))/beta-loss
            meta.update(work=enc(W),apparent=enc(W/I('0.3')))
        meta.update(t=row['t'],sigma=enc(s)); tmp.append(meta)
    res[key]=tmp
# Equal-exergy comparator: exact p_L enclosed by monotone relative entropy roots.
from scipy.optimize import brentq
from scipy.integrate import quad
import math
ref=I('0.45'); ph=I('0.65'); A=D(ph,ref); pl0=I('0.25548252291785'); pl1=I('0.25548252291788')
assert lt(A,D(pl0,ref)) and lt(D(pl1,ref),A)
pl=hull(pl0,pl1); beta2=logit(1-ref)
res['comparison']={'p_low':enc(pl,14),'A_over_gap':enc(A/beta2),'rows':[]}
def approx(p0,p1,t):
    def v(p,c): return min(.9-p,(c*(1-2*p)+math.sqrt(c*c+4*c*p*(1-p)))/(2*(1+c)))
    def T(c): return quad(lambda p:1/v(p,c),p0,p1,epsabs=1e-12,epsrel=1e-12)[0]
    return brentq(lambda c:T(c)-t,1e-12,10,xtol=1e-15)
for t in [2,5]:
    sn,_=certify(I('.35'),I('.55'),b,t,approx(.35,.55,t)); sp,_=certify(pl,ref,b,t,approx(0.2554825229178613,.45,t))
    wn=(A-sn)/beta2; wp=(A-sp)/beta2
    if t==2: assert lt(wn,I(0)) and lt(I(0),wp)
    else: assert lt(wp,wn)
    res['comparison']['rows'].append(dict(t=t,neg_work=enc(wn),positive_work=enc(wp)))
print(json.dumps(res,indent=2))
