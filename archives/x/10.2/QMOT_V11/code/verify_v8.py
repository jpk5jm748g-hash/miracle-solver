#!/usr/bin/env python3
"""Exact rational continuum band certificate; numerical pump and channel corroboration.
No external solver claims. Angular rates divided by 2*pi in MHz unless noted."""
from fractions import Fraction as F
from pathlib import Path
import json,math,platform
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
from scipy.linalg import expm
import mpmath as mp
ROOT=Path(__file__).resolve().parents[1]
I=F('0.1'); J=F(20); W=F(5)
# Thermal occupancy using exact SI values, checked with interval arithmetic.
mp.iv.dps=40
h=mp.iv.mpf('6.62607015e-34'); k=mp.iv.mpf('1.380649e-23')
niv=1/(mp.iv.exp(h*mp.iv.mpf('5e9')/(k*mp.iv.mpf('0.1')))-1)
assert niv.b < mp.iv.mpf('0.099811')
nhi=F('0.099811'); n=float(niv.mid)
def add(p,q):
    r=[F(0)]*max(len(p),len(q))
    for i,v in enumerate(p):r[i]+=v
    for i,v in enumerate(q):r[i]+=v
    return r
def mul(p,q):
    r=[F(0)]*(len(p)+len(q)-1)
    for i,v in enumerate(p):
        for j,w in enumerate(q):r[i+j]+=v*w
    return r
def val(p,x):
    y=F(0)
    for v in p[::-1]:y=y*x+v
    return y
def cert(a,b,links,nu,ngrid=4096):
    a,b,nu=map(F,(a,b,nu)); links=[F(v) for v in links]
    d0=[F(1)];d1=[a,F(1)]
    for j,L in enumerate(links):
        d0,d1=d1,add(mul([b if j==len(links)-1 else I,F(1)],d1),[L*L*x for x in d0])
    p=mul(d1,[x*(-1)**j for j,x in enumerate(d1)])
    assert all(x==0 for x in p[1::2]);q=[x*(-1)**j for j,x in enumerate(p[::2])]
    step=W*W/ngrid; sm=max(val(q,step*i) for i in range(ngrid+1))
    M2=sum(abs(q[j])*j*(j-1)*(W*W)**(j-2) for j in range(2,len(q)))
    upperD=sm+M2*step**2/8
    num=4*(a-I)*(b-I)*math.prod(x*x for x in links)
    lo=num/upperD; hi=num/sm; noise=I*nhi/(a-I)
    assert noise<=nu
    # Exact fixed design certificate, not global optimization.
    return dict(noise_budget=float(nu),a=float(a),b=float(b),links=[float(x) for x in links],degree=len(q)-1,eta_lower=float(lo),eta_upper=float(hi),eta_lower_rational=str(lo),eta_upper_rational=str(hi),noise_upper=float(noise),noise_upper_rational=str(noise),den_coeff=[str(x) for x in q],grid_cells=ngrid)
rows=[cert('199.723','6.966',['20','4.129','5.110'],'0.00005'),cert('99.912','9.660',['20','5.139','6.609'],'0.0001'),cert('25.053','58.967',['20','30.360'],'0.0004'),cert('19.685','19.685',['20'],'0.001')]
old=json.loads((ROOT/'data/channel_certificate_v7.json').read_text())['band']
for r,o in zip(rows,old):
    r['V7_eta']=o['eta'];r['improvement_pp']=100*(r['eta_lower']-o['eta']);r['pointwise_upper']=o['pointwise_upper']
    # additional single-hot-mode spectral bound; upper over all a>=amin and x<=X.
    amin=float(I)*(1+n/r['noise_budget']);X=math.pi*float(J)**2/(2*float(W));ii=float(I);jj=float(J)
    # For x>=0 the optimal a is max(amin,x+2i). On x<=amin-2i use f derivative; on other range (x-i*x*x/J²)/(x+i) is decreasing? derivative may peak. Use conservative first bound when amin>=X+2i only.
    if amin>=X+2*ii:
        xx=min(X,amin/(1+2*amin*ii/jj**2));r['single_hot_mode_area_upper']=4*(amin-ii)*(xx-ii*xx**2/jj**2)/(amin+xx)**2
# entropy and thermal dual/multirail code

def entropy(p):return -sum(x*math.log2(x) for x in p if x>0)
def thermal_rail(d,eta,N):
    G=1+N;t=eta/G; q=(t+d*(1-t)*N)/G**(d+1);v=t/(t+d*(1-t)*N)
    probs=[v+(1-v)/d**2]+[(1-v)/d**2]*(d*d-1)
    ic=(2*q-1)*math.log2(d)-q*entropy(probs)
    return dict(d=d,success=q,depolarizing_visibility=v,Choi_NPT=v>1/(d+1),coherent_info=ic,lower_per_physical_mode=max(0,ic)/d)
ch=json.loads((ROOT/'data/channel_certificate.json').read_text())['channel'];thermal=[thermal_rail(d,ch['eta'],ch['N_out']) for d in [2,3,4,8,16]]
# shared-pump Fock-state population, signal damping common; rates in MHz.
g=.10212; i=.1; kp=.2

def one_opt(g,i,kp):
    delta=kp/2; A=i+delta/2; Om2=g*g-delta*delta/4
    if abs(Om2)<1e-16:t=1/A
    elif Om2>0:t=math.atan(math.sqrt(Om2)/A)/math.sqrt(Om2)
    else:t=math.atanh(math.sqrt(-Om2)/A)/math.sqrt(-Om2)
    mat=np.array([[-i-delta,-g],[g,-i]])
    eta=float(expm(mat*t)[1,0]**2)
    return t,eta
# n labels conserved pump+converted photon, n=0 contains only m.
def pump(M,rtol=3e-10):
    n=np.arange(M+1,dtype=float); sq=np.sqrt(n);couple=sq/math.sqrt(M);scale=g*math.sqrt(M)
    p0=np.zeros((3,M+1));p0[0,M]=1
    def rhs(x,v):
        m,o,z=v.reshape(3,-1);dm=-(2*i+kp*n)*m/scale-2*couple*z;do=-(2*i+kp*(n-1))*o/scale+2*couple*z;dz=-(2*i+kp*(n-.5))*z/scale+couple*(m-o)
        dm[:-1]+=kp*n[1:]*m[1:]/scale;do[1:-1]+=kp*n[1:-1]*o[2:]/scale;dz[1:-1]+=kp*np.sqrt(n[1:-1]*n[2:])*z[2:]/scale
        do[0]=dz[0]=0
        return np.concatenate([dm,do,dz])
    sol=solve_ivp(rhs,[0,2.0],p0.ravel(),rtol=rtol,atol=rtol*1e-3,method='DOP853',dense_output=True)
    assert sol.success
    obj=lambda x:float(sol.sol(x).reshape(3,-1)[1].sum())
    z=minimize_scalar(lambda x:-obj(x),bounds=(0,2),method='bounded',options={'xatol':1e-12}); t=z.x/scale; eta=-z.fun
    xx=math.atan(scale/i); upper=math.exp(-2*i*xx/scale)*math.sin(xx)**2
    ledger=np.max([abs(sol.sol(x).reshape(3,-1)[:2].sum()-math.exp(-2*i*x/scale)) for x in np.linspace(0,2,21)])
    assert eta<=upper+1e-8 and ledger<1e-8
    return dict(M=M,t_ns=t*1000/(2*math.pi),eta=eta,universal_upper=upper,erasure_Q=max(0,2*eta-1),ledger=ledger,nfev=sol.nfev)
pumps=[pump(M) for M in [1,20,100,1000,10000]]
t,eta=one_opt(g,i,kp);assert abs(eta-pumps[0]['eta'])<1e-8
repeat=pump(10000,3e-12);assert abs(repeat['eta']-pumps[-1]['eta'])<1e-7
out=dict(version='V8',environment=dict(python=platform.python_version(),numpy=np.__version__,mpmath=mp.__version__),thermal_n_interval=str(niv),band=rows,thermal_rail=thermal,pumps=pumps,pump_high_accuracy=repeat,exact_M1=dict(t_ns=t*1000/(2*math.pi),eta=eta),scope='exact rational band bound; analytic channel and M1 optimum; floating ODE corroboration for M>1')
(ROOT/'data/results_v8.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
