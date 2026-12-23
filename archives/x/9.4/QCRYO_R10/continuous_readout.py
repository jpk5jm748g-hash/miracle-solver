#!/usr/bin/env python3
"""Interval-evaluated global optimality gap for a restricted rectangular-pulse readout certificate.
All times are ns internally. Full-word certificate uses union + Chernoff, not the true Bayes risk.
"""
import numpy as np, mpmath as mp, json, math
from pathlib import Path
from scipy.optimize import minimize_scalar
P=Path(__file__).resolve().parent
mp.iv.dps=35; iv=mp.iv; mp.mp.dps=45
N=48;m=12;eta=.45*.98**2;r=334e-9; target=.01/N
kap=2*np.pi*.008
# signed chi is immaterial for identical templates; choose explicit exact nominal magnitude
chi=2*np.pi*(.125**2*(-.25)/((-1.5)*(-1.75)))
tail=8/kap

def gram(t):
    lm=np.array([kap/2-1j*chi,kap/2+1j*chi]);a=(kap*np.sqrt(8)/2)/lm*np.array([1.,-1.]);c=np.r_[a.sum(),-a];z=np.r_[0j,-lm];ct=a*(-np.expm1(-lm*t));zt=-lm
    def I(c,z,T,w):
        return sum(x.conjugate()*y*(T if abs(s.conjugate()+v+1j*w)<1e-14 else np.expm1((s.conjugate()+v+1j*w)*T)/(s.conjugate()+v+1j*w)) for x,s in zip(c,z) for y,v in zip(c,z))
    vals=[float((kap*(I(c,z,t,w)+np.exp(1j*w*t)*I(ct,zt,tail,w))).real) for w in (2*np.pi*.1*np.arange(m))]
    B=vals[0]-max(sum(abs(vals[abs(i-j)]) for j in range(m) if i!=j) for i in range(m));return vals[0],B

def amp(t):
    D,B=gram(t);p=target-r*(t+tail)
    return np.inf if p<=0 or B<=0 else -2*np.log(2*p)/(eta*B)
def obj(t):
    a=amp(t);return t*a if a<=1 else 1e9+min(1e9,a)
# Find a witness numerically, then certify it and a global gap independently.
res=minimize_scalar(obj,bounds=(290,450),method='bounded',options={'xatol':1e-6});t0=round(res.x,5);a0=math.ceil((amp(t0)+.00002)*1e7)/1e7
assert 0<a0<=1
K=2*iv.pi*iv.mpf('.008');C=2*iv.pi*(iv.mpf('.125')**2*(-iv.mpf('.25'))/(iv.mpf('1.5')*iv.mpf('1.75')));T=8/K
ET=iv.mpf('.45')*iv.mpf('.98')**2; R=iv.mpf('334e-9'); Ptarget=iv.mpf('.01')/48
LM=[iv.mpc(K/2,-C),iv.mpc(K/2,C)];A=[(K*iv.sqrt(8)/2)/LM[0],-(K*iv.sqrt(8)/2)/LM[1]]; c=[A[0]+A[1],-A[0],-A[1]]; z=[iv.mpc(0),-LM[0],-LM[1]]
def conj(x):return iv.mpc(x.real,-x.imag)
# Only z0+conj(z0)=0; otherwise real part strictly negative unless k>0 constant term.
def J(c,z,t,w,k,constant):
    out=iv.mpc(0)
    for i in range(len(c)):
        for j in range(len(c)):
            s=conj(z[i])+z[j]+iv.mpc(0,w)
            integ=t if constant and i==j==0 and k==0 else (iv.exp(s*t)-1)/s
            out+=conj(c[i])*c[j]*integ
    return out

def integral(t,k=0):
    w=2*iv.pi*iv.mpf('.1')*k;ct=[a*(1-iv.exp(-lm*t)) for a,lm in zip(A,LM)];return (K*(J(c,z,t,w,k,True)+iv.exp(iv.mpc(0,w)*t)*J(ct,[-x for x in LM],T,w,k,False))).real

def point(x):return iv.mpf(str(x))
t=point(t0);a=point(a0);V=[integral(t,k) for k in range(m)]
row=[sum((abs(V[abs(i-j)]) for j in range(m) if j!=i),iv.mpf(0)) for i in range(m)];B=V[0]-max(x.b for x in row);assert B.a>0
error=48*(iv.exp(-ET*a*B/2)/2+R*(t+T));assert error.b<iv.mpf('.01')
U=t*a;L=U.a*iv.mpf('.99') # certify all continuous solutions >= 99% of witness energy
stack=[(150.,600.)];count=0;depth_min=1e9;minwidth=1e9;leaf=0
while stack:
    l,h=stack.pop();count+=1;tl=point(l);th=point(h);budget=Ptarget-R*(tl+T)
    if budget.b<=0:leaf+=1;continue
    # lower bound on required area using B <= D and optimistic residual jump at left endpoint.
    d=integral(iv.mpf([str(l),str(h)]));dm=d.b
    if dm<=0:leaf+=1;continue
    req=-2*iv.log(2*budget.b)/(ET.b*dm);lower=tl*req
    if req.a>1 or lower.a>=L.b:leaf+=1;minwidth=min(minwidth,h-l);continue
    if h-l<1e-5:raise RuntimeError((l,h,str(lower),str(L)))
    mid=(l+h)/2;stack.extend([(l,mid),(mid,h)])
    if count>200000:raise RuntimeError('too many intervals')
t_alt=iv.mpf('340');va=[integral(t_alt,k) for k in range(m)];ba=va[0]-max(sum((abs(va[abs(i-j)]) for j in range(m) if j!=i),iv.mpf(0)).b for i in range(m));err_alt=48*(iv.exp(-ET*ba/2)/2+R*(t_alt+T));assert err_alt.b<iv.mpf('.009');
# amplitude constraint sets a cap of 8 photons only in prescribed isolated-cell model.
H=6.62607015e-34;sumf=sum((5950+100*k)*1e6 for k in range(12))*4;sum_energy=H*sumf*(8*(2*np.pi*8e6)/4)*(float(U.b)*1e-9)
out=dict(N=N,group_size=m,T1_target_ms=3,rate_upper_s_inv=334,eta=.45,margin=.98,tail_ns=tail,pulse_ns=t0,power_fraction=a0,word_error_upper=float(error.b),B_lower=float(B.a),D_interval=[float(V[0].a),float(V[0].b)],window_ns=t0+tail,normalized_energy_lower_ns=float(L.a),normalized_energy_upper_ns=float(U.b),total_incident_read_energy_J=sum_energy,global_gap_relative_to_witness=.01,interval_nodes=count,interval_leaves=leaf,min_leaf_width_ns=minwidth,domain_ns=[150,600],alternate_340ns_full_power_word_bound=float(err_alt.b))
(P/'continuous_readout.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
