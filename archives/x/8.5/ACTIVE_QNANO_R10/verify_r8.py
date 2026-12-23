#!/usr/bin/env python3
"""Exact rational certificates for R8. No external solver, no device data fitted."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from math import factorial
import json, platform

def dot(a,b): return sum((x*y for x,y in zip(a,b)),F(0))
def mv(A,x): return [dot(row,x) for row in A]
def solve(A,b):
    a=[list(map(F,r))+[F(v)] for r,v in zip(A,b)]; n=len(a)
    for i in range(n):
        j=next(j for j in range(i,n) if a[j][i]); a[i],a[j]=a[j],a[i]
        z=a[i][i]; a[i]=[v/z for v in a[i]]
        for j in range(n):
            if j!=i:
                z=a[j][i]; a[j]=[v-z*w for v,w in zip(a[j],a[i])]
    return [r[-1] for r in a]
def dec(x, digits=18, upper=False):
    n=x.numerator*10**digits; d=x.denominator
    z=-((-n)//d) if upper else n//d
    return ('-' if z<0 else '')+str(abs(z)//10**digits)+'.'+str(abs(z)%10**digits).zfill(digits)
def enclosure(lo,hi,digits=18): return [dec(lo,digits),dec(hi,digits,True)]

def branch(T,M,bright):
    # dimensionless a=1, external rate x=7, gamma=3, g=6
    x=F(7); A=[[F(-4),F(-6)],[F(6),F(-3,2)]] if bright else [[F(-4)]]
    n=len(A); D=[F(1),F(3)] if bright else [F(1)]; e=[F(1)]+[F(0)]*(n-1)
    h=solve(A,[-v for v in e])
    # exact Lyapunov matrix P; all entries independently solved
    B=[]; rhs=[]
    for i in range(n):
        for j in range(n):
            B.append([(A[k][i] if l==j else 0)+(A[l][j] if k==i else 0) for k in range(n) for l in range(n)])
            rhs.append(-D[i] if i==j else 0)
    pp=solve(B,rhs); P=[pp[i*n:(i+1)*n] for i in range(n)]
    assert all(P[i][j]==P[j][i] for i in range(n) for j in range(n))
    assert P[0][0]>0 and (n==1 or P[0][0]*P[1][1]>P[0][1]**2)
    # skew coupling, negative diagonal: Euclidean contraction. ||A||2 <= max abs row sum (abs(A) symmetric)
    L=max(sum(map(abs,row)) for row in A)
    err=(L*T)**M*T/factorial(M+1)
    assert err<F(1,10**24)
    y=[F(0)]*n; Y=[F(0)]*n; v=[T*z for z in e]
    for k in range(1,M+1):
        y=[a+b for a,b in zip(y,v)]; Y=[a+T*b/F(k+1) for a,b in zip(Y,v)]
        v=[T*z/F(k+1) for z in mv(A,v)]
    # Y = integral y(t) dt, error <= T*err; after pulse tail included via Lyapunov P
    hD=[a*b for a,b in zip(h,D)]; hP=mv(P,h)
    loss=x/T*(-T*dot(hD,h)+2*dot(hD,Y)+2*dot(hP,y))
    loss_err=2*x/T*(T*sum(map(abs,hD))+sum(map(abs,hP)))*err
    t=(1-x/T*Y[0])*(1 if bright else -1); terr=x*err
    s=1-loss; serr=loss_err
    assert t-terr>0 and s-serr>0 and s+serr<1
    return (t-terr,t+terr,s-serr,s+serr,err)

def min_q(ts,ss,eps):
    # For fixed s the smallest nonnegative t on convex hull attained on a segment.
    best=None; witness=None
    for i,j in combinations_with_replacement(range(len(ts)),2):
        t0=ts[i]; dt=ts[j]-t0; s0=ss[i]; ds=ss[j]-s0
        aa=dt*dt; bb=2*t0*dt-(1-eps)*ds
        cc=t0*t0-(1-eps)*(s0+eps)
        qs=[F(0),F(1)]
        if aa: qs.append(max(F(0),min(F(1),-bb/(2*aa))))
        for q in qs:
            z=aa*q*q+bb*q+cc
            if best is None or z<best: best=z; witness=(i,j,q)
    return best,witness

def channel(T,M):
    rows=[(F(1),F(1),F(1),F(1),F(0)),branch(T,M,False),branch(T,M,True)]
    tl,th,sl,sh,_=zip(*rows)
    lo=F(0); hi=F(1)
    for _ in range(70):
        mid=(lo+hi)/2
        if min_q(tl,sh,mid)[0]>=0: hi=mid
        elif min_q(th,sl,mid)[0]<0: lo=mid
        else: break
    assert hi-lo<F(1,10**18)
    assert min_q(tl,sh,hi)[0]>=0 and min_q(th,sl,lo)[0]<0
    i,j,q=min_q(th,sl,lo)[1]
    return {'T':str(T),'Taylor_degree':M,'branches':{name:{'t':enclosure(r[0],r[1]),'s':enclosure(r[2],r[3]),'state_residual_lt': '1e-24' if r[4] else '0'} for name,r in zip(['bypass','dark','bright'],rows)},'half_diamond':enclosure(lo,hi),'interval_width_le':'1e-18','lower_witness':{'branches':[i,j],'weight_on_second':dec(q)}}

# robust static co-tuning; all intervals chosen acceptance hypotheses, not confidence intervals
box=[(F(54,100),F(60,100)),(-F(10,100),F(10,100)),(F(8,100),F(10,100)),(F(187,100),F(191,100))]
vals=[]
for a,b,c,d in product(*box):
    det=a*d-b*c; assert det>0
    vals.append((abs((d-b)/det),abs((a-c)/det)))
vmax=[max(row[i] for row in vals) for i in range(2)]
reach=F(200)/max(vmax)
# exact alternating-series enclosure for exp(-x), x>=0 <= 3
# Taylor integral remainder sign, |err| <= x^(m+1)/(m+1)!; no transcendental FP

def exp_neg(x,n=100):
    assert x>=0
    a=F(1); t=F(1)
    for k in range(1,n+1): t*= -x/k; a+=t
    b=a-t*x/(n+1)
    return min(a,b),max(a,b)

# two-node collocated impulse example C=I, L=[[2,-1],[-1,2]], period 4, four identical pulses
# peak sum = 1/2/(1-exp(-1)) + 1/2/(1-exp(-3))
a,b=exp_neg(F(1)); c,d=exp_neg(F(3))
thermal=(F(1,2)/(1-a)+F(1,2)/(1-c),F(1,2)/(1-b)+F(1,2)/(1-d))
# local illustrative physical thermal model, R7 per-cycle heat: 2*(16/3)*50*(20 fF)^2*1V^2/(10 ns)
E=2*F(16,3)*50*F(20,10**15)**2/F(10,10**9); C=F(1,10**12); G=F(1,10**7); tau=C/G; delta=E/C
# 10 MHz impulses, dt/tau=1/100
l,u=exp_neg(F(1,10**7)/tau)
physical=(delta/(1-l),delta/(1-u))
# 1 mK cap: bisection of minimum period via exp(-dt/tau)<=1-delta/cap
cap=F(1,1000); target=1-delta/cap; ldt=F(0); udt=F(1,10**5)
for _ in range(80):
    m=(ldt+udt)/2; l,u=exp_neg(m/tau)
    if u<=target: udt=m
    elif l>target: ldt=m
    else: break
assert ldt>0
# spin-independent symmetric port imbalance: amplitudes (1+delta,1-delta), norm leakage exact squared
# 3 encounters total 0.002: require 2*sqrt(q) <= 1/1500 per encounter.
port_budget=F(1,1500); qmax=port_budget**2/4
# rational witness delta=1/3000 makes 2sqrt(delta^2/(1+delta^2)) < 1/1500
imb=F(1,3000); q=imb**2/(1+imb**2); assert q<qmax
results={'qualification':'All channel, thermal and control boxes are specified mathematical examples; no actual hardware measurements or external solver. Decimal endpoints outward rounded.', 'python':platform.python_version(), 'channel':[channel(F(2),100),channel(F(8),300)], 'port':{'per_encounter_half_diamond_bound':str(port_budget),'max_orthogonal_input_power':str(qmax),'relative_amplitude_imbalance_witness':str(imb),'witness_leakage_power':str(q)}, 'cotuning':{'hypothetical_matrix_intervals_pm_per_V':[[str(v) for v in r] for r in box],'voltage_cap_V':200,'maximum_V_per_pm':[str(v) for v in vmax],'symmetric_guaranteed_shift_pm':enclosure(reach,reach)}, 'thermal':{'two_node_uniform_peak':enclosure(*thermal),'illustrative_heat_per_cycle_J':str(E),'C_J_per_K':str(C),'G_W_per_K':str(G),'10_MHz_peak_K':enclosure(*physical),'max_rate_at_1_mK_Hz':enclosure(1/udt,1/ldt,6)}}
print(json.dumps(results,indent=2))
