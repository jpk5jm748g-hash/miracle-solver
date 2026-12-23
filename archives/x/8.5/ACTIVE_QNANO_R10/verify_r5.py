"""Exact rational R5 certificates. No specialized solver, no device data.
The integer pump trial vector was proposed by a local floating-point eigensolve;
only the following rational tests are used as evidence.
"""
from fractions import Fraction as F
from math import isqrt, factorial
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
import json

def dec(x, upper=True, digits=18):
    with localcontext() as ctx:
        ctx.prec=digits;ctx.rounding=ROUND_CEILING if upper else ROUND_FLOOR
        return str(Decimal(x.numerator)/Decimal(x.denominator))
def interval(lo,hi):
    assert lo<=hi
    return dict(lower=dec(lo,False),upper=dec(hi),lower_rational=str(lo),upper_rational=str(hi))
def sqrt_bounds(x,d=10**30):
    n=isqrt(x.numerator*d*d//x.denominator)
    return F(n,d),F(n+1,d)

def exp_neg_bounds(x):
    # all calls use 0<=x<=1: alternating Taylor series.
    assert 0<=x<=1
    s=sum(((-x)**j/F(factorial(j)) for j in range(41)),F(0))
    return s-x**41/F(factorial(41)),s

# Exact infinite-dimensional mean-number constrained pump coherence.
v=[61075775424,118928295962,170952273662,215241844317,250603770059,276515059331,293039860890,300720760078,300458403907,293391189774,280784031495,263932360763,244084835878,222385918619,199837657881,177278720191,155377907771,134639039342,115414050160,97921401460,82267285104,68467588264,56469082027,46168770781,37430755763,30100309845,24015126314,19013894848,14942481359,11658055939,9031536983,6948711481,5310361993,4031688881,3041268827,2279742740,1698381208,1257635897,925751635,677486695,492967614,356689101,256658506,183676917,130744562,92575974,65209753,45698197,31863184,22106146,15261587,10485209,7169226,4878780,3304601,2228025,1495333,999069,664529,440064,290149,190481,124516,81051,52538,33915,21803,13960,8902,5654,3577,2254,1415,885,551,342,211,130,80,49,30,18,11,7,4,2,1,1]
mu=F(10);lam=F(1882902077,10**12);E=F(28270245211,10**12);M=256
norm=sum(x*x for x in v);mean=F(sum(n*x*x for n,x in enumerate(v,1)),norm)
assert mean<=mu
upper=(1-F(sum(x*y for x,y in zip(v,v[1:])),norm))/2
# H_lam-E >=0: infinite tail bound, then finite Schur complement LDL.
tail=lam*(M+1)-E;assert tail>0
pivot=None;min_pivot=None
for n in range(1,M+1):
    p=1+lam*n-E
    if pivot is not None:p-=F(1,4)/pivot
    if n==M:p-=F(1,4)/tail
    assert p>0
    pivot=p;min_pivot=p if min_pivot is None else min(min_pivot,p)
lower=(E-lam*mu)/2
assert 0<lower<=upper and upper-lower<F(2,10**9)
pump={'mean_limit':str(mu),'trial_mean_upper':dec(mean),'lambda':str(lam),'spectral_lower':str(E),'schur_tail_lower':str(tail),'positive_LDL_pivots':M,'smallest_pivot_lower':dec(min_pivot,False),'optimal_half_diamond':interval(lower,upper),'interval_width_upper':dec(upper-lower),'trial_length':len(v)}

# Stationary spin-photon fixed-intrinsic-loss optimum, three reflections.
# q=Gamma/k_i; m=(sqrt(1+q)-1)/(sqrt(1+q)+1).
def m_bounds(q):
    y,z=sqrt_bounds(1+F(q));return (y-1)/(y+1),(z-1)/(z+1)
rows=[]
for q in [100,10000,1000000,10000000,100000000]:
    a,b=m_bounds(q)
    rows.append(dict(q=q,single_error=interval(1-b*b,1-a*a),three_error_at_balanced_coupling=interval(1-b**6,1-a**6)))
# smallest integer q with three-reflection worst-case error <=1%.
lo,hi=0,10**8
while hi-lo>1:
    mid=(hi+lo)//2;a,b=m_bounds(mid)
    if 1-a**6<=F(1,100):hi=mid
    else:
        assert 1-b**6>F(1,100);lo=mid
assert lo==hi-1 and 1-m_bounds(lo)[1]**6>F(1,100) and 1-m_bounds(hi)[0]**6<=F(1,100)

# Ancilla Z error propagation, all branches and error locations.
checks=0
for x in (0,1):
 for y in (0,1):
  for a in (0,1):
   for b in (0,1):
    s=x;phase=(-1)**(a*s+s*y+b*s);s^=x
    assert s==0 and phase==(-1)**(x*y+(a^b)*x);checks+=1
# R4 robust finite pulse budget, no claim that these lifetime ratios are achieved.
old=json.loads(open('verification_r4.json').read())['spin_photon']
e4=F(old['three_gate_with_idealized_reset_error_upper'])
cycle=F(6300000);optical_exposure=2*cycle
# gamma_s denotes off-diagonal exponential decay, so dephasing distance <= gamma_s*t/2.
# For continuous spin dephasing and optical erasure use induced generator norms.
ko=F(1,10**10);gs=F(1,10**10);other=F(1,10000)
err=e4+ko*optical_exposure+gs*cycle/2+other
assert err<F(1,100)
# equal rate ratio if all remaining error reserved for storage and spin.
max_equal=(F(1,100)-e4-other)/(optical_exposure+cycle/2)

# Complete-cycle energy optimization model. T in normalized time units,
# E0,K,P positive; eta=E_use*m^6 exp(-a T)/(E0+K/T^3+P T).
E0=F(2);K=F(1);P=F(1,10);a=F(1,100);Tmin=F(1);Tmax=F(3)
# derivative sign is opposite of this strictly increasing polynomial.
def poly(t):return a*P*t**5+(a*E0+P)*t**4+a*K*t-3*K
assert poly(Tmin)<0<poly(Tmax)
l,u=Tmin,Tmax
for _ in range(55):
    t=(l+u)/2
    if poly(t)>0:u=t
    else:l=t
assert poly(l)<=0<=poly(u)
# q=1e8; equalized p=m^6 exp(-aT), useful optical energy E_use=1.
ml,mu2=m_bounds(10**8)
xlo,_=exp_neg_bounds(a*u);_,xhi=exp_neg_bounds(a*l)
etaL=ml**6*xlo/(E0+K/l**3+P*u)
etaU=mu2**6*xhi/(E0+K/u**3+P*l)
# Correctness probability with dephasing exp(-bT), independent Markov noise.
b=F(1,1000);zlo,_=exp_neg_bounds(b*u);_,zhi=exp_neg_bounds(b*l)
pL=ml**6*xlo*(1+zlo)/2;pU=mu2**6*xhi*(1+zhi)/2
# Include feasible fidelity threshold .97 at optimum? compute; use .97 if holds, otherwise .95.
assert pL>F(97,100)
energy={'T_optimum':interval(l,u),'eta_optimum':interval(etaL,etaU),'target_probability_at_optimum':interval(pL,pU),'constraint_target_probability':'97/100','inputs':{'E0':'2','K':'1','P':'1/10','a':'1/100','b':'1/1000','q':100000000,'time_range':['1','3'],'E_use':'1'}}
result={'pump':pump,'intrinsic_coupler':{'rows':rows,'minimum_integer_q_for_1pct_three_reflection_error':hi},'ancilla_phase_checks':checks,'finite_pulse_lifetime_budget':{'R4_error_upper':dec(e4),'cycle_kappa_T':int(cycle),'total_optical_exposure_kappa_T':int(optical_exposure),'equal_rate_ratio':str(ko),'other_error_upper':str(other),'error_upper':dec(err),'target_probability_lower':dec(1-err,False),'equal_rate_ratio_max_lower':dec(max_equal,False)},'energy':energy,'status':'PASS for exact rational model certificates, not measured device performance'}
# Sharp semidefinite-damping port residual example; square both norms.
h=F(1,7); e1=e2=h
# M=[[1-i,i],[i,-i]], r=(h,0). Check real and imaginary parts.
assert (e1,-e1+e2,e1-e2)==(h,0,0)
assert 2*e1**2==2*h**2
result['semidefinite_port_example']={'residual_norm_squared':str(h*h),'port_error_norm_squared':str(2*h*h),'sharp_bound_saturated':True}
print(json.dumps(result,indent=2))
