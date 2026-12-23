"""Exact rational certificate for the unchanged R05/R06 torus at q=1.
Uses a signed gradient/solenoidal coercivity proof, not a mesh residual.
All asserted numeric bounds are exact fractions; decimal outputs are display only.
"""
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path
import json, platform
D=Path(__file__).resolve().parent

def f(s):return Q(str(s))
# exact interval helpers (real rational endpoints)
def iv(x): return (Q(x),Q(x))
SCALE=10**38
def outward(a,b):return Q(a*SCALE//1,SCALE), Q(-((-b*SCALE)//1),SCALE)
def add(a,b):return outward(a[0]+b[0],a[1]+b[1])
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
    t=[x*y for x in a for y in b];return outward(min(t),max(t))
def div(a,b):
    assert not b[0]<=0<=b[1]
    return mul(a,(1/b[1],1/b[0]))
def scale(a,b):return mul(a,iv(b))
def powi(a,n):
    y=iv(1)
    for _ in range(n):y=mul(y,a)
    return y
def sincos(a,kind,M=24):
    # Taylor about zero; bounded Lagrange remainder on [-b,b].
    b=max(abs(x) for x in a);p=iv(0)
    for k in range(M+1):
        n=2*k+(kind=='sin');p=add(p,scale(powi(a,n),Q((-1)**k,factorial(n))))
    degree=2*M+(kind=='sin');err=b**(degree+1)/factorial(degree+1)
    return outward(p[0]-err,p[1]+err)
# Machin's formula and alternating arctangent series certify pi.
def atan_alt(x,n=32):
    s=sum((-1)**k*x**(2*k+1)/Q(2*k+1) for k in range(n));e=x**(2*n+1)/Q(2*n+1)
    return (s,s+e) if n%2==0 else (s-e,s)
pi_exact=sub(scale(atan_alt(Q(1,5)),16),scale(atan_alt(Q(1,239)),4))
pi_lo=f('3.141592653589793238462643383279');pi_hi=f('3.141592653589793238462643383280'); assert pi_exact[0]>pi_lo and pi_exact[1]<pi_hi
pi=(pi_lo,pi_hi)
N=32; a=Q(1,20); R=Q(1,4); Re=Q(5,4); delta=Q(1,100); rho=R+a; dmin=Re-rho;dmax=Re+rho
V=2*pi_hi**2*R*a*a; assert V<f('.01235')
alpha_min=f('.6582119569')*f('.8')/(17*f('8.45')**2)
alpha_max=f('.6582119569')*f('.8')/(11*f('8.45')**2)
chi_re=(f('.8')/f('8.45'))**2
# Toroidal reflection extension: exact rational constants.
Cext=1+Q(104,11); static_gap=1/Cext
# K1-K0: dynamic Hessian series, max coefficient at n >= 3.
Dmax=2*rho; hess=sum(Q(max(n-1,(n-1)*(n-2)),factorial(n))*Dmax**(n-2) for n in range(2,9))
first=Q(8*7,factorial(9))*Dmax**7
# for n>=9, coefficient ratio <= 1/2 (indeed n/(n-2)/(n+1)*Dmax < .1)
assert hess+2*first<1
ball=f('.145');assert 4*pi_lo*ball**3/3>V
Kreg=ball**2 # Schur: kernel <=2/(4pi r); ball rearrangement
cross=rho*V/(6*pi_lo)
mu_g=f('.0645');mu_s=f('.0087')
assert static_gap-chi_re-Kreg-cross>mu_g
assert chi_re-cross>mu_s
# Bright S component norm, ring Poisson identity, and solenoidal source norm.
t=rho/Re; invr2=(1+t**N)/(1-t**N)/(1-t*t)/Re**2
assert invr2<f('.68'); assert f('.825')**2>invr2
assert max(1-1/r**2+1/r**4 for r in (dmin,dmax))<f('1.1')**2
assert 1+3/dmin**2+9/dmin**4<16
Sz=f('1.1')*f('.825')+4*a*a/dmin*f('.68')
Sr=4*a*f('.68')
Sg=f('.047'); Ss=f('.002')
assert V*N*(Sz**2+Sr**2)/(4*pi_lo)**2<Sg**2
# g'(r), g''(r), g'/r decrease in modulus for r>0.
gp=f('.123');gpp=f('.205')
assert (1+1/dmin**2)/(4*pi_lo*dmin)**2<gp**2
assert (dmin**4+4)/(4*pi_lo*dmin**3)**2<gpp**2
assert gp/dmin<gpp
assert V*N*((a*rho*gpp)**2+(a*a*gp/(2*dmin))**2)<Ss**2
# Complete squares: lambda ||P||^2 <= Sg^2/4(mu_g-lambda)+Ss^2/4(mu_s-lambda).
lam=f('.0078'); P2=(Sg**2/(4*(mu_g-lam))+Ss**2/(4*(mu_s-lam)))/lam
P=f('1.18'); assert P2<P**2
# Exact free-space ring rate and splitting from radial sine/cosine intervals.
rate=iv(1);split=iv(0)
# point source rate gamma_ii=1; finite radial h^2 common to every far-field term.
for j in range(1,N):
    r=scale(sincos(scale(pi,Q(j,N)),'sin'),2*Re)
    sn=sincos(r,'sin');cs=sincos(r,'cos');r2=powi(r,2);r3=powi(r,3)
    rate=add(rate,scale(add(div(sn,r),sub(div(cs,r2),div(sn,r3))),Q(3,2)))
    shift=scale(div(sub(mul(sub(iv(1),div(iv(1),r2)),cs),div(sn,r)),r),Q(-3,4))
    if j%2:split=add(split,scale(shift,2))
h=(1-delta**2/6,Q(1)); F=mul(rate,powi(h,2)); split=mul(split,powi(h,2))
# R06 used an on-shell exchange convention; scatter split norm from source and polarization.
# Dark source: R05 certificate B_N^2 < 8.934e-15, coercivity gives P_d <= ||S_d||/alpha_min.
Sdark2=f('8.934e-15');Ddark=None
# Verify that archived exact geometry bound really implies this uniform source norm.

# Recompute R05 angular bound directly, taking t=4 and r_*=.24 if admissible;
# use all five certified pairs and the minimum, as in R05.
Bs=[]
for t0,r0 in [(Q(3),Q(1,2)),(Q(7,2),Q(9,20)),(Q(15,4),Q(3,8)),(Q(39,10),Q(3,10)),(Q(4),Q(6,25))]:
    assert r0*r0<Re*Re+rho*rho-Re*rho*(t0+1/t0)
    assert Re*Re+rho*rho+a*a+Re*rho*(t0+1/t0)<4
    assert 2*rho<Re*(t0+1/t0)
    Dstar=Q(31,100)+Re*t0
    Mt=8/(12*r0)*(1+1/r0+1/r0**2+(1+3/r0+3/r0**2)*a*Dstar/r0**2)
    Bs.append(V*N*(2*Mt*t0**(-N//2)/(1-t0**(-N)))**2)
assert min(Bs)<Sdark2
# Dark axial-mirror mode also satisfies signed coercivity. Its Cartesian
# moments through order 14 vanish by C32 character -1.
Pd2=min(Bs)/mu_s**2
Dd=6*pi_hi*alpha_max*Pd2
# Direct alternating field: Bessel orders ±16+32k; orthogonality in azimuth.
# |J_l(x)|<= (x/2)^|l|/|l|! for 0<=x<=1.25 by alternating series.
# All positive orders 16,48,80,...; bound successive squared term ratio by (Re/2)^64.
Fd=2*N*(Re/2)**N/Q(factorial(N//2)**2)/(1-(Re/2)**(2*N))
# Material angular moment remainder, squared radial norm bound.
Ld2=Q(3,2)*V*Pd2*rho**30/Q(factorial(15)**2)
# (sqrt(Fd)+sqrt(Ld2))^2 <=2(Fd+Ld2).
Rd=2*(Fd+Ld2); Ddark=f('1.5e-12'); assert Rd+Dd<Ddark
scatter_shift=3*pi_hi*(Sg*P+Sdark2/mu_s)
Delta=f('213');assert max(abs(x) for x in split)+scatter_shift<Delta
Flo=f('4.05');Fhi=f('4.06');assert F[0]>Flo**2 and F[1]<Fhi**2
Lhi=f('.112');assert V<Lhi**2
Rlo=(Flo-Lhi*P)**2;Rhi=(Fhi+Lhi*P)**2; Dhi=6*pi_hi*alpha_max*P2
assert Rlo>f('15.34');assert Rhi+Dhi<f('17.60')
beta=Rlo/(Rlo+Dhi)
# Positive absorption floor using the imaginary axial incident field and ||A|| bound.
Ahi=f('1.032'); assert 1+Kreg+chi_re+alpha_max<Ahi
Vlo=2*pi_lo**2*R*a*a
Slo2=N*Vlo*h[0]**2*(1-dmax**2/5)**2/(6*pi_hi)**2
Dlo=6*pi_lo*alpha_min*Slo2/Ahi**2
beta_upper=1-Dlo/(Rhi+Dhi)
# Design target for a future conforming reconstruction: norm <=.22 and residual <=.001.
# This tests the implication, not the residual of the historical collocation solution.
Ptrial=f('.22')+f('.001')/mu_s
Btrial=(Flo-Lhi*Ptrial)**2
Dtrial=6*pi_hi*alpha_max*Ptrial**2
beta_trial=Btrial/(Btrial+Dtrial)
assert beta_trial>f('.9999')
# Finite pulse error bound vs lossless detuned pulse. Full amplitude, no projections.
g=Q(10000); Ts=Q(1000);tw=Q(1)
tp_hi=pi_hi/(2*g); eps=(Delta/(2*g))**2
# cos(pi eps/4) >=1-1/2(pi eps/4)^2. product lower by subtracting both deficits.
a_unit=1-eps/2-(pi_hi*eps/4)**2/2
# exp(-14)<1e-6 via positive exponential series; applies also to exp(-gamma_b Ts/2).
assert sum(Q(14)**j/factorial(j) for j in range(35))>10**6
exp_upper=Q(1,10**6)
# For a rotationally invariant equatorial belt, polar-cap leakage <= constant^2 weighted cap integral.
# |n-n_pole|<=sqrt2 sqrt(1-u^2); use 1.415>sqrt2; ||L(n)||<=sqrtV P(1+sqrt2 rho)*sqrt(1-u^2).
assert f('5.657')**2>N and f('1.415')**2>2
Ccap=f('5.85'); assert f('5.657')+Lhi*P*(1+f('1.415')*rho)<Ccap
rows=[]
for cap in (Q(1),f('.995'),f('.99'),f('.985'),f('.98'),f('.95')):
    missed=Q(3,2)*Ccap**2*(Q(2,3)-cap+cap**3/3)
    for nr in (Q(0),f('1e-7'),f('1e-6'),f('1e-5')):
        gamhi=Rhi+Dhi+nr
        port=(Rlo-missed)/(Rlo+Dhi+nr)
        assert port>0
        switch=a_unit-gamhi*tp_hi/2
        # U symmetric. Bound |(U D U)bb| >= |Udb|^2 exp(-gamma_d Ts/2) - |Ubb|^2 exp(-gamma_b Ts/2).
        # Use |Ubb|<=1 (contractive). exp(-gamma_d Ts/2)>=1-gamma_d Ts/2.
        A=switch**2*(1-(Ddark+nr)*Ts/2)-exp_upper
        assert A>0
        eta=port**2*(1-exp_upper)**2*A**2
        rows.append(dict(belt=float(cap),nr=float(nr),missed_rate_upper=float(missed),port_lower=float(port),swap_amplitude_lower=float(switch),cycle_lower=float(eta),cycle_exact=str(eta)))
assert beta>f('.998855')
assert Q(rows[0]['cycle_exact'])>f('.991980')
assert Q(next(x for x in rows if x['belt']==.99 and x['nr']==0)['cycle_exact'])>f('.991319')
assert Q(next(x for x in rows if x['belt']==.99 and x['nr']==1e-6)['cycle_exact'])>f('.990328')
# Continuous residual error propagation: signed coercivity uniform on axial-mirror subspace.
# For any Ptilde in this subspace, error <= ||r||/mu_s (both mu_g,mu_s >= mu_s).
# This constant is independent of the small material imaginary part at fixed declared chi interval.
res=dict(note=__doc__,python=platform.python_version(),pi_interval=[str(pi_lo),str(pi_hi)],gradient_gap=float(static_gap),Kreg_upper=float(Kreg),imag_cross_upper=float(cross),mu_g=float(mu_g),mu_s=float(mu_s),source_upper=float(Sg),solenoidal_source_upper=float(Ss),polarization_norm_upper=float(P),polarization_norm_squared_upper=float(P2),vacuum_rate_interval=[float(x) for x in F],coherent_vacuum_splitting_interval=[float(x) for x in split],coherent_splitting_upper=float(Delta),R_lower=float(Rlo),R_upper=float(Rhi),D_upper=float(Dhi),D_lower=float(Dlo),beta_lower=float(beta),beta_upper=float(beta_upper),dark_R_upper=float(Rd),dark_D_upper=float(Dd),dark_total_upper=float(Ddark),dark_lifetime_lower=float(1/Ddark),trial_norm_plus_residual_beta_lower=float(beta_trial),residual_inverse_upper=float(1/mu_s),rows=rows,exact={k:str(v) for k,v in dict(P2=P2,Rlo=Rlo,Rhi=Rhi,Dhi=Dhi,Dlo=Dlo,beta=beta,beta_upper=beta_upper,Rd=Rd,Dd=Dd,Ddark=Ddark,beta_trial=beta_trial,mu_g=mu_g,mu_s=mu_s,source_dark_squared=min(Bs)).items()})
(D/'r07_certificate.json').write_text(json.dumps(res,indent=2)); print(json.dumps({k:v for k,v in res.items() if k not in ('rows','exact')},indent=2));print('cycle endpoints:',[(r['belt'],r['nr'],r['cycle_lower']) for r in rows])
