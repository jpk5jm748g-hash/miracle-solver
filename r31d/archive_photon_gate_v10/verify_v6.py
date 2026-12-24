"""V6 rational finite-rate certificate, exact-convergence control algorithm,
and floating-point diagnostics. No external solver or device data."""
from fractions import Fraction as Q
from math import isqrt, pi, sin, cos, asin, sqrt, exp, log
from pathlib import Path
import itertools, json, math, platform
import numpy as np
import scipy
from scipy.linalg import expm, norm
from scipy.integrate import solve_ivp
P=Path(__file__).resolve().parent
# Rational arithmetic, including an independent Machin identity enclosure.
def atan_bounds(x,n):
    a=sum(((-1)**j*x**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0)); b=a+(-1)**n*x**(2*n+1)/Q(2*n+1)
    return min(a,b),max(a,b)
a,b=atan_bounds(Q(1,5),16); c,d=atan_bounds(Q(1,239),8)
pi_lo=Q(31415926,10**7); pi_hi=Q(355,113)
assert pi_lo<16*a-4*d<16*b-4*c<pi_hi
lam=Q(1,10**6); G=Q(3,50); q=lam/G
D=Q(1393,50000)
assert Q(2449,10)**2<59999<Q(244947,1000)**2
assert 244**2<59999 and G/2/244<Q(1,8000)
# V5 exact path with changed angle, plus the exact chord loss factor.
Bu=2*lam*(pi_hi-D)*Q(244947,1000)/(1-Q(1,64000000))+8*lam/244
assert 0<Bu<1
Bfloor=lambda b: 1-b+b*b/2-b**3/6
Bceil=lambda b: 1-b+b*b/2
r_up=1/(1+lam*(pi_lo-D)*Q(2449,10)/2)
cos_lo=1-D**2/2
def ratio(r,c):
    return Q(1) if r<=c else (1-c*c)/(1+r*r-2*r*c)
flo=Bfloor(Bu)*ratio(r_up,cos_lo)
f0=Q(99847566,10**8); assert flo>f0
# All sufficiently good controls have q(t)<1/5 (V5 localization).
assert Q(213,500)**3>3*(1-f0)/G and Q(213,500)**2/f0<Q(1,5)
# Principal phase defect is at most .081 rad.
dmax=Q(81,1000); assert 1-dmax*dmax/2+dmax**4/24<2*f0-1
# For s=1 or 21/20, minimum weighted angular cost at q_minus<2s*q.
def root_lo(x,N=10**12):
    assert x>=0
    return Q(isqrt(x.numerator*N*N//x.denominator),N)
Bmax=1-f0+(1-f0)**2/2+(1-f0)**3/(3*f0)
s=Q(21,20)
for t in (Q(1),s):
    assert 2*t*q<Q(1,5)<Q(1,4) and 2*t*q*(1-4*t*q)>t*q
c0=2*root_lo(lam*G)*(1-2*q); cs=2*root_lo(s*lam*G)*(1-2*s*q)
upper=Q(0); ix=None
for i in range(810):
    lo=Q(i,10000); hi=lo+Q(1,10000); ang=pi_lo-hi
    X=max(Q(0),(cs*ang-Bmax)/(s-1)); r=root_lo(f0*(1+X)); z=1-lo*lo/2+lo**4/24
    assert 0<r<=1 and 0<z<=1 and 0<c0*ang<1
    f=Bceil(c0*ang)*ratio(r,z)
    if f>upper: upper=f; ix=i
assert flo>Q(9984756686,10**10) and upper<Q(9984759417,10**10)
assert upper-flo<Q(273,10**9)
# Independent ODE replay of the new protocol.
l=float(lam); Gf=float(G); theta=asin(sqrt(float(q))); v=.5; st=sin(theta); ct=cos(theta)
drift=Gf*st*ct/2; omega=math.tan(theta)*sqrt(1-drift**2); detuning=omega/(math.tan(theta)**2)
angle=pi-float(D); tr=theta/v; ta=angle/omega; T=2*tr+ta; J=(theta-st*ct)/v+st**2*ta; R=exp(-Gf*J/2)
def rad(y,phase,up):
    def rhs(t,y):
        th=v*t if up else theta-v*t; u=-1j*((v if up else -v)+Gf*sin(th)*cos(th)/2)*np.exp(1j*phase)
        return np.array([[0,-1j*u],[-1j*u.conjugate(),-Gf/2]],complex)@y
    sol=solve_ivp(rhs,(0,tr),y,rtol=2e-13,atol=2e-15); assert sol.success
    return sol.y[:,-1]
y=rad(np.array([1+0j,0j]),0,True); u=complex(-omega*ct/st,-drift)
H=np.array([[omega,u],[u.conjugate(),detuning-1j*Gf/2]],complex)
y=np.diag([np.exp(1j*angle),1])@expm(-1j*H*ta)@y; y=rad(y,angle,False)
res=norm(y-np.array([R*np.exp(1j*angle),0])); assert res<2e-9

def score(a,T,lam):
    dz=-a-1
    p=np.clip(-dz.real/abs(dz)**2,0,1) if abs(dz)>0 else 0.
    return float(exp(-lam*T)*abs(1+p*dz)**2)
Fnum=score(y[0],T,l); assert float(flo)<=Fnum<=float(upper)
# Finite control enumeration: small diagnostic only. Formula in paper gives
# exact convergence at arbitrary N; exhaustive large-N enumeration is expensive.
def alphabet(g,N):
    return [g*complex(j,k)/N for j in range(-N,N+1) for k in range(-N,N+1) if j*j+k*k<=N*N]
def generator(u,G): return np.array([[0,-1j*u],[-1j*u.conjugate(),-G/2]],complex)
def grid_max(g,G,lam,Tmax,N):
    h=Tmax/N; U=[expm(h*generator(u,G)) for u in alphabet(g,N)]; best=0.; count=0
    def visit(y,j):
        nonlocal best,count
        count+=1; best=max(best,score(y[0],j*h,lam))
        if j<N:
            for M in U: visit(M@y,j+1)
    visit(np.array([1+0j,0j]),0)
    M=g+G/2
    err=(2*M*M*Tmax+2*g+lam)*h+4*g*Tmax/N
    return {'N':N,'alphabet_size':len(U),'nodes':count,'floating_grid_max':best,'analytic_discretization_bound':err}
grids=[grid_max(1,.06,.1,4,N) for N in (1,2,3)]
# Random (fixed seed) contractive averaging tests, not global certificates.
rng=np.random.default_rng(617); max_ratio=0.
for _ in range(100):
    us=.9*np.exp(2j*pi*rng.random(8)); h=.03; U=np.eye(2,dtype=complex)
    for u in us: U=expm(h/len(us)*generator(u,.06))@U
    Ubar=expm(h*generator(np.mean(us),.06)); max_ratio=max(max_ratio,norm(U-Ubar,2)/((1+.06/2)**2*h*h))
assert max_ratio<1
# Direct three-wave mixing: exact finite invariant sector and unequal loss.
# Five-dimensional code plus converted two-photon state. Common lambda=2k.
def direct(g,k,kc):
    lam=2*k; G=kc-lam; Om=sqrt(g*g-G*G/16); t=pi/Om
    A=np.zeros((5,5),complex); A[3,4]=A[4,3]=g; A-=.5j*np.diag([lam]*4+[kc]); K=expm(-1j*A*t)
    expect=np.diag([exp(-lam*t/2)]*3+[-exp(-kc*t/4-lam*t/4),-exp(-kc*t/4-lam*t/4)])
    error=norm(K-expect,2); assert error<2e-14
    F=exp(-max(lam,(lam+kc)/2)*t)
    return {'gT':g*t,'lambda_over_g':lam/g,'kappa_c_over_g':kc/g,'F_and_Pmin':F,'matrix_residual':error}
three=[direct(1,0,0),direct(1,1e-5,2e-5),direct(1,5e-7,.060001),direct(1,1e-5,0)]
# Rational lower bound for balanced case, g=1: exp(-2e-5*pi)>=1-2e-5*pi_hi.
balanced_floor=1-Q(2,10**5)*pi_hi; assert balanced_floor>Q(99993716,10**8)
# Positive-frequency tail example; use ratio carrier/sigma=10^5, pi>3.
ratio_carrier=Q(10**5); neg_tail=Q(4)/(27*ratio_carrier**3*(1-1/ratio_carrier**2)**2)
assert neg_tail<Q(149,10**18)
# Phase-selection rule verified on periodic ring with finite discrete Fourier sum.
N=64; phi=2*pi*np.arange(N)/N; matches=[]
for a,b,c in [(3,5,8),(3,5,9),(-2,4,2),(7,-4,0)]:
    val=np.mean(np.exp(1j*(a+b-c)*phi)); target=float(a+b==c); assert abs(val-target)<1e-14; matches.append(float(abs(val-target)))
# Lorentz passivity identity tested at arbitrary real harmonic parameters.
omega0=2.1; w=1.3; gam=.07; f=.4; eps0=1.; E=.8+.3j
pol=eps0*f*E/(omega0**2-w*w-1j*gam*w)
Pheat=gam*w*w*abs(pol)**2/(2*eps0*f); Pdisp=w*eps0/2*(f/(omega0**2-w*w-1j*gam*w)).imag*abs(E)**2
assert abs(Pheat-Pdisp)<1e-14
report={'model_only':True,'external_solver':False,'versions':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__},'unrestricted':{'lower_fraction':str(flo),'upper_fraction':str(upper),'lower':float(flo),'upper':float(upper),'width':float(upper-flo),'angle_bins':810,'max_upper_bin':ix,'phase_defect_rad':float(D),'gT':T,'gJ':J,'ODE_fidelity':Fnum,'ODE_state_residual':float(res)},'finite_grid_diagnostic':grids,'averaging_test_max_bound_ratio':float(max_ratio),'direct_three_wave':three,'balanced_rational_F_lower':float(balanced_floor),'balanced_F_lower_fraction':str(balanced_floor),'positive_frequency_negative_mass_upper':float(neg_tail),'ring_fourier_max_residual':max(matches),'Lorentz_power_identity_residual':abs(Pheat-Pdisp),'status':'PASS: Fraction certificate, local ODE/matrix diagnostics, small grid enumeration. Large-N global enumeration, actual Maxwell/QED hardware and measurements NOT executed.'}
(P/'verification_v6.json').write_text(json.dumps(report,indent=2)+'\n'); print(json.dumps(report,indent=2))
