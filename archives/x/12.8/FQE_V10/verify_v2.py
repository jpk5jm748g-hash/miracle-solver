"""FQE V2: rational a posteriori spectral certificates and analytic reduced models.
No external device solver. All interval endpoints in spectral certificate are exact fractions.
"""
from fractions import Fraction as F
from math import isqrt, factorial, sqrt, pi, exp, log, sin, cos, atan, sinh, ceil
import json, csv, math, platform
import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.constants import c, hbar, e, epsilon_0, mu_0
from scipy.optimize import brentq
from pathlib import Path
ROOT=Path(__file__).resolve().parent
mp.mp.dps=65
S=10**55
class I:
    def __init__(self,l,h=None): self.l=F(l); self.h=F(l if h is None else h); assert self.l<=self.h
    def __add__(a,b):
        b=asI(b); return I(a.l+b.l,a.h+b.h)
    __radd__=__add__
    def __neg__(a): return I(-a.h,-a.l)
    def __sub__(a,b): return a+-asI(b)
    def __rsub__(a,b): return asI(b)+-a
    def __mul__(a,b):
        b=asI(b); v=[a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h]; return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=asI(b); assert b.l*b.h>0; return a*I(1/b.h,1/b.l)
    def sq(a):
        return I(0 if a.l<=0<=a.h else min(a.l*a.l,a.h*a.h),max(a.l*a.l,a.h*a.h))
    def sqrt(a):
        assert a.l>=0
        def down(x): return isqrt((x.numerator*S*S)//x.denominator)
        return I(F(down(a.l),S),F(down(a.h)+1,S))
    def mid(a): return (a.l+a.h)/2
    def ab(a): return max(abs(a.l),abs(a.h))
def asI(x): return x if isinstance(x,I) else I(x)
def arctan_inv(n,terms):
    z=sum((F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(terms)),F(0))
    rem=F((-1)**terms,(2*terms+1)*n**(2*terms+1)); return I(min(z,z+rem),max(z,z+rem))
PI=16*arctan_inv(5,52)-4*arctan_inv(239,22)
T=PI/2
# Taylor at a rational center of the reduced angle, Lipschitz radius for interval.
def cs(theta):
    k=round(theta.mid()/(2*PI.mid())); x=theta-2*k*PI
    center=F(round(x.mid()*10**44),10**44); rad=(x-center).ab(); assert abs(center)<4
    co=sum(((-1)**j*center**(2*j)/factorial(2*j) for j in range(35)),F(0))
    si=sum(((-1)**j*center**(2*j+1)/factorial(2*j+1) for j in range(35)),F(0))
    errc=abs(center)**69/factorial(69)+rad
    errs=abs(center)**70/factorial(70)+rad
    return I(co-errc,co+errc),I(si-errs,si+errs)
def mpf(q): return mp.mpf(q.numerator)/q.denominator
def rat(x): return F(mp.nstr(x,48))
def outward(x, digits=15, upper=False):
    s=10**digits; a=x*s; n=-((-a.numerator)//a.denominator) if upper else a.numerator//a.denominator
    return f'{n//s}.{n%s:0{digits}d}' if n>=0 else str(F(n,s))

def cert(K,r,M=36):
    m=F('510998.95'); K=F(K); r=F(r); n=M+1
    p=(I(K*(K+2*m))).sqrt(); p1=I((K-1)*(K-1+2*m)).sqrt(); Q=p-p1
    D=[I(0),I(0)]+[(I(m*m)+(p-j*Q).sq()).sqrt()-m-K+j for j in range(2,n)]
    g=r*D[2]; d=[v/g for v in D]; off=[I(j+1).sqrt() for j in range(M)]
    H=mp.matrix(n)
    for j in range(n): H[j,j]=mpf(d[j].mid())
    for j in range(M): H[j,j+1]=H[j+1,j]=mpf(off[j].mid())
    lam,V=mp.eigsy(H)
    lam=[rat(v) for v in lam]; v=[[rat(V[i,j]) for j in range(n)] for i in range(n)]
    # Approximate spectral expansion x(t)=V exp(-i Lambda t) V^T e0.
    coeff=v[0]; init=sum((abs(sum((v[i][j]*coeff[j] for j in range(n)),F(0))-(i==0)) for i in range(n)),F(0))
    # Frobenius norm bounded by entrywise sum, all residuals enclose true matrix.
    residual=F(0)
    for i in range(n):
        for j in range(n):
            x=(d[i]-lam[j])*v[i][j]
            if i: x=x+off[i-1]*v[i-1][j]
            if i<M: x=x+off[i]*v[i+1][j]
            residual+=x.ab()
    spec=init+T.h*residual*sum(map(abs,coeff))
    re,im=I(0),I(0)
    for j in range(n):
        co,si=cs(T*lam[j]); a=v[1][j]*coeff[j]; re=re+a*co; im=im-a*si
    # Exact cutoff bound from V1, using pi/2<11/7, exp(x^2/2)<4.
    x=F(11,7); tail=F(isqrt(M+1)+1)*x*4*x**M/isqrt(factorial(M))
    # Coordinate errors are each <= state-norm error. Rectangular enclosure is conservative.
    err=spec+tail; p1=(re+I(-err,err)).sq()+(im+I(-err,err)).sq()
    low=max(F(0),p1.l); high=min(F(1),p1.h); assert low<=high
    return {'K_eV':float(K),'r':float(r),'cutoff':M,'recoil_eV_mid':float(D[2].mid()),
            'spectral_state_error_upper':outward(spec,48,True),'analytic_tail_upper':outward(tail,18,True),
            'P1_lower':outward(low),'P1_upper':outward(high,upper=True),'width_upper':outward(high-low,18,True)}

def output_eff(g,ki,ke,gamma,det=0):
    k=ki+ke; s=k+gamma; R=4*g*g*s/(s*s+4*det*det)
    return ke*R/(gamma*k+R*(gamma+k))
def loss_checks():
    cases=[]
    for g,ki,gamma in [(1,.01,.02),(1,.1,.1),(1,.2,1),(1,0,.01)]:
        A=ki+gamma; B=ki+4*g*g/gamma; ke=sqrt(A*B); eta=output_eff(g,ki,ke,gamma)
        k=ki+ke; mat=np.array([[-gamma/2,-1j*g],[-1j*g,-k/2]],complex)
        # Independently integrate norm flux using exact 2x2 matrix exponential.
        val,err=quad(lambda t: ke*abs(expm(mat*t)[1,0])**2,0,np.inf,epsabs=1e-11,limit=300)
        assert abs(val-eta)<1e-8
        assert eta>=max(output_eff(g,ki,ke*f,gamma) for f in (.5,2))
        cases.append(dict(g=g,kappa_i=ki,gamma=gamma,kappa_e_opt=ke,eta=eta,quadrature=val,quad_error_est=err))
    assert abs(output_eff(1,0,1,0)-1)<1e-14
    return cases

def slab():
    # Ideal nondispersive dielectric slab; unit photon over periodic y,z cell.
    m=510998.95; K=200000.; en=1.; omega=en*e/hbar; k0=omega/c
    p=sqrt(K*(K+2*m)); p1=sqrt((K-en)*(K-en+2*m)); qc=(en*(2*(K+m)-en))/(p+p1); q=qc*e/(hbar*c)
    n=2.; chi=sqrt(q*q-k0*k0); u=sqrt(n*n*k0*k0-q*q); a=atan(n*n*chi/u)/u
    period=2*pi/q; L=round(.001/period)*period; W=100e-6; b=50e-9; w=5e-9
    IH=a+sin(2*u*a)/(2*u)+cos(u*a)**2/chi
    H0=sqrt(hbar*omega/(2*mu_0*W*L*IH)); Ez=chi*H0*cos(u*a)*exp(-chi*b)/(omega*epsilon_0)
    E=K+m; E1=E-en; alpha=sqrt((E+m)*(E1+m)/(4*E*E1))*(p/(E+m)+p1/(E1+m))
    g=e*c*alpha*Ez/(hbar*omega); delta=float(mp.sqrt(mp.mpf(str(m))**2+(mp.sqrt(mp.mpf(str(K))*(mp.mpf(str(K))+2*mp.mpf(str(m))))-2*(mp.sqrt(mp.mpf(str(K))*(mp.mpf(str(K))+2*mp.mpf(str(m))))-mp.sqrt((mp.mpf(str(K))-1)*(mp.mpf(str(K))-1+2*mp.mpf(str(m))))))**2)-mp.mpf(str(m))-K+2)
    # Maxwell matching and normalization checks, approximate floating point.
    residual=abs(u*math.tan(u*a)/(n*n*chi)-1); assert residual<1e-12
    beta=p/E; Ttrans=L/(beta*c)
    return dict(K_eV=K,photon_eV=en,n=n,q_over_k0=q/k0,slab_halfwidth_nm=a*1e9,decay_length_nm=1e9/chi,period_nm=period*1e9,L_m=L,W_m=W,gap_nm=b*1e9,Ez_V_m=Ez,alpha_z=alpha,g_rad_s=g,recoil_eV=delta,g_over_delta=g*hbar/(delta*e),transit_s=Ttrans,pulse_area=g*Ttrans,transverse_factor_lower=exp(-chi*w),transverse_factor_upper=exp(chi*w),boundary_rel_residual=residual)

def fel():
    m=510998.95; gi=1+65e6/m; lam=10.3e-6; ku=1.; C=1+ku*ku; min_period=.02; Emax=1e9; length=.54
    gz= sqrt(C/(1-(1+lam/min_period)**-2)); a0=Emax/m # SI volts/m divided by rest energy in eV
    def primitive(g):
        return .5*(g*sqrt(g*g-C)-C*math.acosh(g/sqrt(C)))
    def length_to(g): return (primitive(gi)-primitive(g))/(a0*ku)
    gf=gz if length_to(gz)<=length else brentq(lambda x:length_to(x)-length,gz,gi)
    def period(g): return lam/(1/sqrt(1-C/g**2)-1)
    return dict(initial_MeV=65,final_MeV=(gf-1)*m/1e6,ideal_extraction=(gi-gf)/(gi-1),length_m=length,lambda_r_m=lam,K_u=ku,peak_E_V_m=Emax,min_period_m=min_period,initial_period_m=period(gi),final_period_m=period(gf),resonance_floor_gamma=gz,active_constraint='period' if gf==gz else 'length')

def metro():
    d=10e-9; sigma=3e-9; V0=.9; q=2/(d+sqrt(d*d+4*sigma*sigma)); V=V0*exp(-d*q-.5*sigma*sigma*q*q); Fq=q*q*V*V
    return dict(d_nm=d*1e9,sigma_nm=sigma*1e9,V0=V0,q_opt_per_m=q,visibility=V,QFI_per_m2=Fq,one_shot_CR_nm=1e9/sqrt(Fq),hundred_shot_CR_nm=1e9/sqrt(100*Fq))

if __name__=='__main__':
    res={'scope':'Rational spectral enclosures for exact nominal scalar model; other examples are floating-point evaluations of analytic reduced models, not Maxwell/FEL simulations or measurements.', 'python':platform.python_version(),'spectral':[cert(str(K),r) for K in (100,1000,10000,200000) for r in ('0.002','0.005','0.01','0.02','0.05','0.1','0.2','0.5')], 'output_loss':loss_checks(),'ideal_slab':slab(),'reduced_FEL':fel(),'metrology':metro()}
    # The finite-time certificate optimum example: M=36, C=22, b=pi*Lambda/(2 delta), Lambda/delta=1e-9.
    b=pi*1e-9/2; rr=(b/(2*22**2))**(1/3); res['finite_loss_certificate']={'Lambda_over_delta':1e-9,'r_opt':rr,'upper_error_without_cutoff_or_other_errors':22**2*rr**2+b/rr}
    with (ROOT/'certified_scan.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=res['spectral'][0].keys()); w.writeheader(); w.writerows(res['spectral'])
    (ROOT/'verification_v2.json').write_text(json.dumps(res,indent=2)+'\n'); print(json.dumps(res,indent=2))
