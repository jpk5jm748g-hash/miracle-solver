#!/usr/bin/env python3
"""Exact-rational R5 certificate for finite-contrast Casimir torque.
All sign decisions are Fraction-based.  Cosine, square root, oscillator,
exponential and the Matsubara tails are rigorously outward bounded.
The continuum Maxwell operator inequalities and one-dimensional comparison
inequalities are proved in the R5 manuscript, not inferred from this code.
"""
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
import argparse, json

def fl(x,Den=10**6):return F(x.numerator*Den//x.denominator,Den)
def ce(x,Den=10**6):return -fl(-x,Den)

def arctan_bracket(inv,N=12):
    x=F(1,inv)
    sm=lambda j:sum(((-1)**k*x**(2*k+1)/F(2*k+1)) for k in range(j))
    return sm(N),sm(N+1)

def pi_bounds():
    l5,u5=arctan_bracket(5,12)
    l239,u239=arctan_bracket(239,12)
    l=16*l5-4*u239;u=16*u5-4*l239
    a=F(3141592653589793,10**15)
    b=F(3141592653589794,10**15)
    assert a<l<u<b,(float(l),float(u))
    return a,b,{'machin_bracket_verified':True,'lo':str(a),'hi':str(b)}

def cos_poly(t,M=15):
    p=sum((-1)**k*t**(2*k)/factorial(2*k) for k in range(M+1))
    err=t**(2*M+2)/factorial(2*M+2)
    return p,err

def cosine_interval(j,N,pil,piu):
    if j==0:return F(1),F(1)
    if j==N:return F(-1),F(-1)
    tl=F(j,N)*pil;tu=F(j,N)*piu
    assert 0<tl<tu<piu
    pL,eL=cos_poly(tl);pU,eU=cos_poly(tu)
    lo=fl(pU-eU,10**6);hi=ce(pL+eL,10**6)
    assert -1<=lo<=hi<=1,(j,lo,hi)
    return lo,hi

def sqrt_bounds(x,Den=10**4):
    assert x>=0
    y=x.numerator*Den*Den//x.denominator
    m=isqrt(y)
    lo=F(m,Den);hi=F(m+(m*m*x.denominator!=x.numerator*Den*Den),Den)
    assert lo*lo<=x<=hi*hi
    return lo,hi

def exp_taylor(x,N=40):
    assert x>=0
    return sum(x**j/factorial(j) for j in range(N+1))

def upper_exp_minus(x):
    """x exact lower bound to exponent; Taylor lower bound e^x -> upper e^-x."""
    assert x>=0
    return 1/exp_taylor(fl(x,1000),40)

def lower_exp_minus(x):
    """x exact upper bound to exponent; Bernoulli lower e^-x."""
    x=ce(x,1000);N=512
    assert 0<=x<N
    return (1-x/N)**N

def W0(x):return 2+2*x+x*x
def W1(x):return 6+6*x+F(7,2)*x*x+x**3
def W2(x):return 24+24*x+19*x*x+6*x**3+x**4

def polys_convolve(a,b):
    out=[F(0)]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):out[i+j]+=u*v
    return out

def sums_0to4(q):
    assert 0<q<1
    return [q/(1-q),q/(1-q)**2,q*(1+q)/(1-q)**3,q*(1+4*q+q*q)/(1-q)**4,q*(1+11*q+11*q*q+q**3)/(1-q)**5]

def input_model():
    return {'R':F(1,2),'a':F(3,100),'b':F(3,200),'rb':F(3,50),'chi':F(1,50),'T':300}

def physical_modes(pi_l,pi_u):
    kb=F(1380649,10**29) # exact SI Boltzmann constant, J/K
    h=F(662607015,10**42)  # exact SI Planck constant, J s
    c=299792458 # exact speed of light, m/s
    T=300
    def mk(p):return 4*p*p*kb*T/F(h*c*10**6) # κ_1 in inverse micrometers
    kl=fl(mk(pi_l),10**6);ku=ce(mk(pi_u),10**6)
    assert kl>0 and ku>kl
    return kl,ku,kb,h,c

def lorentz_lower(n,kap_ub,c):
    # xi= c*kappa*1e6; oscillator strengths/rates are exact theoretical inputs.
    xi=c*kap_ub*10**6
    OmA,ga=F(15,10)*10**15,F(12,100)*10**15
    OmB,gb=F(18,10)*10**15,F(14,100)*10**15
    def f(O,g):return O*O/(O*O+g*xi+xi*xi)
    return f(OmA,ga)*f(OmB,gb)

def zero_geometry(d,mod):
    R,a,b,rb,chi= (mod[z] for z in ['R','a','b','rb','chi'])
    ell=a+rb;t=R/d;g=d-R-ell
    gamma=(1+2*t*t)/(1-t*t)**4
    I4=(1+9*t*t+9*t**4+t**6)/(1-t*t)**7
    mu=max(a*a,b*b)/(4*R)
    nu=(a*a+b*b)/4+3*rb*rb/5
    geom=I4/d**2*(96*mu*(d+R)+336*nu*(1-ell/(d-R))**(-8))
    return gamma,geom,mu,nu,g

def mode_shape_upper(d,n,kl,ku,mod,pil,piu,N=128):
    R,a,b,rb= (mod[z] for z in ['R','a','b','rb'])
    ell=a+rb; _,_,mu,nu,_=zero_geometry(d,mod)
    kapL,kapU=n*kl,n*ku
    total=F(0)
    for j in range(N):
        _,co_hi=cosine_interval(j,N,pil,piu)
        co_lo,_=cosine_interval(j,N,pil,piu)
        rlo,_=sqrt_bounds(d*d+R*R-2*d*R*co_hi)
        _,rhi=sqrt_bounds(d*d+R*R-2*d*R*co_lo)
        assert rlo>ell
        xhi=ce(kapU*rhi,1000)
        xrhi=ce(kapU*(rhi-ell),1000)
        # Radial envelope is monotone decreasing for fixed kappa; each
        # polynomial is coefficientwise positive after dividing by r powers.
        e1=upper_exp_minus(2*kapL*rlo)
        e2=upper_exp_minus(2*kapL*(rlo-ell))
        g1=2*mu*W0(xhi)*W1(xhi)*e1/rlo**7
        g2=nu*(W1(xrhi)**2+W0(xrhi)*W2(xrhi))*e2/(rlo-ell)**8
        total+=g1+g2
    return 8*d**6*total/N

def jensen_center_lower(d,n,kl,ku,c,mod):
    R=mod['R']
    _,rho_ub=sqrt_bounds(d*d+R*R,10**5)
    xhi=ce(n*ku*rho_ub,1000)
    h=(d/rho_ub)**6*lower_exp_minus(2*xhi)*(1+xhi+xhi*xhi)**2
    factor=(1-3*R/(d+R))
    assert factor>0
    f_low=lorentz_lower(n,n*ku,c)
    # e^-2x A(x)^2 decreasing for x>=1, so use the upper x in all factors.
    assert n*kl*(d-R)>1
    return 2*f_low*h*factor

def spec_bounds(d,mod,z0,M,exp_degree):
    R,a,b,rb,chi=(mod[z] for z in ['R','a','b','rb','chi'])
    g=d-R-a-rb; r=(d/g)**6
    q0=F(22,7)*chi*chi*R*a*b*rb**3/g**6
    assert q0<F(1,100000)
    alpha=F(71,100);assert 2*alpha*alpha>1
    yR=alpha*(R+a)+rb;zR=a+rb
    Uy=[F(1,2)+3*yR/g,F(1,2)+3*yR/g,F(1,2)+yR/g]
    Uz=[alpha+3*zR/g,alpha+3*zR/g,alpha+zR/g]
    Y,Z=Uy[0],Uz[0]
    sq=Y*Y+Z*Z
    _,S=sqrt_bounds(sq,10**6)
    e0=2*r*(4*chi*Y*S+2*chi*Y*Y+2*q0/(1-q0)*Y*(S+chi*Y))
    assert exp_taylor(2*z0,exp_degree)>M
    q=F(1,M); ss=sums_0to4(q)
    YY=polys_convolve(Uy,Uy);YZ=polys_convolve(Uy,Uz)
    # S <= Uy+Uz, and δ_n <= chi; each n≥1 error polynomial.
    scattPoly=[ (6*chi+2*q0*chi/(1-q0))*YY[i]+(4*chi+2*q0/(1-q0))*YZ[i] for i in range(5)]
    escatt=e0+4*r*sum(scattPoly[i]*z0**i*ss[i] for i in range(5))
    bornPoly=[YY[i]+YZ[i] for i in range(5)]
    tail=8*r*sum(bornPoly[i]*z0**i*(ss[i]-q-2**i*q*q) for i in range(5)) # n≥3
    return e0,escatt,tail,q0,{
      'Y':Y,'Z':Z,'r':r,'z0':z0,'M':M,'q':q,
      'scatt_high_ub':escatt-e0,'born_tail_n3_ub':tail
    }

def cert(d,z0,M,exdeg,claim,N,mod,pil,piu,kl,ku,c):
    gam,geom,mu,nu,g=zero_geometry(d,mod)
    ztrue_lo=kl*g
    assert ztrue_lo>z0,(ztrue_lo,z0)
    e0,escatt,tail,q0,aux=spec_bounds(d,mod,z0,M,exdeg)
    v={}
    for n in (1,2):
        v[f'L{n}']=jensen_center_lower(d,n,kl,ku,c,mod)
        v[f'G{n}']=mode_shape_upper(d,n,kl,ku,mod,pil,piu,N=N)
    margin=gam-geom+v['L1']-v['G1']+v['L2']-v['G2']-escatt-tail
    print(f'd={float(d):.3f}um, zero={float(gam-geom):.9f}, n1={float(v["L1"]-v["G1"]):.9f}, n2={float(v["L2"]-v["G2"]):.9f}, all_scatt<={float(escatt):.9f}, high_born_n>=3<={float(tail):.9f}, net={float(margin):.9f}, target={float(claim):.9f}')
    assert margin>claim,(d,float(margin),float(claim))
    vals=dict(gamma=gam,zero_geometry_upper=geom,mode1_center_lower=v['L1'],mode1_shape_upper=v['G1'],mode2_center_lower=v['L2'],mode2_shape_upper=v['G2'],all_modes_scatt_upper=escatt,all_higher_born_abs_upper=tail,margin_lower=margin,certified_claim=claim,zero_selfdressing_upper=e0,q0_upper=q0,**aux)
    return {'d_um':str(d),'chi':str(mod['chi']),'T_K':mod['T'],'claim_fraction':str(claim),'N_interval_subdivisions':N,'outward_rational_intervals_1e_minus_10':{key:{'lower':str(fl(x,10**10)),'upper':str(ce(x,10**10))} for key,x in vals.items()},'display':{key:float(x) for key,x in vals.items()}}

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path);args=p.parse_args()
    pil,piu,pi_info=pi_bounds();kl,ku,kb,h,c=physical_modes(pil,piu)
    mod=input_model()
    configurations=[(F(39,10),F(68,25),230,35,F(1,100),128),
                    (F(4),F(14,5),270,35,F(1,10),128),
                    (F(6),F(22,5),6500,35,F(2,3),128)]
    rec=[cert(*p,mod,pil,piu,kl,ku,c) for p in configurations]
    out={'title':'R5 exact finite-contrast, all-Matsubara Maxwell torque sign certificates',
         'date_KST':'2026-11-16','scope':'Exact chosen local passive Lorentz model; 3D finite thickened Mobius plus spherical probe, T=300 K.',
         'pi':pi_info,'kappa1_um_lower':str(kl),'kappa1_um_upper':str(ku),
         'method':'Exact rational Jensen centreline positives for n=1,2; certified Yukawa derivative bounds; left Darboux quadrature for finite-body thickness; exact positive-series upper for all scattering and n>=3 Born terms.',
         'certificates':rec,'unresolved':['2 micrometer sign at chi=0.020; current bounds insufficient','direct continuum finite-contrast T-matrix interval solve','material fabrication/observable detection']}
    if args.out:
        args.out.parent.mkdir(parents=True,exist_ok=True)
        args.out.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
    print('R5 EXACT RATIONAL CERTIFICATES: PASS')
if __name__=='__main__':main()
