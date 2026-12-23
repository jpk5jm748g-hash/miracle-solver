#!/usr/bin/env python3
"""Exact rational R2 certificates. No material fitting or experimental data."""
from fractions import Fraction as F
from math import isqrt, factorial
from pathlib import Path
import json
from verify import solve

def sqrt_interval(x,d=24):
    x=F(x); s=10**d; n=isqrt(x.numerator*s*s//x.denominator)
    a,b=F(n,s),F(n+1,s)
    assert a*a<=x<b*b
    return a,b

def exp_negative(x,n=160):
    x=F(x); assert 0<=x<n+2
    term=F(1); partial=term
    for j in range(1,n+1):
        term*=x/j; partial+=term
    tail=term*x/(n+1)/(1-x/(n+2))
    assert tail>=0
    return 1/(partial+tail),1/partial

def dyn(D): return F(3,4)*D**2+D**3/9

def optical():
    # k=1; chi=-3+i; a=Im chi/|chi|^2=1/10.
    a=F(1,10); D=F(1,2); B=1+dyn(D)
    # |1/chi|<1/3. Bounds on sigma_abs/(k V) for any finite shape.
    lower=a/(B+F(1,3))**2; upper=1/a
    # True retarded sphere: exact electrostatic P0=(3+9i) E0,
    # incident plane-wave residual <= x + ||G-G0||*sqrt(90).
    x=F(1,1000); p0=sqrt_interval(90); e=(x+dyn(2*x)*p0[1])/a
    sphere=(a*max(F(0),p0[0]-e)**2,a*(p0[1]+e)**2)
    assert sphere[0]<9<sphere[1] and sphere[1]<upper
    # Periodic cube of volume fraction 1/8; eps_m=-2+10i, eps_b=1+10i.
    # Unit-volume normalization; imposed spatially constant current.
    f=F(1,8); delta=10
    residual=3*sqrt_interval(f*(1-f))[1]
    ep=residual/delta
    sm=sqrt_interval(f); sb=sqrt_interval(1-f)
    pm=(delta*max(F(0),sm[0]-ep)**2,delta*(sm[1]+ep)**2)
    pb=(delta*max(F(0),sb[0]-ep)**2,delta*(sb[1]+ep)**2)
    share=(pm[0]/(pm[0]+pb[1]),pm[1]/(pm[1]+pb[0]))
    assert 0<share[0]<=share[1]<1
    # passive Drude realization eps_m=-2+10i at chosen frequency
    gam=F(10,3); wp2=F(109,3)
    assert 1-wp2/(1+gam**2)==-2 and wp2*gam/(1+gam**2)==10
    return dict(finite_shape_normalized_absorption=(lower,upper),diameter_k=D,
                sphere_ka=x,sphere_normalized_absorption=sphere,sphere_p_error=e,
                periodic_cube=dict(metal_fraction=f,field_L2_error=ep,metal_power=pm,
                    host_power=pb,metal_share=share))

def kinetic(O,d,g=F(1),c=F(3,4)):
    # Integrate populations x,y and imaginary coherence b, rho12=i*b.
    # x'= -g*x - 2*O*b, y'= -g*y + 2*O*b,
    # b'= O*(x-y)-(g+d)*b.
    x,y,b=solve([[g,0,2*O],[0,g,-2*O],[-O,O,g+d]],[1,0,0])
    p=c*y
    assert x+y==1/g and p==2*c*O**2/(g*(g*(g+d)+4*O**2))
    failure=g*x+(g-c)*y
    assert p+failure==1
    return dict(p=p,failure=failure,pop_integral=(x,y),imag_coherence_integral=b)

def reactor_root(S,r=F(1,100)):
    # q=Cb=lambda=kappa=1; J^2-(2+S)J+S-r=0.
    D=sqrt_interval(4+S*S+4*r)
    a,b=(2+S-D[1])/2,(2+S-D[0])/2
    fun=lambda j:j*j-(2+S)*j+S-r
    assert fun(a)>=0>=fun(b) and 0<a<=b<min(1,S)
    return a,b

def optimize():
    p=kinetic(F(1,2),F(0))['p']; A=F(3,5); alpha=A*p; r=F(1,100)
    assert alpha==F(9,80)
    J=reactor_root(alpha,r)
    # Analytic flux optimum J*=sqrt(r^2+r)-r, then S(J)=J+(J+r)/(1-J).
    t=sqrt_interval(r*r+r); j=(t[0]-r,t[1]-r)
    s=lambda z:z+(z+r)/(1-z)
    S=(s(j[0]),s(j[1])); flux=(S[0]/alpha,S[1]/alpha)
    eta=(F(3,5)*alpha*j[0]/S[1],F(3,5)*alpha*j[1]/S[0])
    # independent exact rational feasible near-optimal design J=9/100.
    j0=F(9,100); s0=s(j0); f0=s0/alpha; n=s0-j0; C=1-j0
    assert C*n-r==j0 and s0==n+j0 and 1-C==j0
    # per normalized time: input photon 5/2 eV, credit enthalpy 2 eV,
    # net product enthalpy 2 eV, free energy 3/2 eV; model only.
    P=F(5,2)*f0; parasitic=F(2,5)*P; hot=F(3,5)*P
    hot_heat=hot-2*s0; buffer_heat=2*n; H=2*j0; G=F(3,2)*j0
    assert hot_heat>=0 and P==parasitic+hot_heat+buffer_heat+H
    assert P-G==parasitic+hot_heat+buffer_heat+H-G
    eta0=G/P; assert eta0<=eta[1]
    return dict(alpha=alpha,coherent=kinetic(F(1,2),F(0)),J_at_F1=J,
        eta_at_F1=(F(3,5)*J[0],F(3,5)*J[1]),J_star=j,S_star=S,F_star=flux,eta_star=eta,
        feasible=dict(J=j0,F=f0,S=s0,n=n,C=C,eta=eta0,P=P,parasitic=parasitic,hot_heat=hot_heat,
             buffer_heat=buffer_heat,H=H,G=G,energy_residual=P-parasitic-hot_heat-buffer_heat-H,
             optimality_gap_upper=eta[1]-eta0))

def microscopic():
    # Four distinct fermionic states, energies (0,1,2,3) in units of a gap.
    # beta*gap=ln(2), chemical potential zero; Bose occupation at gap is 1.
    eq=[F(1,1+2**e) for e in range(4)]; N=F(1)
    def events(f):
        R=f[0]*f[3]*(1-f[1])*(1-f[2])-f[1]*f[2]*(1-f[0])*(1-f[3])
        ee=[-R,R,R,-R]
        # phonon emission from state 2 to state 1, reverse absorption
        T=(N+1)*f[2]*(1-f[1])-N*f[1]*(1-f[2]); ep=[0,T,-T,0]
        assert sum(ee)==sum(ep)==0 and sum(i*x for i,x in enumerate(ee))==0
        assert sum(i*x for i,x in enumerate(ep))+T==0
        return dict(ee_net=R,ep_net=T,electron_energy_change=-T,phonon_energy_change=T)
    a=events(eq); assert a['ee_net']==a['ep_net']==0
    b=events([F(3,4),F(1,4),F(1,2),F(1,2)])
    assert b['ee_net']!=0 and b['ep_net']!=0
    # elastic interfacial forward minus reverse, arbitrary unit matrix-element rate
    fm,fc=F(3,4),F(1,4); jt=fm*(1-fc)-fc*(1-fm); assert jt==fm-fc==F(1,2)
    return dict(equilibrium_occupations=eq,equilibrium=a,driven=b,elastic_net=jt,
                electron_number_residual=0,total_energy_residual=0)

def thermal():
    lo=10**6*exp_negative(F(6000,299))[0]; hi=10**6*exp_negative(F(6000,301))[1]
    contrast=(F(9,1000)-hi,F(11,1000)-lo)
    assert 0<contrast[0]<=contrast[1]
    return dict(thermal_rate=(lo,hi),on_rate=(F(9,1000),F(11,1000)),signed_contrast=contrast,
                scope='independent synthetic interval; attribution requires controlled exclusion of other channels')

def convert(v):
    if isinstance(v,F):return {'exact':str(v),'decimal':float(v)}
    if isinstance(v,dict):return {k:convert(x) for k,x in v.items()}
    if isinstance(v,(list,tuple)):return [convert(x) for x in v]
    return v

if __name__=='__main__':
    result={'scope':'synthetic model; full-wave norm bounds, not resolved material fields',
            'optics':optical(),'microscopic':microscopic(),'kinetics_reactor_optimum':optimize(),'thermal':thermal()}
    dst=Path(__file__).resolve().parents[1]/'verification'/'r2_exact.json'
    dst.write_text(json.dumps(convert(result),indent=2)+'\n')
    def dec(v):
        if isinstance(v,F):return float(v)
        if isinstance(v,dict):return {k:dec(x) for k,x in v.items()}
        if isinstance(v,(list,tuple)):return [dec(x) for x in v]
        return v
    print(json.dumps(dec(result),indent=2))
