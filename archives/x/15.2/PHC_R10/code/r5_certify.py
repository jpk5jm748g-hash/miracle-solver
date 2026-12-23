#!/usr/bin/env python3
"""Exact rational R5 certificates; no microscopic fit or measured yield."""
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import json, sys, platform
from r3_certify import sq, PI, material, interval
OUT=Path(__file__).resolve().parents[1]/'verification'
S=10**18
def down(x):return F(x.numerator*S//x.denominator,S)
def up(x):return -down(-x)
def enc(x):return interval((down(x[0]),up(x[1])))
def log_bounds(x,N=200):
    assert x>=1
    z=(x-1)/(x+1)
    lo=2*sum((z**(2*n+1)/F(2*n+1) for n in range(N)),F(0))
    hi=lo+2*z**(2*N+1)/((2*N+1)*(1-z*z))
    return down(lo),up(hi)
def exp_bounds(t,N=30):
    if t<0:
        lo,hi=exp_bounds(-t,N);return down(1/hi),up(1/lo)
    assert t<F(N+2)
    term=F(1);lo=term
    for n in range(1,N+1):term*=t/n;lo+=term
    hi=lo+term*t/(N+1)/(1-t/(N+2))
    return down(lo),up(hi)
# Exact longitudinal moment of circular torus: scalar and solenoidal tests.
R=F(12); aa=F(8); bb=F(529,4); A0=(1-aa/bb)/2
loghi=log_bounds(bb/aa)[1]/2
I0=aa*aa/4*(loghi-(1-aa/bb)/2)
def In(n):
    if n==0:return I0
    return A0*A0*aa**(n+2)/(2*n+4)+aa*aa/4*((bb**n-aa**n)/(2*n)-2*(bb**(n+1)-aa**(n+1))/((2*n+2)*bb)+(bb**(n+2)-aa**(n+2))/((2*n+4)*bb**2))
N=200
curv=sum((up(2*F(comb(2*n+2,n+1),4**(n+1))*In(n)/(R**(2*n+2)*aa)) for n in range(N)),F(0))
curv+=up(2*I0/(R**2*aa)*(bb/R**2)**N/(1-bb/R**2))
mc=(A0,1-A0*A0/(A0+curv)); assert mc[0]>F(1,3) and mc[1]<F('.544643')
# Elliptic tubes: longitudinal and solenoidal projection tests, independent of a mesh.
# Beta is outer ellipse scaling, A=4 radial, B=2 vertical.
def elliptical(m,beta):
    beta=F(beta); v=beta*beta; A=(1-1/v)/2; assert 1<beta<3
    l=log_bounds(beta)[1]; I=(l-(1-1/v)/2)/4
    # weighted rho inverse bound, from central symmetry of each section
    den=R*R-16*v
    if m==0:
        Eg=A*F(13,16) # (3+B^2/A^2)/4
        Ej=A*F(7,4)+16*I/den
    else:
        # angular derivative in the scalar potential; exact section/azimuth averages
        Eg=A*F(41,32)+F(m*m)*F(9,4)*20*l/(64*den)
        Ej=A*F(41,32)+10*I/den
    return A*A/Eg,1-A*A/Ej
ell=[]
for m in range(3):
    candidates=[(F(n,100),elliptical(m,F(n,100))) for n in range(110,300)]
    bl,lo=max(candidates,key=lambda z:z[1][0]);bh,hi=min(candidates,key=lambda z:z[1][1])
    ell.append((lo[0],hi[1],str(bl),str(bh)))
assert ell[0][0]>mc[1]
# Sharp separation is of electrostatic first moments, not optical absorptance.
# Exact same volume and Au nominal response as R4.
a,L=material('.62','2.081')[2:];r0=sq(L*L+a*a)[0];r1=sq((1-L)**2+a*a)[0]
assert 0<2*L+r0<2*L+sq(L*L+a*a)[1]<1
assert 0<2*L-1+r1<2*L-1+sq((1-L)**2+a*a)[1]<1 and r1>=1-L
slo=-a/(r0*((L+r0)**2+a*a));shi=-a/(r1*((r1-(1-L))**2+a*a))
f0=a/(L*L+a*a);f1=a/((1-L)**2+a*a);assert L<F(1,2)
rvhi=F('7.676634');assert rvhi**3>144*PI[1]
k=2*PI[1]/F('520.9');t=k*rvhi;Bret=3*t*t/4+t**3/9;rho=1+Bret/a
def moments(m,A2,B2):
    u0=(A2+B2)/8;u1=(A2-B2)/8
    if m==0:u0+=u1;u1=F(0)
    # u2 = u0 + u1 cos(m phi), u4 = 2*u2**2.
    w2=lambda j: F(1,2) if j==0 else F(1,4) if j==2 else F(0)
    w4=lambda j: F(3,8) if j==0 else F(1,4) if j==2 else F(1,16) if j==4 else F(0)
    M2=w2(0)*(R*R+3*u0)+w2(m)*3*u1
    M4=w4(0)*(R**4+10*R*R*u0+5*(2*u0*u0+u1*u1))+w4(m)*(10*R*R*u1+20*u0*u1)+w4(2*m)*5*u1*u1
    return M2,M4
rows=[]
for name,m,A2,B2,bounds in [('untwisted',0,F(16),F(4),ell[0]),('Mobius',1,F(16),F(4),ell[1]),('full_twist',2,F(16),F(4),ell[2]),('circular_torus',0,F(8),F(8),mc)]:
    ml,mh=bounds[:2];assert 0<ml<mh<1
    qlo=max(f1,f0+slo*mh);qhi=min(1/a,f1+shi*(ml-1));assert 0<qlo<qhi
    M2,M4=moments(m,A2,B2);assert M4>=M2*M2
    delta=k*k*sq(M4)[1]/2
    lo=a*(max(F(0),sq(qlo/a)[0]-delta/a)/rho)**2
    hi=min(1/a,a*(rho*sq(qhi/a)[1]+delta/a)**2+k*k*M2/a)
    # Also use universal single-direction lower norm bound, independent of cosine splitting.
    M0=max(sq(L*L+a*a)[1],sq((1-L)**2+a*a)[1]);lo=max(lo,a/(M0+Bret)**2)
    assert 0<lo<hi
    row={'shape':name,'depolarization_z':enc((ml,mh)),'static_sigma_abs_over_kV':enc((qlo,qhi)),'fullwave_mean_of_plus_minus_x_z_polarized_QV':enc((lo,hi)),'M2_x_nm2':str(M2),'M4_x_nm4':str(M4)}
    if len(bounds)==4:row['outer_ellipse_scale_for_lower_upper']=list(bounds[2:])
    rows.append(row)
# Weighted passivity ball exact sharp projection example.
b=(F(3,5),F(4,5));x=(F(4,5),F(2,5));norm=lambda q:sum((v*v for v in q),F(0));dot=lambda q,r:sum((v*w for v,w in zip(q,r)),F(0))
assert norm(b)==1 and norm(x)==dot(b,x) and x[0]**2==F(16,25)
# Uniform-in-angle one-pass Beer--Lambert ballistic transport (synthetic input).
alpha=F(1,10);ell0=F(5);mu0=F(4,5);d=F(4)
def integrand(mu,mode):
    beta=1/(ell0*mu)
    if mode=='thick':return (alpha/(alpha+beta),)*2
    if mode=='front':
        lo,hi=exp_bounds(-(alpha+beta)*d);fac=alpha/(alpha+beta);return fac*(1-hi),fac*(1-lo)
    assert beta>alpha
    al,ah=exp_bounds(-alpha*d);bl,bh=exp_bounds(-beta*d);fac=alpha/(beta-alpha)
    return fac*(al-bh),fac*(ah-bl)
def integral(mode,N=512):
    h=(1-mu0)/N
    lo=sum((down(integrand(mu0+i*h,mode)[0]) for i in range(N)),F(0))*h/2
    hi=sum((up(integrand(mu0+i*h,mode)[1]) for i in range(1,N+1)),F(0))*h/2
    return lo,hi
front,rear,thick=[integral(m) for m in ['front','rear','thick']];assert front[0]>rear[1]>0 and thick[0]>front[1]
bl,bh=1/ell0,1/(ell0*mu0)
dstar=(log_bounds(bh/alpha)[0]/(bh-alpha),log_bounds(bl/alpha)[1]/(bl-alpha))
# Sharp dark Arrhenius moment envelope under a bounded T and fixed mean.
Btemp=F(6000);Tl,Tm,Th=map(F,[300,330,360]);assert Btemp>2*Th
rl=exp_bounds(Btemp*(1/Tm-1/Tl));rh=exp_bounds(Btemp*(1/Tm-1/Th));w=(Tm-Tl)/(Th-Tl)
thermal=(1,(1-w)*rl[1]+w*rh[1]);assert thermal[1]>1
out={'scope':'Exact rational enclosures in specified local optical, passive-channel, ballistic and thermal models. No calibrated catalyst or measured yield.','environment':{'python':sys.version,'platform':platform.platform()},'circular_torus':{'outer_radius_squared_nm2':str(bb),'curvature_upper':str(curv),'series_terms':N},'geometry':rows,'strict_untwisted_minus_circular_moment_lower':str(down(ell[0][0]-mc[1])),'weighted_passivity_example':{'b':list(map(str,b)),'x':list(map(str,x)),'relaxed_optimum':'16/25'},'ballistic':{'alpha_inverse_nm':str(alpha),'mean_free_path_nm':str(ell0),'angular_threshold':str(mu0),'d_nm':str(d),'front':enc(front),'rear':enc(rear),'front_infinite_d_limit':enc(thick),'all_rear_maximizer_thickness_nm':enc(dstar)},'thermal':{'activation_temperature_K':6000,'temperature_limits_and_mean_K':[300,330,360],'dark_mean_rate_relative_to_rate_at_mean_T':enc(thermal)}}
(OUT/'r5_exact.json').write_text(json.dumps(out,indent=2)+'\n')
for row in rows:print(row['shape'],row['depolarization_z']['decimal'],row['static_sigma_abs_over_kV']['decimal'],row['fullwave_mean_of_plus_minus_x_z_polarized_QV']['decimal'],row.get('outer_ellipse_scale_for_lower_upper',''))
print('strict moment gap',float(ell[0][0]-mc[1]),'curvature upper',float(curv))
print('front/rear/thick',list(map(float,front)),list(map(float,rear)),list(map(float,thick)),'rear optimum d',list(map(float,dstar)))
print('thermal chord',float(thermal[1]),'passivity optimum',x[0]**2)
print('PASS: exact rational inequalities; no fitted material rates or 3D field solver.')
