#!/usr/bin/env python3
"""R5 independent algebraic, curvature-kinematic, and Gaussian-event tests."""
from fractions import Fraction
import math
import numpy as np
from scipy.linalg import expm
from r5_curved_solid_torus import analytic_certificate

c=analytic_certificate()
assert c['odd_sector_continuum_lower_s_minus2']=='40000'
assert c['odd_sector_continuum_upper_s_minus2']=='144250000/3'
assert c['gaussian_event_min_spectral_lower_s_minus2']=='39600'
assert c['gaussian_event_cross_parity_resolvent_relative_upper']=='1/98'
assert c['gaussian_event_lower_probability']>0.9999

# Analytic finite-dimensional channel gauge: arbitrary positive bond strengths
# and on-site values (matched between both channels). P is symmetric orthogonal.
N=7
P=np.array([[0,1],[1,0]])
I=np.eye(2)
Nmat=np.zeros((2*N,2*N))
G=np.eye(2*N)
W=[]
for j in range(N-1):
    W.append(P if j in (1,3,5) else I)
    G[2*(j+1):2*(j+2),2*(j+1):2*(j+2)]=W[j]@G[2*j:2*j+2,2*j:2*j+2]
for j in range(N):
    Nmat[2*j:2*j+2,2*j:2*j+2]+=(2+j/7.)*I
for j in range(N-1):
    k=(j+1)/11.
    ab=slice(2*j,2*j+2); cd=slice(2*j+2,2*j+4)
    Nmat[ab,ab]+=k*I;Nmat[cd,cd]+=k*I
    Nmat[ab,cd]+=-k*I;Nmat[cd,ab]+=-k*I
Ntw=G.T@Nmat@G
assert np.linalg.norm(Ntw-Ntw.T)<1.e-12
assert np.allclose(np.linalg.eigvalsh(Ntw),np.linalg.eigvalsh(Nmat))

# Full 3D curvature strain: cylindrical orthonormal components vs Cartesian
# Jacobian of the geometrically identical vector field.
def field_cart(x):
    X,Y,Z=x
    r=np.hypot(X,Y)
    th=np.arctan2(Y,X)
    er=np.array([np.cos(th),np.sin(th),0.])
    ep=np.array([-np.sin(th),np.cos(th),0.])
    ez=np.array([0.,0.,1.])
    ur=0.23*r*r*np.sin(1.2*th)+0.1*Z
    up=0.31*r*np.cos(.7*th)*Z
    uz=.42*np.sin(th)*r +.17*Z*Z
    return ur*er+up*ep+uz*ez

def strain_cyl(x):
    X,Y,Z=x
    r=np.hypot(X,Y)
    th=np.arctan2(Y,X)
    # ur=.23 r^2 sin(1.2 th)+.1 Z
    ur=.23*r*r*np.sin(1.2*th)+.1*Z
    up=.31*r*np.cos(.7*th)*Z
    urr=.46*r*np.sin(1.2*th)
    urt=.23*r*r*1.2*np.cos(1.2*th)
    urz=.1
    upr=.31*np.cos(.7*th)*Z
    upt=-.31*r*.7*np.sin(.7*th)*Z
    upz=.31*r*np.cos(.7*th)
    uzr=.42*np.sin(th)
    uzt=.42*r*np.cos(th)
    uzz=.34*Z
    # cylindrical orthonormal strain tensor
    e=np.array([[urr, .5*(urt/r+upr-up/r), .5*(urz+uzr)],
                [.5*(urt/r+upr-up/r), (upt+ur)/r, .5*(upz+uzt/r)],
                [.5*(urz+uzr),.5*(upz+uzt/r),uzz]])
    er=np.array([np.cos(th),np.sin(th),0.])
    ep=np.array([-np.sin(th),np.cos(th),0.])
    Q=np.column_stack((er,ep,np.array([0.,0.,1.])))
    return Q@e@Q.T

rng=np.random.default_rng(20261109)
for _ in range(25):
    theta=rng.uniform(-2.5,2.5)
    rr=rng.uniform(1.55,2.45)
    z=rng.uniform(-.3,.3)
    x=np.array([rr*np.cos(theta),rr*np.sin(theta),z])
    h=1.e-6
    jac=np.column_stack([(field_cart(x+np.eye(3)[j]*h)-
                         field_cart(x-np.eye(3)[j]*h))/(2*h) for j in range(3)])
    err=np.max(abs(.5*(jac+jac.T)-strain_cyl(x)))
    assert err<3.e-9,err

# Log-Gaussian material is positive for all outcomes, not just event E.
# Under E: ||X||<=1/100, so C/C0 bounded between 99/100 and 100/99.
for _ in range(30):
    H=[]
    for j in range(12):
        a=rng.normal(size=(4,4));h=.5*(a+a.T)
        h=h/(12*np.linalg.norm(h,2))
        H.append(h)
    z=rng.uniform(-5,5,size=12)
    X=sum(.002*z[j]*H[j] for j in range(12))
    C=expm(X)
    assert np.min(np.linalg.eigvalsh(C))>=.99-1.e-14
    assert np.max(np.linalg.eigvalsh(C))<=100/99+1.e-14

# Relative-form resolvent: || P_- (I+B)^-1 P_+ ||<=eps/(1-eps).
for _ in range(20):
    V=rng.normal(size=(8,8));V=.5*(V+V.T)
    eps=1/100
    B=V*(eps/np.linalg.norm(V,2))
    T=np.linalg.inv(np.eye(8)+B)
    cross=np.linalg.norm(T[4:,:4],2)
    assert cross<=eps/(1-eps)+1.e-12

print('PASS: exact Fraction spectral brackets and Gaussian confidence')
print('PASS: open-guide mechanical channel gauge equivalence')
print('PASS: cylindrical curvature strain vs 3D Cartesian derivatives')
print('PASS: log-Gaussian full tensor positivity on event E')
print('PASS: relative-form parity-mixing resolvent norm')
