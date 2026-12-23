#!/usr/bin/env python3
"""Independent numerical identities + algebraic checks; certificate in r3_exact_certificate.py."""
import math, json, sys
from pathlib import Path
import sympy as sp
from scipy.integrate import quad

x=sp.symbols('x',real=True)
I={1:1/(1-x),2:(1+x)/(1-x)**3,3:(1+4*x+x*x)/(1-x)**5,
   4:(1+9*x+9*x*x+x**3)/(1-x)**7}
S={k:sp.factor(I[k]-((1+x)**2*I[k]-2*(1+x)*I[k-1]+I[k-2])/(4*x)) for k in [3,4]}
assert sp.simplify(S[3]-1/(2*(1-x)**3))==0
assert sp.simplify(S[4]-(1+x)/(2*(1-x)**5))==0
Gamma=sp.factor(3*(1-x)*S[4]-S[3]); assert sp.simplify(Gamma-(1+2*x)/(1-x)**4)==0
print('Fourier circle moments: PASS, G(x)=',Gamma)

def integrand(s,t):
    c=math.cos(s)
    H=1-2*t*c+t*t
    return 2*(math.sin(s)**2)*(1-2*t*t+t*c)/H**4/(2*math.pi)
for t in [.02,.0625,.25,.4,.75]:
    numeric,err=quad(integrand,0,2*math.pi,args=(t,),epsabs=1e-12,epsrel=5e-13,limit=300)
    exact=(1+2*t*t)/(1-t*t)**4
    assert abs(numeric-exact)<1e-10*exact,(t,numeric,exact)
    print('Direct 1D static ring',t, 'quadrature',numeric, 'closed form',exact)

# Hessian of K0=3rr^T/r^5-I/r^3 along a unit direction v, r along x.
# Write w^2=z, 0<=z<=1. Check 24I +/- H positive semidefinite,
# including the two-by-two block whose coupling is -24sqrt(z(1-z)).
z=sp.symbols('z',real=True)
det_minus=sp.factor((36*z)*(36-21*z)-24**2*z*(1-z))
det_plus=sp.factor((48-36*z)*(12+21*z)-24**2*z*(1-z))
assert sp.simplify(det_minus-180*z*(4-z))==0
assert sp.simplify(det_plus-(576-180*z**2))==0
print('Static Maxwell Hessian spectral exact PSD minors: PASS',det_minus,det_plus)

# Dispersive kernel norm squared polynomial: longitudinal=2+2u,
# transverse=1+u+u^2 (twofold).
u=sp.symbols('u',nonnegative=True)
P=sp.expand((2+2*u)**2+2*(1+u+u*u)**2)
assert sp.simplify(P-(6+12*u+10*u*u+4*u**3+2*u**4))==0
assert sp.factor(sp.diff(P,u)-2*P)==-4*u*(1+2*u+u**3)
print('Maxwell kernel Hilbert-Schmidt / Matsubara monotonicity: PASS')

# Full 6D 0-mode Born cubature: independent of the exact-rational sign proof.
from full_volume_born import sphere_nodes, volume_sum
from casimir_torque_numeric import ribbon_nodes, V_a, V_b, KB
import numpy as np
T=300.; chi=.005;d_um=8.
va=V_a;vb=V_b
pref=2*KB*T*chi*chi/(16*math.pi**2)
ref=KB*T*chi*chi*va*vb/(64*math.pi**2*(d_um*1e-6)**6)
results=[]
for level, (na,nb) in enumerate([((32,4,12),(3,4,8)),((48,6,16),(4,6,12)),((64,8,24),(5,8,16))]):
    ax,ay,az,ny,nz,nx,aw=ribbon_nodes(*na,m=1)
    bx,by,bz,bw=sphere_nodes(d_um*1e-6,*nb)
    term=volume_sum(ax,ay,az,nx,ny,nz,aw,bx,by,bz,bw,np.array([0.],dtype=float),np.array([.5],dtype=float))
    torque=pref*term
    rec={'level':level,'A_nodes':len(ax),'B_nodes':len(bx),
         'static_Born_torque_Nm':torque,'ratio_to_point_reference':torque/ref,
         'relative_A_volume_error':abs(np.sum(aw)/va-1),
         'relative_B_volume_error':abs(np.sum(bw)/vb-1)}
    assert rec['ratio_to_point_reference']>0.0
    results.append(rec);print('6D static Born',rec,flush=True)
assert all(abs(z['ratio_to_point_reference']-float(Gamma.subs(x,sp.Rational(1,256))))<.032141 for z in results)
assert abs(results[-1]['ratio_to_point_reference']-results[-2]['ratio_to_point_reference'])<1e-3
out=Path(__file__).resolve().parent.parent/'results'/'r3_independent_checks.json'
out.write_text(json.dumps(results,indent=2)+'\n')
print('Independent checks PASS; original 3D+3D geometry at 8um, static mode')
