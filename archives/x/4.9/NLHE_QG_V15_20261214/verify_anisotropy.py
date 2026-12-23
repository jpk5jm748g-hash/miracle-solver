"""Symbolic check for the first anisotropic Corbino correction.
The analytic theorem and the operator-norm estimate are in paper.tex.
"""
import sympy as sp
r,theta,R1,R2,V,ell=sp.symbols('r theta R_1 R_2 V ell',positive=True)
phi0=-V*sp.log(r)/ell
f=1-(r*r+R1**2*R2**2/r**2)/(R1**2+R2**2)
u1=V/(2*ell)*f*sp.cos(2*theta)
def lap(F):
    return sp.diff(F,r,2)+sp.diff(F,r)/r+sp.diff(F,theta,2)/r**2
# (d_xx - d_yy) log r = - 2 cos(2 theta)/r^2
sphi0= 2*V*sp.cos(2*theta)/(ell*r*r)
assert sp.simplify(lap(phi0))==0
assert sp.simplify(lap(u1)+sphi0)==0
assert sp.simplify(u1.subs(r,R1))==0
assert sp.simplify(u1.subs(r,R2))==0
assert sp.simplify((sp.diff(phi0,r).subs(r,2)*ell/V)+sp.Rational(1,2))==0
print('PASS: Δ(phi0)=0, Δu1+(∂xx−∂yy)phi0=0, Dirichlet u1|R1,R2=0')
print('u1=',u1)
