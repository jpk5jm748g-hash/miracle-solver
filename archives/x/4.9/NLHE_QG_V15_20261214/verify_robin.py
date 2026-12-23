"""Symbolic verification of distributed isotropic contact benchmark and examples."""
import sympy as s
import numpy as np
x,p,q,rho,eta1,eta2=s.symbols('x p q rho eta1 eta2', positive=True)
f=s.log(x)/x+p*x+q/x
assert s.simplify(-s.diff(x*s.diff(f,x),x)+f/x-2/x**2)==0
M=s.Matrix([[1-eta1,1+eta1],[rho+eta2,1/rho-eta2/rho**2]])
y=s.Matrix([eta1,-s.log(rho)/rho-eta2*(1-s.log(rho))/rho**2])
assert s.simplify(f.subs(x,1)-eta1*s.diff(f,x).subs(x,1)-(M*s.Matrix([p,q])-y)[0])==0
assert s.simplify(f.subs(x,rho)+eta2*s.diff(f,x).subs(x,rho)-(M*s.Matrix([p,q])-y)[1])==0
assert s.simplify(-M.det()-(rho-1/rho+eta1*(rho+1/rho)+eta2*(1+1/rho**2)+eta1*eta2*(1-1/rho**2)))==0
print('PASS: differential equation, two Robin traces, positive determinant magnitude')
L=np.log(2); R=2.; X=np.sqrt(2)
print('eta1=eta2, dimensionless probe factor f(sqrt(2))/(L+eta1+eta2/R)^2')
for e in [0,.01,.1,1,10]:
    a,b=np.linalg.solve([[1-e,1+e],[R+e,1/R-e/R**2]], [e,-L/R-e*(1-L)/R**2])
    F=(np.log(X)/X+a*X+b/X)/(L+e+e/R)**2
    print(e,F)
