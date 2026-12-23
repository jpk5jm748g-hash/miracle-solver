#!/usr/bin/env python3
"""Independent local algebra/regression checks for R2, not a substitute for proof."""
import numpy as np, math
from pathlib import Path
from fractions import Fraction as F

# Static Maxwell transfer: K(r) = (3 rhat*rhat - I)/|r|^3.
# Its derivative along v has eigenvalues 3*(-t +/- sqrt(4+5*t*t))/2 and 3*t.
for t in np.linspace(-1,1,1001):
 s=math.sqrt(max(0.,1-t*t))
 D=3*np.array([[t,0,s],[0,t,0],[s,0,-2*t]])
 eig=np.linalg.eigvalsh(D)
 assert max(abs(eig))<=6+1e-13
for t in [-1.,1.]:
 s=0.
 D=3*np.array([[t,0,s],[0,t,0],[s,0,-2*t]])
 assert abs(max(abs(np.linalg.eigvalsh(D)))-6)<1e-13

# P_theta= u u^T, the derivative has spectrum {-1,0,+1}.
for theta in np.linspace(0,3,201):
 u=np.array([0,math.cos(theta),math.sin(theta)])
 u1=np.array([0,-math.sin(theta),math.cos(theta)])
 P=np.outer(u,u);P1=np.outer(u1,u)+np.outer(u,u1)
 assert np.linalg.norm(P@P-P)<1e-14
 assert abs(np.linalg.norm(P1,2)-1.)<1e-13

# q0 and the two certified rational witness margins are independent of pi numerics.
ch=F(1,200);R=F(1,2);a=F(3,100);b=F(3,200);rb=F(3,50)
d=F(100);gap=d-R-a-rb;ratio=(d/gap)**6
q0upper=F(22,7)*ch**2*R*a*b*rb**3/gap**6
assert q0upper < F(1,10**22)
assert 16*(ratio-1)+12*ratio*(6*ch+3*q0upper)<F(119,125)
print('PASS static Maxwell derivative spectral norm = 6/r^4')
print('PASS anisotropic projector differentiation')
print('PASS independent exact rational inequality, finite-contrast certificate')
