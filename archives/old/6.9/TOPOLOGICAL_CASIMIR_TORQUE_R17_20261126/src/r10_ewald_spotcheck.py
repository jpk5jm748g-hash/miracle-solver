"""Independent floating-point Ewald cross-check, not an interval certificate.
The exact inequalities are proved by r10_periodic_certificate.py.
"""
import numpy as np
from scipy.special import erf,erfc
from itertools import product
from math import pi,sqrt,exp
from pathlib import Path
root=Path(__file__).resolve().parent.parent

def radial_hessian(vec, fp, fpp):
 r=np.linalg.norm(vec)
 return (fpp-fp/r)*np.outer(vec,vec)/r**2+(fp/r)*np.eye(3)

def ewald_diff(r,L):
 alpha=9/(4*L)
 rho=np.linalg.norm(r);x=alpha*rho
 # -erf(alpha*rho)/rho  (regularized self/central correction)
 # self derivatives by numerical stable integral of exp(-t^2 rho^2)
 from scipy.integrate import fixed_quad
 def fpt(t):
  e=exp(-(t*rho)**2)
  return -2/sqrt(pi)*(-2*t*t*rho*e)
 def fppt(t):
  e=exp(-(t*rho)**2)
  return -2/sqrt(pi)*((4*t**4*rho*rho-2*t*t)*e)
 fp,_=fixed_quad(np.vectorize(fpt),0,alpha,n=24)
 fpp,_=fixed_quad(np.vectorize(fppt),0,alpha,n=24)
 out=radial_hessian(r,fp,fpp)
 # Rapidly convergent erfc real images
 for n in product(range(-3,4),repeat=3):
  if n==(0,0,0):continue
  rr=r+L*np.array(n); R=np.linalg.norm(rr);x=alpha*R
  ee=exp(-x*x); er=erfc(x)
  fp=-er/R**2-2*alpha/sqrt(pi)*ee/R
  fpp=2*er/R**3+4*alpha/sqrt(pi)*ee/R**2+4*alpha**3/sqrt(pi)*ee
  out+=radial_hessian(rr,fp,fpp)
 # Reciprocal Fourier Hessian, pairing opposite reciprocal vectors
 for n in product(range(-5,6),repeat=3):
  if n==(0,0,0):continue
  nn=np.array(n,dtype=float); n2=nn@nn
  out+=-(4*pi/L**3)*np.exp(-16*pi*pi*n2/81)*np.outer(nn,nn)/n2*np.cos(2*pi*(nn@r)/L)
 return out

rs=[np.array([2.0,0.25,0.15]),np.array([0.2,0.3,0.4]),np.array([0.0,0.0,0.0])+np.array([1e-6,0,0])]
log=[]
for L in [80.0,100.0,200.0]:
 for r in rs:
  H=ewald_diff(r,L)
  val=np.linalg.norm(H,2);ub=54/L**3
  assert val<ub
  log.append(f'L={L:.0f} um r={np.array2string(r,precision=6)} norm(delta K)={val:.9e} um^-3 rigorous upper={ub:.9e} um^-3')
(root/'checks/r10_ewald_spotcheck.log').write_text('\n'.join(log)+'\n')
print('\n'.join(log))
