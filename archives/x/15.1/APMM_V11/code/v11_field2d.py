"""2-D circular-rod Laplace reference with exact circular boundaries (MFS).
Not the 3-D segmented V10 geometry. Float residuals, not interval arithmetic.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, json
from scipy.optimize import root
from pathlib import Path
P=Path(__file__).resolve().parents[1]; R=6.; theta=np.arange(48)*2*np.pi/48
base=1.61*np.array([1,1j,-1,-1j]); v=np.array([.5,-.5,.5,-.5])
def G(z,s):
    z=np.asarray(z)[...,None]; return np.log(abs((R*R-z*s.conj())/(R*(z-s))))
def deriv(z,s):return -s.conj()/(R*R-z*s.conj())-1/(z-s)
def second(z,s):return -(s.conj()/(R*R-z*s.conj()))**2+1/(z-s)**2

def calc(c,a,tag,n=48):
    th=2*np.pi*np.arange(n)/n
    src=(c[:,None]+.60*a[:,None]*np.exp(1j*th)).ravel(); col=(c[:,None]+a[:,None]*np.exp(1j*th)).ravel()
    q=np.linalg.solve(G(col,src),np.repeat(v,n));
    # derivative of real analytic potential; zero RF field in transverse plane
    def func(x):
        p=deriv(x[0]+1j*x[1],src)@q;return [p.real,-p.imag]
    sol=root(func,[0.,0.]);assert sol.success or np.linalg.norm(func(sol.x))<1e-10
    z=complex(*sol.x); hess=second(z,src)@q
    # Dense boundary check, with analytic second derivative envelope in angle.
    # d/dtheta z = ia exp(i theta), |z''|=a. For each source, distance to
    # electrode circle >= ||c-s|-a|; image denominator >= R^2-|s|(|c|+a).
    # Log derivative and second derivative bound give interpolation gap M2*dtheta^2/8.
    N=4096; t=np.arange(N)*2*np.pi/N; eps=0.; dense=0.
    for center,r,V in zip(c,a,v):
        pts=center+r*np.exp(1j*t)
        res=max(abs(G(pts,src)@q-V));dense=max(dense,res)
        d=np.abs(np.abs(center-src)-r);im=R*R-abs(src)*(abs(center)+r)
        b1=1/d+abs(src)/im;b2=1/d**2+(abs(src)/im)**2
        m2=np.sum(abs(q)*(r*b1+r*r*b2));eps=max(eps,res+m2*(2*np.pi/N)**2/8)
    rho=min(np.abs(z-c)-a)*.99
    # If exact boundary sup error <= eps, max principle and harmonic disk
    # Fourier bound: |D_xx error| <= 4 eps/rho^2 (likewise any directional second derivative).
    return dict(case=tag,n=n,null_x_mm=z.real,null_y_mm=z.imag,curvature_per_mm2=abs(hess),dense_boundary_residual=float(dense),boundary_interpolation_envelope=float(eps),directional_curvature_error_formula=float(4*eps/rho**2),coeff_condition=float(np.linalg.cond(G(col,src))))
rows=[]
for n in [16,32,48]:rows.append(calc(base,np.full(4,.86),f'nominal_{n}',n))
for dr in [-.01,.01]:
    for da in [-.01,.01]:rows.append(calc((1.61+dr)*base/1.61,np.full(4,.86+da),f'sym_radial_{dr}_radius_{da}'))
for shift in [-.01,.01]:
    c=base.copy();c[0]+=shift;rows.append(calc(c,np.full(4,.86),f'one_rod_radial_{shift}'))
    c=base.copy();c[0]+=1j*shift;rows.append(calc(c,np.full(4,.86),f'one_rod_tangential_{shift}'))
out=dict(scope='2D infinitely long circular rods and grounded circular shield; not 3D or full tolerance box. Bound formula exact for exact data; float evaluations only.',rows=rows)
(P/'data/v11_field2d.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
