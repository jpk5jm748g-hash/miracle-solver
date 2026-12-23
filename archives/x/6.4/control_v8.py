"""Finite-box, one-parameter pulse search and exact-arithmetic analytic enclosure formulas.
Displayed bounds use floating-point evaluations (no roundoff enclosure). No device efficiency claim.
"""
from pathlib import Path
import json, math
import numpy as np
ROOT=Path(__file__).resolve().parent

def search(N=3,a=1.,m=1.,T=20.,steps=4000,ngrid=361):
    # u=-q A, q=1. The pulse is u=b sin^2(pi t/T) cos(2mt).
    # Target >=1.5 pairs in finite periodic box (not continuum density).
    grid=np.linspace(.10,.46,ngrid); target=1.5
    ks=2*np.pi*np.fft.fftfreq(N); x,y,z=np.meshgrid(ks,ks,ks,indexing='ij'); x,y,z=x.ravel(),y.ravel(),z.ravel()
    perp=np.hypot(np.sin(x),np.sin(y))/a; M0=m+(2-np.cos(x)-np.cos(y))/a
    def d(u):
        th=z[None,:]+a*u[:,None]; return np.stack([np.sin(th)/a,np.broadcast_to(perp,th.shape),M0+(1-np.cos(th))/a],axis=-1)
    D0=d(np.zeros(1))[0]; om0=np.linalg.norm(D0,axis=-1); n0=D0/om0[:,None]
    s=np.broadcast_to(-n0,(2,len(grid),N**3,3)).copy(); dt=T/steps
    for i in range(steps):
        t=(i+.5)*dt; F=np.sin(np.pi*t/T)**2*np.cos(2*m*t); D=d(grid*F); om=np.linalg.norm(D,axis=-1); nh=D/om[...,None]
        C=np.cos(2*om*dt)[None,...,None]; S=np.sin(2*om*dt)[None,...,None]*np.array([1,-1])[:,None,None,None]
        s=C*s+S*np.cross(nh,s)+(1-C)*nh*np.sum(nh*s,axis=-1,keepdims=True)
    prob=np.clip((1+np.sum(n0*s,axis=-1))/2,0,1).transpose(1,0,2).reshape(len(grid),-1)
    omega=np.tile(om0,2); pairs=prob.sum(axis=1); U=2*(prob*omega).sum(axis=1); eta=2*m*pairs/U
    # Uniform product-midpoint analytic operator error (derivation in manuscript).
    G1=np.pi/T+2*m; G2=2*np.pi**2/T**2+4*m*np.pi/T+4*m*m
    hmax=np.sqrt(3/a**2+(m+6/a)**2); h1=grid[-1]*G1; h2=a*h1*h1+grid[-1]*G2
    timeerr=T*dt**2*(hmax*h1/6+h2/24)
    halfgrid=(grid[1]-grid[0])/2; paramerr=T*halfgrid/2
    def bounds(delta):
        lo=np.maximum(0,np.sqrt(prob)-delta)**2; hi=np.minimum(1,np.sqrt(prob)+delta)**2
        return lo,hi
    lo,hi=bounds(timeerr); nlo=lo.sum(axis=1); Uhi=2*(hi*omega).sum(axis=1)
    Khi_center=2*(hi*(omega-m)).sum(axis=1)
    lower=1/(1+Khi_center/(2*m*nlo)); feasible=nlo>=target
    bestlow=int(np.argmax(np.where(feasible,lower,-1)))
    l,h=bounds(timeerr+paramerr); Nhi=h.sum(axis=1)
    # eta=1/(1+kinetic/rest); use lower kinetic and upper pair count, tighter than Ulo/Nhi.
    Khi=2*(h*(omega-m)).sum(axis=1); Klo=2*(l*(omega-m)).sum(axis=1)
    upper=1/(1+Klo/(2*m*Nhi)); possible=Nhi>=target
    bestupper=int(np.argmax(np.where(possible,upper,-1)))
    numerical=int(np.argmax(np.where(pairs>=target,eta,-1)))
    assert feasible.any() and lower[bestlow]<=upper[bestupper]+1e-12
    return dict(N=N,a=a,m=m,T=T,steps=steps,grid_count=ngrid,amplitude_interval=[float(grid[0]),float(grid[-1])],target_pairs=target,peak_u_derivative_bound=float(h1),midpoint_operator_bound=float(timeerr),parameter_operator_bound=float(paramerr),analytic_formula_lower_float=float(lower[bestlow]),analytic_formula_upper_float=float(upper[bestupper]),lower_at_amplitude=float(grid[bestlow]),upper_cell_center=float(grid[bestupper]),lower_at_nominal_pairs=float(pairs[bestlow]),lower_at_pair_count_lower=float(nlo[bestlow]),numerical_best_eta=float(eta[numerical]),numerical_best_amplitude=float(grid[numerical]),numerical_best_pairs=float(pairs[numerical]),scope='Fixed finite Wilson lattice, prescribed classical pulse family; net matter energy only. Analytic enclosure formulas evaluated with ordinary floating point, not rigorous rounded numerical certificate.')
if __name__=='__main__':
    out=search(); (ROOT/'control_v8.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
