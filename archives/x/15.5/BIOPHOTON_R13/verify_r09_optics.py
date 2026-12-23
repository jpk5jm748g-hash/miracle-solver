#!/usr/bin/env python3
"""Exact finite-ray and passive-mode certificates (standard-library rational arithmetic)."""
from fractions import Fraction as F
from math import isqrt
import json, heapq, pathlib, sys, time
P=pathlib.Path(__file__).resolve().parent

def exp_upper(x):
    assert 0<=x<22
    v=u=F(1)
    for j in range(1,21):u=u*x/j;v+=u
    return v+u*x/21/(1-x/22)
def exp_lower(x):
    v=u=F(1)
    for j in range(1,21):u=u*x/j;v+=u
    return v
# nearest z-face cap cos(theta)>=3/4; positive ballistic lower at every grid point.
ray=[]; rho=F(1,2*10**9)
for lam,t,a in [(450,F(5,3),F(2,25)),(550,F(4,3),F(1,25)),(650,F(1),F(1,50))]:
    c=1-a/t; b=1/(8*exp_upper(2*t)); candidates=[]
    for i in range(1,1001):
        R=F(i,10**9); assert R>rho
        off=rho*rho+(2*(t-a)*R+c*(rho/R)**2)/(1-c)
        candidates.append((b-47*off,R,off))
    margin,R,off=max(candidates);assert margin>0
    ray.append(dict(wavelength_nm=lam,rho_mm=str(rho),R_mm=str(R),ballistic_lower=str(b),offdiag_upper=str(off),margin=str(margin),margin_display=float(margin),inverse_inf_upper=float(1/margin)))
# Cavity: normalized intrinsic loss k_i=1; x=external loss, gamma=drive HWHM.
# F=4*x/((1+x)*(1+x+2*g)), in units of drive variance/k_i.
# Exact upper/lower sqrt brackets.
def sqrt_bounds(z,den=10**12):
    k=isqrt(z.numerator*den**2//z.denominator);lo=F(k,den);hi=F(k+1,den);assert lo*lo<=z<hi*hi;return lo,hi
cav=[]
for g in map(F,[0,1,10,100]):
    a,b=sqrt_bounds(1+2*g); optimal_lo=4/(1+b)**2;optimal_hi=4/(1+a)**2
    # at x*=sqrt(1+2g), F*=4/(1+x*)^2. Check derivative sign exactly.
    assert 1+2*g-a*a>=0 and 1+2*g-b*b<0
    cav.append(dict(gamma_over_intrinsic=str(g),external_over_intrinsic_lo=str(a),external_over_intrinsic_hi=str(b),normalized_max_flux_lo=str(optimal_lo),normalized_max_flux_hi=str(optimal_hi),external_display=float(a),flux_display=float(optimal_lo),critical_coupling_flux=float(F(4)/((1+1)*(1+1+2*g)))))
# Uniformly dissipative 2-mode example: A=[[x-2i,3/4-i/4],[3/4-i/4,y-2i]], C=(1/2,1/2).
# alpha=7/4; |J(x)-J(y)|<=64/343 ||x-y||_inf.
def J(x,y):return ((y-F(3,4))**2+F(49,16))/(4*((x*y-F(9,2))**2+(-2*(x+y)+F(3,8))**2))
L=F(64,343);tol=F(1,100000);best=F(-1);bestxy=None;Q=[];counter=0;leaves=0
start=time.monotonic()
def add(x,y,r):
    global best,bestxy,counter,leaves
    v=J(x,y);counter+=1
    if v>best:best=v;bestxy=(x,y)
    ub=v+L*r
    if ub>best+tol:heapq.heappush(Q,(-ub,counter,x,y,r))
    else:leaves+=1
add(F(0),F(0),F(2))
while Q and -Q[0][0]>best+tol:
    ub,_,x,y,r=heapq.heappop(Q);r/=2
    for i in [-1,1]:
        for j in [-1,1]:add(x+i*r,y+j*r,r)
    assert counter<2000000
# Every discarded box has bound <= then-best+tol <= final-best+tol.
upper=best+tol
out=dict(environment=dict(python=sys.version,external_solver=False),ray=ray,cavity=cav,passive_matrix=dict(objective_lower=str(best),objective_upper=str(upper),lower_display=float(best),upper_display=float(upper),best_point=[str(z) for z in bestxy],best_point_display=[float(z) for z in bestxy],tolerance=str(tol),evaluated_boxes=counter,remaining_heap=len(Q),discarded_leaves=leaves,elapsed=time.monotonic()-start))
(P/'results_r09_optics.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
